# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using LinearAlgebra
using Random
using JSON3
using PhaseCraft
using PhaseCraft.SpectralFFTL
using PhaseCraft.AdjointFFTL
using PhaseCraft.DiffFIRMultiPoint
using PhaseCraft.DiffIIRBiquads
using PhaseCraft.Spec: QUANT_Q1_23
using PhaseCraft.FixedPoint: QFormatSpec, compute_preringing_db, quantize_taps
using PhaseCraft.PhaseEngine: certify_minphase_auto
using PhaseCraft.ManifestV0Exporter: verify_manifest_v0, write_manifest_v0
using PhaseCraft.OracleBMOA: run_bmoa_audit

const DDSP_ROOT = normpath(joinpath(@__DIR__, ".."))
const DDSP_SCHEMA = joinpath(DDSP_ROOT, "spec", "dsp-coeff-manifest.schema.json")
const DDSP_PY = joinpath(DDSP_ROOT, "scripts", "verify_manifest_python.py")

# Holomorphic reference forwards (real cos/sin DFT): valid complex-step extensions of Re/Im of rfft
function _ddsp_rfft_ref(h, M)
    nr = M ÷ 2 + 1
    Hr = [sum(h[n] * cos(2π * (k - 1) * (n - 1) / M) for n in eachindex(h)) for k in 1:nr]
    Hi = [-sum(h[n] * sin(2π * (k - 1) * (n - 1) / M) for n in eachindex(h)) for k in 1:nr]
    return Hr, Hi
end

function _ddsp_hot!(g, aw, h, u, N, beta)
    forward_spectra!(aw, h)
    fill!(aw.G_H, zero(ComplexF64))
    group_delay_forward_and_adjoint!(aw.gd, aw.G_H, aw.G_D, aw.H, aw.D, u)
    smooth_true_peak_4x_and_adjoint!(aw.G_H, aw, aw.H; beta=beta)
    rfft_adjoint!(g, aw.ws, aw.G_H, N)
    rfft_adjoint!(g, aw.ws, aw.G_D, N, true)
    return nothing
end
_ddsp_hot_allocs(g, aw, h, u, N, beta) = (_ddsp_hot!(g, aw, h, u, N, beta); @allocated _ddsp_hot!(g, aw, h, u, N, beta))

_ddsp_bell(f, f0, g, Q) = g / (1 + (Q * (f / f0 - f0 / f))^2)

function _ddsp_rbj_peak(f0, gdb, Q, fs)
    A = 10^(gdb / 40)
    w = 2π * f0 / fs
    al = sin(w) / (2Q)
    a0 = 1 + al / A
    return BiquadSection((1 + al * A) / a0, -2cos(w) / a0, (1 - al * A) / a0, -2cos(w) / a0, (1 - al / A) / a0)
end

function _ddsp_zero_radius(s::BiquadSection)
    disc = s.b1^2 - 4 * s.b0 * s.b2
    disc < 0 && return sqrt(s.b2 / s.b0)
    return max(abs(-s.b1 + sqrt(disc)), abs(-s.b1 - sqrt(disc))) / (2 * abs(s.b0))
end

# Andrew Simper's linear trapezoidal SVF tick (time domain), independent of the analytic SOS mapping
function _ddsp_simper_svf(s::CytomicSVFSection, x)
    a1 = 1 / (1 + s.g * (s.g + s.k))
    a2 = s.g * a1
    a3 = s.g * a2
    ic1 = ic2 = 0.0
    y = similar(x)
    for n in eachindex(x)
        v3 = x[n] - ic2
        v1 = a1 * ic1 + a2 * v3
        v2 = ic2 + a2 * ic1 + a3 * v3
        ic1 = 2v1 - ic1
        ic2 = 2v2 - ic2
        y[n] = s.m0 * x[n] + s.m1 * v1 + s.m2 * v2
    end
    return y
end

@testset "Direct DDSP (AdjointFFTL, Multi-Point FIR, Stable IIR / SVF Biquads)" begin
    @testset "Complex-step gradient verification (< 1e-11) & AllocCheck" begin
        rng = MersenneTwister(1201)
        M, N, beta = 64, 24, 40.0
        h = randn(rng, N) .* 0.3
        h[1] += 1.0
        aw = AdjointWorkspace(M)
        nr = aw.ws.n_rfft
        a, b, c = randn(rng, nr), randn(rng, nr), rand(rng, nr)

        L1(x) = (R = _ddsp_rfft_ref(x, M); sum(a .* R[1] .+ b .* R[2] .+ c .* (R[1] .^ 2 .+ R[2] .^ 2)))
        forward_spectra!(aw, h)
        G = ComplexF64[(a[k] + 2c[k] * real(aw.H[k])) + im * (b[k] + 2c[k] * imag(aw.H[k])) for k in 1:nr]
        g = zeros(N)
        rfft_adjoint!(g, aw.ws, G, N)
        gc = complex_step_grad(L1, h)
        @test norm(g - gc) / norm(gc) < 1e-11

        w, v = randn(rng, nr), rand(rng, nr)
        function L2(x)
            Hr, Hi = _ddsp_rfft_ref(x, M)
            Dr, Di = _ddsp_rfft_ref(x .* (0:(length(x) - 1)), M)
            tau = (Dr .* Hr .+ Di .* Hi) ./ (Hr .^ 2 .+ Hi .^ 2 .+ 1e-12)
            return sum(w .* tau .+ v .* tau .^ 2)
        end
        gd = group_delay_smooth!(zeros(nr), aw.H, aw.D)
        GH, GD = zeros(ComplexF64, nr), zeros(ComplexF64, nr)
        group_delay_forward_and_adjoint!(gd, GH, GD, aw.H, aw.D, w .+ 2v .* gd)
        g = zeros(N)
        rfft_adjoint!(g, aw.ws, GH, N)
        rfft_adjoint!(g, aw.ws, GD, N, true)
        gc = complex_step_grad(L2, h)
        @test norm(g - gc) / norm(gc) < 1e-11

        M4 = 4M
        function L3(x)
            Hr, Hi = _ddsp_rfft_ref(x, M)
            y = [(4 / M4) * (Hr[1] + sum((k == nr ? 1.0 : 2.0) * (Hr[k] * cos(2π * (k - 1) * (m - 1) / M4) -
                Hi[k] * sin(2π * (k - 1) * (m - 1) / M4)) for k in 2:nr)) for m in 1:M4]
            ymax = maximum(abs.(real.(y)))
            return log(sum(exp.(beta .* (y .- ymax)) .+ exp.(-beta .* (y .+ ymax)))) / beta + ymax
        end
        GH = zeros(ComplexF64, nr)
        p = smooth_true_peak_4x_and_adjoint!(GH, aw, aw.H; beta=beta)
        g = zeros(N)
        rfft_adjoint!(g, aw.ws, GH, N)
        gc = complex_step_grad(L3, h)
        @test norm(g - gc) / norm(gc) < 1e-11
        ymax = maximum(abs, aw.y_up)
        @test ymax <= p <= ymax + log(2M4) / beta
        @test isapprox(p, L3(h); rtol=1e-13)

        u = randn(rng, nr)
        gg = zeros(N)
        @test isfinite(verify_adjoint_kernels_noalloc!(gg, aw, u, N, beta)) # static @check_allocs proof
        @test _ddsp_hot_allocs(gg, aw, h, u, N, beta) == 0

        # F03 regression: PHR inequality AL (Nocedal & Wright, 2006) stays bounded when g < -λ/ρ
        λ, ρ, g_neg = 2.5, 4.0, -5.0
        @test DiffFIRMultiPoint._al(λ, ρ, g_neg) == -(λ^2) / (2.0 * ρ)
        @test DiffFIRMultiPoint._al_slope(λ, ρ, g_neg) == 0.0
        g_act, eps_fd = 0.3, 1e-6
        fd_slope = (DiffFIRMultiPoint._al(λ, ρ, g_act + eps_fd) - DiffFIRMultiPoint._al(λ, ρ, g_act - eps_fd)) / (2.0 * eps_fd)
        @test isapprox(DiffFIRMultiPoint._al_slope(λ, ρ, g_act), fd_slope; rtol=1e-7)
    end

    @testset "DiffFIRMultiPoint: 3 positions, incoherent modal null, hard constraints, manifest" begin
        fs = 48_000.0
        f = exp.(range(log(20.0), log(20_000.0); length=480))
        base = [_ddsp_bell(x, 60.0, 8.0, 4.0) + _ddsp_bell(x, 2500.0, -4.0, 1.2) - 0.5 * log2(max(x, 1000.0) / 1000.0) for x in f]
        pos = [base .+ 0.8 .* sin.(log.(f) .* 3.1 .+ k) for k in 1:3]
        pos[3] .+= [_ddsp_bell(x, 120.0, -20.0, 8.0) for x in f] # deep spatial null below Schroeder
        coh3 = [abs(log(x / 120.0)) < 0.15 ? 0.25 : 0.95 for x in f]
        mk(coh) = [SpatialObservation("p$k", copy(f), pos[k], nothing, k == 3 ? coh : fill(0.95, length(f)), 1.0) for k in 1:3]
        contract(obs; anchor=1) = DiffFIRContract(; fs_hz=fs, n_taps=511, n_fft=8192, observations=obs, target_freqs_hz=copy(f),
            target_mag_db=zeros(length(f)), band_low_hz=30.0, band_high_hz=16_000.0, schroeder_hz=250.0,
            max_modal_boost_db=0.0, max_boost_db=6.0, max_cut_db=-12.0, max_group_delay_ms=12.0,
            max_preringing_db=-30.0, max_true_peak_dbtp=-1.0, peak_anchor_index=anchor)
        c = contract(mk(coh3))
        r = optimize_fir_multipoint_ddsp(c; phase=:minimum)

        # (a) monotone acceptance with a strict multi-point ERB improvement over the deterministic warm start
        @test r.accepted
        @test isempty(r.diagnostics)
        @test r.opt.erb_multipoint_db < r.warm.erb_multipoint_db - 0.05
        @test r.taps_q == r.opt.taps_q

        # (b) no aggressive boost into the low-coherence (γ² = 0.25) modal null at 120 Hz
        ws = SpectralWorkspace(c.n_fft)
        Ldb(t) = 20 .* log10.(abs.(eval_freq_response!(zeros(ComplexF64, ws.n_rfft), ws, t)))
        fb = [(k - 1) * fs / c.n_fft for k in 1:(ws.n_rfft)]
        i_null = findall(x -> 110 <= x <= 130, fb)
        i_ref = findall(x -> 300 <= x <= 1000, fb)
        rel_boost(t) = (L = Ldb(t); maximum(L[i_null]) - sort(L[i_ref])[cld(length(i_ref), 2)])
        L = Ldb(r.taps_q)
        @test maximum(L[i_null]) <= c.max_modal_boost_db
        @test rel_boost(r.taps_q) < 3.0
        r_blind = optimize_fir_multipoint_ddsp(contract(mk(nothing)); phase=:minimum) # same data, coherence ignored
        @test rel_boost(r_blind.taps) > rel_boost(r.taps_q) + 1.0

        # (c) exact hard constraints on the quantized taps (independent recomputation where cheap)
        @test r.opt.feasible
        @test r.opt.true_peak_dbtp <= c.max_true_peak_dbtp
        @test r.opt.max_group_delay_ms <= c.max_group_delay_ms
        @test r.opt.preringing_db <= c.max_preringing_db
        @test compute_preringing_db(r.taps_q) <= c.max_preringing_db
        gd = group_delay_samples!(zeros(ws.n_rfft), ws, r.taps_q)
        @test maximum(gd[findall(x -> 30 <= x <= 16_000, fb)]) * 1000 / fs <= c.max_group_delay_ms
        @test maximum(L[findall(x -> x < 250, fb)]) <= c.max_modal_boost_db
        @test r.opt.minphase_status == :strictly_minimum_phase
        sc_opt = certify_minphase_auto(r.opt.taps_q)
        @test sc_opt.status == :strictly_minimum_phase && (1.0 - sc_opt.max_reflection_coeff) > 0.1
        @test r.bmoa.oracle_bits == 256

        # (d) v0.1.0 manifest accepted by the Julia and Python verifiers
        m = diff_fir_to_manifest_v0(r; manifest_id="ddsp_diff_fir_multipoint_v0", schema_path=DDSP_SCHEMA)
        @test verify_manifest_v0(m; schema_path=DDSP_SCHEMA)
        mpath = joinpath(mktempdir(), "ddsp.manifest.json")
        write_manifest_v0(mpath, m; schema_path=DDSP_SCHEMA)
        py = JSON3.read(read(`python3 $DDSP_PY $mpath $DDSP_SCHEMA`, String), Dict{String, Any})
        @test py["status"] == "PASS"
        vm(x) = x["oracleProvenance"]["verifiedMetrics"]["maxOracleErrorUlps"]
        @test vm(m) == max(r.bmoa.worst_direct_ulps, r.bmoa.worst_fma_ulps)

        # (e) a different coeff_format re-runs BMOA / PlantValidation on the manifest's own taps
        m17 = diff_fir_to_manifest_v0(r; coeff_format=QFormatSpec(1, 17), schema_path=DDSP_SCHEMA)
        @test verify_manifest_v0(m17; schema_path=DDSP_SCHEMA)
        t17 = Float64.(m17["payload"]["banks"][1]["tapsInt"]) ./ 2.0^17
        @test t17 != r.taps_q
        a17 = run_bmoa_audit(t17; n_samples=c.n_taps + 128, bits=256)
        @test vm(m17) == max(a17.worst_direct_ulps, a17.worst_fma_ulps)

        # (f) :linear keeps exact Type-I symmetry; :mixed anchored at its warm-start peak
        rl = optimize_fir_multipoint_ddsp(contract(mk(coh3); anchor=256); phase=:linear)
        @test rl.accepted && rl.opt.feasible
        @test rl.taps == reverse(rl.taps) && rl.taps_q == reverse(rl.taps_q)
        @test rl.opt.erb_multipoint_db < rl.warm.erb_multipoint_db
        @test rl.opt.true_peak_dbtp <= c.max_true_peak_dbtp && rl.opt.preringing_db <= c.max_preringing_db
        @test rl.opt.max_group_delay_ms <= c.max_group_delay_ms && rl.opt.max_gain_excess_db <= 0.0
        DF = PhaseCraft.DiffFIRMultiPoint # internal warm start only locates the mixed-phase main peak
        a_mix = argmax(abs.(DF._warm_start(c, DF._prepare(c), :mixed)))
        rmx = optimize_fir_multipoint_ddsp(contract(mk(coh3); anchor=a_mix); phase=:mixed)
        @test rmx.accepted && rmx.opt.feasible
        @test rmx.opt.erb_multipoint_db < rmx.warm.erb_multipoint_db
        @test rmx.opt.preringing_db <= c.max_preringing_db && rmx.opt.minphase_status == :not_required

        # (g) regression: certified PD-lifted finite-support projection on unit-circle zeros + max-phase tail
        # and on deeper outer-cycle counts (n_outer = 6, where legacy hard-clipped Kolmogorov flipped zeros)
        N_adv = 511
        aw_adv = AdjointWorkspace(8192)
        b_uc = [1.0, 1.0 - 2.0 * cos(0.85π), 1.0 - 2.0 * cos(0.85π), 1.0] # zeros at z = -1 and exp(±j 0.85π)
        h_s = zeros(N_adv - 3)
        h_s[1] = 1.0
        h_s[end - 40] = -0.3
        h_s[end] = 0.5
        h_adv = zeros(N_adv)
        for i in eachindex(h_s), j in eachindex(b_uc)
            h_adv[i + j - 1] += h_s[i] * b_uc[j]
        end
        reverse!(h_adv)
        h_adv ./= (2.0 * norm(h_adv))
        @test maximum(abs, h_adv[450:N_adv]) > 0.1
        h_proj = DF._minphase_project(h_adv, aw_adv; quant=QUANT_Q1_23, certify=true)
        @test length(h_proj) == N_adv && all(isfinite, h_proj)
        hq_proj = quantize_taps(h_proj, QUANT_Q1_23)
        sc_proj = certify_minphase_auto(hq_proj)
        @test sc_proj.status == :strictly_minimum_phase
        @test sc_proj.max_reflection_coeff < 1.0
        H_adv = abs.(eval_freq_response!(zeros(ComplexF64, aw_adv.ws.n_rfft), aw_adv.ws, h_adv))
        H_proj = abs.(eval_freq_response!(zeros(ComplexF64, aw_adv.ws.n_rfft), aw_adv.ws, h_proj))
        pb = H_adv .> 0.1 * maximum(H_adv)
        @test maximum(abs.(20.0 .* log10.(H_proj[pb] ./ H_adv[pb]))) < 0.05
        # Guard against unclipped near-unit-circle out-of-band zero drift across outer cycles
        r6 = optimize_fir_multipoint_ddsp(c; phase=:minimum, n_outer=6)
        @test r6.accepted && isempty(r6.diagnostics) && r6.opt.feasible
        @test r6.opt.minphase_status == :strictly_minimum_phase
        sc6 = certify_minphase_auto(r6.opt.taps_q)
        @test sc6.status == :strictly_minimum_phase && (1.0 - sc6.max_reflection_coeff) > 0.05
    end

    @testset "DiffIIRBiquads: polar min-phase, Cytomic SVF, expanded circle, BigFloat & Q2.30, Rust" begin
        fs = 48_000.0
        ref = [_ddsp_rbj_peak(150.0, 6.0, 1.4, fs), _ddsp_rbj_peak(1000.0, -4.0, 1.0, fs),
            _ddsp_rbj_peak(4000.0, 3.0, 2.0, fs), _ddsp_rbj_peak(10_000.0, -5.0, 0.8, fs)]
        freqs = exp.(range(log(20.0), log(20_000.0); length=512))
        T = 20 .* log10.(abs.(sos_response(ref, 1.0, freqs, fs)))
        have_rustc = Sys.which("rustc") !== nothing
        fits = (
            fit_sos_ddsp(freqs, T, fs; parametrization=:pole_zero_polar, n_sections=5, minimum_phase=true),
            fit_sos_ddsp(freqs, T, fs; parametrization=:cytomic_svf, n_sections=5),
            fit_sos_ddsp_expanded(eval_sos_time_domain(ref, 1.0, [1.0; zeros(1023)]), fs; gamma=1.003, n_fft=1024, n_sections=5),
        )
        for r in fits
            cert = certify_sos(r, freqs, T)
            @test cert.erb_err_db < 0.5
            @test cert.erb_err_q_db < 0.5
            @test r.max_pole_radius < 0.998 && cert.pole_margin_ok
            @test cert.max_pole_radius_q < 0.998
            @test cert.oracle_bits == 256
            @test cert.rel_l2_f64 < 1e-12
            @test cert.rel_l2_f32 < 1e-3
            @test cert.denormal_free_f32
            if r.parametrization === :pole_zero_polar # minimum phase by construction: zeros inside r_max
                @test all(s -> _ddsp_zero_radius(s) < 0.998, r.sections)
            end
            if have_rustc
                dir = mktempdir()
                name = "ddsp_sos_$(r.parametrization)"
                rs = export_sos_rust_const(r, joinpath(dir, "$name.rs"); module_name=name)
                @test occursin("#![no_std]", read(rs, String)) && occursin("#![forbid(unsafe_code)]", read(rs, String))
                @test success(`rustc --edition=2024 --crate-type=lib --crate-name=$name -D warnings -o $(joinpath(dir, "$name.rlib")) $rs`)
            end
        end
        svf = fits[2]
        @test length(svf.svf) == 5
        x = randn(MersenneTwister(12), 2048)
        y_svf = reduce((acc, s) -> _ddsp_simper_svf(s, acc), svf.svf; init=x)
        y_sos = eval_sos_time_domain(svf.sections, svf.gain, x)
        @test norm(y_svf - y_sos) / norm(y_sos) < 1e-10
        @test_throws "more integer bits" quantize_sos_fixed(svf.sections, 1.0, QFormatSpec(1, 31)) # |a1| >= 1 never truncated
        @test_throws "by more than 6.0 dB" quantize_sos_fixed(svf.sections, 4.0) # only the gain is too large
        # CodegenCommon governance (SPDX allowlist, sanitized identifiers) also guards the SOS export
        @test_throws ArgumentError export_sos_rust_const(svf, joinpath(mktempdir(), "bad.rs"); spdx_license="Proprietary")
        rs_s = export_sos_rust_const(svf, joinpath(mktempdir(), "ok.rs"); module_name="Synth SVF-Bank")
        @test occursin("`synth_svf_bank`", read(rs_s, String))
    end

    @testset "Dependency hygiene (zero FFTW / MKL / Enzyme_jll / Zygote)" begin
        proj = read(joinpath(DDSP_ROOT, "Project.toml"), String)
        man = read(joinpath(DDSP_ROOT, "Manifest.toml"), String)
        for dep in ("FFTW", "FFTW_jll", "MKL_jll", "Enzyme_jll")
            rx = Regex("\\b$(dep)\\b")
            @test !occursin(rx, proj)
            @test !occursin(rx, man)
        end
        for dep in ("Enzyme", "Zygote") # may appear only as weak-dep extension triggers, never installed
            @test !occursin("[[deps.$dep]]", man)
            @test !occursin(Regex("^$dep = ", "m"), proj)
        end
        @test occursin(r"^Optim = "m, proj) && occursin(r"^ForwardDiff = "m, proj)
    end
end
