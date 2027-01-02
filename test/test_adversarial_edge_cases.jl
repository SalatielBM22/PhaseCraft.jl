# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using LinearAlgebra
using Random
using JSON3
using JSONSchema
using TOML
using PhaseCraft
using PhaseCraft.Spec: FrequencyResponse
using PhaseCraft.SpectralFFTL: SpectralWorkspace, eval_freq_response!, next_pow2
using PhaseCraft.PhaseEngine
using PhaseCraft.Synthesis: synthesize_minphase_kolmogorov, synthesize_minphase_dhct,
    synthesize_linear_windowed, synthesize_linear_wls_qr, compute_erb_weights
using PhaseCraft.OptimizationMOO: EvalWorkerBuffer, compute_true_peak_4x_dbtp!
using PhaseCraft.ParametricEQ
using PhaseCraft.ParametricPhaseEQ
using PhaseCraft.CrossoversAndPhase
using PhaseCraft.ParametricWorkbench
using PhaseCraft.ComplexSOCP: design_low_delay_fir_socp, design_complex_fir_socp
using PhaseCraft.IfirAndFrm: design_ifir, design_frm
using PhaseCraft.DiffFIRMultiPoint: SpatialObservation, DiffFIRContract
using PhaseCraft.DiffIIRBiquads
using PhaseCraft.RecipeRunner: compile_recipe

const EDGE_ROOT = normpath(joinpath(@__DIR__, ".."))
const EDGE_RECIPE_SCHEMA = joinpath(EDGE_ROOT, "spec", "compiler-recipe.schema.json")

function _hot_tp_4x(taps::Vector{Float64}; n_fft::Int=next_pow2(max(length(taps), 128)))::Float64
    buf = EvalWorkerBuffer(n_fft, 4 * n_fft)
    eval_freq_response!(buf.H_buf, buf.ws, taps)
    return compute_true_peak_4x_dbtp!(buf, taps, -Inf)
end

@testset "Adversarial Edge Cases & Workbench Regressions" begin
    @testset "Regression 1: 4x True Peak Nyquist bin parity with HotMetrics (< 1e-12 dB)" begin
        # 1a. Alternating Nyquist impulse [+1, -1, +1, -1] / 4 (pure energy at Nyquist bin)
        h_alt = Float64[1.0, -1.0, 1.0, -1.0] ./ 4.0
        tp_wb_alt = ParametricWorkbench._compute_true_peak_4x_dbtp(h_alt)
        tp_pv_alt = PhaseCraft.PlantValidation._compute_4x_true_peak_dbtp(h_alt)
        tp_hm_alt = _hot_tp_4x(h_alt)
        tp_hm_alt_pv = _hot_tp_4x(h_alt; n_fft=next_pow2(max(256, 4 * length(h_alt))))
        @test abs(tp_wb_alt - tp_hm_alt) < 1e-12
        @test abs(tp_pv_alt - tp_hm_alt_pv) < 1e-12

        # 1b. High-pass filter (~0 dB gain at Nyquist)
        wb_hp = WorkbenchSpec(
            "reg_tp_hpf"; fs_hz=48_000.0, n_taps=255, synthesis_method=:windowed,
            window_kind=:blackman_harris_4term,
            crossovers=[CrossoverSpec(:linkwitz_riley, :high_pass, 4, 2000.0; phase_mode=:linear)],
        )
        res_hp = compile_parametric_workbench(wb_hp)
        @test abs(20.0 * log10(max(abs(res_hp.H_realized[end]), 1e-12))) < 0.25 # ~0 dB at Nyquist
        tp_hm_hp = _hot_tp_4x(res_hp.taps_f64)
        tp_pv_hp = PhaseCraft.PlantValidation._compute_4x_true_peak_dbtp(res_hp.taps_f64)
        tp_hm_hp_pv = _hot_tp_4x(res_hp.taps_f64; n_fft=next_pow2(max(256, 4 * length(res_hp.taps_f64))))
        @test abs(res_hp.true_peak_4x_dbtp - tp_hm_hp) < 1e-12
        @test abs(tp_pv_hp - tp_hm_hp_pv) < 1e-12
    end

    @testset "Regression 2: Hybrid log+uniform IRLS grid beats linear subsampling in sub-bass" begin
        lt = LinkwitzTransformSpec(50.0, 0.7, 25.0, 0.707; phase_mode=:minimum, max_boost_db=18.0)
        pk = ParametricEQBand(BAND_PEAKING, 45.0, 4.0, 4.0; phase_mode=:minimum)
        wb = WorkbenchSpec(
            "reg_irls_lt_bass"; fs_hz=48_000.0, n_taps=255, n_fft=8192,
            synthesis_method=:iterative_wls_irls, irls_iters=4,
            eq_bands=[pk], linkwitz_transforms=[lt],
        )
        res_hyb = compile_parametric_workbench(wb)

        # Reproduce legacy uniform-linear subsampling on the identical target H_target
        n_rfft = length(res_hyb.freqs_hz)
        n_sub = min(n_rfft, max(4 * wb.n_taps, 512))
        idxs_lin = unique(round.(Int, range(1, n_rfft; length=n_sub)))
        f_lin = res_hyb.freqs_hz[idxs_lin]
        H_lin = res_hyb.H_target[idxs_lin]
        w_erb_lin = compute_erb_weights(f_lin, wb.band_low_hz, min(wb.band_high_hz, 0.49 * wb.fs_hz))
        peak_lin = max(maximum(abs, H_lin), 1e-6)
        w_rel_lin = Float64[max(w_erb_lin[k], 1e-4) / max(abs(H_lin[k]) / peak_lin, 0.05)^2 for k in eachindex(f_lin)]
        h_lin = ParametricWorkbench._synthesize_complex_wls_irls_qr(
            f_lin, H_lin, w_rel_lin, wb.fs_hz, wb.n_taps; irls_iters=wb.irls_iters, lp=wb.irls_lp, delay=0.0,
        )
        ws = SpectralWorkspace(wb.n_fft)
        H_real_lin = eval_freq_response!(zeros(ComplexF64, n_rfft), ws, h_lin)

        bass = findall(f -> 25.0 <= f <= 100.0, res_hyb.freqs_hz)
        rms_db(Hr, Ht, idxs) = sqrt(sum(
            abs2(20.0 * log10(max(abs(Hr[k]), 1e-12)) - 20.0 * log10(max(abs(Ht[k]), 1e-12))) for k in idxs
        ) / length(idxs))
        err_bass_hyb = rms_db(res_hyb.H_realized, res_hyb.H_target, bass)
        err_bass_lin = rms_db(H_real_lin, res_hyb.H_target, bass)
        @test err_bass_hyb < err_bass_lin
        # Damped Burrus-Barreto-Selesnick L_4 IRLS, minimum phase from n = 0: rms_band_err_db ≈ 0.85 dB and peak ≈ 4.1 dB
        # (centred on (N-1)/2 it gave 0.59 dB and 6.7 dB: at 255 taps L_4 trades full-band RMS for bass and peak)
        @test res_hyb.rms_band_err_db < 0.95
        @test res_hyb.max_band_err_db < 4.5
    end

    @testset "Adversarial 1: Fail-closed ArgumentError on NaN / Inf inputs" begin
        for bad in (NaN, Inf, -Inf)
            # FrequencyResponse
            @test_throws ArgumentError FrequencyResponse([10.0, bad], [0.0, 0.0])
            @test_throws ArgumentError FrequencyResponse([10.0, 100.0], [bad, 0.0])
            @test_throws ArgumentError FrequencyResponse([10.0, 100.0], [0.0, 0.0], [0.0, bad])

            # ParametricEQBand
            @test_throws ArgumentError ParametricEQBand(BAND_PEAKING, bad, 3.0, 1.0)
            @test_throws ArgumentError ParametricEQBand(BAND_PEAKING, 1000.0, bad, 1.0)
            @test_throws ArgumentError ParametricEQBand(BAND_PEAKING, 1000.0, 3.0, bad)

            # ParametricPhaseBand
            @test_throws ArgumentError ParametricPhaseBand(PHASE_BELL, bad; phase_deg=45.0, q=1.0)
            @test_throws ArgumentError ParametricPhaseBand(PHASE_BELL, 1000.0; phase_deg=bad, q=1.0)
            @test_throws ArgumentError ParametricPhaseBand(GROUP_DELAY_BELL, 500.0; delay_ms=bad, q=1.0)
            @test_throws ArgumentError ParametricPhaseBand(PHASE_SHELF, 1000.0; phase_deg=90.0, q=bad)

            # ArbitraryPhaseCurve
            @test_throws ArgumentError ArbitraryPhaseCurve([0.0, bad]; phase_rad=[0.0, 0.0])
            @test_throws ArgumentError ArbitraryPhaseCurve([0.0, 1000.0]; phase_rad=[0.0, bad])
            @test_throws ArgumentError ArbitraryPhaseCurve([0.0, 1000.0]; group_delay_seconds=[0.0, bad], anchor_phase_rad=0.0)
            @test_throws ArgumentError ArbitraryPhaseCurve([0.0, 1000.0]; group_delay_seconds=[0.0, 0.0], anchor_phase_rad=bad)

            # DiffFIRContract & SpatialObservation
            f_ok = [20.0, 100.0, 1000.0, 10_000.0]
            m_ok = zeros(4)
            obs_ok = [SpatialObservation("p1", f_ok, m_ok, nothing, ones(4), 1.0)]
            @test_throws ArgumentError SpatialObservation("bad", f_ok, [0.0, bad, 0.0, 0.0], nothing, ones(4), 1.0)
            @test_throws ArgumentError SpatialObservation("badw", f_ok, m_ok, nothing, ones(4), bad)
            @test_throws ArgumentError DiffFIRContract(; fs_hz=bad, n_taps=63, n_fft=256, observations=obs_ok, target_freqs_hz=f_ok, target_mag_db=m_ok)
            @test_throws ArgumentError DiffFIRContract(; fs_hz=48_000.0, n_taps=63, n_fft=256, observations=obs_ok, target_freqs_hz=f_ok, target_mag_db=[0.0, bad, 0.0, 0.0])
            @test_throws ArgumentError DiffFIRContract(; fs_hz=48_000.0, n_taps=63, n_fft=256, observations=obs_ok, target_freqs_hz=f_ok, target_mag_db=m_ok, max_boost_db=bad)

            # fit_sos_ddsp
            f_sos = exp.(range(log(20.0), log(10_000.0); length=32))
            t_sos = zeros(32)
            t_bad = copy(t_sos); t_bad[5] = bad
            @test_throws ArgumentError fit_sos_ddsp(f_sos, t_bad, 48_000.0; n_sections=1, iterations=10, n_starts=1)
            @test_throws ArgumentError fit_sos_ddsp(f_sos, t_sos, bad; n_sections=1, iterations=10, n_starts=1)

            # design_low_delay_fir_socp & design_complex_fir_socp
            @test_throws ArgumentError design_low_delay_fir_socp(21, [(0.0, 0.3π, 1.0, 1.0), (0.5π, π, 0.0, 1.0)], bad)
            @test_throws ArgumentError design_low_delay_fir_socp(21, [(0.0, 0.3π, bad, 1.0), (0.5π, π, 0.0, 1.0)], 5.0)
            @test_throws ArgumentError design_low_delay_fir_socp(21, [(0.0, 0.3π, 1.0, bad), (0.5π, π, 0.0, 1.0)], 5.0)
            @test_throws ArgumentError design_complex_fir_socp(11, [-0.5, 0.0, 0.5], ComplexF64[1.0, bad, 1.0], [1.0, 1.0, 1.0])

            # design_ifir & design_frm
            @test_throws ArgumentError design_ifir(bad, 0.1π, 0.01, 0.01)
            @test_throws ArgumentError design_ifir(0.04π, 0.06π, bad, 0.01)
            @test_throws ArgumentError design_frm(0.40π, bad, 0.01, 0.01)
            @test_throws ArgumentError design_frm(0.40π, 0.42π, 0.01, bad)
        end
    end

    @testset "Adversarial 2: DC gain = 0 (HPF & BPF) across all minimum-phase paths" begin
        ws = SpectralWorkspace(2048)
        fs = 48_000.0
        freqs = Float64[(k - 1) * fs / ws.n_fft for k in 1:(ws.n_rfft)]
        xo_hp = CrossoverSpec(:butterworth, :high_pass, 4, 6000.0; phase_mode=:linear)
        xo_bp = CrossoverSpec(:butterworth, :band_pass, 4, 6000.0; fc_high_hz=16_000.0, phase_mode=:linear)

        for (label, xo) in (("HPF", xo_hp), ("BPF", xo_bp))
            mag = abs.(eval_crossover_response(xo, freqs))
            @test mag[1] == 0.0 # exact DC = 0

            h_kolm = synthesize_minphase_kolmogorov(mag, ws, 65)
            h_dhct = synthesize_minphase_dhct(mag, ws, 65)
            @test all(isfinite, h_kolm) && maximum(abs, h_kolm) > 0.0
            @test all(isfinite, h_dhct) && maximum(abs, h_dhct) > 0.0
            @test norm(h_kolm .- h_dhct) / norm(h_kolm) < 1e-12

            h_proto = synthesize_linear_windowed(mag, ws, 33; window_type=:kaiser, kaiser_beta=6.0)
            r_pl = factor_minimum_phase_pei_lin(h_proto)
            @test all(isfinite, r_pl.taps) && r_pl.schur_cohn.status == :strictly_minimum_phase

            p_auto = PhaseEngine._full_autocorrelation(h_proto)
            r_mn = factor_minimum_phase_mian_nainer(p_auto)
            @test all(isfinite, r_mn.taps) && r_mn.autocorr_rel_residual < 1e-3

            r_ow = factor_minimum_phase_orchard_willson(p_auto)
            @test all(isfinite, r_ow.taps) && r_ow.schur_cohn.status == :strictly_minimum_phase
            @test r_ow.lifted_rel_residual < 1e-10
            @test r_ow.autocorr_rel_residual < 1e-5

            # Verify zero DC normalization exploded DC gain: realized DC gain stays attenuated
            H_ow = eval_freq_response!(zeros(ComplexF64, ws.n_rfft), ws, r_ow.taps)
            @test abs(H_ow[1]) < 0.05 * maximum(abs, H_ow)

            # fit_sos_ddsp(minimum_phase=true) on HPF/BPF magnitude (floored at -100 dB)
            f_sos = exp.(range(log(20.0), log(20_000.0); length=256))
            T_db = Float64[20.0 * log10(max(abs(h), 1e-5)) for h in eval_crossover_response(xo, f_sos)]
            r_sos = fit_sos_ddsp(f_sos, T_db, fs; minimum_phase=true, n_sections=4, iterations=400, n_starts=2)
            @test isfinite(r_sos.fit_err_db) && r_sos.fit_err_db < 1.5
            @test all(s -> all(isfinite, (s.b0, s.b1, s.b2, s.a1, s.a2)), r_sos.sections)
            @test r_sos.max_pole_radius <= 0.998
        end
    end

    @testset "Adversarial 3: Float32 DF-I vs Cytomic TPT SVF near |z| = 1 (25 Hz @ 192 kHz)" begin
        fs = 192_000.0
        freqs = exp.(range(log(10.0), log(40_000.0); length=512))
        eq_25 = ParametricEQBand(BAND_PEAKING, 25.0, 6.0, 1.5; phase_mode=:minimum)
        T_25 = 20.0 .* log10.(abs.(eval_eq_bank_response([eq_25], freqs)))

        fit = fit_sos_ddsp(
            freqs, T_25, fs;
            parametrization=:cytomic_svf, n_sections=1, r_max=0.99995,
            fmin_hz=15.0, fmax_hz=10_000.0, band_low_hz=10.0, band_high_hz=20_000.0,
            iterations=1200, n_starts=5, seed=UInt64(20260401),
        )
        @test fit.fit_err_db < 1e-3
        @test fit.max_pole_radius > 0.996 # extreme low-frequency pole proximity to |z| = 1

        # Quantized Q1.23 stimulus combining 25 Hz resonant tone + broadband noise
        n_samp = 16_384
        t_s = (0:(n_samp - 1)) ./ fs
        x_q = round.(2.0^23 .* (0.4 .* sin.(2π .* 25.0 .* t_s) .+ 0.2 .* (2.0 .* rand(MersenneTwister(2026), n_samp) .- 1.0))) ./ 2.0^23

        # Ground-truth BigFloat(256) oracle evaluated directly on the exact fitted SVF on quantized Q1.23 input
        y_bf = setprecision(() -> eval_svf_time_domain(fit.svf, x_q; T=BigFloat), BigFloat, 256)
        rel_err(y) = Float64(norm(big.(y) .- y_bf) / norm(y_bf))

        err_df1_f64 = rel_err(eval_sos_time_domain(fit.sections, fit.gain, x_q; T=Float64))
        err_svf_f64 = rel_err(eval_svf_time_domain(fit.svf, x_q; T=Float64))
        err_df1_f32 = rel_err(eval_sos_time_domain(fit.sections, fit.gain, x_q; T=Float32))
        err_svf_f32 = rel_err(eval_svf_time_domain(fit.svf, x_q; T=Float32))

        @test err_svf_f64 < 1e-12 # ~eps / (1 - r_p) at r_p = 0.9998 (~2e-13 observed)
        @test err_df1_f64 < 1e-8 # even Float64 DF-I loses ~3 orders of magnitude to 1 + a1 + a2 cancellation vs SVF
        @test err_svf_f32 < 1e-3
        @test err_df1_f32 > 100.0 * err_svf_f32 # Float32 TPT SVF beats Float32 DF-I by > 100x (~700x observed)
    end

    @testset "Adversarial 4: Severe quantization (Q1.9 / Q1.11) fails closed in CLI with zero manifest" begin
        rschema = JSONSchema.Schema(JSON3.read(read(EDGE_RECIPE_SCHEMA, String), Dict{String, Any}))
        for (qfmt, tag) in (("Q1.9", "q19"), ("Q1.11", "q111"))
            tmp = mktempdir()
            rec_path = joinpath(tmp, "impossible_$(tag).toml")
            out_dir = joinpath(tmp, "out_$(tag)")
            write(rec_path, """
            schemaVersion = "0.3.0"
            name = "adv_impossible_$(tag)"
            workflow = "MULTIRATE_FIR"

            [specification]
            fs_hz = 96000.0
            passband_edge = 0.4
            min_stopband_atten_db = 90.0

            [design]
            topology = "half_band"
            n_taps = 23

            [quantization]
            coeff_format = "$(qfmt)"
            input_format = "Q1.23"
            """)
            @test JSONSchema.validate(rschema, TOML.parsefile(rec_path)) === nothing
            @test_throws ArgumentError compile_recipe(rec_path, out_dir)
            manifests = isdir(out_dir) ? filter(f -> endswith(f, ".manifest.json"), readdir(out_dir)) : String[]
            @test isempty(manifests) # fail-closed: never emit a misleading manifest
        end
    end

    @testset "Adversarial 5: Extreme sample rates (8 kHz & 384 kHz) & even/odd N (128 / 127)" begin
        for fs in (8_000.0, 384_000.0), N in (128, 127), meth in (:windowed, :iterative_wls_irls)
            fc = fs == 8_000.0 ? 1000.0 : 10_000.0
            eq = ParametricEQBand(BAND_PEAKING, fc, -3.0, 2.0; algorithm=EQ_RAISED_COSINE, phase_mode=:linear)
            ph = ParametricPhaseBand(PHASE_BELL, fc; phase_deg=-45.0, q=2.0)
            wb = WorkbenchSpec(
                "adv_rate_$(Int(fs))_$(N)_$(meth)";
                fs_hz=fs, n_taps=N, synthesis_method=meth, window_kind=:tukey, window_alpha=0.25,
                eq_bands=[eq], phase_bands=[ph],
            )
            res = compile_parametric_workbench(wb)
            @test length(res.taps_f64) == N
            @test all(isfinite, res.taps_f64)
            @test all(isfinite, res.H_realized)
            @test isfinite(res.rms_band_err_db) && res.rms_band_err_db < 1.0
            @test abs(res.true_peak_4x_dbtp - _hot_tp_4x(res.taps_f64)) < 1e-12
        end
    end
end
