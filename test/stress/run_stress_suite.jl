# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Stress suite: hard specifications that must be met, and impossible ones that must be refused. Every claim of the
# compiler is compared with a measurement written here, which shares no code with src/: the response is a direct cosine
# sum refined by golden-section search, not an FFT.
# Usage: julia --project=. test/stress/run_stress_suite.jl [group...]     (default: all; writes stress_<group>.json
#        to $STRESS_OUT or a temporary folder)
#        julia --project=. test/stress/run_stress_suite.jl --report DIR OUT.md     (one table from the JSON files in DIR)
using JSON3, LinearAlgebra, Printf, Random, Test, TOML
using PhaseCraft
using PhaseCraft: AdjointFFTL, DiffFIRMultiPoint
using PhaseCraft.Contracts: ProductionExportBlockedError
using PhaseCraft.AdjointFFTL: AdjointWorkspace, complex_step_grad, forward_spectra!, group_delay_forward_and_adjoint!,
    group_delay_smooth!, rfft_adjoint!, smooth_true_peak_4x_and_adjoint!
using PhaseCraft.ComplexSOCP: design_low_delay_fir_socp
using PhaseCraft.ContinuousBounds: certify_fir_stopband_continuous
using PhaseCraft.ConvexAutocorr: design_convex_minphase_fir
using PhaseCraft.DiffFIRMultiPoint: DiffFIRContract, SpatialObservation, optimize_fir_multipoint_ddsp
using PhaseCraft.DiffIIRBiquads: certify_sos, fit_sos_ddsp
using PhaseCraft.FarrowAndSplines: design_modified_farrow, eval_modified_farrow_taps
using PhaseCraft.FilipRemez: RemezBand, design_filip_remez, design_remez_lowpass
using PhaseCraft.FixedPoint: QFormatSpec
using PhaseCraft.FractionalDelayIIR: design_thiran_allpass
using PhaseCraft.HalfBandAndCIC: CICSpec, design_cic_compensation_fir, design_halfband_vaidyanathan_nguyen
using PhaseCraft.LagrangeAndSincInterp: design_lagrange_fd
using PhaseCraft.PhaseEngine: factor_minimum_phase_zero_extraction
using PhaseCraft.SparseAndFWL: design_fwl_fir_milp, design_minimax_lp_type1, design_sparse_fir_reweighted_l1_lp
using PhaseCraft.WarpedFIR: certify_wfir, design_wfir, eval_wfir_freq_response

const ROWS = NamedTuple[]
const GROUPS = Pair{String, Function}[]
db(x) = 20.0 * log10(max(x, 1e-300))

# One line of the report and one test. `rule` is the sentence the numbers must satisfy.
function check!(case, rule, ok::Bool; numbers...)
    push!(ROWS, (case=case, rule=rule, ok=ok, numbers=Dict(string(k) => (v isa Float64 && !isfinite(v) ? string(v) : v) for (k, v) in numbers)))
    ok || println("  FAILED $case: $rule ", join(("$k=$v" for (k, v) in numbers), " "))
    @test ok
end

# The message of a deliberate refusal; any other exception, such as a MethodError, is a bug and stops the suite
function refused(f)
    try
        f()
        return nothing
    catch e
        e isa Union{ArgumentError, ErrorException, ProductionExportBlockedError} || rethrow()
        return first(sprint(showerror, e), 160)
    end
end

# Exact Schur-Cohn step-down in rationals: true if every zero is strictly inside the circle
function inside(h)
    a = Rational{BigInt}.(h)
    while length(a) > 1
        iszero(a[1]) && return false
        k = a[end] / a[1]
        abs(k) < 1 || return false
        a = [(a[i] - k * a[end+1-i]) for i in 1:(length(a)-1)]
    end
    return true
end

# |H(e^jw)| by direct summation
function mag(h, w)
    s, c = 0.0, 0.0
    for n in eachindex(h)
        a, b = sincos(w * (n - 1))
        s += h[n] * a
        c += h[n] * b
    end
    return hypot(s, c)
end

# Largest value of f on [lo, hi]: grid, then golden-section search around the 6 best points
function peak(f, lo, hi, n)
    ws = range(lo, hi; length=n)
    v = map(f, ws)
    best = maximum(v)
    g = (sqrt(5) - 1) / 2
    for i in partialsortperm(v, 1:min(6, n); rev=true)
        a, b = ws[max(i - 1, 1)], ws[min(i + 1, n)]
        for _ in 1:40
            x, y = b - g * (b - a), a + g * (b - a)
            f(x) > f(y) ? (b = y) : (a = x)
        end
        best = max(best, f((a + b) / 2))
    end
    return best
end
stop_peak(h, lo, hi) = peak(w -> mag(h, w), lo, hi, 16 * length(h))
pass_error(h, lo, hi) = peak(w -> abs(mag(h, w) - 1.0), lo, hi, 16 * length(h))

# The certificate must lie on or above the measured peak, and not far above it
function check_certificate(case, h, lo, hi, true_peak)
    up = certify_fir_stopband_continuous(h, lo, hi, clamp(-db(true_peak), 20.0, 180.0)).bound.continuous_upper_db
    slack = db(true_peak) > -150 ? 0.5 : 2.0 # the largest grid of the certificate, 2^22 points, is no longer fine enough
    check!(case, "certificate at most $slack dB above the measured peak, never below it", db(true_peak) - 1e-6 <= up <= db(true_peak) + slack;
        measured_db=db(true_peak), certificate_db=up)
end

group(f, name) = push!(GROUPS, name => f)

# Remez: length and transition width over pi
function check_remez(cases)
    for (N, tw) in cases
        wp, ws = (0.3 - tw / 2) * π, (0.3 + tw / 2) * π
        r = design_remez_lowpass(N, wp, ws)
        p, e = stop_peak(r.taps_f64, ws, π), pass_error(r.taps_f64, 0.0, wp)
        case = "remez lowpass N=$N transition=$(tw)pi"
        check!(case, "both bands reach the levelled error of the solver within 1 percent",
            abs(p / r.delta - 1) < 0.01 && abs(e / r.delta - 1) < 0.01;
            stopband_db=db(p), passband_db=db(e), solver_db=db(r.delta), bits=r.precision_bits)
        check_certificate(case, r.taps_f64, ws, Float64(π), p)
    end
end
group(() -> check_remez(((255, 0.08), (513, 0.04))), "deep") # near 160 dB: 128-bit exchange
group(() -> check_remez(((1025, 0.02),)), "deep_1025")

group("minimax") do
    check_remez(((255, 0.01), (513, 0.005), (513, 0.01), (1025, 0.005), (1025, 0.01)))
    # The LP of Clarabel solves the same problem on a grid, so its optimum is a lower bound that Remez must match
    for (N, tw) in ((65, 0.05), (65, 0.12), (129, 0.03), (255, 0.02))
        wp, ws = (0.3 - tw / 2) * π, (0.3 + tw / 2) * π
        a = stop_peak(design_remez_lowpass(N, wp, ws).taps_f64, ws, π)
        lp = design_minimax_lp_type1(N, wp, ws)
        b = max(stop_peak(lp.taps, ws, π), pass_error(lp.taps, 0.0, wp))
        check!("LP against Remez N=$N transition=$(tw)pi", "two solvers agree within 0.2 dB (the LP sees 6N points per band)", abs(db(a) - db(b)) < 0.2;
            remez_db=db(a), lp_db=db(b), status=lp.status)
    end
    # Asymmetric bands: narrow transition on one side, wide on the other, unequal gains and weights
    for (name, N, bands) in (
        ("asymmetric band-pass", 255, [(0.0, 0.20, 0.0, 10.0), (0.22, 0.45, 1.0, 1.0), (0.55, 1.0, 0.0, 100.0)]),
        ("five-band", 255, [(0.0, 0.10, 1.0, 1.0), (0.13, 0.30, 0.0, 10.0), (0.34, 0.50, 0.5, 1.0), (0.55, 0.70, 0.0, 30.0), (0.76, 1.0, 1.0, 1.0)]),
        ("band-stop", 513, [(0.0, 0.30, 1.0, 1.0), (0.31, 0.32, 0.0, 1.0), (0.35, 1.0, 1.0, 1.0)]))
        r = design_filip_remez(N, [RemezBand(a * π, b * π, g, w) for (a, b, g, w) in bands])
        errs = [w * peak(x -> abs(mag(r.taps_f64, x) - g), a * π, b * π, 8N) for (a, b, g, w) in bands]
        check!("remez $name N=$N", "no band exceeds the levelled error of the solver by 1 percent",
            maximum(errs) < 1.01 * r.delta; weighted_errors=errs, solver=r.delta, bits=r.precision_bits)
    end
end

group("conic") do
    for (form, N, wp, ws) in ((:lp, 33, 0.2, 0.4), (:lp, 65, 0.3, 0.4), (:lp, 65, 0.3, 0.32), (:kyp_sdp, 21, 0.2, 0.45), (:kyp_sdp, 33, 0.3, 0.45))
        d = design_convex_minphase_fir(N, wp * π, ws * π; formulation=form)
        case = "$form minimum phase N=$N $(wp)pi-$(ws)pi"
        r = Float64.(d.autocorr.r_lags)
        R(w) = r[1] + 2sum(r[k+1] * cos(k * w) for k in 1:(N-1))
        low = -peak(w -> -R(w), 0.0, π, 64N)
        check!(case, "the power spectrum stays positive between grid points", low > 0; minimum=low, status=d.autocorr.status)
        check!(case, "strictly minimum phase", inside(d.taps); max_k=d.schur_cohn.max_reflection_coeff)
        p = stop_peak(d.taps, ws * π, π)
        claimed = sqrt(d.autocorr.objective_value + 2e-6 * r[1]) # stopband of the program plus the positive-definite lift
        check!(case, "stopband no worse than the solver's optimum plus the lift", p < 1.05 * claimed; measured_db=db(p), claimed_db=db(claimed))
        check_certificate(case, d.taps, ws * π, Float64(π), p)
    end
    for (N, wp, ws, delay) in ((65, 0.25, 0.35, 20.0), (127, 0.25, 0.30, 40.0), (127, 0.40, 0.42, 30.0), (201, 0.25, 0.28, 60.0))
        d = design_low_delay_fir_socp(N, (wp * π, ws * π), delay)
        p = stop_peak(d.taps, ws * π, π)
        check!("socp low delay N=$N delay=$delay", "stopband as reported within 0.2 dB, at the optimum within 5 percent",
            abs(db(p) + d.stopband_atten_db) < 0.2 && p < 1.05 * d.delta; measured_db=db(p), reported_db=-d.stopband_atten_db,
            optimum_db=db(d.delta), status=d.solver_status)
        check_certificate("socp low delay N=$N delay=$delay", d.taps, ws * π, Float64(π), p)
    end
end

group("integer") do
    for (N, wp, ws, dp, ds) in ((65, 0.25, 0.35, 0.01, 0.003), (127, 0.25, 0.30, 0.01, 0.003), (255, 0.25, 0.27, 0.02, 0.01))
        d = design_sparse_fir_reweighted_l1_lp(N, wp * π, ws * π; delta_p=dp, delta_s=ds)
        p, e = stop_peak(d.taps, ws * π, π), pass_error(d.taps, 0.0, wp * π)
        check!("sparse LP N=$N", "reported band errors are the measured ones within 2 percent",
            abs(p / d.max_stopband_err - 1) < 0.02 && abs(e / d.max_passband_err - 1) < 0.02; stopband=p, reported=d.max_stopband_err, passband=e, reported_passband=d.max_passband_err, zeros=N - d.n_active)
        check!("sparse LP N=$N", "limits kept within 2 percent after pruning", p < 1.02ds && e < 1.02dp; stopband=p, passband=e)
    end
    for (N, bits, wp, ws) in ((21, 11, 0.25, 0.45), (31, 13, 0.25, 0.40), (41, 15, 0.3, 0.4))
        d = design_fwl_fir_milp(N, wp * π, ws * π, QFormatSpec(1, bits); time_limit_sec=20.0)
        rounded = round.(design_minimax_lp_type1(N, wp * π, ws * π).taps .* 2.0^bits) ./ 2.0^bits
        worst(h) = max(stop_peak(h, ws * π, π), pass_error(h, 0.0, wp * π))
        check!("milp N=$N Q1.$bits", "integer taps, never worse than rounding the continuous optimum",
            d.taps_q == d.taps_int ./ 2.0^bits && worst(d.taps_q) <= 1.001 * worst(rounded);
            milp_db=db(worst(d.taps_q)), rounding_db=db(worst(rounded)), status=d.termination_status, fallback=d.fallback_used)
    end
end

# Recipes no filter can satisfy: compile_recipe must throw and leave no manifest behind
group("refusal") do
    lowpass(method, n; atten=120.0, fmt="Q1.23", spec=(;), design=(;)) = Dict("schemaVersion" => "0.3.0", "name" => "impossible",
        "workflow" => "FIR_SYNTHESIS", "specification" => Dict{String, Any}("fs_hz" => 48000.0, "passband_edge" => 0.25,
            "stopband_edge" => 0.30, "min_stopband_atten_db" => atten, (string(k) => v for (k, v) in pairs(spec))...),
        "design" => Dict{String, Any}("method" => method, "n_taps" => n, (string(k) => v for (k, v) in pairs(design))...),
        "quantization" => Dict("coeff_format" => fmt), "export" => Dict("targets" => ["manifest", "rust_no_std", "wav"]))
    sparse = TOML.parsefile(joinpath(@__DIR__, "..", "..", "examples", "recipes", "sparse_fir_rust_nostd.toml"))
    sparse["quantization"]["sparsity"]["min_zeros"] = 0.98
    half(atten) = Dict("schemaVersion" => "0.3.0", "name" => "impossible", "workflow" => "MULTIRATE_FIR",
        "specification" => Dict("fs_hz" => 96000.0, "passband_edge" => 0.40, "min_stopband_atten_db" => atten),
        "design" => Dict("topology" => "half_band", "n_taps" => 15), "export" => Dict("targets" => ["manifest"]))
    room = TOML.parsefile(joinpath(@__DIR__, "..", "..", "examples", "recipes", "multipoint_room_ddsp.toml"))
    merge!(room["specification"], Dict("max_true_peak_dbtp" => -60.0, "max_boost_db" => 0.0))
    merge!(room["design"], Dict("n_taps" => 63, "n_outer" => 1, "iterations" => 2))
    cases = [
        ("convex_socp N=15 at 120 dB", lowpass("convex_socp", 15; spec=(target_delay_samples=5.0,))),
        ("convex_lp N=15 at 120 dB", lowpass("convex_lp", 15)),
        ("kyp_sdp N=15 at 120 dB", lowpass("kyp_sdp", 15)),
        ("wls_qr N=15 at 120 dB", lowpass("wls_qr", 15)),
        ("milp N=15 at 120 dB", lowpass("milp", 15; fmt="Q1.15", design=(time_limit_s=5.0,))),
        ("csd_local_search N=15 at 120 dB", lowpass("csd_local_search", 15; fmt="Q1.15")),
        ("remez N=15 at 120 dB", lowpass("remez", 15; spec=(phase=Dict("policy" => "linear"),))),
        ("minimum phase N=15 at 120 dB", lowpass("remez", 15; spec=(phase=Dict("policy" => "minimum"),))),
        ("half-band N=15 at 120 dB", half(120.0)),
        ("wls_qr N=255 at 120 dB in Q1.15 (word length, not order)", lowpass("wls_qr", 255; fmt="Q1.15", spec=(stopband_edge=0.45,))),
        ("sparse FIR with 98 percent zeros", sparse),
        ("room correction with a true peak of -60 dBTP", room),
    ]
    for (case, recipe) in cases
        mktempdir() do dir
            path = joinpath(dir, "recipe.toml")
            open(io -> TOML.print(io, recipe), path, "w")
            msg = refused(() -> compile_recipe(path, joinpath(dir, "out"); render_plots=false))
            files = isdir(joinpath(dir, "out")) ? readdir(joinpath(dir, "out")) : String[]
            check!(case, "refused, and no file is delivered", msg !== nothing && isempty(files); error=something(msg, "accepted"), files=files)
        end
    end
    # The same routes with an attainable limit must still compile, or the refusals above prove nothing
    for (case, recipe) in (("wls_qr N=127 at 45 dB", lowpass("wls_qr", 127; atten=45.0)), ("remez N=127 at 45 dB", lowpass("remez", 127; atten=45.0, spec=(phase=Dict("policy" => "linear"),))),
        ("convex_socp N=101 at 40 dB", lowpass("convex_socp", 101; atten=40.0, spec=(target_delay_samples=40.0,))),
        ("convex_lp N=45 at 30 dB", lowpass("convex_lp", 45; atten=30.0, spec=(stopband_edge=0.40,))),
        ("kyp_sdp N=21 at 20 dB", lowpass("kyp_sdp", 21; atten=20.0, spec=(stopband_edge=0.50,))),
        ("milp N=21 at 20 dB", lowpass("milp", 21; atten=20.0, fmt="Q1.11", spec=(stopband_edge=0.45,), design=(time_limit_s=5.0,))),
        ("csd_local_search N=61 at 20 dB", lowpass("csd_local_search", 61; atten=20.0, fmt="Q1.15", spec=(stopband_edge=0.35,))),
        ("minimum phase N=127 at 45 dB", lowpass("remez", 127; atten=45.0, spec=(phase=Dict("policy" => "minimum"),))), ("half-band N=15 at 20 dB", half(20.0)))
        mktempdir() do dir
            path = joinpath(dir, "recipe.toml")
            open(io -> TOML.print(io, recipe), path, "w")
            msg = refused(() -> compile_recipe(path, joinpath(dir, "out"); render_plots=false))
            check!(case, "attainable limit accepted", msg === nothing; error=something(msg, ""))
        end
    end
    msg = refused(() -> design_sparse_fir_reweighted_l1_lp(15, 0.25π, 0.30π; delta_p=1e-6, delta_s=1e-6))
    check!("sparse LP N=15 at 120 dB", "refused by the solver", msg !== nothing; error=something(msg, "accepted"))
end

group("gradients") do
    # Adjoints against complex-step derivatives of a real cosine/sine transform written here
    spectrum(h, M) = ([sum(h[n] * cos(2π * k * (n - 1) / M) for n in eachindex(h)) for k in 0:(M÷2)],
        [-sum(h[n] * sin(2π * k * (n - 1) / M) for n in eachindex(h)) for k in 0:(M÷2)])
    for (i, (M, N, beta, shape)) in enumerate(Iterators.product((64, 128), (8, 24, 48), (20.0, 60.0), (:random, :decay)))
        rng = MersenneTwister(4000 + i)
        h = randn(rng, N) .* (shape == :decay ? 0.8 .^ (0:(N-1)) : 0.2)
        h[1] += 1.0
        nr, M4 = M ÷ 2 + 1, 4M
        u, a = randn(rng, nr), randn(rng, nr)
        function loss(x)
            Hr, Hi = spectrum(x, M)
            Dr, Di = spectrum(x .* (0:(N-1)), M)
            tau = (Dr .* Hr .+ Di .* Hi) ./ (Hr .^ 2 .+ Hi .^ 2 .+ 1e-12)
            y = [(4 / M4) * (Hr[1] + sum((k == nr ? 1.0 : 2.0) * (Hr[k] * cos(2π * (k - 1) * m / M4) - Hi[k] * sin(2π * (k - 1) * m / M4)) for k in 2:nr)) for m in 0:(M4-1)]
            top = maximum(abs.(real.(y)))
            tp = log(sum(exp.(beta .* (y .- top)) .+ exp.(-beta .* (y .+ top)))) / beta + top
            return sum(a .* (Hr .^ 2 .+ Hi .^ 2)) + sum(u .* tau) + tp
        end
        aw = AdjointWorkspace(M)
        forward_spectra!(aw, h)
        G, GD, g = 2 .* a .* aw.H, zeros(ComplexF64, nr), zeros(N)
        group_delay_forward_and_adjoint!(zeros(nr), G, GD, aw.H, aw.D, u)
        smooth_true_peak_4x_and_adjoint!(G, aw, aw.H; beta=beta)
        rfft_adjoint!(g, aw.ws, G, N)
        rfft_adjoint!(g, aw.ws, GD, N, true)
        ref = complex_step_grad(loss, h)
        err = norm(g - ref) / norm(ref)
        check!("adjoint M=$M N=$N beta=$beta $shape", "equals the complex-step derivative to 1e-10", err < 1e-10; relative_error=err)
    end
end

# Positions whose cancellations contradict each other: a dip at one is a peak at the next
function conflicting_room(n_pos)
    f = exp.(range(log(20.0), log(20_000.0); length=400))
    bell(x, f0, g, q) = g / (1 + (q * (x / f0 - f0 / x))^2)
    return map(1:n_pos) do k
        m = [sum(bell(x, f0, 14.0 * (-1)^(k + j), 6.0) for (j, f0) in enumerate((70.0, 160.0, 420.0, 1300.0, 5200.0))) for x in f]
        SpatialObservation("p$k", f, m, nothing, fill(0.95, length(f)), 1.0)
    end
end

group("ddsp") do
    tf = exp.(range(log(20.0), log(0.49 * 48000); length=256))
    # (positions, phase, outer cycles, iterations): from an exhausted budget to a normal one
    for (np, phase, outer, iters, boost) in ((5, :minimum, 1, 1, 6.0), (5, :minimum, 2, 40, 6.0), (6, :minimum, 2, 40, 1.0), (7, :linear, 1, 1, 6.0),
        (7, :linear, 2, 40, 3.0), (8, :minimum, 1, 3, 0.5), (8, :minimum, 3, 60, 6.0))
        N = 255
        c = DiffFIRContract(fs_hz=48000.0, n_taps=N, n_fft=4096, observations=conflicting_room(np), target_freqs_hz=tf,
            target_mag_db=zeros(length(tf)), band_low_hz=40.0, band_high_hz=16000.0, max_boost_db=boost,
            peak_anchor_index=phase == :linear ? (N + 1) ÷ 2 : 1, max_preringing_db=phase == :linear ? 0.0 : -30.0)
        r = optimize_fir_multipoint_ddsp(c; phase=phase, n_outer=outer, iterations=iters)
        case = "ddsp $np positions $phase budget=$(outer)x$iters boost<=$boost dB"
        sel = r.accepted ? r.opt : r.warm
        check!(case, "the result never violates the limits more than the starting point", sel.violation <= r.warm.violation;
            start=r.warm.violation, result=sel.violation, accepted=r.accepted)
        check!(case, "accepted only if the error of the quantized taps went down", !r.accepted || r.opt.erb_multipoint_db < r.warm.erb_multipoint_db;
            start_db=r.warm.erb_multipoint_db, result_db=sel.erb_multipoint_db)
        # Upper gain limit measured here on the delivered taps, outside the bass guard and inside the band
        g = db(stop_peak(r.taps_q, 2π * 300 / 48000, 2π * 15000 / 48000))
        check!(case, "a result called feasible keeps the gain limit", !sel.feasible || g <= boost + 0.05; gain_db=g, limit_db=boost)
        check!(case, "integer multiples of the Q1.23 step", all(x -> isinteger(x * 2.0^23), r.taps_q); taps=N)
    end
    # Poles pressed against their limit: very narrow resonances at low frequency
    f = exp.(range(log(20.0), log(20_000.0); length=512))
    for (fc, q, gain, rmax) in ((40.0, 20.0, 12.0, 0.998), (60.0, 30.0, -15.0, 0.998), (100.0, 10.0, 18.0, 0.9995), (12000.0, 25.0, 12.0, 0.998)), par in (:pole_zero_polar, :cytomic_svf)
        t = [gain / (1 + (q * (x / fc - fc / x))^2) for x in f]
        r = fit_sos_ddsp(f, t, 48000.0; parametrization=par, n_sections=3, r_max=rmax, iterations=200, n_starts=1)
        cert = certify_sos(r, f, t)
        rad = maximum(s -> maximum(abs, eigvals([-s.a1 -s.a2; 1.0 0.0])), cert.sections_q)
        case = "iir $par fc=$fc Q=$q r_max=$rmax"
        # 2^-28 is enough for complex poles, as these are; rounding can move a double real pole by 2^-15
        check!(case, "stable after quantization; polar form also inside r_max, up to the coefficient step 2^-30", rad < 1 && (par != :pole_zero_polar || rad < rmax + 2.0^-28);
            pole_radius=rad)
        H(x) = (z = cispi(-2x / 48000); cert.gain_q * prod((s.b0 + s.b1 * z + s.b2 * z^2) / (1 + s.a1 * z + s.a2 * z^2) for s in cert.sections_q))
        rms(v) = sqrt(sum(abs2, v) / length(v))
        left, start = rms(db.(abs.(H.(f))) .- t), rms(t)
        check!(case, "the quantized sections come closer to the target than no filter at all", left < start; rms_error_db=left, without_filter_db=start)
    end
end

group("multirate") do
    for (R, stages, M, N) in ((32, 5, 1, 63), (32, 5, 2, 63), (8, 3, 1, 31), (64, 6, 1, 95))
        wp, ws = (M == 2 ? 0.30 : 0.5) * π, 0.8π
        d = design_cic_compensation_fir(CICSpec(stages, R, M, 16), N, wp, ws)
        # Whole chain as one FIR at the input rate: boxcars of R*M, then the compensation taps every R samples
        h = zeros((N - 1) * R + 1)
        h[1:R:end] .= d.taps
        for _ in 1:stages
            c = cumsum([h; zeros(R * M - 1)])
            h = (c .- [zeros(R * M); c[1:(end - R * M)]]) ./ (R * M)
        end
        top = peak(w -> mag(h, w / R), 0.0, wp, 400)
        low = -peak(w -> -mag(h, w / R), 0.0, wp, 400)
        s = peak(w -> mag(h, w / R), ws, π, 400)
        check!("cic R=$R stages=$stages M=$M", "ripple and stopband of the chain as reported, within 0.02 and 0.5 dB (a stopband below -200 dB counts as -200)",
            abs(db(top / low) - d.cascade_passband_ripple_db) < 0.02 && abs(max(db(s), -200) + min(d.cascade_stopband_atten_db, 200)) < 0.5; # Float64 sums say nothing below -200 dB
           
            ripple_db=db(top / low), reported_ripple_db=d.cascade_passband_ripple_db, stopband_db=db(s), reported_stopband_db=-d.cascade_stopband_atten_db)
        check!("cic R=$R stages=$stages M=$M", "register width covers the largest possible sum",
            big(2)^(d.cic_exact_width_bits - 1) >= big(R * M)^stages * big(2)^15; bits=d.cic_exact_width_bits)
    end
    for (N, wp) in ((31, 0.40), (127, 0.45), (255, 0.48))
        d = design_halfband_vaidyanathan_nguyen(N, wp * π)
        p, e = stop_peak(d.taps, (1 - wp) * π, π), pass_error(d.taps, 0.0, wp * π)
        c = (N + 1) ÷ 2
        check!("half-band N=$N", "centre tap 1/2, exact zeros at every other tap on both sides, and symmetry",
            abs(d.taps[c] - 0.5) < 1e-12 && all(k -> iszero(d.taps[c + k]) && iszero(d.taps[c - k]), 2:2:(c - 1)) && d.taps == reverse(d.taps); centre=d.taps[c])
        check!("half-band N=$N", "both bands have the same error (power symmetry), the stopband is as reported within 0.1 dB and below -20 dB",
            abs(p / e - 1) < 1e-3 && abs(db(p) + d.stopband_atten_db) < 0.1 && db(p) < -20; stopband_db=db(p), reported_db=-d.stopband_atten_db)
    end
    for (N, P, alpha) in ((8, 3, 0.4), (12, 5, 0.4), (16, 6, 0.6))
        d = design_modified_farrow(N, P, alpha)
        for mu in (0.0, 1e-9, 0.5, 1.0 - 1e-9)
            h = eval_modified_farrow_taps(d.subfilters, mu - 0.5)
            delay = N / 2 - 1 + mu
            err = peak(w -> abs(sum(h[n] * cis(-w * (n - 1)) for n in 1:N) - cis(-w * delay)), 0.0, alpha * π, 300)
            limit = 2 * (10^(d.passband_ripple_db / 20) - 1) + 2 * d.max_phase_err_rad + 1e-9
            check!("farrow N=$N P=$P mu=$mu", "delay N/2 - 1 + mu within the reported ripple and phase error, and within 0.1 of the ideal response",
                err <= min(limit, 0.1); error=err, limit=limit)
        end
    end
    for N in (3, 7, 11), frac in (1e-6, 0.5, 1 - 1e-6)
        D = (N - 1) ÷ 2 + frac
        l = design_lagrange_fd(N, D)
        # Lagrange interpolation reproduces polynomials up to degree N
        moments = maximum(abs(sum(l.taps_f64[n+1] * (n - D)^p for n in 0:N) - (p == 0)) / max(1.0, Float64(N)^p) for p in 0:N)
        check!("lagrange N=$N D=$D", "moments up to order N vanish", moments < 1e-13; largest=moments)
    end
    for N in (2, 5, 10), frac in (-0.499, 0.0, 0.499)
        D = N + frac
        a = design_thiran_allpass(N, D).a
        gd0 = N - 2 * sum((k - 1) * a[k] for k in eachindex(a)) / sum(a) # group delay at w = 0
        rad = maximum(abs, eigvals([(-a[2:end])'; Matrix(1.0I, N - 1, N)]))
        check!("thiran N=$N D=$D", "delay at DC is D, poles inside the unit circle", abs(gd0 - D) < 1e-8 && rad < 1; delay=gd0, pole_radius=rad)
    end
end

group("warped") do
    f = exp.(range(log(20.0), log(20_000.0); length=400))
    t = [8.0 / (1 + (3 * (x / 80 - 80 / x))^2) - 5.0 / (1 + (4 * (x / 3000 - 3000 / x))^2) for x in f]
    for lam in (0.5, 0.766, 0.9), n in (24, 64, 128)
        d = design_wfir(f, t, 48000.0; n_taps=n, lambda=lam)
        c = certify_wfir(d, f, t)
        # Chain of all-pass sections (z^-1 - lambda) / (1 - lambda z^-1), evaluated here
        H = map(f) do x
            z1 = cis(-2π * x / 48000)
            a = (z1 - c.lambda_q) / (1 - c.lambda_q * z1)
            sum(c.weights_q[k] * a^(k - 1) for k in 1:n)
        end
        e = maximum(abs, H .- eval_wfir_freq_response(c.weights_q, c.lambda_q, f, 48000.0)) / maximum(abs, H)
        check!("wfir lambda=$lam N=$n", "response equals the all-pass chain; Float32 runtime below 1e-4 against 256 bits",
            e < 1e-10 && c.rel_l2_f32 < 1e-4 && c.denormal_free_f32; difference=e, float32=c.rel_l2_f32, erb_error_db=c.erb_err_q_db)
    end
end

group("zeros") do
    autocorr(h) = [sum(h[i] * h[i+k] for i in 1:(length(h)-k)) for k in 0:(length(h)-1)]
    poly(fs...) = reduce((a, b) -> [sum(a[i] * b[n-i+1] for i in max(1, n - length(b) + 1):min(n, length(a))) for n in 1:(length(a)+length(b)-1)], fs)
    pair(w) = [1.0, -2cos(w), 1.0]
    base = [0.05, 0.2, 0.6, 0.2, 0.05] # positive amplitude, no zero on the circle
    cases = [ # (description, prototype, can the method factor it?)
        ("simple zeros at 12 frequencies", poly(base, (pair(w) for w in range(1.2, 3.0; length=12))...), true),
        ("double zero at pi", poly(base, [1.0, 1.0], [1.0, 1.0]), true),
        ("zeros 1e-3 rad apart", poly(base, pair(2.0), pair(2.001)), true),
        ("zeros 1e-6 rad apart", poly(base, pair(2.0), pair(2.000001)), nothing),
        ("order 4 at pi", poly(base, ntuple(_ -> [1.0, 1.0], 4)...), nothing),
        ("order 8 at pi", poly(base, ntuple(_ -> [1.0, 1.0], 8)...), nothing),
        ("order 4 at DC and at pi", poly(base, ntuple(_ -> [1.0, 0.0, -1.0], 4)...), nothing),
        ("double zero inside the band", poly(base, pair(2.0), pair(2.0)), false),
        ("triple zero inside the band", poly(base, pair(2.0), pair(2.0), pair(2.0)), nothing),
    ]
    for (name, h, factorable) in cases
        h ./= sum(abs, h)
        strict = false
        for margin in (1e-8, 1e-6, 1e-4)
            out = Ref{Any}(nothing)
            msg = refused(() -> (out[] = factor_minimum_phase_zero_extraction(h; zero_margin=margin)))
            case = "zero extraction, $name, margin $margin"
            if out[] === nothing
                check!(case, "refused only where refusing is allowed", factorable !== true; error=msg)
                continue
            end
            r = autocorr(h)
            res = norm(autocorr(out[].taps) .- r) / norm(r)
            claim = out[].schur_cohn.status == :strictly_minimum_phase
            strict |= claim
            check!(case, "a returned factor has the same magnitude to 1e-6, and is called strictly minimum phase only if it is",
                factorable !== false && res < 1e-6 && (!claim || inside(out[].taps)); residual=res, strictly_minimum_phase=claim)
        end
        factorable === true && check!("zero extraction, $name", "one margin up to 1e-4 gives a strictly minimum phase factor", strict)
    end
end

cell(v) = v isa Real && !(v isa Integer) ? @sprintf("%.6g", v) : v isa AbstractVector ? join(cell.(v), ", ") : replace(string(v), "|" => "/", "\n" => " ")

function report(dir, out)
    open(out, "w") do io
        println(io, "<!-- SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22 -->\n<!-- SPDX-License-Identifier: Apache-2.0 -->\n")
        println(io, "# Stress suite results\n\nWritten by `test/stress/run_stress_suite.jl --report`. Do not edit by hand.\n")
        println(io, "Each row compares a claim of the compiler with a measurement that shares no code with it. The group `refusal` ",
            "checks that a specification no filter can meet delivers no file.\n")
        for (name, _) in GROUPS
            r = JSON3.read(read(joinpath(dir, "stress_$name.json"), String))
            println(io, "## $name\n\n$(r.checks) checks, $(r.failed) failed.\n\n| Case | Rule | Measured | Result |\n|---|---|---|---|")
            for x in r.rows
                numbers = join(("$k = $(cell(v))" for (k, v) in sort!(collect(pairs(x.numbers)); by=first)), "; ")
                println(io, "| $(cell(x.case)) | $(cell(x.rule)) | $numbers | $(x.ok ? "met" : "**not met**") |")
            end
            println(io)
        end
    end
end

function main()
    get(ARGS, 1, "") == "--report" && return report(ARGS[2], ARGS[3])
    names = first.(GROUPS)
    wanted = isempty(ARGS) ? names : ARGS
    issubset(wanted, names) || error("Unknown group in $(join(wanted, ' ')); choose from $(join(names, ' '))")
    out_dir = mkpath(get(ENV, "STRESS_OUT", mktempdir(; cleanup=false)))
    ok = true
    for (name, f) in GROUPS
        name in wanted || continue
        empty!(ROWS)
        t = @elapsed try
            @testset "stress: $name" begin f() end
        catch e
            e isa Test.TestSetException || rethrow()
            ok = false
        end
        failed = count(r -> !r.ok, ROWS)
        @printf("%-10s %3d checks, %d failed, %.0f s\n", name, length(ROWS), failed, t)
        open(io -> JSON3.pretty(io, (group=name, checks=length(ROWS), failed=failed, rows=ROWS)), joinpath(out_dir, "stress_$name.json"), "w")
    end
    println("Results: $out_dir")
    ok || exit(1)
end

main()
