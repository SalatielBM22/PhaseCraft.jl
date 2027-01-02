# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using JSON3
using JSONSchema
using TOML
using PhaseCraft
using PhaseCraft.Spec
using PhaseCraft.SpectralFFTL: SpectralWorkspace, eval_freq_response!, group_delay_samples!, next_pow2
using PhaseCraft.BatchedSpectral
using PhaseCraft.AutoPlanner
using PhaseCraft.ParametricWorkbench: WorkbenchSpec, compile_parametric_workbench, workbench_to_manifest_v0
using PhaseCraft.ManifestV0Exporter: write_manifest_v0
using PhaseCraft.Synthesis: synthesize_fir
using PhaseCraft.PhaseEngine: certify_schur_cohn, certify_minphase_argument_principle
using PhaseCraft.OracleBMOA
using PhaseCraft.ParametricEQ: ParametricEQBand, BAND_PEAKING
using PhaseCraft.CrossoversAndPhase: CrossoverSpec
using PhaseCraft.OptimizationMOO
using PhaseCraft.FixedPoint: quantize_taps, estimate_dsp_slices
using PhaseCraft.RecipeRunner: compile_recipe
using Random: MersenneTwister

const AP_ROOT = normpath(joinpath(@__DIR__, ".."))
const AP_MANIFEST_SCHEMA = joinpath(AP_ROOT, "spec", "dsp-coeff-manifest.schema.json")

_ap_db(h, f, fs) = 20 * log10(abs(sum(h[n] * cis(-2π * f / fs * (n - 1)) for n in eachindex(h))))

function _ap_polish_spec(pcs, pre_db)
    fr = synthetic_transducer_fr(48_000.0; n_points=512)
    targ = FrequencyResponse(copy(fr.freqs_hz), harman_target_db(fr.freqs_hz))
    c = HardConstraints(48_000.0, 31, 127, 8.0, pre_db, 3.0, 10.0, -1.0, 20.0, 20_000.0, QUANT_Q1_23)
    eq = EQPolicy(SMOOTH_ERB, 3.0, 15.0, 6.0, -12.0, 1e-3, 5e-2, -18.0, 1.5)
    return FIRDesignSpec("ap_polish", fr, targ, c, eq, pcs, UInt64(7))
end

@testset "AutoPlan, Batched FFTL Spectra & Memetic Polish" begin
    @testset "AutoPlan at 48k..384k and arbitrary SDR rates" begin
        f_res = 10.0
        ref = plan_filter_dimensions(48_000.0; f_res_hz=f_res)
        @test !ref.escalate_to_minphase && ref.phase_mode == :linear && isodd(ref.recommended_n_taps)
        for fs in (12_000.0, 48_000.0, 96_000.0, 192_000.0, 250_000.0, 384_000.0)
            p = plan_filter_dimensions(fs; f_res_hz=f_res)
            @test p.actual_bin_hz <= f_res / 4
            @test ispow2(p.recommended_n_fft) && p.recommended_n_fft >= 8 * p.recommended_n_taps
            @test abs(p.recommended_n_taps - ref.recommended_n_taps * fs / 48_000.0) <= 2 * max(fs / 48_000.0, 1.0) + 1 # N ∝ fs (ceil + odd rounding scales with fs)
            @test abs(p.actual_gd_ms - ref.actual_gd_ms) <= 1e3 / min(fs, 48_000.0)       # same latency (1 slow-rate sample)
            @test p.recommended_n_taps <= 131_071
        end
        tight = plan_filter_dimensions(48_000.0; f_res_hz=f_res, max_group_delay_ms=20.0)
        @test tight.escalate_to_minphase && tight.phase_mode == :minimum && isnan(tight.actual_gd_ms)
        @test tight.n_taps_gd_cap == typemax(Int) # caps are reported for the final (minimum) phase
        @test occursin("allow $(floor(Int, 2 * 20e-3 * 48_000) + 1)", tight.diagnostics[1])
        @test tight.recommended_n_fft >= 8 * tight.recommended_n_taps # cepstral oversampling
        dsp = plan_filter_dimensions(48_000.0; f_res_hz=f_res, max_dsp_slices=120)
        @test dsp.escalate_to_minphase && dsp.recommended_n_taps == dsp.n_taps_dsp_cap == 120 ÷ estimate_dsp_slices("XC7A50T", 24, 24, 1)
        sel = plan_filter_dimensions(48_000.0; f_res_hz=40.0, min_stopband_atten_db=80.0, transition_hz=500.0, window_kind=:kaiser)
        @test sel.n_taps_selectivity == ceil(Int, (80.0 - 7.95) / (14.36 * 500.0 / 48_000.0)) + 1
        @test sel.recommended_n_taps >= sel.n_taps_selectivity
        @test_throws ArgumentError plan_filter_dimensions(48_000.0; f_res_hz=30_000.0)
        @test_throws ArgumentError plan_filter_dimensions(48_000.0; f_res_hz=10.0, phase_mode=:mixed)
        # fs-aware contract hygiene
        @test default_band_high_hz(12_000.0) == 5_400.0 && default_band_high_hz(96_000.0) == 20_000.0
        @test WorkbenchSpec("sdr"; fs_hz=12_000.0, n_taps=255).band_high_hz == 5_400.0
        sp = _ap_polish_spec([PHASE_LINEAR], -1.0)
        c = sp.constraints
        big_c(n) = HardConstraints(c.fs_hz, c.n_min, n, c.max_group_delay_ms, c.max_preringing_db, c.max_band_error_db,
            c.min_stopband_atten_db, c.max_true_peak_dbtp, c.band_low_hz, c.band_high_hz, c.quantization)
        @test validate_spec(FIRDesignSpec(sp.name, sp.measured, sp.target, big_c(131_071), sp.eq_policy, sp.phase_classes, sp.seed)) === nothing
        @test_throws ArgumentError validate_spec(FIRDesignSpec(sp.name, sp.measured, sp.target, big_c(131_073), sp.eq_policy, sp.phase_classes, sp.seed))
        # auto f_res from the narrowest contract feature: 50 Hz / Q 10 = 5 Hz -> 5 / 2.5 bins = 2 Hz
        wb = WorkbenchSpec("fres"; fs_hz=48_000.0, n_taps=255, eq_bands=[ParametricEQBand(BAND_PEAKING, 50.0, -6.0, 10.0)])
        @test estimate_auto_f_res(wb) ≈ 2.0
        @test estimate_auto_f_res(WorkbenchSpec("flat"; fs_hz=48_000.0, n_taps=255)) == 40.0
        @test estimate_auto_f_res(wb; fs_hz=384_000.0, config=AutoPlanConfig(max_n_taps_cap=65_535)) ≈ 2 * 384_000.0 / 65_535
    end

    @testset "compile_multirate_set preserves the crossover + EQ contract across rates" begin
        wb = WorkbenchSpec("mr"; fs_hz=48_000.0, n_taps=1025, synthesis_method=:windowed, window_kind=:blackman_harris_4term,
            eq_bands=[ParametricEQBand(BAND_PEAKING, 1000.0, -4.0, 2.0; phase_mode=:linear)],
            crossovers=[CrossoverSpec(:linkwitz_riley, :low_pass, 4, 2000.0; phase_mode=:linear)])
        set = compile_multirate_set(wb, [44_100.0, 48_000.0, 96_000.0, 192_000.0]; auto_plan=AutoPlanConfig(f_res_hz=40.0))
        @test [e.fs_hz for e in set] == [44_100.0, 48_000.0, 96_000.0, 192_000.0]
        ref = set[2]
        f_chk = exp.(range(log(30.0), log(15_000.0); length=48))
        for e in set
            @test e.result.spec.n_taps == e.plan.recommended_n_taps && e.result.spec.fs_hz == e.fs_hz
            @test abs(e.result.rms_band_err_db - ref.result.rms_band_err_db) < 0.25
            @test e.result.max_band_err_db < 0.25
            @test abs(e.plan.actual_gd_ms - ref.plan.actual_gd_ms) <= 1e3 / min(e.fs_hz, 48_000.0)
            d = [_ap_db(e.result.taps_f64, f, e.fs_hz) - _ap_db(ref.result.taps_f64, f, 48_000.0) for f in f_chk
                 if _ap_db(ref.result.taps_f64, f, 48_000.0) > -40.0]
            @test maximum(abs, d) < 0.25
        end
        spec = _ap_polish_spec([PHASE_LINEAR], -1.0)
        for e in compile_multirate_set(spec, [44_100.0, 96_000.0]; auto_plan=AutoPlanConfig(f_res_hz=200.0))
            @test length(e.result.taps) == e.plan.recommended_n_taps && e.result.fs_hz == e.fs_hz && all(isfinite, e.result.taps)
        end
        esc = only(compile_multirate_set(spec, [48_000.0]; auto_plan=AutoPlanConfig(f_res_hz=20.0))) # linear > 8 ms
        @test esc.plan.escalate_to_minphase && esc.result.phase_class == PHASE_MINIMUM_KOLMOGOROV
    end

    @testset "BatchedSpectralPlan (P=16) parity with SpectralWorkspace + zero allocation" begin
        rng = MersenneTwister(10)
        n_fft, P, N = 4096, 16, 255
        taps = randn(rng, N, P) .* 0.05
        ws = SpectralWorkspace(n_fft)
        H1 = Vector{ComplexF64}(undef, ws.n_rfft)
        g1 = Vector{Float64}(undef, ws.n_rfft)
        for pref in (:auto, :cpu_batched, :cpu_threads)
            plan = BatchedSpectralPlan(n_fft, P; preference=pref)
            @test plan.backend in (:cpu_batched, :cpu_threads)
            H = Matrix{ComplexF64}(undef, plan.n_rfft, P)
            gd = Matrix{Float64}(undef, plan.n_rfft, P)
            eval_batch_freq_and_gd!(H, gd, plan, taps)
            for b in 1:P
                eval_freq_response!(H1, ws, taps[:, b])
                group_delay_samples!(g1, ws, taps[:, b])
                @test maximum(abs.(abs.(H[:, b]) .- abs.(H1))) / maximum(abs, H1) < 1e-13
                @test maximum(abs.(gd[:, b] .- g1)) < 1e-13 * max(1.0, maximum(abs, g1))
            end
            run_batch(H, gd, plan, taps) = (eval_batch_freq_and_gd!(H, gd, plan, taps); @allocated eval_batch_freq_and_gd!(H, gd, plan, taps))
            @test run_batch(H, gd, plan, taps) == 0
            @test verify_batch_kernels_noalloc!(plan.buf, plan.buf_n, plan.ramp, taps, gd, H, plan.spec_n, 1e-12) === nothing
        end
        @test select_spectral_backend(4096, 16; array_type=BitMatrix) == :device # non-Array storage (e.g. a GPU array)
        @test_throws ArgumentError select_spectral_backend(1000, 16)
        @test_throws ArgumentError eval_batch_freq_and_gd!(zeros(ComplexF64, 2049, 16), zeros(2049, 16), BatchedSpectralPlan(4096, 16), zeros(5000, 16))
    end

    @testset "polish_pareto_winner: hard constraints feasible, ERB error never worse" begin
        n_fft = 2048
        for (pcs, pre_db, xs) in (
            ([PHASE_LINEAR], -1.0, ([0.0, 0.1, 0.2, 6.0, 0.0, 20.0, 0.0], [0.5, 0.1, 0.2, 6.0, 0.0, 20.0, 0.0])),
            ([PHASE_MINIMUM_KOLMOGOROV], 0.0, ([0.0, 0.1, 0.2, 6.0, 0.0, 20.0, 0.0],)),
            ([PHASE_MINIMUM_KOLMOGOROV], -15.0, ([0.0, 0.1, 0.2, 6.0, 0.0, 20.0, 0.0],)),
        )
            spec = _ap_polish_spec(pcs, pre_db)
            pgrid = OptimizationMOO._build_eval_grid(spec, n_fft)
            buf = EvalWorkerBuffer(n_fft, 4 * n_fft)
            for x in xs
                cand = evaluate_candidate(x, spec, buf, pgrid)
                @test cand.feasible
                r = polish_pareto_winner(cand, spec, pgrid; buf=buf)
                out = r.candidate
                @test out.feasible && all(<=(0.0), out.constraints)
                @test out.erb_rms_err_db <= cand.erb_rms_err_db
                @test out.taps_q == quantize_taps(out.taps, spec.constraints.quantization) && out.n_taps == cand.n_taps
                # the polished winner is re-scored exactly like a MOO candidate
                @test score_quantized_taps(out.taps_q, spec, buf, pgrid).erb ≈ out.erb_rms_err_db
                if pre_db == -15.0 # factor peaks after tap 1 -> pre-ringing contract must veto it
                    @test !r.accepted && out === cand
                else
                    @test r.accepted && r.erb_after_db < r.erb_before_db
                    pcs[1] == PHASE_MINIMUM_KOLMOGOROV && @test r.schur_cohn_status == :strictly_minimum_phase
                end
            end
        end
        lin = _ap_polish_spec([PHASE_LINEAR], -1.0)
        pg = OptimizationMOO._build_eval_grid(lin, n_fft)
        cand = evaluate_candidate([0.0, 0.1, 0.2, 6.0, 0.0, 20.0, 0.0], lin, EvalWorkerBuffer(n_fft, 4n_fft), pg)
        @test_throws ArgumentError polish_pareto_winner(cand, lin, pg; mode=:minphase_convex_ow)
        @test polish_pareto_winner(cand, lin, pg; mode=:none).candidate === cand
    end

    @testset "recipes: auto_taps/auto_fft/f_res_hz/target_sample_rates_hz and memetic_polish" begin
        tmp = mktempdir()
        rschema = JSONSchema.Schema(JSON3.read(read(joinpath(AP_ROOT, "spec", "compiler-recipe.schema.json"), String), Dict{String, Any}))
        r = TOML.parsefile(joinpath(AP_ROOT, "examples", "recipes", "loudspeaker_lr24_linkwitz.toml"))
        delete!(r, "export")
        merge!(r["design"], Dict("auto_taps" => true, "auto_fft" => true, "f_res_hz" => 200.0))
        r["specification"]["target_sample_rates_hz"] = [44_100.0, 96_000.0]
        @test JSONSchema.validate(rschema, r) === nothing
        path = joinpath(tmp, "auto.toml")
        open(io -> TOML.print(io, r), path, "w")
        res = compile_recipe(path, joinpath(tmp, "auto"))
        @test res.auto_plan !== nothing && res.result.spec.n_taps == res.auto_plan.recommended_n_taps
        @test res.result.spec.n_fft == res.auto_plan.recommended_n_fft
        @test [e.fs_hz for e in res.rate_set] == [44_100.0, 96_000.0]
        @test all(e -> isfile(e.manifest_path) && e.result.spec.fs_hz == e.fs_hz, res.rate_set)
        @test isfile(joinpath(tmp, "auto", "loudspeaker_lr24_linkwitz_96000hz.manifest.json"))
        r["design"]["auto_taps"] = false # 1025 linear-phase taps or more: over 10 ms at 48 kHz
        r["specification"]["max_group_delay_ms"] = 1.0
        open(io -> TOML.print(io, r), path, "w")
        @test_throws r"max_group_delay_ms" compile_recipe(path, joinpath(tmp, "late"))
        @test !isdir(joinpath(tmp, "late"))
        q = TOML.parsefile(joinpath(AP_ROOT, "examples", "recipes", "demo_harman_eq.toml"))
        q["specification"]["max_preringing_db"] = -1.0
        merge!(q["design"], Dict("n_max" => 127, "phase_classes" => ["LINEAR"], "pop_size" => 8, "f_calls_limit" => 16,
            "memetic_polish" => true))
        @test JSONSchema.validate(rschema, q) === nothing
        qpath = joinpath(tmp, "polish.toml")
        open(io -> TOML.print(io, q), qpath, "w")
        mo = compile_recipe(qpath, joinpath(tmp, "polish"); render_plots=false)
        @test mo.polish !== nothing
        @test mo.moo.winner.erb_rms_err_db <= mo.polish.erb_before_db
        mo.polish.accepted && @test mo.moo.winner === mo.polish.candidate
    end

    @testset "synthesize_fir(use_wls_qr=true): in-band ERB error matches or beats the windowed path" begin
        spec = _ap_polish_spec([PHASE_LINEAR], -1.0)
        ws = SpectralWorkspace(4096)
        pg = OptimizationMOO._build_eval_grid(spec, 4096)
        buf = EvalWorkerBuffer(4096, 4 * 4096)
        for N in (63, 127, 255)
            win = synthesize_fir(spec, ws, PHASE_LINEAR, N)
            wls = synthesize_fir(spec, ws, PHASE_LINEAR, N; use_wls_qr=true)
            @test wls.method_name == "PHASE_LINEAR_WLS_QR" && wls.taps == reverse(wls.taps)
            # in-band weights average 1 and out-of-band ones are 20x lighter, so the fit is spent on the band
            @test score_quantized_taps(wls.taps, spec, buf, pg).erb <= score_quantized_taps(win.taps, spec, buf, pg).erb
        end
        # 63 taps -> grid stride 8 (93.75 Hz): no grid point inside [1000.1, 1000.2] Hz -> uniform weights, finite taps
        c = spec.constraints
        narrow = HardConstraints(c.fs_hz, c.n_min, c.n_max, c.max_group_delay_ms, c.max_preringing_db, c.max_band_error_db,
            c.min_stopband_atten_db, c.max_true_peak_dbtp, 1000.1, 1000.2, c.quantization)
        h = synthesize_fir(FIRDesignSpec("empty_band", spec.measured, spec.target, narrow, spec.eq_policy, [PHASE_LINEAR], spec.seed),
            ws, PHASE_LINEAR, 63; use_wls_qr=true).taps
        @test length(h) == 63 && all(isfinite, h) && h == reverse(h)
    end

    @testset "BMOA steady-state window: 0-ULP parity with the full kernels at N = 128" begin
        N = 128
        h = round.(randn(MersenneTwister(11), N) .* 0.05 .* 2^23) ./ 2^23
        x = bmoa_stress_family(:mixed_magnitudes, 2N - 1)
        y_full, y_win = Vector{Float64}(undef, 2N - 1), Vector{Float64}(undef, N)
        for (full!, proof!) in ((fir_eval_direct_kernel!, verify_fir_eval_direct_window_noalloc!),
                                (fir_eval_fma_kernel!, verify_fir_eval_fma_window_noalloc!))
            full!(y_full, x, h)
            proof!(y_win, x, h) # AllocCheck ignore_throw=false proof, then runs the window kernel
            @test reinterpret(UInt64, y_win) == reinterpret(UInt64, y_full[N:end])
        end
        @test double64_fir_eval(x, h; first_output=N) == double64_fir_eval(x, h)[N:end]
        @test bigfloat_fir_oracle(x, h; first_output=N) == bigfloat_fir_oracle(x, h)[N:end]
        a = run_bmoa_audit(h; steady_state_only=true, n_eval=64)
        @test a.n_samples == 64 && a.n_taps == N && length(a.families) == 5 && a.worst_double64_rel_err < 1e-25
        @test run_bmoa_audit(h).n_samples == 128 # N <= 512 keeps the full (transient) mode
        @test run_bmoa_audit(repeat(h, 5); n_samples=1000).n_samples == 128 # N > 512: automatic window
        @test_throws ArgumentError run_bmoa_audit(h; steady_state_only=true, n_eval=0)
    end

    @testset "minimum-phase order guard: argument principle agrees with exact Schur-Cohn" begin
        h = synthesize_fir(_ap_polish_spec([PHASE_MINIMUM_KOLMOGOROV], 0.0), SpectralWorkspace(8192), PHASE_MINIMUM_KOLMOGOROV, 255).taps
        @test certify_schur_cohn(h).status == :strictly_minimum_phase
        @test certify_minphase_argument_principle(h).status == :argument_principle_minphase
        for bad in (reverse(h), [0.0; h[1:(end - 1)]]) # maximum phase; one sample of delay (zero at infinity)
            @test certify_schur_cohn(bad).status in (:non_minimum_phase, :leading_zero)
            ap = certify_minphase_argument_principle(bad)
            @test ap.status == :non_minimum_phase && isnan(ap.max_reflection_coeff) && ap.bits == 0
        end
    end

    @testset "run_moo_compiler: :batched spectra reproduce :threads (same seed, front and winner)" begin
        spec = _ap_polish_spec([PHASE_LINEAR, PHASE_MINIMUM_KOLMOGOROV], -1.0)
        pg = OptimizationMOO._build_eval_grid(spec, 2048) # run_moo_compiler's grid for n_max = 127
        buf = EvalWorkerBuffer(2048, 4 * 2048)
        plan = BatchedSpectralPlan(2048, 1)
        H, gd = Matrix{ComplexF64}(undef, plan.n_rfft, 1), Matrix{Float64}(undef, plan.n_rfft, 1)
        for x in ([0.3, 0.1, 0.2, 6.0, 0.0, 20.0, 0.0], [0.9, 0.7, 0.4, 4.0, 0.5, 30.0, -1.0])
            ref = evaluate_candidate(x, spec, buf, pg)
            eval_batch_freq_and_gd!(H, gd, plan, reshape(ref.taps_q, :, 1))
            copyto!(buf.H_buf, H)
            copyto!(buf.gd_buf, gd)
            bat = evaluate_candidate(x, spec, buf, pg; spectra_ready=true)
            @test maximum(abs, bat.objectives .- ref.objectives) < 1e-12 && maximum(abs, bat.constraints .- ref.constraints) < 1e-12
        end
        for alg in (:SOBOL_QMC, :SOBOL_REFINE)
            a = run_moo_compiler(spec; algorithm=alg, pop_size=12, f_calls_limit=48, spectral_backend=:threads)
            b = run_moo_compiler(spec; algorithm=alg, pop_size=12, f_calls_limit=48, spectral_backend=:batched)
            @test a.spectral_backend == :threads && b.spectral_backend == :batched
            @test b.all_X == a.all_X && b.pareto_F == a.pareto_F && b.winner.x == a.winner.x
        end
        @test run_moo_compiler(spec; pop_size=8, f_calls_limit=16, spectral_backend=:auto).spectral_backend == :threads # 8 * 2048 < 2^18
        @test_throws ArgumentError run_moo_compiler(spec; spectral_backend=:gpu)
    end

    @testset "192 kHz, N = 8193: v0 manifests (linear + minimum phase) in seconds, Python-verified" begin
        tmp = mktempdir()
        for m in (:windowed, :minphase_kolmogorov)
            eqb = [ParametricEQBand(BAND_PEAKING, 1000.0, -4.0, 2.0; phase_mode=m == :windowed ? :linear : :minimum)]
            wb(n) = WorkbenchSpec("ap_192k_$(m)_$n"; fs_hz=192_000.0, n_taps=n, synthesis_method=m, eq_bands=eqb)
            workbench_to_manifest_v0(compile_parametric_workbench(wb(1025))) # JIT warm-up of the N > 512/1024 paths
            t = @elapsed begin
                res = compile_parametric_workbench(wb(8193))
                man = workbench_to_manifest_v0(res; schema_path=AP_MANIFEST_SCHEMA)
            end
            @test t < 10.0 # was O(N^2) BigFloat (N + 128 sample BMOA audit, full Schur-Cohn step-down)
            @test length(res.taps_f64) == 8193 && res.spec.fs_hz == 192_000.0
            if m == :windowed # symmetric: the exact step-down stops at |k_M| = 1
                @test res.schur_cohn.status in (:unit_circle_boundary, :non_minimum_phase) && res.schur_cohn.bits == 256
            else
                @test res.schur_cohn.status == :argument_principle_minphase
            end
            @test man["oracleProvenance"]["verifiedMetrics"]["schurCohnMaxReflection"] === nothing
            mpath = write_manifest_v0(joinpath(tmp, "$m.manifest.json"), man; schema_path=AP_MANIFEST_SCHEMA)
            py = JSON3.read(read(`python3 $(joinpath(AP_ROOT, "scripts", "verify_manifest_python.py")) $mpath $AP_MANIFEST_SCHEMA`, String))
            @test py["status"] == "PASS" && py["payloadSha256"] == man["integrity"]["payloadSha256"]
        end
    end
end
