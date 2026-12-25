# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using PhaseCraft
using PhaseCraft.Spec
using PhaseCraft.SpectralFFTL
using PhaseCraft.Synthesis
using PhaseCraft.MCDM
using PhaseCraft.OptimizationMOO
using LinearAlgebra
using Random
using Statistics

function _measure_spectral_allocs(
    ws::SpectralWorkspace,
    H::Vector{ComplexF64},
    yr::Vector{Float64},
    xc::Vector{ComplexF64},
    yc::Vector{ComplexF64},
    gd::Vector{Float64},
    x::Vector{Float64},
    h64::Vector{Float64},
)
    rfft!(H, ws, x)
    irfft!(yr, ws, H)
    fft!(yc, ws, xc)
    ifft!(yc, ws, xc)
    dht!(ws.dht_buf, ws, x)
    eval_freq_response!(H, ws, x)
    group_delay_samples!(gd, ws, h64)
    a_rfft = @allocated rfft!(H, ws, x)
    a_irfft = @allocated irfft!(yr, ws, H)
    a_fft = @allocated fft!(yc, ws, xc)
    a_ifft = @allocated ifft!(yc, ws, xc)
    a_dht = @allocated dht!(ws.dht_buf, ws, x)
    a_eval = @allocated eval_freq_response!(H, ws, x)
    a_gd = @allocated group_delay_samples!(gd, ws, h64)
    return (a_rfft, a_irfft, a_fft, a_ifft, a_dht, a_eval, a_gd)
end

@testset "Core Spec, SpectralFFTL & Synthesis" begin
    @testset "Spec Contracts, TOML/JSON/CSV & Feasibility Validation" begin
        fr = synthetic_transducer_fr(48_000.0; n_points=256)
        @test length(fr.freqs_hz) == 256
        @test fr.phase_rad !== nothing

        tmp = mktempdir()
        csv_path = joinpath(tmp, "meas.csv")
        open(csv_path, "w") do io
            println(io, "freq_hz,mag_db,phase_rad")
            for i in eachindex(fr.freqs_hz)
                println(io, "$(fr.freqs_hz[i]),$(fr.mag_db[i]),$(fr.phase_rad[i])")
            end
        end
        fr2 = load_fr_csv(csv_path)
        @test maximum(abs.(fr2.mag_db .- fr.mag_db)) < 1e-12
        @test maximum(abs.(fr2.phase_rad .- fr.phase_rad)) < 1e-12

        toml_path = joinpath(tmp, "spec.toml")
        open(toml_path, "w") do io
            write(io, """
            name = "test_headphone_eq"
            measured_csv = "meas.csv"
            target = "harman"
            seed = 20260401
            phase_classes = ["LINEAR", "MINIMUM_KOLMOGOROV", "MINIMUM_DHCT", "MIXED_KIRKEBY", "APODIZING"]

            [constraints]
            fs_hz = 48000.0
            n_min = 63
            n_max = 511
            max_group_delay_ms = 6.0
            max_preringing_db = -20.0
            max_band_error_db = 3.0
            min_stopband_atten_db = 30.0
            max_true_peak_dbtp = -1.0
            band_low_hz = 20.0
            band_high_hz = 20000.0
            quantization = "Q1.23"

            [eq_policy]
            smoothing_mode = "ERB"
            smoothing_fraction = 3.0
            fdw_cycles = 15.0
            max_boost_db = 6.0
            max_cut_db = -12.0
            kirkeby_beta_inband = 0.001
            kirkeby_beta_outband = 0.05
            ref_level_dbfs = -18.0
            headroom_db = 1.5
            """)
        end
        spec = load_spec_toml(toml_path)
        @test spec.name == "test_headphone_eq"
        @test spec.constraints.quantization == QUANT_Q1_23
        @test validate_spec(spec) === nothing
    end

    @testset "SpectralFFTL Zero-Alloc & BigFloat (>128-bit) Oracle Parity" begin
        ws = SpectralWorkspace(1024)
        rng = MersenneTwister(42)
        x = randn(rng, 1024)
        h64 = copy(x[1:64])
        H = Vector{ComplexF64}(undef, ws.n_rfft)
        yr = Vector{Float64}(undef, ws.n_fft)
        xc = ComplexF64.(x)
        yc = Vector{ComplexF64}(undef, ws.n_fft)
        gd = Vector{Float64}(undef, ws.n_rfft)
        a_rfft, a_irfft, a_fft, a_ifft, a_dht, a_eval, a_gd = _measure_spectral_allocs(ws, H, yr, xc, yc, gd, x, h64)
        @test a_rfft == 0
        @test a_irfft == 0
        @test a_fft == 0
        @test a_ifft == 0
        @test a_dht == 0
        @test a_eval == 0
        @test a_gd == 0

        oracle_fft = bigfloat_fft_oracle(x; bits=256)
        rel_err = norm(H .- ComplexF64.(oracle_fft[1:ws.n_rfft])) / norm(ComplexF64.(oracle_fft[1:ws.n_rfft]))
        @test rel_err < 1e-14
    end

    @testset "Kolmogorov FFT vs Purely Real DHCT vs BigFloat Oracle & Zero-FFT Simpson Oracle" begin
        M = 2048
        ws = SpectralWorkspace(M)
        mag_fn(w) = 1.0 + 0.45 * cos(w) + 0.15 * cos(2.0 * w)
        mag_rfft = Float64[mag_fn(2π * (k - 1) / M) for k in 1:ws.n_rfft]
        mag_full = Float64[mag_fn(2π * (k - 1) / M) for k in 1:M]

        N = 64
        h_kolm = synthesize_minphase_kolmogorov(mag_rfft, ws, N)
        h_dhct = synthesize_minphase_dhct(mag_rfft, ws, N)
        h_oracle_bf = bigfloat_kolmogorov_minphase_oracle(mag_full, N; bits=256)
        h_oracle_f64 = Float64.(h_oracle_bf)

        err_kolm_dhct = norm(h_kolm .- h_dhct) / norm(h_oracle_f64)
        err_kolm_bf = norm(h_kolm .- h_oracle_f64) / norm(h_oracle_f64)
        err_dhct_bf = norm(h_dhct .- h_oracle_f64) / norm(h_oracle_f64)
        @test err_kolm_dhct < 1e-13
        @test err_kolm_bf < 1e-13
        @test err_dhct_bf < 1e-13

        omegas = Float64[2π * (k - 1) / M for k in 1:ws.n_rfft]
        phi_simpson = kolmogorov_simpson_minphase_oracle(w -> log(mag_fn(w)), omegas; n_subdiv=512, n_harm=128)
        H_dhct = eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, h_dhct)
        phi_dhct = angle.(H_dhct)
        max_phase_err = maximum(abs.(angle.(cis.(phi_dhct .- phi_simpson))))
        @test max_phase_err < 1e-6

        status, max_k = certify_minphase_schur_cohn(h_dhct; bits=256)
        @test status == :strictly_minimum_phase
        @test max_k < 1.0
    end

    @testset "All Phase Classes, Householder-QR WLS/IRLS & Quantization" begin
        fr = synthetic_transducer_fr(48_000.0; n_points=512)
        targ = FrequencyResponse(copy(fr.freqs_hz), harman_target_db(fr.freqs_hz))
        c = HardConstraints(48_000.0, 63, 511, 6.0, -20.0, 3.0, 30.0, -1.0, 20.0, 20_000.0, QUANT_Q1_23)
        eq = EQPolicy(SMOOTH_ERB, 3.0, 15.0, 6.0, -12.0, 1e-3, 5e-2, -18.0, 1.5)
        spec = FIRDesignSpec("synth_test", fr, targ, c, eq, [PHASE_LINEAR, PHASE_MINIMUM_KOLMOGOROV, PHASE_MINIMUM_DHCT, PHASE_MIXED_KIRKEBY, PHASE_APODIZING], UInt64(1234))

        ws = SpectralWorkspace(4096)
        res_lin_qr = synthesize_fir(spec, ws, PHASE_LINEAR, 127; use_wls_qr=true, irls_iters=2)
        @test res_lin_qr.n_taps == 127
        @test maximum(abs.(res_lin_qr.taps .- reverse(res_lin_qr.taps))) < 1e-13

        res_mp = synthesize_fir(spec, ws, PHASE_MINIMUM_DHCT, 255)
        res_lin = synthesize_fir(spec, ws, PHASE_LINEAR, 255)
        res_mix = synthesize_fir(spec, ws, PHASE_MIXED_KIRKEBY, 255; phase_alpha=0.25)
        res_apo = synthesize_fir(spec, ws, PHASE_APODIZING, 255; phase_alpha=0.15)

        @test compute_preringing_db(res_mp.taps) <= -80.0
        @test compute_preringing_db(res_apo.taps) < compute_preringing_db(res_lin.taps)
        @test length(res_mix.taps) == 255

        q23 = quantize_taps(res_mp.taps, QUANT_Q1_23)
        q31 = quantize_taps(res_mp.taps, QUANT_Q1_31)
        @test maximum(abs.(q23 .- res_mp.taps)) < 1e-6
        @test maximum(abs.(q31 .- res_mp.taps)) < 1e-9
        sat = quantize_taps([1.5, -1.5], QUANT_Q1_23)
        @test sat[1] > 0.9999 && sat[2] == -1.0
    end
end

@testset "MOO, MCDM & Hot-Loop Allocation Proofs" begin
    @testset "MCDM (Dominance, Knee, TOPSIS, VIKOR, Chebyshev ASF, GUM)" begin
        # Convex 2D Pareto front with clear knee at index 3 (0.2, 0.2) + one dominated point (index 6)
        F = [
            0.0 1.0;
            0.05 0.55;
            0.20 0.20;
            0.55 0.05;
            1.0 0.0;
            0.60 0.60
        ]
        nd = filter_nondominated(F)
        @test nd == [1, 2, 3, 4, 5]
        # F10 regression: dedup_tol must check L_inf across ALL objectives before dropping a row
        @test filter_nondominated([1.0 + 1e-12 100.0; 1.0 0.0]; dedup_tol=1e-9) == [2] # row 2 strictly dominates row 1
        @test filter_nondominated([1.0 + 1e-12 0.0; 1.0 100.0]; dedup_tol=1e-9) == [1, 2]
        @test filter_nondominated([1.0 100.0; 1.0 + 1e-12 0.0]; dedup_tol=1e-9) == [1, 2]
        @test filter_nondominated([1.0 100.0; 1.0 + 1e-12 100.0]; dedup_tol=1e-9) == [1] # true duplicate dropped
        rep = run_mcdm_selection(F[nd, :], [0.5, 0.5]; obj_uncertainties=[0.01, 0.01])
        @test rep.knee_idx == 3
        @test rep.topsis_idx == 3
        @test rep.vikor_idx == 3
        @test rep.asf_idx == 3
        @test rep.consensus_idx == 3
        @test rep.winner_asf_u_c > 0.0
        @test isapprox(rep.winner_asf_U_k2, 2.0 * rep.winner_asf_u_c; rtol=1e-12)
    end

    @testset "AllocCheck Static Proof & Runtime Zero-Alloc on Hot Kernel" begin
        buf = EvalWorkerBuffer(2048, 8192)
        n_r = buf.ws.n_rfft
        rng = MersenneTwister(99)
        h = randn(rng, 127) .* 0.05
        eval_freq_response!(buf.H_buf, buf.ws, h)
        group_delay_samples!(buf.gd_buf, buf.ws, h)
        meas_db = zeros(Float64, n_r)
        targ_db = zeros(Float64, n_r)
        erb_w = fill(1.0 / n_r, n_r)
        band_m = fill(true, n_r)
        stop_m = fill(false, n_r)

        # Calling @check_allocs-decorated compute_metrics_hot! statically proves 0 allocations via LLVM IR!
        # 1) Static LLVM IR proof via AllocCheck.@check_allocs
        verify_compute_metrics_hot!(buf.metrics_buf, buf.H_buf, buf.gd_buf, h, meas_db, targ_db, erb_w, band_m, stop_m, 48_000.0)
        # 2) Runtime zero-allocation proof on production kernel
        _check_hot_allocs = (m, H, gd, hv, md, td, ew, bm, sm) -> begin
            compute_metrics_hot!(m, H, gd, hv, md, td, ew, bm, sm, 48_000.0)
            return @allocated compute_metrics_hot!(m, H, gd, hv, md, td, ew, bm, sm, 48_000.0)
        end
        allocs = _check_hot_allocs(buf.metrics_buf, buf.H_buf, buf.gd_buf, h, meas_db, targ_db, erb_w, band_m, stop_m)
        @test all(isfinite, buf.metrics_buf)
        @test allocs == 0
    end

    @testset "QualityIndicators (exact 1D-4D HV, IGD+) & Deterministic Sobol QMC MOO" begin
        # 1. Exact analytical hypervolume checks (1D, 2D, 3D, 4D inclusion-exclusion + edge cases)
        @test hypervolume(reshape([2.0], 1, 1), [5.0]) == 3.0
        @test hypervolume([2.0 6.0; 5.0 3.0], [10.0, 10.0]) == 47.0
        @test hypervolume([2.0 6.0; 5.0 3.0; 6.0 7.0; 2.0 6.0; 11.0 1.0], [10.0, 10.0]) == 47.0
        @test hypervolume([10.0 1.0; 1.0 10.0], [10.0, 10.0]) == 0.0
        # 3D overlapping boxes: V1=6, V2=18, V12=4 -> 20; tied z-plane check
        @test hypervolume([1.0 2.0 3.0; 2.0 1.0 1.0], [4.0, 4.0, 4.0]) == 20.0
        @test hypervolume([1.0 2.0 1.0; 2.0 1.0 1.0], [4.0, 4.0, 4.0]) == 24.0
        # 3D three-box inclusion-exclusion: A=(1,3,3), B=(3,1,3), C=(3,3,1) vs ref=(5,5,5)
        # V_i = 4*2*2 = 16; V_ij = 2*2*2 = 8; V_123 = 2*2*2 = 8 -> 3*16 - 3*8 + 8 = 32
        @test hypervolume([1.0 3.0 3.0; 3.0 1.0 3.0; 3.0 3.0 1.0], [5.0, 5.0, 5.0]) == 32.0
        # 4D two-box inclusion-exclusion: A=(1,2,1,2), B=(2,1,2,1) vs ref=(4,4,4,4)
        # V_A = 3*2*3*2 = 36; V_B = 2*3*2*3 = 36; V_AB = 2*2*2*2 = 16 -> 56
        @test hypervolume([1.0 2.0 1.0 2.0; 2.0 1.0 2.0 1.0], [4.0, 4.0, 4.0, 4.0]) == 56.0
        # 4D three-box inclusion-exclusion: A=(1,2,2,2), B=(2,1,2,2), C=(2,2,1,2) vs ref=(3,3,3,4)
        # V_i = 2*1*1*2 = 4; V_ij = 1*1*1*2 = 2; V_123 = 1*1*1*2 = 2 -> 3*4 - 3*2 + 2 = 8
        @test hypervolume([1.0 2.0 2.0 2.0; 2.0 1.0 2.0 2.0; 2.0 2.0 1.0 2.0], [3.0, 3.0, 3.0, 4.0]) == 8.0
        @test_throws ArgumentError hypervolume(zeros(1, 5), ones(5))
        @test_throws ArgumentError hypervolume(zeros(1, 2), [1.0, Inf])

        # Exact IGD+ checks (Ishibuchi et al. 2015)
        @test igd_plus([1.0 2.0; 2.0 1.0], [1.0 2.0; 2.0 1.0]) == 0.0
        @test igd_plus([0.5 0.5], [1.0 2.0; 2.0 1.0]) == 0.0 # weakly dominates Z
        @test isapprox(igd_plus([2.0 3.0], [1.0 1.0]), sqrt(5.0); rtol=1e-14)
        @test isapprox(igd_plus([2.0 0.0], [1.0 1.0]), 1.0; rtol=1e-14) # max(0-1, 0) = 0

        fr = synthetic_transducer_fr(48_000.0; n_points=512)
        targ = FrequencyResponse(copy(fr.freqs_hz), harman_target_db(fr.freqs_hz))
        c = HardConstraints(48_000.0, 63, 511, 8.0, -15.0, 2.5, 10.0, -1.0, 20.0, 20_000.0, QUANT_Q1_23)
        eq = EQPolicy(SMOOTH_ERB, 3.0, 15.0, 6.0, -12.0, 1e-3, 5e-2, -18.0, 1.5)
        spec = FIRDesignSpec(
            "moo_test_transducer",
            fr,
            targ,
            c,
            eq,
            [PHASE_MINIMUM_DHCT, PHASE_APODIZING, PHASE_MIXED_KIRKEBY, PHASE_LINEAR],
            UInt64(20260401),
        )

        # Bitwise determinism independent of seed AND global RNG state + BLAS guard
        Random.seed!(1234)
        r1 = run_moo_compiler(spec; algorithm=:SOBOL_QMC, pop_size=20, f_calls_limit=80, n_objectives=3, seed=UInt64(111))
        Random.seed!(987654)
        r2 = run_moo_compiler(spec; algorithm=:SOBOL_QMC, pop_size=20, f_calls_limit=80, n_objectives=3, seed=UInt64(999))
        @test r1.algorithm == :SOBOL_QMC
        @test r1.blas_threads_in_worker == 1
        @test r1.fftl_threads_in_worker == 1
        @test r1.winner.feasible
        @test r1.winner.true_peak_dbtp <= -1.0
        @test r1.winner.erb_improvement_db > 0.0
        @test r1.hypervolume > 0.0
        @test r1.all_X == r2.all_X && r1.all_F == r2.all_F && r1.all_G == r2.all_G
        @test r1.pareto_F == r2.pareto_F && r1.hypervolume === r2.hypervolume
        @test r1.winner.taps_q == r2.winner.taps_q

        # :SOBOL_REFINE (3 objectives + 4 objectives) + bitwise determinism + IGD+
        Random.seed!(42)
        rr1 = run_moo_compiler(spec; algorithm=:SOBOL_REFINE, pop_size=16, f_calls_limit=64, n_objectives=3, seed=UInt64(10), ref_front=r1.pareto_F)
        Random.seed!(4321)
        rr2 = run_moo_compiler(spec; algorithm=:SOBOL_REFINE, pop_size=16, f_calls_limit=64, n_objectives=3, seed=UInt64(20), ref_front=r1.pareto_F)
        @test rr1.algorithm == :SOBOL_REFINE && rr1.blas_threads_in_worker == 1
        @test rr1.winner.feasible && rr1.igd_plus >= 0.0
        @test rr1.all_X == rr2.all_X && rr1.pareto_F == rr2.pareto_F && rr1.winner.taps_q == rr2.winner.taps_q

        r_4d = run_moo_compiler(spec; algorithm=:SOBOL_REFINE, pop_size=20, f_calls_limit=80, n_objectives=4, seed=UInt64(779))
        @test r_4d.n_objectives == 4 && r_4d.winner.feasible && r_4d.hypervolume > 0.0

        # Legacy stochastic algorithm names fail closed with ArgumentError
        for legacy in (:NSGA2, :SMS_EMOA, :NSGA3, :CCMO, :ECA, :SHADE)
            @test_throws ArgumentError run_moo_compiler(spec; algorithm=legacy, pop_size=8, f_calls_limit=16)
        end

        # Deterministic budget sweep statistics (replacing stochastic multi-seed)
        bs = run_moo_budget_sweep(spec; budgets=[32, 64], algorithm=:SOBOL_QMC, pop_size=16)
        @test bs.budgets == [32, 64] && length(bs.hv_values) == 2
        @test bs.hv_values[2] >= bs.hv_values[1] - 1e-12
        @test bs.hv_values[2] > 0.0

        # Sparse FPGA 4-objective deterministic reproducibility (RNG-independent)
        sp_spec = FIRDesignSpec(
            "sparse_det_test",
            fr,
            targ,
            HardConstraints(48_000.0, 15, 63, 4.0, -1.0, 4.0, 0.0, -1.0, 20.0, 20_000.0, QUANT_Q1_23),
            EQPolicy(SMOOTH_ERB, 6.0, 15.0, 12.0, -18.0, 1e-3, 5e-2, -18.0, 1.5),
            [PHASE_MINIMUM_KOLMOGOROV],
            UInt64(20260401),
        )
        Random.seed!(7)
        s1 = PhaseCraft.SparseConvexFIR.run_sparse_fpga_moo(sp_spec; algorithm=:SOBOL_REFINE, pop_size=12, f_calls_limit=24, seed=UInt64(1))
        Random.seed!(99999)
        s2 = PhaseCraft.SparseConvexFIR.run_sparse_fpga_moo(sp_spec; algorithm=:SOBOL_REFINE, pop_size=12, f_calls_limit=24, seed=UInt64(2))
        @test s1.algorithm == :SOBOL_REFINE && s1.blas_threads_in_worker == 1
        @test s1.all_F == s2.all_F && s1.pareto_F == s2.pareto_F && s1.hypervolume === s2.hypervolume
        @test s1.winner.sparse.taps_q17 == s2.winner.sparse.taps_q17
        @test_throws ArgumentError PhaseCraft.SparseConvexFIR.run_sparse_fpga_moo(sp_spec; algorithm=:NSGA2, pop_size=8, f_calls_limit=16)
    end
end

using PhaseCraft.MetrologyExport
using PhaseCraft.PlotsABNT
using JSON3
import CairoMakie # loads the figure renderer (PhaseCraftCairoMakieExt)
using WAV

@testset "Metrology, ABNT Plots & End-to-End Pipeline" begin
    @testset "ABNT NBR 5891:2014 Half-to-Even Rounding & pt-BR Formatting" begin
        @test abnt_round(2.35, 1) == 2.4
        @test abnt_round(2.45, 1) == 2.4
        @test abnt_round(2.55, 1) == 2.6
        @test fmt_ptbr(-1.25, 2) == "-1,25"
        @test fmt_ptbr(-1.25, 2; unicode_minus=true) == "−1,25"
    end

    @testset "End-to-End Pipeline, WAV/JSON/CSV/IBGE & Vector ABNT Plots" begin
        fr = synthetic_transducer_fr(48_000.0; n_points=512)
        targ = FrequencyResponse(copy(fr.freqs_hz), harman_target_db(fr.freqs_hz))
        c = HardConstraints(48_000.0, 63, 511, 6.0, -18.0, 2.5, 12.0, -1.0, 20.0, 20_000.0, QUANT_Q1_23)
        eq = EQPolicy(SMOOTH_ERB, 3.0, 15.0, 6.0, -12.0, 1e-3, 5e-2, -18.0, 1.5)
        spec = FIRDesignSpec(
            "e2e_test_fir",
            fr,
            targ,
            c,
            eq,
            [PHASE_MINIMUM_DHCT, PHASE_APODIZING, PHASE_MIXED_KIRKEBY, PHASE_LINEAR],
            UInt64(20260401),
        )
        out_dir = mktempdir()
        res = compile_fir_pipeline(spec, out_dir; algorithm=:SOBOL_REFINE, pop_size=24, f_calls_limit=144, n_objectives=3, seed=UInt64(20260401))

        @test res.moo.winner.feasible
        @test res.moo.winner.true_peak_dbtp <= -1.0
        @test res.moo.winner.erb_improvement_db > 0.5
        @test res.bigfloat_rel_err < 1e-13

        for p in (
            res.exports.wav64, res.exports.wav24, res.exports.csv,
            res.exports.json, res.exports.ibge_md, res.exports.ibge_tex,
            res.plots.bode_pdf, res.plots.bode_svg, res.plots.bode_png,
            res.plots.freq_pdf, res.plots.freq_svg, res.plots.freq_png,
            res.plots.impulse_pdf, res.plots.impulse_svg, res.plots.impulse_png,
            res.plots.step_pdf, res.plots.step_svg, res.plots.step_png,
            res.plots.pz_pdf, res.plots.pz_svg, res.plots.pz_png,
            res.plots.sparsity_pdf, res.plots.sparsity_svg, res.plots.sparsity_png,
            res.plots.pareto_pdf, res.plots.pareto_svg, res.plots.pareto_png,
        )
            @test isfile(p)
            @test filesize(p) > 0
        end

        y64, fs_read = WAV.wavread(res.exports.wav64)
        @test fs_read == 48_000.0
        @test length(y64) == res.moo.winner.n_taps

        meta = JSON3.read(read(res.exports.json, String))
        @test meta["winner"]["all_constraints_satisfied"] == true
        @test all(chk["status"] == "PASS" for chk in meta["constraints"])
    end

    include("test_phase_plant_export.jl")
end

include("test_convex_solvers_and_oracles.jl")
include("test_oracle_bmoa.jl")
include("test_continuous_bounds.jl")
include("test_tfs_apodizing_and_ds.jl")
include("test_multistage_and_noise_shaper.jl")
include("test_multirate_cic_and_farrow.jl")
include("test_manifest_v0_contract.jl")
include("test_codegen_rust_sv_amaranth.jl")
include("test_parametric_workbench.jl")
include("test_adversarial_metrology_and_cli.jl")
include("test_autoplan_batched_and_polish.jl")
include("test_socp_csd_ifir_frm.jl")
include("test_direct_ddsp_fir_and_iir.jl")
include("test_cli_workflows.jl")
include("test_adversarial_edge_cases.jl")
include("test_analysis_latex_and_doctor.jl")
include("test_wav_multiway_wfir.jl")
include("test_sdr_pfb_and_iir_limit_cycles.jl")
include("test_fractional_delay_and_interp.jl")
include("test_canonical_workflows_and_sparse_rust.jl")
include("test_phase_policies_remez_hpf_and_planner.jl")
include("test_output_quantizer_ds32_and_decimator.jl")
