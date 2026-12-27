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

        # Sparse FIR 4-objective deterministic reproducibility (RNG-independent)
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
        s1 = PhaseCraft.SparseConvexFIR.run_sparse_fir_moo(sp_spec; algorithm=:SOBOL_REFINE, pop_size=12, f_calls_limit=24, seed=UInt64(1))
        Random.seed!(99999)
        s2 = PhaseCraft.SparseConvexFIR.run_sparse_fir_moo(sp_spec; algorithm=:SOBOL_REFINE, pop_size=12, f_calls_limit=24, seed=UInt64(2))
        @test s1.algorithm == :SOBOL_REFINE && s1.blas_threads_in_worker == 1
        @test s1.all_F == s2.all_F && s1.pareto_F == s2.pareto_F && s1.hypervolume === s2.hypervolume
        @test s1.winner.sparse.taps_q == s2.winner.sparse.taps_q
        @test_throws ArgumentError PhaseCraft.SparseConvexFIR.run_sparse_fir_moo(sp_spec; algorithm=:NSGA2, pop_size=8, f_calls_limit=16)
    end
end
