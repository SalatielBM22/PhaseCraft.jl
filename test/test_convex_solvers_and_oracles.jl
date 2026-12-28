# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using LinearAlgebra
using PhaseCraft
using PhaseCraft.FixedPoint
using PhaseCraft.FilipRemez
using PhaseCraft.ConvexAutocorr
using PhaseCraft.SparseAndFWL
using PhaseCraft.PhaseEngine
using PhaseCraft.OracleBMOA

@testset "Convex Solvers, Filip Remez, Sparse/FWL & >128-bit BMOA Oracles" begin
    @testset "Filip (2016) Improved Remez (Types I-IV + Auto BigFloat(256) Promotion)" begin
        # Type-I Low-pass (odd N = 31)
        bands_lp = [RemezBand(0.0, 0.35 * π, 1.0, 1.0), RemezBand(0.50 * π, π, 0.0, 1.0)]
        r1 = design_filip_remez(31, bands_lp; symmetry=:even)
        @test r1.filter_type == :type1
        @test length(r1.taps_f64) == 31
        @test maximum(abs.(r1.taps_f64 .- reverse(r1.taps_f64))) < 1e-13
        @test r1.delta < 0.015
        @test r1.precision_bits == 53

        # Type-II Low-pass (even N = 32, structural zero at z = -1)
        r2 = design_filip_remez(32, bands_lp; symmetry=:even)
        @test r2.filter_type == :type2
        @test length(r2.taps_f64) == 32
        @test maximum(abs.(r2.taps_f64 .- reverse(r2.taps_f64))) < 1e-13
        # Feasibility check: a Type-II FIR has a forced zero at w = pi, so a highpass must be rejected
        @test_throws ArgumentError design_filip_remez(
            32,
            [RemezBand(0.0, 0.3 * π, 0.0, 1.0), RemezBand(0.5 * π, π, 1.0, 1.0)];
            symmetry=:even,
        )

        # Type-IV Hilbert transformer (even N = 20, odd symmetry)
        bands_hilb = [RemezBand(0.12 * π, 0.88 * π, 1.0, 1.0)]
        r4 = design_filip_remez(20, bands_hilb; symmetry=:odd)
        @test r4.filter_type == :type4
        @test maximum(abs.(r4.taps_f64 .+ reverse(r4.taps_f64))) < 1e-13

        # Automatic BigFloat(256) promotion when target_stopband_delta < 1e-8
        r_bf = design_filip_remez(21, bands_lp; symmetry=:even, target_stopband_delta=1e-10, max_iter=25)
        @test r_bf.precision_bits >= 256
        @test eltype(r_bf.taps) == BigFloat
        @test r_bf.delta < 0.05
    end

    @testset "Convex Autocorrelation (LP, SOCP, KYP-SDP D=r[0]/2, Float64 & BigFloat)" begin
        # Discretized LP + Olivier-Barnard PD Cholesky + Orchard-Willson + 256-bit Schur-Cohn
        mp_lp = design_convex_minphase_fir(15, 0.30 * π, 0.50 * π; formulation=:lp, passband_ripple_db=0.3, intersample_eps=1e-6, gamma_eps=1e-5)
        @test mp_lp.autocorr.min_spectrum_grid > 0.0
        @test mp_lp.schur_cohn.status == :strictly_minimum_phase
        @test mp_lp.factor.lifted_rel_residual < 1e-10
        @test mp_lp.factor.autocorr_rel_residual < 1e-4

        # Band edges between two points of the uniform grid: the ripple limit holds there too
        for design in (design_convex_autocorr_lp, design_convex_autocorr_kyp_sdp), wp in (0.10π, 0.203π)
            r = design(15, wp, wp + 0.2π; passband_ripple_db=0.3).r_lags
            db(w) = 10log10(r[1] + 2sum(r[k + 1] * cos(k * w) for k in 1:14))
            @test maximum(abs ∘ db, range(0.0, wp; length=2000)) < 0.302
        end

        # Narrow transition: the valleys between grid points must be positive too, not only the grid
        r = design_convex_autocorr_lp(65, 0.30π, 0.32π).r_lags
        @test minimum(w -> r[1] + 2sum(r[k + 1] * cos(k * w) for k in 1:64), range(0, π; length=40_001)) > 0.0

        # Exact KYP-SDP (D = r[0]/2)
        mp_sdp = design_convex_minphase_fir(11, 0.28 * π, 0.52 * π; formulation=:kyp_sdp, passband_ripple_db=0.3, intersample_eps=1e-6, gamma_eps=1e-5)
        @test mp_sdp.autocorr.formulation == :kyp_sdp
        @test mp_sdp.autocorr.min_spectrum_grid > 0.0
        @test mp_sdp.schur_cohn.status == :strictly_minimum_phase
        @test mp_sdp.factor.lifted_rel_residual < 1e-10
        @test mp_sdp.factor.autocorr_rel_residual < 1e-4

        # Designs whose factor once came out non-minimum-phase, with the residual at rounding level
        for (form, n, wp, ws) in ((:lp, 21, 0.10, 0.30), (:lp, 41, 0.20, 0.30), (:lp, 81, 0.20, 0.25), (:kyp_sdp, 15, 0.20, 0.50))
            d = design_convex_minphase_fir(n, wp * π, ws * π; formulation=form)
            @test d.schur_cohn.status == :strictly_minimum_phase
        end

        # BigFloat Clarabel convex autocorrelation LP
        ac_bf = setprecision(BigFloat, 128) do
            design_convex_autocorr_lp(7, 0.30 * π, 0.55 * π; passband_ripple_db=0.5, n_grid=48, intersample_eps=1e-6, precision=BigFloat)
        end
        @test eltype(ac_bf.r_lags) == BigFloat
        @test ac_bf.min_spectrum_grid > 0.0

        # SOCP arbitrary weighted fit
        omegas = collect(range(0.0, π; length=160))
        targ = Float64[w <= 0.35 * π ? 1.0 : (w >= 0.50 * π ? 0.0 : 0.5) for w in omegas]
        wts = Float64[(w <= 0.35 * π || w >= 0.50 * π) ? 1.0 : 0.05 for w in omegas]
        ac_socp = design_convex_autocorr_socp(13, omegas, targ, wts; intersample_eps=1e-7)
        @test ac_socp.formulation == :socp
        @test ac_socp.min_spectrum_grid > 0.0
    end

    @testset "Reweighted-L1 Sparse LP (Candès 2008; Baran 2010) & Kodek (1980) FWL MILP (HiGHS + Clarabel)" begin
        sp = design_sparse_fir_reweighted_l1_lp(25, 0.25 * π, 0.50 * π; delta_p=0.05, delta_s=0.03, reweight_iters=3)
        @test length(sp.taps) == 25
        @test sp.n_active < sp.n_taps
        @test sp.max_passband_err <= 0.06
        @test sp.max_stopband_err <= 0.04

        q15 = QFormatSpec(1, 15)
        fwl = design_fwl_fir_milp(13, 0.25 * π, 0.50 * π, q15; time_limit_sec=5.0)
        @test length(fwl.taps_q) == 13
        @test maximum(abs.(fwl.taps_q .- reverse(fwl.taps_q))) == 0.0
        @test fwl.realized_pb_err < 0.15
        @test fwl.realized_sb_err < 0.15
        @test fwl.solver_used in (:HiGHS, :Clarabel)
    end

    @testset ">128-Bit Quantized-Input Oracles, 5 BMOA Families, Direct BigFloat DFT & AllocCheck ignore_throw=false" begin
        bands_lp = [RemezBand(0.0, 0.30 * π, 1.0, 1.0), RemezBand(0.48 * π, π, 0.0, 1.0)]
        h_q = design_filip_remez(23, bands_lp; symmetry=:even).taps_f64

        bmoa = run_bmoa_audit(h_q; n_samples=96, bits=256)
        @test bmoa.oracle_bits == 256
        @test bmoa.zero_alloc_verified == true
        @test length(bmoa.families) == 5
        @test bmoa.worst_double64_rel_err < 1e-26
        @test all(isfinite(f.baseline_dev_l2) && isfinite(f.fma_ref_err_l2) for f in bmoa.families)

        # FFTL vs structurally independent butterfly-free direct BigFloat(256) DFT (GenericFFT/FFTW removed)
        par = verify_fftl_bigfloat_parity(h_q; bits=256)
        @test par.rel_err_fftl_bf_vs_direct_dft_bf < 1e-65
        @test par.rel_err_f64_vs_direct_dft_bf < 1e-14
        @test verify_genericfft_bigfloat_parity(h_q; bits=256).rel_err_fftl_bf_vs_genericfft_bf == par.rel_err_fftl_bf_vs_direct_dft_bf
    end
end
