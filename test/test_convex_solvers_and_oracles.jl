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

    @testset "Remez exchange on hard specifications" begin
        F = PhaseCraft.FilipRemez
        lp(n, wp, ws) = (2n + 1, [RemezBand(0.0, wp * π, 1.0, 1.0), RemezBand(ws * π, π, 0.0, 1.0)])
        bs(n) = (2n + 1, [RemezBand(0.0, 0.2π, 1.0, 1.0), RemezBand(0.3π, 0.5π, 0.0, 1.0), RemezBand(0.6π, π, 1.0, 1.0)])
        hp(N) = (N, [RemezBand(0.0, 2π * 25 / 48_000, 0.0, 1.0), RemezBand(2π * 45 / 48_000, π, 1.0, 1.0)])
        # Filip (2016), Example 2.8 has a stopband "centered at π" and gives no width: [π - 1e-6, π] stands for the single point
        comb = (1041, [RemezBand(0.0, 0.99π, 1.0, 1.0), RemezBand(π - 1e-6, π, 0.0, 1.0)])
        response(h, w) = (n = (length(h) - 1) ÷ 2; h[n + 1] + 2sum(h[n + 1 - k] * cos(k * w) for k in 1:n))

        # Alternation theorem, checked on the delivered taps: n + 2 alternating errors of size delta, and none larger in the bands
        function check_minimax(r, bands)
            err(w) = (b = argmin(b -> max(b.w_lo - w, w - b.w_hi), bands); b.weight(w) * (b.desired(w) - response(r.taps_f64, w)))
            at_ref = err.(r.extrema_omega)
            @test length(at_ref) == (length(r.taps_f64) - 1) ÷ 2 + 2
            @test all(<(0), at_ref[1:(end - 1)] .* at_ref[2:end])
            @test all(e -> isapprox(abs(e), r.delta; rtol=1e-4), at_ref)
            @test maximum(abs(err(w)) for b in bands for w in range(b.w_lo, b.w_hi; length=1500)) <= r.delta * (1 + 1e-4)
        end

        @testset "$name" for (name, (n_taps, bands), bits) in (
            ("hpf_narrow_257", hp(257), 53),
            ("Filip (2016) Example 2.6, n = 50", lp(50, 0.4, 0.5), 53), ("Filip (2016) Example 2.6, n = 80", lp(80, 0.4, 0.5), 128),
            ("Filip (2016) Example 2.6, n = 100", lp(100, 0.4, 0.5), 128), ("Filip (2016) Example 2.7, n = 80", bs(80), 128),
            ("Filip (2016) Example 2.7, n = 100", bs(100), 128), ("Filip (2016) Example 2.8, n = 520", comb, 128),
        )
            r = design_filip_remez(n_taps, bands)
            @test r.precision_bits == bits
            @test r.leveling_gap <= 1e-6 # The same limit for every precision
            @test !r.used_single_exchange
            check_minimax(r, bands)
            # The exchange itself is level in Float64: the 128-bit cases only recover the taps again
            ftype, L = F._classify_type(n_taps, :even)
            r64 = F._solve_filip_core(n_taps, bands, ftype, L, Float64; w_start=F._start_reference(bands, ftype, L))
            @test r64.max_error / r64.delta - 1 <= 1e-6 && r64.iterations == r.iterations <= 20
            name == "Filip (2016) Example 2.8, n = 520" && @test isapprox(r.delta, 1.6067e-7; rtol=2e-4) # Value printed in the article
        end

        @testset "Interpolation on all L + 2 nodes" begin
            # Without the node at ω = π this exchange does not converge, even though the condition number of rho is 1
            r = F._solve_filip_core(hp(257)..., :type1, 128, Float64)
            @test r.leveling_gap <= 1e-9 && !r.used_single_exchange
            # Same reference, taps in Float64 and in 256 bits
            r = design_filip_remez(hp(1025)...)
            r256 = setprecision(() -> F._solve_filip_core(hp(1025)..., :type1, 512, BigFloat; level=r), BigFloat, 256)
            @test r.precision_bits == 53 && maximum(abs, r.taps_f64 - r256.taps_f64) < 2e-10
        end

        @testset "A long candidate list keeps its largest peak" begin
            peaks = [2.0, 3.0, 9.0, 1.0, 3.0, 2.0] # The largest one is next to the smallest
            err(w) = peaks[clamp(floor(Int, 6w / π) + 1, 1, 6)] * sin(6w)
            alt_w, alt_e, _, _ = F._scan_extrema_omega(err, [(0.0, Float64(π), RemezBand(0.0, π, 0.0, 1.0))], collect(range(0.3, 2.8; length=4)), 1.0, 1e-13)
            @test length(alt_w) == 4 && maximum(abs, alt_e) ≈ 9.0
            @test all(<(0), alt_e[1:3] .* alt_e[2:4])
        end

        @testset "The rounding floor does not relax the escalation limit" begin
            # The Float64 exchange stops at its floor 64 u C_n with a gap near 1e-4: BigFloat has to finish it
            bands = [RemezBand(0.0, 0.26π, 1.0, 1.0), RemezBand(0.37π, π, 0.0, 1.0)]
            r = design_filip_remez(249, bands)
            @test r.precision_bits >= 128 && r.leveling_gap <= 1e-6
        end

        @testset "Uniform nodes are the second attempt" begin
            bands = [RemezBand(0.0, 0.96π, 0.0, 100.0), RemezBand(0.98π, π, 1.0, 1.0)]
            r64 = F._solve_filip_core(79, bands, :type1, 39, Float64; w_start=F._start_reference(bands, :type1, 39))
            @test r64.leveling_gap > 1e-2 # The default start does not converge here
            r = design_filip_remez(79, bands)
            @test r.precision_bits == 53 && r.leveling_gap <= 1e-6
            check_minimax(r, bands)
        end

        @testset "Start reference: distinct nodes inside the bands" begin
            narrow = [RemezBand(0.0, 3e-9, 1.0, 1.0), RemezBand(π - 3e-9, π, 0.0, 1.0)]
            for (n_taps, bands) in (lp(4, 0.3, 0.6), bs(100), hp(1025), comb, (15, narrow)), ftype in (:type1, :type2, :type3, :type4)
                ftype != :type1 && (bands === comb[2] || bands === narrow) && continue # Their structural zeros leave no band there
                L = (n_taps - 1) ÷ 2
                w = F._start_reference(bands, ftype, L)
                @test length(w) == L + 2 && all(>(1e-13), diff(w))
                @test all(x -> any(b -> b.w_lo - 1e-9 <= x <= b.w_hi + 1e-9, bands), w)
            end
            # Repeated nodes used to level at a wrong filter with delta = 7
            h = design_filip_remez(15, narrow).taps_f64
            @test abs(response(h, 0.0) - 1) < 1e-9 && abs(response(h, Float64(π))) < 1e-9
        end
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
