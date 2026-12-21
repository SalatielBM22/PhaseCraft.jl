# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using PhaseCraft
using PhaseCraft.OracleBMOA

@testset "BMOA <B, M, O> Attribution Contract (Jiang et al., 2026) & FFTL Parity" begin
    @testset "4-State Outcome, Conservative Mechanism, Reproducibility & Exceptional Values" begin
        y_a = Float64[1.0, 2.0, 3.0]
        y_b = Float64[1.0, nextfloat(2.0), 3.0]

        # 1. Exact bit-identical pair => :no_deviation and :neutral (NEVER :improvement!)
        a_neut = classify_bmoa_attribution(y_a, copy(y_a), copy(y_a), copy(y_a), 0.0, 1e-16, 1e-16)
        @test a_neut.baseline === :strict_ieee754_non_contracted
        @test a_neut.mechanism === :no_deviation
        @test a_neut.outcome === :neutral
        @test a_neut.fma_improved_accuracy == false
        @test a_neut.exceptional_mismatch == false
        @test a_neut.reproducible == true

        # 2. Controlled deviation with E_c < E_s => :fma_contraction & :improvement
        a_imp = classify_bmoa_attribution(y_a, y_b, copy(y_a), copy(y_b), 1e-16, 2e-16, 1e-16)
        @test a_imp.mechanism === :fma_contraction
        @test a_imp.outcome === :improvement
        @test a_imp.fma_improved_accuracy == true
        @test a_imp.exceptional_mismatch == false
        @test a_imp.reproducible == true

        # 3. Controlled deviation with E_c > E_s => :fma_contraction & :degradation
        a_deg = classify_bmoa_attribution(y_a, y_b, copy(y_a), copy(y_b), 1e-16, 1e-16, 3e-16)
        @test a_deg.mechanism === :fma_contraction
        @test a_deg.outcome === :degradation
        @test a_deg.fma_improved_accuracy == false

        # 4. Controlled deviation with equal errors E_c == E_s => :fma_contraction & :neutral
        a_eq = classify_bmoa_attribution(y_a, y_b, copy(y_a), copy(y_b), 1e-16, 2e-16, 2e-16)
        @test a_eq.mechanism === :fma_contraction
        @test a_eq.outcome === :neutral
        @test a_eq.fma_improved_accuracy == false

        # 5. Non-finite NaN / Inf => :unknown & exceptional_mismatch
        a_nan = classify_bmoa_attribution(Float64[1.0, 2.0], Float64[1.0, NaN], Float64[1.0, 2.0], Float64[1.0, NaN], NaN, 1e-16, NaN)
        @test a_nan.outcome === :unknown
        @test a_nan.fma_improved_accuracy == false
        @test a_nan.exceptional_mismatch == true

        a_inf = classify_bmoa_attribution(Float64[1.0, Inf], Float64[1.0, -Inf], Float64[1.0, Inf], Float64[1.0, -Inf], NaN, Inf, Inf)
        @test a_inf.outcome === :unknown
        @test a_inf.exceptional_mismatch == true

        # 6. Signed-zero (-0.0 vs +0.0) discrepancy => bitwise deviation + exceptional_mismatch
        a_sz = classify_bmoa_attribution(Float64[0.0, 1.0], Float64[-0.0, 1.0], Float64[0.0, 1.0], Float64[-0.0, 1.0], 0.0, 0.0, 0.0)
        @test a_sz.mechanism === :fma_contraction
        @test a_sz.outcome === :neutral
        @test a_sz.exceptional_mismatch == true
        @test a_sz.fma_improved_accuracy == false

        # 7. Non-reproducible second execution => reproducible == false
        a_nr = classify_bmoa_attribution(y_a, y_b, Float64[1.0, nextfloat(2.0), 3.0], copy(y_b), 1e-16, 2e-16, 1e-16)
        @test a_nr.reproducible == false
    end

    @testset "End-to-End run_bmoa_audit & Exact-Zero-Deviation Power-of-Two Impulse" begin
        # Single power-of-two tap h = [0.5]: zero accumulation => direct and FMA are bit-identical
        b_exact = run_bmoa_audit(Float64[0.5]; n_samples=32, bits=256)
        @test all(r.baseline === :strict_ieee754_non_contracted for r in b_exact.families)
        @test all(r.mechanism === :no_deviation for r in b_exact.families)
        @test all(r.outcome === :neutral for r in b_exact.families)
        @test all(r.fma_improved_accuracy == false for r in b_exact.families)
        @test all(r.exceptional_mismatch == false for r in b_exact.families)
        @test all(r.reproducible == true for r in b_exact.families)

        # Non-trivial filter exercises FMA contraction and validates all invariants
        h_nt = Float64[0.125, -0.371, 0.6180339887498949, -0.371, 0.125]
        b_nt = run_bmoa_audit(h_nt; n_samples=64, bits=256)
        @test b_nt.zero_alloc_verified
        @test all(r.reproducible for r in b_nt.families)
        @test all(r.exceptional_mismatch == false for r in b_nt.families)
        @test all(r.outcome in (:improvement, :degradation, :neutral) for r in b_nt.families)
        @test all(r.fma_improved_accuracy == (r.outcome === :improvement) for r in b_nt.families)
        @test any(r.mechanism === :fma_contraction for r in b_nt.families)
    end

    @testset "FFTL BigFloat Parity vs Independent Direct DFT & Knopp (2026) Error Floor" begin
        h = Float64[sin(0.37 * k) / (1.0 + 0.1 * k) for k in 1:29]
        par = verify_fftl_bigfloat_parity(h; bits=256)
        @test par.rel_err_fftl_bf_vs_direct_dft_bf < 1e-65
        # Knopp (2026, arXiv:2612.00427v1) reports <= 7.3 * eps for Float64 FFTL; assert safely above 7.3*eps
        @test par.rel_err_f64_vs_direct_dft_bf < 1e-14
        @test 7.3 * eps(Float64) < 1e-14

        # F15 regression: Muller et al. (2018, Def. 2.5) ulp(0) = 2^-1074 and exact BigFloat exponent boundary
        setprecision(BigFloat, 256) do
            @test fractional_ulp_error(0.0, BigFloat(0)) == 0.0
            @test fractional_ulp_error(Float64(ldexp(1.0, -1074)), BigFloat(0)) == 1.0
            ref_below_one = BigFloat(1) - ldexp(BigFloat(1), -256)
            # Float64(ref_below_one) rounds up to 1.0 (exponent 0, ulp 2^-52), true BigFloat exponent is -1 (ulp 2^-53)
            @test isapprox(fractional_ulp_error(1.0, ref_below_one), 2.0^(-203); rtol=1e-12)
        end
    end
end
