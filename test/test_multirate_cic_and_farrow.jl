# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using LinearAlgebra
using PhaseCraft
using PhaseCraft.HalfBandAndCIC
using PhaseCraft.FarrowAndSplines

@testset "Multirate Half-Band, Hogenauer CIC + Compensation & Farrow/Spline ASRC" begin
    @testset "Vaidyanathan-Nguyen Half-Band FIR (Exact Zeros, 2K = (N+1)/2)" begin
        # N = 4K - 1 = 31 (K = 8 -> Type-II prototype length 2K = 16)
        hb = design_halfband_vaidyanathan_nguyen(31, 0.40 * π)
        @test hb.n_taps == 31
        @test length(hb.prototype_type2) == 16
        @test hb.taps[16] == 0.5
        # Every even-indexed tap (except center tap 16) must be identically 0.0
        for idx in 2:2:30
            if idx != 16
                @test hb.taps[idx] == 0.0
            end
        end
        @test hb.exact_zero_count == 14
        @test maximum(abs.(hb.taps .- reverse(hb.taps))) < 1e-14
        @test hb.stopband_atten_db > 50.0
        @test hb.passband_ripple_db < 0.05
        # Invalid length rejected
        @test_throws ArgumentError design_halfband_vaidyanathan_nguyen(33, 0.40 * π)
    end

    @testset "Hogenauer CIC Exact Width & Low-Rate Inverse-Sinc Compensation FIR" begin
        # Digital down-converter example: 5-stage CIC, R = 16, M = 1, 16-bit input -> W_cic = 16 + 5*4 = 36 bits
        cic = CICSpec(5, 16, 1, 16)
        @test cic_exact_width(cic) == 36
        # M = 2 -> W_cic = 16 + ceil(5 * log2(32)) = 41 bits
        @test cic_exact_width(CICSpec(5, 16, 2, 16)) == 41

        # Verify CIC droop is substantial without compensation, and flat after H_comp
        @test cic_magnitude_response(cic, 0.0) == 1.0
        @test 20.0 * log10(cic_magnitude_response(cic, 0.40 * π)) < -2.0

        comp = design_cic_compensation_fir(cic, 31, 0.40 * π, 0.65 * π; method=:remez)
        @test comp.cic_exact_width_bits == 36
        @test length(comp.taps) == 31
        @test maximum(abs.(comp.taps .- reverse(comp.taps))) < 1e-13
        @test comp.cascade_passband_ripple_db < 0.05
        @test comp.cascade_stopband_atten_db > 55.0

        # The cascade written as one FIR at the CIC input rate has the response of the two factors, for any R, M and N
        for (n, R, M) in ((5, 16, 1), (3, 5, 2), (1, 2, 1), (6, 64, 1)), taps in ([0.25, -0.5, 1.0, -0.5, 0.25], comp.taps)
            spec = CICSpec(n, R, M)
            h = cic_cascade_taps(spec, taps)
            @test length(h) == (length(taps) - 1) * R + 1 + n * (R * M - 1)
            @test sum(h) ≈ sum(taps)
            for w in (0.0, 0.3, 1.7, Float64(π))
                fir = abs(sum(taps[k] * cis(-w * (k - 1)) for k in eachindex(taps)))
                @test isapprox(abs(sum(h[k] * cis(-w / R * (k - 1)) for k in eachindex(h))), fir * cic_magnitude_response(spec, w); atol=1e-12)
            end
        end

        comp_qr = design_cic_compensation_fir(cic, 31, 0.40 * π, 0.65 * π; method=:wls_qr, irls_iters=3)
        @test comp_qr.cascade_passband_ripple_db < 0.15
        @test comp_qr.cascade_stopband_atten_db > 50.0
    end

    @testset "Vesma-Saramaki Modified & Transposed Farrow ASRC (< -140 dB Imaging)" begin
        # Hybrid polyphase (4x) + Modified Farrow: alpha = 0.22, N = 10, P = 5
        far = design_modified_farrow(10, 5, 0.22; n_images=4, pb_weight=1.0, sb_weight=1.0, n_phases_audit=128)
        @test far.n_taps == 10
        @test far.degree_P == 5
        @test length(far.subfilters) == 6
        @test !far.is_transposed

        # Verify exact Type-II (even p) & Type-IV (odd p) midpoint symmetry
        for p in 0:5
            cp = far.subfilters[p + 1]
            if iseven(p)
                @test maximum(abs.(cp .- reverse(cp))) == 0.0
            else
                @test maximum(abs.(cp .+ reverse(cp))) == 0.0
            end
        end

        # Must achieve < -140 dB worst-case imaging & < 0.001 dB passband ripple across 128 phases!
        @test far.worst_case_imaging_db < -140.0
        @test far.passband_ripple_db < 0.001
        @test far.max_phase_err_rad < 1e-6

        # Unbounded, the LP returned |c_5| = 11.2 (Julia 1.11) or 19.1 (1.12, overflowing the recipe's Q5.23)
        @test maximum(maximum(abs, cp) for cp in far.subfilters) < 8.0

        # Transposed Farrow for arbitrary decimation
        tfar = design_transposed_farrow(8, 4, 0.20; n_images=3, n_phases_audit=64)
        @test tfar.is_transposed == true
        @test tfar.worst_case_imaging_db < -100.0
    end

    @testset "Unser Causal/Anti-Causal IIR Prefiltered B-Splines (n=3, 5) & O-MOMS" begin
        M = 64
        x = Float64[sin(2π * 0.07 * (k - 1)) + 0.3 * cos(2π * 0.19 * (k - 1)) for k in 1:M]

        # Exact knot interpolation s(k) == x[k] for cubic B-spline
        c3 = bspline_prefilter(x; degree=3)
        err3 = maximum(abs(bspline_eval(c3, Float64(k - 1); degree=3) - x[k]) for k in 1:M)
        @test err3 < 1e-13

        # Exact knot interpolation for quintic B-spline
        c5 = bspline_prefilter(x; degree=5)
        err5 = maximum(abs(bspline_eval(c5, Float64(k - 1); degree=5) - x[k]) for k in 1:M)
        @test err5 < 1e-12

        # Exact knot interpolation for cubic O-MOMS
        cm = omoms3_prefilter(x)
        errm = maximum(abs(omoms3_eval(cm, Float64(k - 1)) - x[k]) for k in 1:M)
        @test errm < 1e-13

        # Verify midpoint sinusoidal accuracy
        t_mid = 20.37
        truth = sin(2π * 0.07 * t_mid) + 0.3 * cos(2π * 0.19 * t_mid)
        @test abs(bspline_eval(c5, t_mid; degree=5) - truth) < 1e-3
        @test abs(omoms3_eval(cm, t_mid) - truth) < 5e-3
    end
end
