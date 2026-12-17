# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using Random
using PhaseCraft
using PhaseCraft.ContinuousBounds
using PhaseCraft.FilipRemez: RemezBand, design_filip_remez
using PhaseCraft.PhaseEngine: factor_minimum_phase_pei_lin
using PhaseCraft.SpectralFFTL: SpectralWorkspace, eval_freq_response!

@testset "Continuous-Frequency Analytic FIR Bounds (Lipschitz & 2nd-Order Green)" begin
    # 1. Deep-stopband Type-I linear-phase Remez LPF
    bands = [
        RemezBand(0.0, 0.20 * π, 1.0, 1.0),
        RemezBand(0.35 * π, Float64(π), 0.0, 10.0),
    ]
    rem = design_filip_remez(63, bands)
    h_lp = rem.taps_f64

    # Check both passband and stopband at coarse n_fft=2048 against 65536-pt ultra-dense truth
    ws_dense = SpectralWorkspace(65536)
    H_dense = eval_freq_response!(Vector{ComplexF64}(undef, ws_dense.n_rfft), ws_dense, h_lp)
    w_dense = Float64[(k - 1) * 2π / 65536 for k in 1:(ws_dense.n_rfft)]

    for (w_lo, w_hi, is_sb) in ((0.0, 0.20 * π, false), (0.35 * π, Float64(π), true))
        b = bound_fir_band_continuous(h_lp, w_lo, w_hi; n_fft=2048)
        idx = findall(w -> w_lo <= w <= w_hi, w_dense)
        true_max = maximum(abs(H_dense[k]) for k in idx)
        true_min = minimum(abs(H_dense[k]) for k in idx)
        @test b.continuous_upper_mag >= true_max - 1e-15
        @test b.continuous_lower_mag <= true_min + 1e-15
        @test b.margin_2nd_order < b.margin_1st_order # O(dw^2) strictly tighter than O(dw)
        if is_sb
            cert = certify_fir_stopband_continuous(h_lp, w_lo, w_hi, 60.0; n_fft=16384)
            @test cert.passed
            @test cert.bound.continuous_stopband_atten_db > 60.0
        else
            @test b.continuous_passband_ripple_db < 0.15
        end
    end

    # 2. Asymmetric non-linear-phase FIR (random decaying impulse) — verifies phase-centering c1/c2
    rng = MersenneTwister(20261217)
    h_asym = Float64[randn(rng) * exp(-0.07 * (n - 1)) for n in 1:47]
    H_asym = eval_freq_response!(Vector{ComplexF64}(undef, ws_dense.n_rfft), ws_dense, h_asym)
    b_asym = bound_fir_band_continuous(h_asym, 0.12 * π, 0.88 * π; n_fft=2048)
    idx_a = findall(w -> 0.12 * π <= w <= 0.88 * π, w_dense)
    @test b_asym.continuous_upper_mag >= maximum(abs(H_asym[k]) for k in idx_a) - 1e-15
    @test b_asym.continuous_lower_mag <= minimum(abs(H_asym[k]) for k in idx_a) + 1e-15

    # 3. Minimum-phase FIR & Hz-domain wrapper
    h_mp = factor_minimum_phase_pei_lin(h_lp).taps
    H_mp = eval_freq_response!(Vector{ComplexF64}(undef, ws_dense.n_rfft), ws_dense, h_mp)
    b_hz = bound_fir_band_continuous_hz(h_mp, 8_400.0, 24_000.0, 48_000.0; n_fft=4096)
    idx_m = findall(w -> 2π * 8_400.0 / 48_000.0 <= w <= Float64(π), w_dense)
    @test b_hz.continuous_upper_mag >= maximum(abs(H_mp[k]) for k in idx_m) - 1e-15
    @test b_hz.continuous_lower_mag <= minimum(abs(H_mp[k]) for k in idx_m) + 1e-15

    # 4. Exact-zero impulse & single-point band edge cases + invalid inputs fail closed
    b_zero = bound_fir_band_continuous(zeros(Float64, 15), 0.0, Float64(π))
    @test b_zero.continuous_upper_mag == 0.0 && b_zero.continuous_lower_mag == 0.0
    b_pt = bound_fir_band_continuous(h_lp, 0.1 * π, 0.1 * π; n_fft=512)
    @test b_pt.continuous_upper_mag >= b_pt.continuous_lower_mag
    @test_throws ArgumentError bound_fir_band_continuous(Float64[], 0.0, 1.0)
    @test_throws ArgumentError bound_fir_band_continuous(Float64[1.0, NaN], 0.0, 1.0)
    @test_throws ArgumentError bound_fir_band_continuous(Float64[1.0, 0.5], 2.0, 1.0)
end
