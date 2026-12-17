# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using Random
using PhaseCraft
using PhaseCraft.ContinuousBounds
using PhaseCraft.FilipRemez: RemezBand, design_filip_remez
using PhaseCraft.PhaseEngine: factor_minimum_phase_pei_lin
using PhaseCraft.SpectralFFTL: SpectralWorkspace, eval_freq_response!

@inline function _exact_fir_eval(h::Vector{Float64}, w::Float64)::ComplexF64
    return sum(h[n] * cis(-w * Float64(n - 1)) for n in eachindex(h))
end

@testset "Continuous-Frequency Analytic FIR Bounds (Peano/Lipschitz + IEEE-754 + NBR 5891)" begin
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
        @test b.continuous_upper_mag >= true_max
        @test b.continuous_lower_mag <= true_min
        @test b.margin_2nd_order < b.margin_1st_order # O(dw^2) strictly tighter than O(dw)
        if is_sb
            # Adaptive n_fft=0 auto-sizing must certify 60 dB without manual FFT tuning
            cert_auto = certify_fir_stopband_continuous(h_lp, w_lo, w_hi, 60.0)
            @test cert_auto.passed
            @test cert_auto.bound.continuous_stopband_atten_db > 60.0
        else
            @test b.continuous_passband_ripple_db < 0.15
        end
    end

    # 2. Deep stopband (> 90 dB) adaptive n_fft=0 certification (prevents L_2 = Theta(N^2) stall)
    rem_deep = design_filip_remez(101, [
        RemezBand(0.0, 0.18 * π, 1.0, 1.0),
        RemezBand(0.35 * π, Float64(π), 0.0, 10.0),
    ])
    cert_deep = certify_fir_stopband_continuous(rem_deep.taps_f64, 0.35 * π, Float64(π), 90.0)
    @test cert_deep.passed
    @test cert_deep.bound.continuous_stopband_atten_db >= 90.0
    @test cert_deep.bound.n_fft >= 16384

    # 3. Adversarial inter-bin peak & notch placed strictly halfway between two FFT bins
    N_adv = 63
    M_coarse = 256 # exact next_pow2(4 * N_adv)
    dw_c = 2.0 * Float64(π) / Float64(M_coarse)
    k_mid = 47
    w_mid = (Float64(k_mid) + 0.5) * dw_c
    mid_idx = (N_adv - 1) >> 1
    h_peak = Float64[(2.0 / N_adv) * cos(w_mid * Float64((n - 1) - mid_idx)) for n in 1:N_adv]
    true_peak_mid = abs(_exact_fir_eval(h_peak, w_mid))
    b_peak = bound_fir_band_continuous(h_peak, (k_mid - 2) * dw_c, (k_mid + 3) * dw_c; n_fft=M_coarse)
    # Discrete grid strictly misses the off-grid peak; continuous envelope strictly encloses it
    @test b_peak.grid_max_mag < true_peak_mid
    @test b_peak.continuous_upper_mag >= true_peak_mid

    h_notch = Float64[((n - 1) == mid_idx ? 1.0 : 0.0) - h_peak[n] for n in 1:N_adv]
    true_min_mid = abs(_exact_fir_eval(h_notch, w_mid))
    b_notch = bound_fir_band_continuous(h_notch, (k_mid - 2) * dw_c, (k_mid + 3) * dw_c; n_fft=M_coarse)
    @test b_notch.grid_min_mag > true_min_mid
    @test b_notch.continuous_lower_mag <= true_min_mid

    # 4. Asymmetric non-linear-phase FIR (random decaying impulse) — verifies phase-centering c1/c2
    rng = MersenneTwister(20261217)
    h_asym = Float64[randn(rng) * exp(-0.07 * (n - 1)) for n in 1:47]
    H_asym = eval_freq_response!(Vector{ComplexF64}(undef, ws_dense.n_rfft), ws_dense, h_asym)
    b_asym = bound_fir_band_continuous(h_asym, 0.12 * π, 0.88 * π; n_fft=2048)
    idx_a = findall(w -> 0.12 * π <= w <= 0.88 * π, w_dense)
    @test b_asym.continuous_upper_mag >= maximum(abs(H_asym[k]) for k in idx_a)
    @test b_asym.continuous_lower_mag <= minimum(abs(H_asym[k]) for k in idx_a)

    # 5. Minimum-phase FIR & Hz-domain wrapper
    h_mp = factor_minimum_phase_pei_lin(h_lp).taps
    H_mp = eval_freq_response!(Vector{ComplexF64}(undef, ws_dense.n_rfft), ws_dense, h_mp)
    b_hz = bound_fir_band_continuous_hz(h_mp, 8_400.0, 24_000.0, 48_000.0; n_fft=4096)
    idx_m = findall(w -> 2π * 8_400.0 / 48_000.0 <= w <= Float64(π), w_dense)
    @test b_hz.continuous_upper_mag >= maximum(abs(H_mp[k]) for k in idx_m)
    @test b_hz.continuous_lower_mag <= minimum(abs(H_mp[k]) for k in idx_m)

    # 6. Higham (2002) conservative upward inflation on L1/L2 constants
    lc = fir_lipschitz_constants(h_lp)
    raw_l1_norm = sum(abs, h_lp)
    raw_l1_d = sum(abs((i - 1) - lc.c1) * abs(h_lp[i]) for i in eachindex(h_lp))
    raw_l2_d = sum(((i - 1) - lc.c2)^2 * abs(h_lp[i]) for i in eachindex(h_lp))
    @test lc.l1_norm > raw_l1_norm
    @test lc.l1_deriv > raw_l1_d
    @test lc.l2_second_deriv > raw_l2_d

    # 7. Metrological reporting: ABNT NBR 5891:2014 (nominal) + Rump (2010) outward decimal rounding
    s_pb = summarize_continuous_bound(bound_fir_band_continuous(h_lp, 0.0, 0.20 * π; n_fft=4096); digits=3)
    b_pb = bound_fir_band_continuous(h_lp, 0.0, 0.20 * π; n_fft=4096)
    @test s_pb.continuous_upper_db >= b_pb.continuous_upper_db
    @test s_pb.continuous_lower_db <= b_pb.continuous_lower_db
    @test s_pb.continuous_stopband_atten_db <= b_pb.continuous_stopband_atten_db
    @test s_pb.continuous_passband_ripple_db >= b_pb.continuous_passband_ripple_db
    @test s_pb.margin_1st_order >= b_pb.margin_1st_order
    @test s_pb.margin_2nd_order >= b_pb.margin_2nd_order

    # Exact ABNT NBR 5891:2014 half-to-even tie-breaking on nominal fields
    b_tie = ContinuousBandBound(
        0.0, 1.0, 4096, 0.00125, 0.0, 0.0, 0.0, 0.0,
        0.12345, 0.12355, 0.00011, 0.00001, 1.0, 0.9,
        0.00011, -0.91514, 60.12349, 0.04511,
    )
    s_tie = summarize_continuous_bound(b_tie; digits=4)
    @test s_tie.grid_max_mag == 0.1234 # half-to-even: 4 is even
    @test s_tie.grid_min_mag == 0.1236 # half-to-even: 6 is even
    @test s_tie.dw_rad == 0.0012       # half-to-even: 2 is even
    @test s_tie.continuous_stopband_atten_db == 60.1234 # RoundDown preserves soundness
    @test s_tie.continuous_passband_ripple_db == 0.0452 # RoundUp preserves soundness

    # 8. Exact-zero impulse, ultra-narrow band, single-point band & invalid inputs fail closed
    b_zero = bound_fir_band_continuous(zeros(Float64, 15), 0.0, Float64(π))
    @test b_zero.continuous_upper_mag == 0.0 && b_zero.continuous_lower_mag == 0.0
    b_pt = bound_fir_band_continuous(h_lp, 0.1 * π, 0.1 * π; n_fft=512)
    @test b_pt.continuous_upper_mag >= b_pt.continuous_lower_mag
    b_tiny = bound_fir_band_continuous(h_lp, 0.25, nextfloat(0.25); n_fft=512)
    @test b_tiny.continuous_upper_mag >= b_tiny.continuous_lower_mag
    @test_throws ArgumentError bound_fir_band_continuous(Float64[], 0.0, 1.0)
    @test_throws ArgumentError bound_fir_band_continuous(Float64[1.0, NaN], 0.0, 1.0)
    @test_throws ArgumentError bound_fir_band_continuous(Float64[1.0, 0.5], 2.0, 1.0)
    @test_throws ArgumentError summarize_continuous_bound(b_zero; digits=-1)
end
