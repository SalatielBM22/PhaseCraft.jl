# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using LinearAlgebra
using PhaseCraft
using PhaseCraft.FarrowAndSplines
using PhaseCraft.FractionalDelayIIR
using PhaseCraft.LagrangeAndSincInterp
using PhaseCraft.QuinticOMOMS
using PhaseCraft.SpectralFFTL

function _measure_tone_sfdr_db(y::Vector{Float64}, f_tone_hz::Float64, fs_hz::Float64)
    n = length(y)
    # 7-term Albrecht window for >160 dB sidelobe suppression in spectral purity measurement
    w = PhaseCraft.WindowCatalog.build_window(:albrecht_7, n)
    yw = y .* w
    n_fft = next_pow2(max(n, 4096))
    buf = zeros(Float64, n_fft)
    buf[1:n] .= yw
    ws = SpectralWorkspace(n_fft)
    H = eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, buf)
    mags = abs.(H)
    k_fund = round(Int, f_tone_hz * n_fft / fs_hz) + 1
    guard = 12 # exclude mainlobe of Albrecht-7
    lo = max(1, k_fund - guard)
    hi = min(length(mags), k_fund + guard)
    fund_pk = maximum(@view mags[lo:hi])
    spur_pk = 0.0
    for k in 1:length(mags)
        (lo <= k <= hi) && continue
        mags[k] > spur_pk && (spur_pk = mags[k])
    end
    return 20.0 * log10(fund_pk / max(spur_pk, 1e-18))
end

@testset "Fractional-Delay IIR, Lagrange, Rational Polyphase Sinc & O-MOMS5" begin
    @testset "Thiran All-Pass (N=1..8, D=N+0.35, |H|=1, Schur-Cohn & Stability Guard)" begin
        prev_pd_err = Inf
        for N in 1:8
            D = N + 0.35
            res = design_thiran_allpass(N, D; wp_rad=0.5π)
            @test res.order == N
            @test res.schur_cohn.status == :strictly_minimum_phase
            @test res.schur_cohn.max_reflection_coeff < 1.0
            @test res.max_mag_dev < 1e-13
            @test !res.optimal_range_warning
            @test res.max_phase_delay_err < prev_pd_err
            prev_pd_err = res.max_phase_delay_err
            if N >= 3
                @test res.max_phase_delay_err < 0.05
            end
            # Exact unit-modulus verification at arbitrary frequencies
            ev = eval_allpass_fd_response(res.a, range(0.0, Float64(π); length=257))
            @test maximum(abs(abs(z) - 1.0) for z in ev.H) < 1e-13
            # Time-domain sinusoidal delay check (steady state)
            f0 = 0.04 # cycles/sample
            x = Float64[sin(2π * f0 * (n - 1)) for n in 1:256]
            y = apply_allpass_fd(x, res)
            ref = Float64[sin(2π * f0 * ((n - 1) - D)) for n in 1:256]
            @test maximum(abs.(y[100:end] .- ref[100:end])) < (N == 1 ? 5e-3 : 1e-4)
        end
        # Exact integer delay D = N yields trivial pure delay z^{-N}
        z3 = design_thiran_allpass(3, 3.0)
        @test z3.a == [1.0, 0.0, 0.0, 0.0]
        @test z3.max_phase_delay_err < 1e-14

        # Fail-closed rejection at and below Thiran stability boundary D <= N - 1
        @test_throws ArgumentError design_thiran_allpass(3, 2.0)
        @test_throws ArgumentError design_thiran_allpass(3, 1.5)
        @test_throws ArgumentError design_thiran_allpass(1, 0.0)
    end

    @testset "WLS All-Pass FD (Householder QR, Schur-Cohn & Wideband Superiority vs Thiran)" begin
        wp = 0.75π
        for (N, D) in ((2, 2.35), (4, 4.35), (6, 6.35))
            th = design_thiran_allpass(N, D; wp_rad=wp)
            wls = design_wls_allpass_fd(N, D, wp; n_grid=256, max_iter=20)
            @test wls.schur_cohn.status == :strictly_minimum_phase
            @test wls.max_mag_dev < 1e-13
            @test wls.converged
            @test wls.max_phase_delay_err < th.max_phase_delay_err
        end
        # Cascade alignment helper check: exact analytical phase parity + Thiran DC-flat delay check
        s1 = design_thiran_allpass(2, 2.25)
        s2 = design_wls_allpass_fd(2, 2.40, 0.65π)
        w0 = 2π * 0.03
        x = Float64[sin(w0 * (n - 1)) for n in 1:256]
        yc, meta = cascade_allpass_fd(x, [s1, s2])
        @test isapprox(meta.total_delay, 4.65; atol=1e-14)
        @test meta.max_mag_dev < 1e-13
        H_exp = eval_allpass_fd_response(s1.a, [w0]).H[1] * eval_allpass_fd_response(s2.a, [w0]).H[1]
        ref_exact = Float64[sin(w0 * (n - 1) + angle(H_exp)) for n in 1:256]
        @test maximum(abs.(yc[120:end] .- ref_exact[120:end])) < 1e-12
        # Two maximally flat Thiran stages achieve tight time-domain delay accuracy at 0.06π
        yt, metat = cascade_allpass_fd(x, [s1, design_thiran_allpass(2, 2.40)])
        @test isapprox(metat.total_delay, 4.65; atol=1e-14)
        ref_d = Float64[sin(w0 * ((n - 1) - 4.65)) for n in 1:256]
        @test maximum(abs.(yt[120:end] .- ref_d[120:end])) < 1e-3
    end

    @testset "Lagrange FD & Analytical Farrow (P=1..5) vs Modified Farrow" begin
        for P in 1:5
            # Exact integer delay Kronecker delta
            for k in 0:P
                lk = design_lagrange_fd(P, Float64(k))
                expected = zeros(Float64, P + 1)
                expected[k + 1] = 1.0
                @test maximum(abs.(lk.taps_f64 .- expected)) < 1e-14
                @test lk.taps_sum_err < 1e-14
            end

            # Analytical Lagrange Farrow matches design_lagrange_fd exactly across μ̃ ∈ [-0.5, 0.5]
            lf = design_lagrange_farrow(P; alpha=0.22, n_images=4, n_phases_audit=64)
            @test lf.n_taps == P + 1
            @test lf.is_even_length == isodd(P)
            mid = 0.5 * Float64(P)
            for mu_t in (-0.5, -0.31, -0.05, 0.0, 0.17, 0.42, 0.5)
                h_farrow = eval_modified_farrow_taps(lf.subfilters, mu_t)
                h_direct = design_lagrange_fd(P, mid + mu_t).taps_f64
                @test maximum(abs.(h_farrow .- h_direct)) < 1e-13
            end
        end

        # Imaging contrast: minimax Modified Farrow beats Lagrange Farrow P=5 by > 50 dB
        lf5 = design_lagrange_farrow(5; alpha=0.22, n_images=4, n_phases_audit=64)
        mf5 = design_modified_farrow(10, 5, 0.22; n_images=4, n_phases_audit=64)
        @test mf5.worst_case_imaging_db < lf5.worst_case_imaging_db - 50.0
    end

    @testset "Rational L/M Polyphase Windowed-Sinc (160/147 & 147/160, 997 Hz SFDR > 110 dB)" begin
        # 44.1 -> 48 kHz (L/M = 48_000/44_100, reduced to 160/147)
        up = design_rational_polyphase_sinc(48_000, 44_100; window=:kaiser, target_stopband_db=120.0, transition_ratio=0.1, fs_in_hz=44_100.0)
        @test up.spec.L == 160 && up.spec.M == 147
        @test up.max_phase_dc_err < 1e-14
        @test up.stopband_atten_db >= 110.0

        n_up = 8192
        x_up = Float64[0.5 * sin(2π * 997.0 * (n - 1) / 44_100.0) for n in 1:n_up]
        y_up = resample_rational_polyphase(x_up, up)
        skip_up = ceil(Int, up.group_delay_out_samples) + 32
        tail_up = skip_up + 32
        sfdr_up = _measure_tone_sfdr_db(y_up[skip_up:(end - tail_up)], 997.0, 48_000.0)
        @test sfdr_up > 110.0

        # 48 -> 44.1 kHz (L/M = 44_100/48_000, reduced to 147/160)
        dn = design_rational_polyphase_sinc(44_100, 48_000; window=:kaiser, target_stopband_db=120.0, transition_ratio=0.1, fs_in_hz=48_000.0)
        @test dn.spec.L == 147 && dn.spec.M == 160
        @test dn.max_phase_dc_err < 1e-14
        @test dn.stopband_atten_db >= 110.0

        n_dn = 8192
        x_dn = Float64[0.5 * sin(2π * 997.0 * (n - 1) / 48_000.0) for n in 1:n_dn]
        y_dn = resample_rational_polyphase(x_dn, dn)
        skip_dn = ceil(Int, dn.group_delay_out_samples) + 32
        tail_dn = skip_dn + 32
        sfdr_dn = _measure_tone_sfdr_db(y_dn[skip_dn:(end - tail_dn)], 997.0, 44_100.0)
        @test sfdr_dn > 110.0

        # Albrecht cosine-sum window variant (compact ratio 3/2)
        alb = design_rational_polyphase_sinc(3, 2; window=:albrecht, target_stopband_db=115.0, transition_ratio=0.15, fs_in_hz=48_000.0)
        @test alb.max_phase_dc_err < 1e-14
        @test alb.stopband_atten_db >= 115.0
    end

    @testset "Quintic O-MOMS5 (Blu, Thévenaz & Unser 2001): Degree 0..5, Knots & Sinusoid vs B-Spline5" begin
        poles = omoms5_poles()
        @test abs(poles.z1) < 1.0 && abs(poles.z2) < 1.0
        @test isapprox(poles.q0 + 2.0 * poles.q1 + 2.0 * poles.q2, 1.0; atol=1e-15)

        # Partition of unity at arbitrary fractional offsets
        for u in (0.0, 0.13, 0.37, 0.5, 0.81)
            @test isapprox(sum(omoms5_kernel(u - k) for k in -3:3), 1.0; atol=1e-14)
        end

        # Exact knot interpolation even on short signal (M = 1, 3, 12), medium (M = 96), and underflow-regime (M = 512)
        for M in (1, 3, 12, 96, 512)
            xs = Float64[sin(2π * 0.07 * (k - 1)) + 0.3 * cos(2π * 0.19 * (k - 1)) for k in 1:M]
            cs = omoms5_prefilter(xs)
            @test all(isfinite, cs)
            err = maximum(abs(omoms5_eval(cs, Float64(k - 1)) - xs[k]) for k in 1:M)
            @test err < 1e-13
        end

        # F07/F08 regression: FarrowAndSplines exact nodal interpolation at M = 1, 3, 512 (no gain/underflow error)
        for M in (1, 3, 512)
            xs = Float64[sin(2π * 0.07 * (k - 1)) + 0.3 * cos(2π * 0.19 * (k - 1)) for k in 1:M]
            c3 = bspline_prefilter(xs; degree=3)
            c5 = bspline_prefilter(xs; degree=5)
            cm = omoms3_prefilter(xs)
            @test all(isfinite, c3) && all(isfinite, c5) && all(isfinite, cm)
            @test maximum(abs(bspline_eval(c3, Float64(k - 1); degree=3) - xs[k]) for k in 1:M) < 1e-13
            @test maximum(abs(bspline_eval(c5, Float64(k - 1); degree=5) - xs[k]) for k in 1:M) < 1e-12
            @test maximum(abs(omoms3_eval(cm, Float64(k - 1)) - xs[k]) for k in 1:M) < 1e-13
        end

        # Exact polynomial reproduction up to degree 5 (strictly interior, >= 48 samples from mirror edge
        # so z1^48 ≈ 4e-16 falls below IEEE-754 Float64 machine epsilon)
        M_poly = 128
        for deg in 0:5
            ks = Float64[(k - 1) / M_poly for k in 1:M_poly]
            yp = Float64[t^deg for t in ks]
            cp = omoms5_prefilter(yp)
            max_pe = 0.0
            for idx in 48:80
                t = Float64(idx) + 0.37
                tn = t / M_poly
                max_pe = max(max_pe, abs(omoms5_eval(cp, t) - tn^deg))
            end
            @test max_pe < 1e-13
        end

        # Sinusoidal interpolation accuracy: O-MOMS5 beats quintic B-spline and cubic O-MOMS3
        M_sin = 128
        f_test = 0.11
        x_sin = Float64[sin(2π * f_test * (k - 1)) for k in 1:M_sin]
        c_om5 = omoms5_prefilter(x_sin)
        c_bs5 = bspline_prefilter(x_sin; degree=5)
        c_om3 = omoms3_prefilter(x_sin)
        t_pts = [40.0 + 0.07 * j for j in 0:400]
        err_om5 = maximum(abs(omoms5_eval(c_om5, t) - sin(2π * f_test * t)) for t in t_pts)
        err_bs5 = maximum(abs(bspline_eval(c_bs5, t; degree=5) - sin(2π * f_test * t)) for t in t_pts)
        err_om3 = maximum(abs(omoms3_eval(c_om3, t) - sin(2π * f_test * t)) for t in t_pts)
        @test err_om5 < err_bs5
        @test err_om5 < err_om3
    end
end
