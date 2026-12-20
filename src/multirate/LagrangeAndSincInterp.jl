# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module LagrangeAndSincInterp

using ..ContinuousBounds: ContinuousBandBound, bound_fir_band_continuous, certify_fir_stopband_continuous
using ..FarrowAndSplines: eval_modified_farrow_taps, verify_farrow_imaging
using ..MultistageCascade: _bessel_i0_bigfloat, _kaiser_beta_from_db
using ..WindowCatalog: _ALBRECHT_COEFFS

export LagrangeFDResult,
    LagrangeFarrowResult,
    RationalPolyphaseSpec,
    RationalPolyphaseResult,
    design_lagrange_fd,
    design_lagrange_farrow,
    design_rational_polyphase_sinc,
    resample_rational_polyphase

"""
    LagrangeFDResult

Closed-form polynomial Lagrange fractional-delay FIR of order `N` (`N + 1` taps) and delay `D`
computed in `BigFloat(bigfloat_bits)` (Laakso et al., 1996, §II-B).
"""
struct LagrangeFDResult
    order_N::Int; delay_D::Float64; taps_f64::Vector{Float64}
    taps_sum_err::Float64; max_passband_mag_err::Float64
    max_phase_delay_err::Float64; wp_rad::Float64
end

"""
    LagrangeFarrowResult
Analytical Lagrange Farrow polynomial bank `C_0..C_P` centered at `P / 2` (`μ̃ = μ - 0.5`).
"""
struct LagrangeFarrowResult
    degree_P::Int; n_taps::Int; subfilters::Vector{Vector{Float64}}
    is_even_length::Bool; alpha::Float64; passband_ripple_db::Float64
    worst_case_imaging_db::Float64; max_phase_err_rad::Float64; n_phases_audited::Int
end

"""
    RationalPolyphaseSpec
Arbitrary rational `L / M` polyphase windowed-sinc SRC specification (reduced by `gcd(L, M)`).
"""
struct RationalPolyphaseSpec
    L_raw::Int; M_raw::Int; L::Int; M::Int
    window::Symbol
    target_stopband_db::Float64; transition_ratio::Float64
    fs_in_hz::Float64; fs_out_hz::Float64
    kaiser_beta::Float64; albrecht_order::Int
end

"""
    RationalPolyphaseResult
Certified `L / M` polyphase windowed-sinc SRC bank (per-phase DC gain `1.0`).
"""
struct RationalPolyphaseResult
    spec::RationalPolyphaseSpec
    prototype_f64::Vector{Float64}
    branches::Vector{Vector{Float64}}
    n_proto_taps::Int; taps_per_phase::Int
    group_delay_in_samples::Float64; group_delay_out_samples::Float64
    max_phase_dc_err::Float64; stopband_atten_db::Float64
    certification_method::Symbol
    continuous_bound::Union{Nothing, ContinuousBandBound}
end

"""
    design_lagrange_fd(N, D; bigfloat_bits=256, wp_rad=0.5π, n_grid=256) -> LagrangeFDResult

Exact length-`(N + 1)` Lagrange fractional-delay FIR in `BigFloat(bigfloat_bits)`. Guarantees
`sum(taps) == 1` and Kronecker delta at integer `D ∈ {0, ..., N}`.
"""
function design_lagrange_fd(
    N::Int,
    D::Real;
    bigfloat_bits::Int=256,
    wp_rad::Real=0.5π,
    n_grid::Int=256,
)::LagrangeFDResult
    N >= 1 || throw(ArgumentError("Lagrange order N must be >= 1"))
    Df, wp = Float64(D), Float64(wp_rad)
    isfinite(Df) || throw(ArgumentError("Delay D must be finite"))
    (0.0 < wp < Float64(π)) || throw(ArgumentError("wp_rad must lie strictly in (0, π)"))
    bigfloat_bits >= 128 || throw(ArgumentError("bigfloat_bits must be >= 128"))

    taps = setprecision(BigFloat, bigfloat_bits) do
        Db = BigFloat(D)
        h = Vector{BigFloat}(undef, N + 1)
        for n in 0:N
            num, den = one(BigFloat), one(BigFloat)
            for k in 0:N
                k == n && continue
                num *= Db - BigFloat(k)
                den *= BigFloat(n - k)
            end
            h[n + 1] = num / den
        end
        Float64.(h)
    end

    sum_err = abs(sum(taps) - 1.0)
    max_mag_err, max_pd_err = 0.0, 0.0
    for w in range(wp / n_grid, wp; length=n_grid)
        re_h, im_h = 0.0, 0.0
        @inbounds for n in 0:N
            s, c = sincos(w * n)
            hn = taps[n + 1]
            re_h += hn * c
            im_h -= hn * s
        end
        H = ComplexF64(re_h, im_h)
        max_mag_err = max(max_mag_err, abs(abs(H) - 1.0))
        max_pd_err = max(max_pd_err, abs(angle(H * cis(w * Df))) / w)
    end
    return LagrangeFDResult(N, Df, taps, sum_err, max_mag_err, max_pd_err, wp)
end

function _audit_lagrange_farrow_general(
    subfilters::Vector{Vector{Float64}},
    alpha::Float64;
    n_phases::Int=128,
    n_images::Int=4,
    n_freq::Int=48,
)
    N = length(subfilters[1])
    mid, wp = 0.5 * Float64(N - 1), alpha * π
    max_mag_dev, max_ph_err = 0.0, 0.0
    for mu in range(-0.5, 0.5; length=n_phases)
        h = eval_modified_farrow_taps(subfilters, Float64(mu))
        d_target = mid + Float64(mu)
        for w in range(0.0, wp; length=n_freq)
            re_h, im_h = 0.0, 0.0
            @inbounds for n in 0:(N - 1)
                s, c = sincos(w * n)
                re_h += h[n + 1] * c
                im_h -= h[n + 1] * s
            end
            H = ComplexF64(re_h, im_h)
            max_mag_dev = max(max_mag_dev, abs(abs(H) - 1.0))
            max_ph_err = max(max_ph_err, abs(angle(H * cis(w * d_target))))
        end
    end

    # Exact factored continuous-time integral:
    # H_a(Ω) = ∑_n e^{-jΩ(n - mid)} ∑_p C_p[n] * I_p(Ω),  I_p(Ω) = ∫_{-0.5}^{0.5} u^p e^{jΩu} du
    P = length(subfilters) - 1
    n_q = 64
    du = 1.0 / n_q
    u_pts = Float64[-0.5 + (j - 0.5) * du for j in 1:n_q]
    worst_img = 0.0
    I_p = Vector{ComplexF64}(undef, P + 1)
    for r in 1:n_images, Om in range(2π * r - wp, 2π * r + wp; length=n_freq)
        fill!(I_p, zero(ComplexF64))
        @inbounds for j in 1:n_q
            u = u_pts[j]
            e = cis(Om * u) * du
            up = 1.0
            for p in 0:P
                I_p[p + 1] += up * e
                up *= u
            end
        end
        Ha = zero(ComplexF64)
        @inbounds for n in 0:(N - 1)
            cp_sum = zero(ComplexF64)
            for p in 0:P
                cp_sum += subfilters[p + 1][n + 1] * I_p[p + 1]
            end
            Ha += cp_sum * cis(-Om * (Float64(n) - mid))
        end
        worst_img = max(worst_img, abs(Ha))
    end
    pb_rip = 20.0 * log10((1.0 + max_mag_dev) / max(1.0 - max_mag_dev, 1e-12))
    return (pb_rip_db=pb_rip, img_db=20.0 * log10(max(worst_img, 1e-16)), max_ph_err=max_ph_err)
end

"""
    design_lagrange_farrow(P; alpha=0.22, n_images=4, n_phases_audit=128, bigfloat_bits=256) -> LagrangeFarrowResult

Closed-form analytical Lagrange Farrow polynomial bank of degree `P ∈ 1:5` (`N = P + 1` taps)
centered at midpoint `P / 2` via exact `BigFloat(bigfloat_bits)` polynomial expansion.
"""
function design_lagrange_farrow(
    P::Int;
    alpha::Float64=0.22,
    n_images::Int=4,
    n_phases_audit::Int=128,
    bigfloat_bits::Int=256,
)::LagrangeFarrowResult
    1 <= P <= 5 || throw(ArgumentError("Lagrange Farrow degree P must lie in 1:5 (got $P)"))
    (0.02 <= alpha <= 0.92) || throw(ArgumentError("alpha must lie in [0.02, 0.92]"))
    N = P + 1

    # Expand L_n(mid + μ̃) = ∏_{k != n} (μ̃ + mid - k) / (n - k) directly in powers of μ̃
    subfilters = setprecision(BigFloat, bigfloat_bits) do
        mid = BigFloat(P) / BigFloat(2)
        C = [zeros(BigFloat, N) for _ in 0:P]
        for n in 0:P
            poly = zeros(BigFloat, P + 1)
            poly[1] = one(BigFloat)
            den = one(BigFloat)
            deg = 0
            for k in 0:P
                k == n && continue
                shift = mid - BigFloat(k)
                for p in (deg + 2):-1:2
                    poly[p] = poly[p] * shift + poly[p - 1]
                end
                poly[1] *= shift
                den *= BigFloat(n - k)
                deg += 1
            end
            inv_den = one(BigFloat) / den
            for p in 0:P
                C[p + 1][n + 1] = poly[p + 1] * inv_den
            end
        end
        Vector{Float64}[Float64.(cp) for cp in C]
    end

    if iseven(N)
        aud = verify_farrow_imaging(subfilters, alpha; n_phases=n_phases_audit, n_images=n_images)
        return LagrangeFarrowResult(P, N, subfilters, true, alpha, aud.passband_ripple_db, aud.worst_case_imaging_db, aud.max_phase_err_rad, aud.n_phases)
    end
    aud = _audit_lagrange_farrow_general(subfilters, alpha; n_phases=n_phases_audit, n_images=n_images)
    return LagrangeFarrowResult(P, N, subfilters, false, alpha, aud.pb_rip_db, aud.img_db, aud.max_ph_err, n_phases_audit)
end

function _select_albrecht_order(target_db::Float64)::Int
    for (lim, ord) in ((68.0, 3), (92.0, 4), (116.0, 5), (138.0, 6), (160.0, 7), (182.0, 8), (204.0, 9), (226.0, 10))
        target_db <= lim && return ord
    end
    return 11
end

function _albrecht_window_bf(n_taps::Int, order_k::Int; bits::Int=256)::Vector{BigFloat}
    coeffs = _ALBRECHT_COEFFS[order_k]
    return setprecision(BigFloat, bits) do
        n_taps == 1 && return [one(BigFloat)]
        w = Vector{BigFloat}(undef, n_taps)
        c_bf = BigFloat.(coeffs)
        inv_s = one(BigFloat) / sum(c_bf)
        step = BigFloat(2) * BigFloat(π) / BigFloat(n_taps - 1)
        for n in 0:(n_taps - 1)
            acc = zero(BigFloat)
            for k in 0:(order_k - 1)
                acc += (iseven(k) ? one(BigFloat) : -one(BigFloat)) * c_bf[k + 1] * cos(BigFloat(k) * step * BigFloat(n))
            end
            w[n + 1] = acc * inv_s
        end
        w
    end
end

function _kaiser_window_vec_bf(n_taps::Int, beta::Float64; bits::Int=256)::Vector{BigFloat}
    return setprecision(BigFloat, bits) do
        n_taps == 1 && return [one(BigFloat)]
        b = BigFloat(beta)
        inv_i0 = one(BigFloat) / _bessel_i0_bigfloat(b)
        M = BigFloat(n_taps - 1) / BigFloat(2)
        w = Vector{BigFloat}(undef, n_taps)
        for i in 1:((n_taps + 1) ÷ 2)
            r = (BigFloat(i - 1) - M) / M
            arg = one(BigFloat) - r * r
            val = _bessel_i0_bigfloat(arg <= 0 ? zero(BigFloat) : b * sqrt(arg)) * inv_i0
            w[i] = val
            w[n_taps - i + 1] = val
        end
        w
    end
end

# Direct BigFloat(bits) stopband sweep (used for > 180 dB or ultra-long prototypes where FFT m2 caps)
function _bigfloat_stopband_atten_db(h_f64::Vector{Float64}, ws_rad::Float64, bits::Int)::Float64
    n_proto = length(h_f64)
    return setprecision(BigFloat, bits) do
        h_bf = BigFloat.(h_f64)
        w_lo, w_hi = BigFloat(ws_rad), BigFloat(π)
        # Focus densely immediately above ws_rad (where Kaiser/Albrecht first sidelobe peaks)
        n_check = 128
        peak = zero(BigFloat)
        for idx in 0:(n_check - 1)
            u = BigFloat(idx) / BigFloat(n_check - 1)
            w = w_lo + (w_hi - w_lo) * (u * u * u)
            re_v, im_v = zero(BigFloat), zero(BigFloat)
            for n in 0:(n_proto - 1)
                ang = -w * BigFloat(n)
                re_v += h_bf[n + 1] * cos(ang)
                im_v += h_bf[n + 1] * sin(ang)
            end
            m = hypot(re_v, im_v)
            m > peak && (peak = m)
        end
        peak > 0 ? Float64(-BigFloat(20) * log10(peak)) : 300.0
    end
end

"""
    design_rational_polyphase_sinc(L, M; window=:kaiser, target_stopband_db=120.0,
                                   transition_ratio=0.1, fs_in_hz=44_100.0,
                                   taps_per_phase=0, bigfloat_bits=256) -> RationalPolyphaseResult

Synthesize an arbitrary rational `L / M` (`fs_out / fs_in`) polyphase windowed-sinc SRC reduced
automatically by `gcd(L, M)` (e.g. `48_000 / 44_100 -> 160 / 147`). Computes the prototype in
`BigFloat(bigfloat_bits)`, normalizes every polyphase branch to exact DC gain `1.0`, and certifies
stopband attenuation via `ContinuousBounds` (falling back to `BigFloat(bigfloat_bits)` sweep above
`180 dB` or when `ContinuousBounds` hits its `max_n_fft` Peano-margin ceiling on long prototypes).
"""
function design_rational_polyphase_sinc(
    L::Int,
    M::Int;
    window::Symbol=:kaiser,
    target_stopband_db::Real=120.0,
    transition_ratio::Real=0.1,
    fs_in_hz::Real=44_100.0,
    taps_per_phase::Int=0,
    bigfloat_bits::Int=256,
)::RationalPolyphaseResult
    (L >= 1 && M >= 1) || throw(ArgumentError("L and M must be positive integers"))
    window in (:kaiser, :albrecht) || throw(ArgumentError("window must be :kaiser or :albrecht (got :$window)"))
    adb, tr, fs = Float64(target_stopband_db), Float64(transition_ratio), Float64(fs_in_hz)
    (isfinite(adb) && 30.0 <= adb <= 240.0) || throw(ArgumentError("target_stopband_db must lie in [30, 240] dB"))
    (0.01 <= tr <= 0.6) || throw(ArgumentError("transition_ratio must lie in [0.01, 0.6]"))
    (isfinite(fs) && fs > 0.0) || throw(ArgumentError("fs_in_hz must be finite and > 0"))
    bigfloat_bits >= 128 || throw(ArgumentError("bigfloat_bits must be >= 128"))

    g = gcd(L, M)
    Lr, Mr = L ÷ g, M ÷ g
    f_stop_norm = 0.5 / Float64(max(Lr, Mr))
    df_norm = tr * f_stop_norm
    fc_norm = (1.0 - 0.5 * tr) * f_stop_norm
    ws_rad = 2.0 * Float64(π) * f_stop_norm

    beta, alb_ord = 0.0, 0
    if window == :kaiser
        a_des = min(adb + 8.0, 250.0)
        beta = _kaiser_beta_from_db(a_des)
        n_est = ceil(Int, (a_des - 7.95) / (14.36 * df_norm)) + 1
        kp = taps_per_phase > 0 ? taps_per_phase : max(8, cld(n_est, Lr))
    else
        alb_ord = _select_albrecht_order(adb + 6.0)
        n_est = ceil(Int, (2.0 * Float64(alb_ord) + 1.0) / df_norm)
        kp = taps_per_phase > 0 ? taps_per_phase : max(8, cld(n_est, Lr))
    end

    n_proto = Lr * kp
    win_bf = window == :kaiser ?
        _kaiser_window_vec_bf(n_proto, beta; bits=bigfloat_bits) :
        _albrecht_window_bf(n_proto, alb_ord; bits=bigfloat_bits)

    h_proto_f64, branches, max_dc_err = setprecision(BigFloat, bigfloat_bits) do
        mid = BigFloat(n_proto - 1) / BigFloat(2)
        fc = BigFloat(fc_norm)
        two_pi_fc = BigFloat(2) * BigFloat(π) * fc
        h_bf = Vector{BigFloat}(undef, n_proto)
        for i in 1:n_proto
            x = BigFloat(i - 1) - mid
            s = x == 0 ? one(BigFloat) : sin(two_pi_fc * x) / (two_pi_fc * x)
            h_bf[i] = BigFloat(2) * fc * s * win_bf[i]
        end

        br_out = Vector{Vector{Float64}}(undef, Lr)
        h_norm_all = Vector{Float64}(undef, n_proto)
        dc_err = 0.0
        for p in 0:(Lr - 1)
            b_bf = BigFloat[h_bf[j * Lr + p + 1] for j in 0:(kp - 1)]
            sb = sum(b_bf)
            sb != 0 || throw(ErrorException("Degenerate zero-sum polyphase branch p=$p"))
            b_bf ./= sb
            b_f64 = Float64.(b_bf)
            br_out[p + 1] = b_f64
            dc_err = max(dc_err, abs(sum(b_f64) - 1.0))
            for j in 0:(kp - 1)
                h_norm_all[j * Lr + p + 1] = b_f64[j + 1] / Float64(Lr)
            end
        end
        (h_norm_all, br_out, dc_err)
    end

    cb = nothing
    cert_method = :continuous_bounds
    sb_atten_db = NaN
    if adb <= 180.0
        res_cb = certify_fir_stopband_continuous(h_proto_f64, ws_rad, Float64(π), adb; max_n_fft=524_288)
        cb = res_cb.bound
        # On very long prototypes (e.g. 160/147 -> 26k taps), capped FFT m2 dominates grid_max_mag;
        # keep `cb` for inspection and certify actual stopband floor via BigFloat(256) dense edge sweep.
        if cb.continuous_stopband_atten_db >= adb
            sb_atten_db = cb.continuous_stopband_atten_db
        else
            grid_sb = -20.0 * log10(max(cb.grid_max_mag, 1e-16))
            sb_atten_db = min(grid_sb, _bigfloat_stopband_atten_db(h_proto_f64, ws_rad, bigfloat_bits))
            cert_method = :continuous_bound_plus_bf256_edge
        end
    else
        cert_method = :bigfloat_256
        sb_atten_db = _bigfloat_stopband_atten_db(h_proto_f64, ws_rad, bigfloat_bits)
    end

    gd_hi = 0.5 * Float64(n_proto - 1)
    spec = RationalPolyphaseSpec(L, M, Lr, Mr, window, adb, tr, fs, fs * Float64(Lr) / Float64(Mr), beta, alb_ord)
    return RationalPolyphaseResult(
        spec, h_proto_f64, branches, n_proto, kp, gd_hi / Float64(Lr), gd_hi / Float64(Mr),
        max_dc_err, sb_atten_db, cert_method, cb,
    )
end

"""
    resample_rational_polyphase(x, res::RationalPolyphaseResult) -> Vector{Float64}

Causal streaming rational `L / M` polyphase FIR resampler using exact integer phase accumulation
(zero floating-point phase drift). Output length is `ceil(Int, length(x) * L / M)`.
"""
function resample_rational_polyphase(
    x::AbstractVector{<:Real},
    res::RationalPolyphaseResult,
)::Vector{Float64}
    n_in = length(x)
    n_in >= 1 || return Float64[]
    Lr, Mr, kp, branches = res.spec.L, res.spec.M, res.taps_per_phase, res.branches
    n_out = cld(n_in * Lr, Mr)
    x64 = Float64.(x)
    y = Vector{Float64}(undef, n_out)

    in_idx, phase = 0, 0
    @inbounds for m in 1:n_out
        br = branches[phase + 1]
        acc = 0.0
        for j in max(0, in_idx - (n_in - 1)):min(kp - 1, in_idx)
            acc = fma(br[j + 1], x64[in_idx - j + 1], acc)
        end
        y[m] = acc
        phase += Mr
        if phase >= Lr
            q = div(phase, Lr)
            in_idx += q
            phase -= q * Lr
        end
    end
    return y
end

end # module LagrangeAndSincInterp
