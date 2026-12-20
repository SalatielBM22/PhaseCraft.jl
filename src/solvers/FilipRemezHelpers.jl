# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Included by FilipRemez: fast DCT-I, public entry point with automatic BigFloat promotion,
# Type-II/III parity promotion, and ergonomic LP/HP/BP/BS/Multiband/Diff/Hilbert helpers.

# Fast O(L log L) DCT-I for power-of-2 L via iterative radix-2 FFT in precision T (falls back to Chebyshev recurrence).
function _dct1_from_vals(vals::Vector{T})::Vector{T} where {T<:AbstractFloat}
    L = length(vals) - 1
    N2 = 2 * L
    if ispow2(N2) && L >= 8
        buf = Vector{Complex{T}}(undef, N2)
        @inbounds for j in 0:L
            buf[j + 1] = Complex{T}(vals[j + 1], zero(T))
        end
        @inbounds for j in 1:(L - 1)
            buf[N2 - j + 1] = Complex{T}(vals[j + 1], zero(T))
        end
        j = 1
        @inbounds for i in 1:N2
            if i < j
                buf[i], buf[j] = buf[j], buf[i]
            end
            m = N2 >> 1
            while m >= 1 && j > m
                j -= m
                m >>= 1
            end
            j += m
        end
        len = 2
        while len <= N2
            ang = -T(2) * T(π) / T(len)
            wlen = Complex{T}(cos(ang), sin(ang))
            half = len >> 1
            for start in 1:len:N2
                w = one(Complex{T})
                @inbounds for k in 0:(half - 1)
                    u = buf[start + k]
                    v = buf[start + k + half] * w
                    buf[start + k] = u + v
                    buf[start + k + half] = u - v
                    w *= wlen
                end
            end
            len <<= 1
        end
        inv_L = inv(T(L))
        a = Vector{T}(undef, L + 1)
        @inbounds for k in 0:L
            ak = real(buf[k + 1]) * inv_L
            a[k + 1] = (k == 0 || k == L) ? T(0.5) * ak : ak
        end
        return a
    end
    a = zeros(T, L + 1)
    @inbounds for k in 0:L
        ck_step = cos(T(k) * T(π) / T(L))
        t0, t1 = one(T), ck_step
        s = T(0.5) * vals[1] + T(0.5) * (isodd(k) ? -vals[end] : vals[end])
        for j in 1:(L - 1)
            s += vals[j + 1] * t1
            t0, t1 = t1, T(2) * ck_step * t1 - t0
        end
        ak = (T(2) / T(L)) * s
        a[k + 1] = (k == 0 || k == L) ? T(0.5) * ak : ak
    end
    return a
end

function _min_transition_rad(bands::AbstractVector{RemezBand})::Float64
    length(bands) < 2 && return Inf
    return minimum(bands[i + 1].w_lo - bands[i].w_hi for i in 1:(length(bands) - 1))
end

"""
    design_filip_remez(n_taps, bands; symmetry=:even, max_iter=60, tol=1e-9,
                       target_stopband_delta=1e-3, target_stopband_db=0.0,
                       precision_bits=0, auto_adjust_parity=false) -> FilipRemezResult

Filip (2016, ACM TOMS 43(1)) Improved Parks-McClellan / Remez Exchange across Linear-Phase
Types I-IV with automatic `BigFloat(256)` (or `BigFloat(128)` for large orders) promotion when
`target_stopband_delta < 1e-8`, `target_stopband_db > 140.0`, or `min_transition_rad < 2e-3`.
"""
function design_filip_remez(
    n_taps::Int,
    bands::AbstractVector{RemezBand};
    symmetry::Symbol=:even,
    max_iter::Int=60,
    tol::Float64=1e-9,
    target_stopband_delta::Float64=1e-3,
    target_stopband_db::Real=0.0,
    precision_bits::Int=0,
    auto_adjust_parity::Bool=false,
)
    bvec = collect(bands)
    n_eff, ftype, L = _resolve_parity(n_taps, bvec, symmetry, auto_adjust_parity)
    min_tr = _min_transition_rad(bvec)
    sb_db = max(Float64(target_stopband_db), -20.0 * log10(max(target_stopband_delta, 1e-300)))
    need_bf = (precision_bits > 64) || (target_stopband_delta < 1e-8) || (sb_db > 140.0) || (min_tr < 2e-3)
    if need_bf
        bits = precision_bits > 0 ? max(precision_bits, 128) :
            ((sb_db > 140.0 || target_stopband_delta < 1e-8) ? 256 : (n_eff > 1025 ? 128 : 256))
        return setprecision(BigFloat, bits) do
            _solve_filip_core(n_eff, bvec, ftype, L, BigFloat; max_iter=max_iter, tol=tol)
        end
    end
    r = _solve_filip_core(n_eff, bvec, ftype, L, Float64; max_iter=max_iter, tol=tol)
    (isfinite(r.leveling_gap) && r.leveling_gap <= 1e-3) && return r
    bits = n_eff > 1025 ? 128 : 256
    return setprecision(BigFloat, bits) do
        _solve_filip_core(n_eff, bvec, ftype, L, BigFloat; max_iter=max_iter, tol=tol)
    end
end

"""
    design_remez_lowpass(n_taps, wp, ws; pb_weight=1.0, sb_weight=1.0, auto_adjust_parity=false, kw...)

Linear-phase equiripple lowpass FIR (Type I for odd `n_taps`, Type II for even `n_taps`).
"""
function design_remez_lowpass(
    n_taps::Int, wp::Real, ws::Real;
    pb_weight::Real=1.0, sb_weight::Real=1.0, auto_adjust_parity::Bool=false, kw...,
)
    0.0 < wp < ws < π || throw(ArgumentError("Lowpass requires 0 < wp < ws < pi"))
    bands = [RemezBand(0.0, wp, 1.0, pb_weight), RemezBand(ws, Float64(π), 0.0, sb_weight)]
    return design_filip_remez(n_taps, bands; symmetry=:even, auto_adjust_parity=auto_adjust_parity, kw...)
end

"""
    design_remez_highpass(n_taps, ws, wp; sb_weight=1.0, pb_weight=1.0, auto_adjust_parity=false, kw...)

Linear-phase equiripple highpass FIR (Type I; fails closed on even `n_taps` unless `auto_adjust_parity=true`).
"""
function design_remez_highpass(
    n_taps::Int, ws::Real, wp::Real;
    sb_weight::Real=1.0, pb_weight::Real=1.0, auto_adjust_parity::Bool=false, kw...,
)
    0.0 < ws < wp < π || throw(ArgumentError("Highpass requires 0 < ws < wp < pi"))
    bands = [RemezBand(0.0, ws, 0.0, sb_weight), RemezBand(wp, Float64(π), 1.0, pb_weight)]
    return design_filip_remez(n_taps, bands; symmetry=:even, auto_adjust_parity=auto_adjust_parity, kw...)
end

"""
    design_remez_bandpass(n_taps, ws1, wp1, wp2, ws2; w_s1=1.0, w_p=1.0, w_s2=1.0, auto_adjust_parity=false, kw...)

Linear-phase equiripple bandpass FIR (Type I or Type II).
"""
function design_remez_bandpass(
    n_taps::Int, ws1::Real, wp1::Real, wp2::Real, ws2::Real;
    w_s1::Real=1.0, w_p::Real=1.0, w_s2::Real=1.0, auto_adjust_parity::Bool=false, kw...,
)
    0.0 < ws1 < wp1 < wp2 < ws2 < π || throw(ArgumentError("Bandpass requires 0 < ws1 < wp1 < wp2 < ws2 < pi"))
    bands = [
        RemezBand(0.0, ws1, 0.0, w_s1),
        RemezBand(wp1, wp2, 1.0, w_p),
        RemezBand(ws2, Float64(π), 0.0, w_s2),
    ]
    return design_filip_remez(n_taps, bands; symmetry=:even, auto_adjust_parity=auto_adjust_parity, kw...)
end

"""
    design_remez_bandstop(n_taps, wp1, ws1, ws2, wp2; w_p1=1.0, w_s=1.0, w_p2=1.0, auto_adjust_parity=false, kw...)

Linear-phase equiripple bandstop FIR (Type I; fails closed on even `n_taps` unless `auto_adjust_parity=true`).
"""
function design_remez_bandstop(
    n_taps::Int, wp1::Real, ws1::Real, ws2::Real, wp2::Real;
    w_p1::Real=1.0, w_s::Real=1.0, w_p2::Real=1.0, auto_adjust_parity::Bool=false, kw...,
)
    0.0 < wp1 < ws1 < ws2 < wp2 < π || throw(ArgumentError("Bandstop requires 0 < wp1 < ws1 < ws2 < wp2 < pi"))
    bands = [
        RemezBand(0.0, wp1, 1.0, w_p1),
        RemezBand(ws1, ws2, 0.0, w_s),
        RemezBand(wp2, Float64(π), 1.0, w_p2),
    ]
    return design_filip_remez(n_taps, bands; symmetry=:even, auto_adjust_parity=auto_adjust_parity, kw...)
end

"""
    design_remez_multiband(n_taps, edges, gains, weights; auto_adjust_parity=false, kw...)

Linear-phase equiripple multiband FIR from `2B` ordered edges in `[0, pi]`, `B` gains, and `B` weights.
"""
function design_remez_multiband(
    n_taps::Int,
    edges::AbstractVector{<:Real},
    gains::AbstractVector{<:Real},
    weights::AbstractVector{<:Real};
    symmetry::Symbol=:even,
    auto_adjust_parity::Bool=false,
    kw...,
)
    nb = length(gains)
    (nb >= 1 && length(edges) == 2 * nb && length(weights) == nb) ||
        throw(ArgumentError("Multiband requires length(edges) == 2*length(gains) and length(weights) == length(gains)"))
    bands = [RemezBand(edges[2i - 1], edges[2i], gains[i], weights[i]) for i in 1:nb]
    return design_filip_remez(n_taps, bands; symmetry=symmetry, auto_adjust_parity=auto_adjust_parity, kw...)
end

"""
    design_remez_differentiator(n_taps; w_lo=0.0, w_hi=pi, slope=1.0, weight_mode=:inverse_freq,
                                auto_adjust_parity=false, kw...)

Linear-phase equiripple FIR differentiator approximating `H_d(e^{jw}) = j * slope * w * e^{-jw(N-1)/2}`.
Full-band (`w_hi >= pi - 1e-9`) selects Type IV (`even n_taps`); band-limited supports Types III/IV.
"""
function design_remez_differentiator(
    n_taps::Int;
    w_lo::Real=0.0,
    w_hi::Real=Float64(π),
    slope::Real=1.0,
    weight_mode::Symbol=:inverse_freq,
    auto_adjust_parity::Bool=false,
    kw...,
)
    0.0 <= w_lo < w_hi <= Float64(π) + 1e-15 || throw(ArgumentError("Require 0 <= w_lo < w_hi <= pi"))
    weight_mode in (:inverse_freq, :uniform) || throw(ArgumentError("weight_mode must be :inverse_freq or :uniform"))
    sl = Float64(slope)
    wf = weight_mode == :inverse_freq ? (w -> 1.0 / max(w, 1e-3)) : (_ -> 1.0)
    bands = [RemezBand(Float64(w_lo), min(Float64(w_hi), Float64(π)), w -> sl * w, wf)]
    return design_filip_remez(n_taps, bands; symmetry=:odd, auto_adjust_parity=auto_adjust_parity, kw...)
end

"""
    design_remez_hilbert(n_taps, w_lo, w_hi; sign=-1.0, weight=1.0, auto_adjust_parity=false, kw...)

Linear-phase equiripple FIR Hilbert transformer approximating `H_d(e^{jw}) = j * sign * e^{-jw(N-1)/2}`
over `[w_lo, w_hi] ⊂ (0, pi]` (Type III for odd `n_taps` with `w_hi < pi`, Type IV for even `n_taps`).
"""
function design_remez_hilbert(
    n_taps::Int, w_lo::Real, w_hi::Real;
    sign::Real=-1.0, weight::Real=1.0, auto_adjust_parity::Bool=false, kw...,
)
    0.0 < w_lo < w_hi <= Float64(π) + 1e-15 || throw(ArgumentError("Hilbert requires 0 < w_lo < w_hi <= pi"))
    s = Float64(sign)
    (abs(s) == 1.0) || throw(ArgumentError("Hilbert sign must be +1.0 or -1.0"))
    bands = [RemezBand(Float64(w_lo), min(Float64(w_hi), Float64(π)), s, Float64(weight))]
    return design_filip_remez(n_taps, bands; symmetry=:odd, auto_adjust_parity=auto_adjust_parity, kw...)
end
