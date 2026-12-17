# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module ContinuousBounds

using ..SpectralFFTL: SpectralWorkspace, next_pow2, eval_freq_response!

export ContinuousBandBound,
    fir_lipschitz_constants,
    bound_fir_band_continuous,
    bound_fir_band_continuous_hz,
    certify_fir_stopband_continuous

"""
    ContinuousBandBound

Analytic continuous-frequency magnitude envelope for a causal real FIR filter `h[0..N-1]`
across every frequency `ω ∈ [w_lo_rad, w_hi_rad]` (not only at discrete FFT grid points).

Combines:
1. 1st-order phase-centered Lipschitz bound `|H(ω) - H(ω_k)| <= (Δω/2) * L_1(h; c_1)`
   where `L_1(h; c) = sum(|n - c| * |h[n]|)` and `c_1` is the `|h|`-weighted median;
2. 2nd-order Green's-function linear-interpolation bound on each subinterval `[θ_j, θ_{j+1}]`:
   `|H_c2(ω) - H_c2,lin(ω)| <= (Δω^2 / 8) * L_2(h; c_2)` where `L_2(h; c) = sum((n - c)^2 * |h[n]|)`
   and `c_2` is the `|h|`-weighted centroid (plus `64 * eps(Float64) * ||h||_1` FFT rounding pad).
"""
struct ContinuousBandBound
    w_lo_rad::Float64
    w_hi_rad::Float64
    n_fft::Int
    dw_rad::Float64
    center_l1::Float64
    center_l2::Float64
    l1_deriv_bound::Float64
    l2_second_deriv_bound::Float64
    grid_max_mag::Float64
    grid_min_mag::Float64
    margin_1st_order::Float64
    margin_2nd_order::Float64
    continuous_upper_mag::Float64
    continuous_lower_mag::Float64
    continuous_upper_db::Float64
    continuous_lower_db::Float64
    continuous_stopband_atten_db::Float64
    continuous_passband_ripple_db::Float64
end

"""
    fir_lipschitz_constants(h) -> NamedTuple

Compute optimal phase-centering shifts `(c1, c2)` and exact 1st/2nd derivative magnitude bounds
`L_1(h; c_1) = sum |n - c_1||h[n]|` and `L_2(h; c_2) = sum (n - c_2)^2|h[n]|` for real FIR `h`.
"""
function fir_lipschitz_constants(h::AbstractVector{<:Real})
    N = length(h)
    N >= 1 || throw(ArgumentError("h must be non-empty"))
    h64 = Float64.(h)
    all(isfinite, h64) || throw(ArgumentError("h contains non-finite values"))

    l1_norm = sum(abs, h64)
    if l1_norm == 0.0
        c = 0.5 * (N - 1)
        return (c1=c, c2=c, l1_deriv=0.0, l2_second_deriv=0.0, l1_norm=0.0)
    end

    # Exact |h|-weighted median minimizes L_1(h; c); |h|-weighted centroid minimizes L_2(h; c)
    half_s = 0.5 * l1_norm
    acc = 0.0
    c1 = 0.0
    @inbounds for i in 1:N
        acc += abs(h64[i])
        if acc >= half_s
            c1 = Float64(i - 1)
            break
        end
    end
    # Preserve exact midpoint for symmetric filters
    if isodd(N)
        mid = (N - 1) >> 1
        sym_err = maximum(abs(h64[i] - h64[N - i + 1]) for i in 1:mid; init=0.0)
        sym_err <= 1e-12 * maximum(abs, h64) && (c1 = Float64(mid))
    end

    num_c2 = 0.0
    @inbounds for i in 1:N
        num_c2 += Float64(i - 1) * abs(h64[i])
    end
    c2 = num_c2 / l1_norm

    l1_d = 0.0
    l2_d = 0.0
    @inbounds for i in 1:N
        a = abs(h64[i])
        n0 = Float64(i - 1)
        l1_d += abs(n0 - c1) * a
        d2 = n0 - c2
        l2_d += d2 * d2 * a
    end
    return (c1=c1, c2=c2, l1_deriv=l1_d, l2_second_deriv=l2_d, l1_norm=l1_norm)
end

@inline function _eval_fir_single_omega(h::Vector{Float64}, w::Float64)::ComplexF64
    re = 0.0
    im = 0.0
    @inbounds for i in eachindex(h)
        s, c = sincos(-w * Float64(i - 1))
        hi = h[i]
        re += hi * c
        im += hi * s
    end
    return ComplexF64(re, im)
end

"""
    bound_fir_band_continuous(h, w_lo_rad, w_hi_rad; n_fft=0) -> ContinuousBandBound

Compute mathematically guaranteed continuous-frequency upper and lower magnitude bounds
over every `ω ∈ [w_lo_rad, w_hi_rad] ⊆ [0, π]` for real causal FIR `h`.
Evaluates exact band endpoints `[w_lo_rad, w_hi_rad]` plus all interior FFTL grid points so
every subinterval has width `<= 2π / n_fft` with zero out-of-band transition spillover.
"""
function bound_fir_band_continuous(
    h::AbstractVector{<:Real},
    w_lo_rad::Real,
    w_hi_rad::Real;
    n_fft::Int=0,
)::ContinuousBandBound
    w_lo = Float64(w_lo_rad)
    w_hi = Float64(w_hi_rad)
    0.0 <= w_lo <= w_hi <= Float64(π) + 1e-12 ||
        throw(ArgumentError("Band edges must satisfy 0 <= w_lo_rad <= w_hi_rad <= π"))
    w_hi = min(w_hi, Float64(π))
    h64 = Float64.(h)
    N = length(h64)
    M = n_fft > 0 ? next_pow2(max(n_fft, 16, 4 * N)) : next_pow2(max(4096, 16 * N))

    lc = fir_lipschitz_constants(h64)
    dw = 2.0 * Float64(π) / Float64(M)

    ws = SpectralWorkspace(M)
    H_grid = eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, h64)

    # Assemble exact ordered nodes: w_lo, all interior grid points w_k ∈ (w_lo, w_hi), and w_hi
    k_first = floor(Int, w_lo / dw) + 1
    k_last = ceil(Int, w_hi / dw) - 1
    k_first = max(k_first, 1)
    k_last = min(k_last, ws.n_rfft - 2) # 0-based index -> Julia k+1

    nodes_w = Float64[w_lo]
    nodes_H = ComplexF64[_eval_fir_single_omega(h64, w_lo)]
    for k0 in k_first:k_last
        wk = Float64(k0) * dw
        if wk > w_lo + 1e-14 && wk < w_hi - 1e-14
            push!(nodes_w, wk)
            push!(nodes_H, H_grid[k0 + 1])
        end
    end
    if w_hi > w_lo + 1e-14
        push!(nodes_w, w_hi)
        push!(nodes_H, _eval_fir_single_omega(h64, w_hi))
    end

    # Exact FFTL + trig rounding safety pad (>8x Knopp 2026 <= 7.3*eps bound)
    fp_pad = max(64.0, 2.0 * Float64(N)) * eps(Float64) * lc.l1_norm

    grid_max = 0.0
    grid_min = Inf
    @inbounds for v in nodes_H
        m = abs(v)
        m > grid_max && (grid_max = m)
        m < grid_min && (grid_min = m)
    end

    # Maximum subinterval width (<= dw, and == 0 when w_lo == w_hi)
    max_step = 0.0
    @inbounds for j in 1:(length(nodes_w) - 1)
        step_j = nodes_w[j + 1] - nodes_w[j]
        step_j > max_step && (max_step = step_j)
    end

    m1 = 0.5 * max_step * lc.l1_deriv + fp_pad
    m2 = (max_step * max_step / 8.0) * lc.l2_second_deriv + fp_pad

    # Exact continuous upper bound: |H(ω)| <= min(grid_max + m1, grid_max + m2)
    upper_mag = min(grid_max + m1, grid_max + m2)

    # Exact continuous lower bound: max of 1st-order Lipschitz and 2nd-order phase-centered chord bound
    chord_min = grid_min
    if length(nodes_w) >= 2
        chord_min = Inf
        @inbounds for j in 1:(length(nodes_w) - 1)
            a = nodes_H[j] * cis(nodes_w[j] * lc.c2)
            b = nodes_H[j + 1] * cis(nodes_w[j + 1] * lc.c2)
            d = b - a
            den = abs2(d)
            t = den > 1e-30 ? clamp(-real(a * conj(d)) / den, 0.0, 1.0) : 0.0
            cm = abs(a + t * d)
            cm < chord_min && (chord_min = cm)
        end
    end
    lower_mag = max(0.0, grid_min - m1, chord_min - m2)

    upper_db = 20.0 * log10(max(upper_mag, 1e-15))
    lower_db = lower_mag > 1e-15 ? 20.0 * log10(lower_mag) : -300.0
    atten_db = -upper_db
    ripple_db = lower_mag > 1e-15 ? 20.0 * log10(upper_mag / lower_mag) : Inf

    return ContinuousBandBound(
        w_lo, w_hi, M, dw, lc.c1, lc.c2, lc.l1_deriv, lc.l2_second_deriv,
        grid_max, grid_min, m1, m2, upper_mag, lower_mag,
        upper_db, lower_db, atten_db, ripple_db,
    )
end

"""
    bound_fir_band_continuous_hz(h, f_lo_hz, f_hi_hz, fs_hz; n_fft=0) -> ContinuousBandBound

Hz-domain convenience wrapper for `bound_fir_band_continuous`.
"""
function bound_fir_band_continuous_hz(
    h::AbstractVector{<:Real},
    f_lo_hz::Real,
    f_hi_hz::Real,
    fs_hz::Real;
    n_fft::Int=0,
)::ContinuousBandBound
    fs_hz > 0 || throw(ArgumentError("fs_hz must be positive"))
    w_lo = 2.0 * Float64(π) * Float64(f_lo_hz) / Float64(fs_hz)
    w_hi = 2.0 * Float64(π) * Float64(f_hi_hz) / Float64(fs_hz)
    return bound_fir_band_continuous(h, w_lo, w_hi; n_fft=n_fft)
end

"""
    certify_fir_stopband_continuous(h, w_lo_rad, w_hi_rad, min_atten_db; n_fft=0) -> NamedTuple

Verify rigorously that `20*log10(|H(e^{jω})|) <= -min_atten_db` for EVERY continuous
`ω ∈ [w_lo_rad, w_hi_rad]` (not merely on discrete FFT bins).
"""
function certify_fir_stopband_continuous(
    h::AbstractVector{<:Real},
    w_lo_rad::Real,
    w_hi_rad::Real,
    min_atten_db::Real;
    n_fft::Int=0,
)
    b = bound_fir_band_continuous(h, w_lo_rad, w_hi_rad; n_fft=n_fft)
    req = Float64(min_atten_db)
    return (passed=(b.continuous_stopband_atten_db >= req), bound=b, margin_db=(b.continuous_stopband_atten_db - req))
end

end # module ContinuousBounds
