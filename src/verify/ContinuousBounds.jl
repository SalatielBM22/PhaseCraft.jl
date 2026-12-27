# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module ContinuousBounds

using ..SpectralFFTL: SpectralWorkspace, next_pow2, eval_freq_response!

export ContinuousBandBound,
    ContinuousBoundSummary,
    fir_lipschitz_constants,
    bound_fir_band_continuous,
    bound_fir_band_continuous_hz,
    certify_fir_stopband_continuous,
    summarize_continuous_bound

"""
    ContinuousBandBound

Analytic continuous-frequency magnitude envelope for a causal real FIR filter `h[0..N-1]`
across every frequency `ω ∈ [w_lo_rad, w_hi_rad]` (not only at discrete FFT grid points).

Combines:
1. 1st-order phase-centered Lipschitz bound `|H(ω) - H(ω_k)| <= (Δω/2) * L_1(h; c_1)`
   where `L_1(h; c) = sum(|n - c| * |h[n]|)` and `c_1` is the `|h|`-weighted median;
2. 2nd-order remainder of linear interpolation on each subinterval `[θ_j, θ_{j+1}]` of width `<= Δω`. The remainder is
   the integral of `H_c2''` against a Green's function whose own integral is at most `Δω^2 / 8`, so
   `|H_c2(ω) - H_c2,lin(ω)| <= (Δω^2 / 8) * L_2(h; c_2)` where `L_2(h; c) = sum((n - c)^2 * |h[n]|)`
   and `c_2` is the `|h|`-weighted centroid;
3. Conservative IEEE Std 754-2019 floating-point error padding and directed outward rounding
   (`γ_k = k*u/(1 - k*u)` summation inflation in the notation of Higham, 2002; `nextfloat`/`prevfloat`
   outward bounds in the manner of Rump, 2010; a-priori FFT forward-error term derived in `_fp_pad`).

For exact semi-infinite non-negativity of trigonometric polynomials without grid sampling,
contrast with KYP-SDP / Gram-matrix formulations in `ConvexAutocorr.jl` (Dumitrescu, 2017).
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
    ContinuousBoundSummary

Metrological single-pass decimal summary of a `ContinuousBandBound`:
- Nominal descriptors (`grid_max_mag`, `grid_min_mag`, `dw_rad`) follow **ABNT NBR 5891:2014**
  convergent round-half-to-even (`RoundNearest`).
- Certified envelopes round strictly outward (`RoundUp` for upper bounds, ripple, and margins;
  `RoundDown` for lower bounds and stopband attenuation) per IEEE Std 754-2019 and Rump (2010),
  ensuring decimal reporting never overstates guaranteed attenuation or understates ripple.
"""
struct ContinuousBoundSummary
    digits::Int
    nominal_rounding_standard::String
    bound_rounding_standard::String
    grid_max_mag::Float64
    grid_min_mag::Float64
    dw_rad::Float64
    margin_1st_order::Float64
    margin_2nd_order::Float64
    continuous_upper_db::Float64
    continuous_lower_db::Float64
    continuous_stopband_atten_db::Float64
    continuous_passband_ripple_db::Float64
end

# Forward rounding factor (Higham, 2002) γ_k = k*u / (1 - k*u), u = eps(Float64)/2,
# rounded upward via nextfloat (Rump, 2010).
@inline function _higham_gamma_up(k_ops::Int)::Float64
    k = max(16.0, Float64(k_ops))
    ku = k * (0.5 * eps(Float64))
    ku < 0.25 || throw(ArgumentError("Filter length too large for IEEE-754 Float64 gamma bound"))
    return nextfloat(ku / (1.0 - ku))
end

@inline function _db_outward(mag::Float64, mode::RoundingMode)::Float64
    mag <= 0.0 && return -Inf
    return setprecision(BigFloat, 128) do
        setrounding(BigFloat, mode) do
            Float64(BigFloat(20) * log10(BigFloat(mag)))
        end
    end
end

@inline function _db_ratio_up(num::Float64, den::Float64)::Float64
    return setprecision(BigFloat, 128) do
        setrounding(BigFloat, RoundUp) do
            Float64(BigFloat(20) * log10(BigFloat(num) / BigFloat(den)))
        end
    end
end

@inline function _round_decimal_safe(x::Float64, mode::RoundingMode, digits::Int)::Float64
    !isfinite(x) && return x
    r = round(x, mode; digits=digits)
    return r == 0.0 ? 0.0 : r
end

"""
    fir_lipschitz_constants(h) -> NamedTuple

Compute phase-centering shifts `(c1, c2)` and conservatively upper-bounded 1st/2nd derivative
magnitude constants `L_1(h; c_1) = sum |n - c_1||h[n]|`, `L_2(h; c_2) = sum (n - c_2)^2|h[n]|`,
and `||h||_1` for real FIR `h`.

Note on IEEE Std 754-2019 rigor: any `c1, c2 ∈ ℝ` preserves mathematical validity of the
phase-centered envelope (`|e^{jωc} H(ω)| = |H(ω)|`). The returned `l1_deriv`, `l2_second_deriv`,
and `l1_norm` are inflated by Higham's `1 + γ_{4N}` factor and `nextfloat` (Higham, 2002;
Rump, 2010) so recursive Float64 summation cannot underestimate any bound constant.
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

    # Rigorous IEEE-754 upward rounding of summation bounds (Higham, 2002; Rump, 2010)
    gamma_up = _higham_gamma_up(4 * N)
    scale_up = nextfloat(1.0 + gamma_up)
    l1_norm_up = nextfloat(l1_norm * scale_up)
    l1_d_up = l1_d > 0.0 ? nextfloat(l1_d * scale_up) : 0.0
    l2_d_up = l2_d > 0.0 ? nextfloat(l2_d * scale_up) : 0.0
    return (c1=c1, c2=c2, l1_deriv=l1_d_up, l2_second_deriv=l2_d_up, l1_norm=l1_norm_up)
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

# Interior nodes evaluated directly in BigFloat(128) and rounded once to Float64; no FFT involved.
function _eval_fir_nodes_exact(h::Vector{Float64}, nodes_w::Vector{Float64})::Vector{ComplexF64}
    return setprecision(BigFloat, 128) do
        hb = BigFloat.(h)
        ComplexF64[ComplexF64(evalpoly(cis(-BigFloat(w)), hb)) for w in nodes_w]
    end
end

"""
    _fp_pad(N, M, l1_norm; exact_nodes=false) -> Float64

A-priori (not measured) bound on the floating-point error of every node value and its phase
rotation, `max(64, 8N + 8*log2(M)) * eps * ||h||_1`, to first order in `u = eps/2`:

- **FFT, `<= 5.9*log2(M)*eps*||h||_1`.** Each of the `log2(M)` radix-2 levels multiplies a path from
  `h[n]` to `H[k]` by one twiddle and one addition: `sqrt(2)*γ_2 + μ + u <= 5.9u` for twiddles with
  `μ <= 2u`, where `sqrt(2)*γ_2` bounds a complex product because each of its two parts sums two rounded real
  products. Summing `|h[n]|` over the paths gives `||h||_1`; the real-input split step at most doubles it.
  It assumes a Cooley-Tukey/Stockham power-of-two FFT with directly evaluated twiddles, which `FFTL.jl` is (`cispi` tables, radices 2/4/8/16).
- **Everything else, `<= 8N*eps*||h||_1`.** Direct endpoint sums (`~2.1N*eps`), or node rounding plus the
  `cis(w*c2)` rotation (`~4.8N*eps`), plus `Float64.(h)` conversion (`<= 0.5*eps`).

`exact_nodes=true` drops the FFT term.
"""
function _fp_pad(N::Int, M::Int, l1_norm::Float64; exact_nodes::Bool=false)::Float64
    l1_norm > 0.0 || return 0.0
    log2M = exact_nodes ? 0.0 : ceil(Float64, log2(Float64(M)))
    return nextfloat(max(64.0, 8.0 * Float64(N) + 8.0 * log2M) * eps(Float64) * l1_norm)
end

"""
    bound_fir_band_continuous(h, w_lo_rad, w_hi_rad; n_fft=0, exact_nodes=false) -> ContinuousBandBound

Compute mathematically guaranteed continuous-frequency upper and lower magnitude bounds
over every `ω ∈ [w_lo_rad, w_hi_rad] ⊆ [0, π]` for real causal FIR `h`.
Evaluates exact band endpoints `[w_lo_rad, w_hi_rad]` plus all interior FFTL grid points so
every subinterval has width `<= 2π / n_fft` with zero out-of-band transition spillover.

Soundness applies to `Float64.(h)` (exact with 0 conversion error for fixed-point taps up to
53 bits such as `Q1.15`, `Q1.23`, `Q1.31`; for `BigFloat`/`Int128` inputs the `<= 0.5*eps*||h||_1`
conversion error is strictly absorbed by `fp_pad`). Internal arithmetic uses directed outward
rounding (`nextfloat`/`prevfloat`; Rump, 2010); use `summarize_continuous_bound` for single-pass
decimal reporting combining ABNT NBR 5891:2014 (nominal fields) with outward rounding (bounds).

By default the interior nodes come from `FFTL.jl` and are covered by the a-priori FFT error term of
`_fp_pad`. `exact_nodes=true` evaluates them directly in `BigFloat(128)` on the same grid, with no FFT
library in the trusted base (`O(N*n_fft)`; for external audits).
"""
function bound_fir_band_continuous(
    h::AbstractVector{<:Real},
    w_lo_rad::Real,
    w_hi_rad::Real;
    n_fft::Int=0,
    exact_nodes::Bool=false,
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

    # Assemble exact ordered nodes: w_lo, all interior grid points w_k ∈ (w_lo, w_hi), and w_hi
    k_first = floor(Int, w_lo / dw) + 1
    k_last = ceil(Int, w_hi / dw) - 1
    k_first = max(k_first, 1)
    k_last = min(k_last, (M >> 1) - 1)

    k_in = [k0 for k0 in k_first:k_last if w_lo + 1e-14 < Float64(k0) * dw < w_hi - 1e-14]
    nodes_w = Float64.(k_in) .* dw
    nodes_H = if exact_nodes
        _eval_fir_nodes_exact(h64, nodes_w)
    else
        ws = SpectralWorkspace(M)
        eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, h64)[k_in .+ 1]
    end
    pushfirst!(nodes_w, w_lo)
    pushfirst!(nodes_H, _eval_fir_single_omega(h64, w_lo))
    if w_hi > w_lo
        push!(nodes_w, w_hi)
        push!(nodes_H, _eval_fir_single_omega(h64, w_hi))
    end

    fp_pad = _fp_pad(N, M, lc.l1_norm; exact_nodes=exact_nodes)

    grid_max = 0.0
    grid_min = Inf
    @inbounds for v in nodes_H
        m = abs(v)
        m > grid_max && (grid_max = m)
        m < grid_min && (grid_min = m)
    end

    # Maximum subinterval width (<= dw, == 0 when w_lo == w_hi), rounded upward (Rump, 2010)
    max_step = 0.0
    @inbounds for j in 1:(length(nodes_w) - 1)
        step_j = nodes_w[j + 1] - nodes_w[j]
        step_j > max_step && (max_step = step_j)
    end
    max_step_up = max_step > 0.0 ? nextfloat(nextfloat(max_step)) : 0.0

    m1_analytic = (max_step_up > 0.0 && lc.l1_deriv > 0.0) ?
        nextfloat(0.5 * max_step_up * lc.l1_deriv) : 0.0
    m2_analytic = (max_step_up > 0.0 && lc.l2_second_deriv > 0.0) ?
        nextfloat(nextfloat(nextfloat(max_step_up * max_step_up) / 8.0) * lc.l2_second_deriv) : 0.0
    m1 = (m1_analytic == 0.0 && fp_pad == 0.0) ? 0.0 : nextfloat(m1_analytic + fp_pad)
    m2 = (m2_analytic == 0.0 && fp_pad == 0.0) ? 0.0 : nextfloat(m2_analytic + fp_pad)

    # Exact continuous upper bound (Rump, 2010):
    # |H(ω)| <= min(grid_max + m1, grid_max + m2)
    u1 = (grid_max == 0.0 && m1 == 0.0) ? 0.0 : nextfloat(grid_max + m1)
    u2 = (grid_max == 0.0 && m2 == 0.0) ? 0.0 : nextfloat(grid_max + m2)
    upper_mag = min(u1, u2)

    # Exact continuous lower bound: max of 1st-order Lipschitz and 2nd-order phase-centered chord bound
    chord_min = grid_min
    if length(nodes_w) >= 2
        chord_min = Inf
        @inbounds for j in 1:(length(nodes_w) - 1)
            a = nodes_H[j] * cis(nodes_w[j] * lc.c2)
            b = nodes_H[j + 1] * cis(nodes_w[j + 1] * lc.c2)
            d = b - a
            den = abs2(d)
            t = den > 1e-30 * max(abs2(a), abs2(b), 1e-30) ? clamp(-real(a * conj(d)) / den, 0.0, 1.0) : 0.0
            cm = abs(a + t * d)
            cm < chord_min && (chord_min = cm)
        end
    end
    l1_low = grid_min > m1 ? prevfloat(grid_min - m1) : 0.0
    l2_low = chord_min > m2 ? prevfloat(chord_min - m2) : 0.0
    lower_mag = max(0.0, l1_low, l2_low)

    upper_db = _db_outward(upper_mag, RoundUp)
    lower_db = _db_outward(lower_mag, RoundDown)
    atten_db = -upper_db
    ripple_db = lower_mag > 0.0 ? max(0.0, _db_ratio_up(upper_mag, lower_mag)) : Inf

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
    certify_fir_stopband_continuous(h, w_lo_rad, w_hi_rad, min_atten_db; n_fft=0, max_n_fft=4_194_304) -> NamedTuple

Verify rigorously that `20*log10(|H(e^{jω})|) <= -min_atten_db` for EVERY continuous
`ω ∈ [w_lo_rad, w_hi_rad]` (not merely on discrete FFT bins).

When `n_fft == 0`, sizes `M` adaptively from `L_2(h; c_2)` so the 2nd-order Peano margin
satisfies `m2 <= 0.05 * 10^(-min_atten_db/20)` (capped at `max_n_fft`), preventing false
rejections on deep stopbands where `L_2 = Θ(N^2)` cancels a fixed `O(N)` grid size.
"""
function certify_fir_stopband_continuous(
    h::AbstractVector{<:Real},
    w_lo_rad::Real,
    w_hi_rad::Real,
    min_atten_db::Real;
    n_fft::Int=0,
    max_n_fft::Int=4_194_304,
)
    req = Float64(min_atten_db)
    isfinite(req) || throw(ArgumentError("min_atten_db must be finite"))
    M_use = n_fft
    if M_use <= 0
        N = length(h)
        lc = fir_lipschitz_constants(h)
        if lc.l2_second_deriv > 0.0
            a_req = 10.0^(-req / 20.0)
            eps_tol = max(0.05 * a_req, 1e-12 * max(lc.l1_norm, 1.0))
            m_needed_f = 2.0 * Float64(π) * sqrt(lc.l2_second_deriv / (8.0 * eps_tol))
            m_cap = next_pow2(max(max_n_fft, 4096, 16 * N))
            M_use = m_needed_f >= Float64(m_cap) ?
                m_cap :
                next_pow2(max(4096, 16 * N, ceil(Int, m_needed_f)))
        end
    end
    b = bound_fir_band_continuous(h, w_lo_rad, w_hi_rad; n_fft=M_use)
    return (
        passed=(b.continuous_stopband_atten_db >= req),
        bound=b,
        margin_db=(b.continuous_stopband_atten_db - req),
    )
end

"""
    summarize_continuous_bound(b::ContinuousBandBound; digits::Int=4) -> ContinuousBoundSummary

Produce a single-pass metrological decimal summary of `b`:
- Nominal descriptors (`grid_max_mag`, `grid_min_mag`, `dw_rad`) use **ABNT NBR 5891:2014**
  convergent round-half-to-even (`RoundNearest`).
- Rigorous continuous bounds (`margin_*`, `continuous_upper_db`, `continuous_passband_ripple_db`)
  round strictly upward (`RoundUp`), while lower bounds (`continuous_lower_db`,
  `continuous_stopband_atten_db`) round strictly downward (`RoundDown`) per IEEE Std 754-2019
  and Rump (2010), preventing decimal formatting from invalidating a verified guarantee.
"""
function summarize_continuous_bound(b::ContinuousBandBound; digits::Int=4)::ContinuousBoundSummary
    digits >= 0 || throw(ArgumentError("digits must be non-negative"))
    return ContinuousBoundSummary(
        digits,
        "ABNT NBR 5891:2014 (RoundNearest / half-to-even)",
        "IEEE Std 754-2019 & Rump (2010) outward rounding (RoundUp/RoundDown)",
        _round_decimal_safe(b.grid_max_mag, RoundNearest, digits),
        _round_decimal_safe(b.grid_min_mag, RoundNearest, digits),
        _round_decimal_safe(b.dw_rad, RoundNearest, digits),
        _round_decimal_safe(b.margin_1st_order, RoundUp, digits),
        _round_decimal_safe(b.margin_2nd_order, RoundUp, digits),
        _round_decimal_safe(b.continuous_upper_db, RoundUp, digits),
        _round_decimal_safe(b.continuous_lower_db, RoundDown, digits),
        _round_decimal_safe(b.continuous_stopband_atten_db, RoundDown, digits),
        _round_decimal_safe(b.continuous_passband_ripple_db, RoundUp, digits),
    )
end

end # module ContinuousBounds
