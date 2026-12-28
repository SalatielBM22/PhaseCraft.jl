# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module FilipRemez
# Parks-McClellan exchange after Filip (2016) and Pachón & Trefethen (2009; read as Oxford report 08/20, 2008).
# From both: the levelled error and the second barycentric formula share one weight vector over all L + 2 nodes, and a new
# reference keeps the global extremum. From Filip (2016): approximate Fekete points and reference scaling as the start, and
# the condition number of the numerator of the levelled error. From the report: weights summed as logarithms, and the
# one-point exchange as a fallback.
# Different from both: nodes live in angular omega with half-angle cosine differences, extrema come from a dense scan with
# parabolic/golden refinement (not from colleague-matrix eigenvalues), local extrema below the levelled error stay
# candidates, and only the taps are computed again in 128 bits when the exchange is level and the Float64 taps are not.

using LinearAlgebra

export RemezBand,
    FilipRemezResult,
    design_filip_remez,
    design_remez_lowpass,
    design_remez_highpass,
    design_remez_bandpass,
    design_remez_bandstop,
    design_remez_multiband,
    design_remez_differentiator,
    design_remez_hilbert

"""
    RemezBand(w_lo, w_hi, desired, weight)

Disjoint normalized-frequency band `[w_lo, w_hi] ⊂ [0, pi]` (rad/sample).
"""
struct RemezBand
    w_lo::Float64
    w_hi::Float64
    desired::Function
    weight::Function
end

RemezBand(w_lo::Real, w_hi::Real, desired::Real, weight::Real) =
    RemezBand(Float64(w_lo), Float64(w_hi), _ -> Float64(desired), _ -> Float64(weight))

struct FilipRemezResult{T<:AbstractFloat}
    taps::Vector{T}
    taps_f64::Vector{Float64}
    filter_type::Symbol
    delta::Float64
    max_error::Float64
    leveling_gap::Float64
    iterations::Int
    precision_bits::Int
    extrema_omega::Vector{Float64}
    used_single_exchange::Bool
end

FilipRemezResult{T}(taps, taps_f64, filter_type, delta, max_error, leveling_gap, iterations, precision_bits, extrema_omega) where {T<:AbstractFloat} =
    FilipRemezResult{T}(taps, taps_f64, filter_type, delta, max_error, leveling_gap, iterations, precision_bits, extrema_omega, false)

function _classify_type(n_taps::Int, symmetry::Symbol)::Tuple{Symbol, Int}
    n_taps >= 3 || throw(ArgumentError("n_taps must be >= 3"))
    if symmetry == :even
        return isodd(n_taps) ? (:type1, (n_taps - 1) >> 1) : (:type2, (n_taps >> 1) - 1)
    elseif symmetry == :odd
        if isodd(n_taps)
            n_taps >= 5 || throw(ArgumentError("Type-III FIR requires odd n_taps >= 5"))
            return (:type3, (n_taps - 3) >> 1)
        end
        return (:type4, (n_taps >> 1) - 1)
    end
    throw(ArgumentError("symmetry must be :even or :odd"))
end

@inline function _q_factor(ftype::Symbol, w::T) where {T<:AbstractFloat}
    ftype == :type1 && return one(T)
    ftype == :type2 && return cos(w / T(2))
    ftype == :type3 && return sin(w)
    return sin(w / T(2))
end

function _validate_bands(bands::AbstractVector{RemezBand}, ftype::Symbol)
    !isempty(bands) || throw(ArgumentError("At least one RemezBand is required"))
    prev_hi = -1.0
    for (idx, b) in enumerate(bands)
        0.0 <= b.w_lo < b.w_hi <= Float64(π) + 1e-15 ||
            throw(ArgumentError("Band $idx invalid edges [$(b.w_lo), $(b.w_hi)]"))
        b.w_lo > prev_hi || throw(ArgumentError("Remez bands must be strictly disjoint and ordered"))
        prev_hi = b.w_hi
        if ftype in (:type2, :type3) && b.w_hi >= π - 1e-12 && abs(b.desired(π)) > 1e-12
            throw(ArgumentError("Structural zero at w = pi forbids non-zero desired gain for $ftype (pass auto_adjust_parity=true to promote order by +1)"))
        end
        if ftype in (:type3, :type4) && b.w_lo <= 1e-12 && abs(b.desired(0.0)) > 1e-12
            throw(ArgumentError("Structural zero at w = 0 forbids non-zero desired gain for $ftype"))
        end
    end
end

function _resolve_parity(n_taps::Int, bands::AbstractVector{RemezBand}, symmetry::Symbol, auto_adjust_parity::Bool)
    ftype, L = _classify_type(n_taps, symmetry)
    if auto_adjust_parity && ftype in (:type2, :type3)
        hits_nyq = any(b -> b.w_hi >= π - 1e-12 && abs(b.desired(π)) > 1e-12, bands)
        if hits_nyq
            n_taps += 1
            ftype, L = _classify_type(n_taps, symmetry)
        end
    end
    _validate_bands(bands, ftype)
    return n_taps, ftype, L
end

# Cancellation-free cosine difference using half-angle s2 = sin^2(w/2), c2 = cos^2(w/2):
# cos(w_k) - cos(w_j) = 2*(s2_j - s2_k) near w=0 and 2*(c2_k - c2_j) near w=pi.
@inline function _cos_diff(s2k::T, c2k::T, s2j::T, c2j::T)::T where {T<:AbstractFloat}
    return (s2k > T(0.5) && s2j > T(0.5)) ? T(2) * (c2k - c2j) : T(2) * (s2j - s2k)
end

function _half_angle_sq(w::Vector{T}) where {T<:AbstractFloat}
    n = length(w)
    s2 = Vector{T}(undef, n)
    c2 = Vector{T}(undef, n)
    half = T(0.5)
    @inbounds for k in 1:n
        sh, ch = sincos(w[k] * half)
        s2[k] = sh * sh
        c2[k] = ch * ch
    end
    return s2, c2
end

function _barycentric_weights_omega(s2::Vector{T}, c2::Vector{T})::Vector{T} where {T<:AbstractFloat}
    m = length(s2)
    w = Vector{T}(undef, m)
    if T === Float64
        logs = Vector{Float64}(undef, m)
        sgns = Vector{Float64}(undef, m)
        @inbounds for k in 1:m
            lp = 0.0
            sg = 1.0
            sk, ck = s2[k], c2[k]
            for j in 1:m
                j == k && continue
                d = _cos_diff(sk, ck, s2[j], c2[j])
                lp += log(max(abs(d), floatmin(Float64)))
                d < 0.0 && (sg = -sg)
            end
            logs[k] = lp
            sgns[k] = sg
        end
        lp_min = minimum(logs)
        @inbounds for k in 1:m
            w[k] = sgns[k] * exp(lp_min - logs[k])
        end
        return w
    end
    @inbounds for k in 1:m
        p = one(T)
        sk, ck = s2[k], c2[k]
        for j in 1:m
            j == k && continue
            p *= _cos_diff(sk, ck, s2[j], c2[j])
        end
        w[k] = p == zero(T) ? zero(T) : inv(p)
    end
    mx = maximum(abs, w)
    mx > zero(T) && (w ./= mx)
    return w
end

function _barycentric_eval_omega(
    wq::T,
    w_nodes::Vector{T},
    s2_nodes::Vector{T},
    c2_nodes::Vector{T},
    y_nodes::Vector{T},
    b_weights::Vector{T},
    tol_w::T,
)::T where {T<:AbstractFloat}
    sh, ch = sincos(wq * T(0.5))
    s2q, c2q = sh * sh, ch * ch
    num = zero(T)
    den = zero(T)
    @inbounds for k in eachindex(w_nodes)
        if abs(wq - w_nodes[k]) <= tol_w
            return y_nodes[k]
        end
        d = _cos_diff(s2q, c2q, s2_nodes[k], c2_nodes[k])
        d == zero(T) && return y_nodes[k]
        t = b_weights[k] / d
        num += t * y_nodes[k]
        den += t
    end
    return den == zero(T) ? y_nodes[1] : num / den
end

function _taps_from_cosine_poly(a::Vector{T}, ftype::Symbol, n_taps::Int)::Vector{T} where {T<:AbstractFloat}
    L = length(a) - 1
    h = zeros(T, n_taps)
    if ftype == :type1
        h[L + 1] = a[1]
        for k in 1:L
            v = a[k + 1] / T(2)
            h[L + 1 - k] = v; h[L + 1 + k] = v
        end
    elseif ftype == :type2
        M = n_taps >> 1
        b = zeros(T, M)
        b[1] = a[1] + (L >= 1 ? a[2] / T(2) : zero(T))
        for m in 2:L; b[m] = (a[m] + a[m + 1]) / T(2); end
        M >= 2 && (b[M] = a[L + 1] / T(2))
        for m in 1:M
            v = b[m] / T(2)
            h[M - m + 1] = v; h[M + m] = v
        end
    elseif ftype == :type3
        M = (n_taps - 1) >> 1
        c = zeros(T, M)
        c[1] = a[1] - (L >= 2 ? a[3] / T(2) : zero(T))
        for m in 2:M
            c[m] = ((m - 1 <= L ? a[m] : zero(T)) - (m + 1 <= L ? a[m + 2] : zero(T))) / T(2)
        end
        for m in 1:M
            v = c[m] / T(2)
            h[M + 1 - m] = v; h[M + 1 + m] = -v
        end
    else # :type4
        M = n_taps >> 1
        d = zeros(T, M)
        d[1] = a[1] - (L >= 1 ? a[2] / T(2) : zero(T))
        for m in 2:L; d[m] = (a[m] - a[m + 1]) / T(2); end
        M >= 2 && (d[M] = a[L + 1] / T(2))
        for m in 1:M
            v = d[m] / T(2)
            h[M - m + 1] = v; h[M + m] = -v
        end
    end
    return h
end

# Real amplitude of (anti)symmetric taps at `w`: the response without its linear phase
function _amplitude(h::Vector{Float64}, ftype::Symbol, w::T)::T where {T<:AbstractFloat}
    n, wave = length(h), ftype in (:type1, :type2) ? cos : sin
    a = isodd(n) ? T(h[(n + 1) ÷ 2]) : zero(T)
    for j in 1:(n ÷ 2)
        a += 2 * T(h[j]) * wave(w * T(n + 1 - 2j) / 2)
    end
    return a
end

function _working_bands(bands::Vector{RemezBand}, ftype::Symbol, ::Type{T}) where {T<:AbstractFloat}
    return Tuple{T, T, RemezBand}[(
        (ftype in (:type3, :type4) && b.w_lo < 1e-7) ? T(1e-6) : T(b.w_lo),
        (ftype in (:type2, :type3) && b.w_hi > Float64(π) - 1e-7) ? T(π) - T(1e-6) : min(T(b.w_hi), T(π)),
        b,
    ) for b in bands]
end

# `w_start` is the first reference (uniform per band by default). With `level`, a result whose exchange is already level, no
# exchange runs: the weights, rho and the interpolated values are computed again in `T` at its reference, and then the taps.
function _solve_filip_core(
    n_taps::Int,
    bands::Vector{RemezBand},
    ftype::Symbol,
    L::Int,
    ::Type{T};
    max_iter::Int=60,
    max_single_iters::Int=40,
    tol::Float64=1e-9,
    w_start::Union{Nothing, Vector{Float64}}=nothing,
    level::Union{Nothing, FilipRemezResult}=nothing,
)::FilipRemezResult{T} where {T<:AbstractFloat}
    n_ref = L + 2
    pi_T = T(π)
    w_bands = _working_bands(bands, ftype, T)
    w_ref = w_start === nothing ? _init_reference_nodes_omega(w_bands, n_ref) : T.(w_start)
    band_eps = T === Float64 ? 1e-13 : eps(T) * T(1024)
    tol_w = T === Float64 ? 1e-13 : max(eps(T) * T(1024), T(1e-32))

    function eval_dw_hat_w(w::T)
        q = _q_factor(ftype, w)
        wf = Float64(w)
        best_b, best_dist = w_bands[1][3], T(Inf)
        @inbounds for (wa, wb, b) in w_bands
            if wa - band_eps <= w <= wb + band_eps
                return (T(b.desired(wf)) / q, T(b.weight(wf)) * q)
            end
            dist = w < wa ? wa - w : w - wb
            if dist < best_dist
                best_dist = dist
                best_b = b
            end
        end
        return (T(best_b.desired(wf)) / q, T(best_b.weight(wf)) * q)
    end

    function solve_ref_step(wr::Vector{T})
        s2r, c2r = _half_angle_sq(wr)
        bw = _barycentric_weights_omega(s2r, c2r)
        D_ref = Vector{T}(undef, n_ref)
        W_ref = Vector{T}(undef, n_ref)
        @inbounds for k in 1:n_ref
            D_ref[k], W_ref[k] = eval_dw_hat_w(wr[k])
        end
        num = zero(T); den = zero(T); mag = zero(T)
        @inbounds for k in 1:n_ref
            sgn = isodd(k) ? one(T) : -one(T)
            num += bw[k] * D_ref[k]
            mag += abs(bw[k] * D_ref[k])
            den += sgn * bw[k] / W_ref[k]
        end
        rho_k = den == zero(T) ? zero(T) : num / den
        # C_n = mag / |num| bounds the relative rounding error of rho by u C_n (Filip, 2016, Sec. 5.2.1), and a gap near that
        # level cannot shrink further. The factor 64 is empirical. This only stops the exchange: escalation has its own limit.
        floor_gap = num == zero(T) ? 0.0 : Float64(64 * eps(T) / 2 * mag / abs(num))
        # All L + 2 nodes: leaving out the one at a band edge is unstable (Filip, 2016, Sec. 5.2)
        y = T[D_ref[k] - (isodd(k) ? one(T) : -one(T)) * rho_k / W_ref[k] for k in 1:n_ref]
        e_ref = T[(isodd(k) ? one(T) : -one(T)) * rho_k for k in 1:n_ref]
        err_w(wq::T) = begin
            Dh, Wh = eval_dw_hat_w(wq)
            Wh * (Dh - _barycentric_eval_omega(wq, wr, s2r, c2r, y, bw, tol_w))
        end
        return rho_k, e_ref, s2r, c2r, y, bw, floor_gap, err_w
    end

    best_gap = Inf
    best_state = nothing
    prev_gap, prev2_gap, prev_abs_rho, stagnant = Inf, Inf, 0.0, 0
    iters = 0
    used_single = false
    need_single = false

    if level !== nothing
        w_ref = T.(level.extrema_omega)
        rho_k, _, s2r, c2r, y, bw, _, _ = solve_ref_step(w_ref)
        best_gap = max(level.max_error / level.delta - 1.0, 0.0)
        best_state = (w_ref, rho_k, abs(rho_k) * (1 + T(best_gap)), s2r, c2r, y, bw)
        iters, used_single, max_iter = level.iterations, level.used_single_exchange, 0
    end

    for iter in 1:max_iter
        iters = iter
        rho_k, e_ref, s2r, c2r, y, bw, floor_gap, err_w = solve_ref_step(w_ref)
        alt_w, alt_e, cand_w, cand_e = _scan_extrema_omega(err_w, w_bands, w_ref, rho_k, tol_w; grid_density=8)
        max_err = isempty(cand_e) ? abs(rho_k) : maximum(abs, cand_e)
        abs_rho = Float64(abs(rho_k))
        gap = abs_rho > 0.0 ? Float64((max_err - abs(rho_k)) / abs(rho_k)) : Float64(max_err)
        if best_state === nothing || (isfinite(gap) && gap < best_gap)
            best_gap = gap
            best_state = (copy(w_ref), rho_k, max_err, s2r, c2r, y, bw)
        end
        (isfinite(gap) && gap < max(tol, floor_gap) && iter >= 2) && break
        # De la Vallee Poussin: |rho| increases monotonically while shifting band-edge nodes even if gap spikes.
        progressed = (abs_rho > prev_abs_rho * (1.0 + 1e-10)) || (isfinite(gap) && gap < prev_gap * (1.0 - 1e-4))
        stagnant = progressed ? 0 : stagnant + 1
        two_cycle = iter >= 8 && isfinite(prev2_gap) && isfinite(gap) && abs(gap - prev2_gap) < 1e-4 * max(gap, 1e-12)
        prev2_gap, prev_gap, prev_abs_rho = prev_gap, gap, max(prev_abs_rho, abs_rho)
        if length(alt_w) != n_ref || two_cycle || stagnant >= 6
            need_single = true
            break
        end
        w_ref = alt_w
    end

    if need_single && best_gap > tol
        used_single = true
        w_ref = copy(best_state[1])
        for _ in 1:max_single_iters
            iters += 1
            rho_k, e_ref, s2r, c2r, y, bw, floor_gap, err_w = solve_ref_step(w_ref)
            _, _, cand_w, cand_e = _scan_extrema_omega(err_w, w_bands, w_ref, rho_k, tol_w; grid_density=8)
            max_err = isempty(cand_e) ? abs(rho_k) : maximum(abs, cand_e)
            gap = abs(rho_k) > zero(T) ? Float64((max_err - abs(rho_k)) / abs(rho_k)) : Float64(max_err)
            if isfinite(gap) && gap < best_gap
                best_gap = gap
                best_state = (copy(w_ref), rho_k, max_err, s2r, c2r, y, bw)
            end
            (isfinite(gap) && gap < max(tol, floor_gap)) && break
            next_w = _single_point_exchange(w_ref, e_ref, cand_w, cand_e, rho_k, tol_w)
            next_w === nothing && break
            w_ref = next_w
        end
    end

    w_best, rho_b, max_err_b, s2_b, c2_b, y_b, bw_b = best_state
    vals = T[_barycentric_eval_omega(T(j) * pi_T / T(L), w_best, s2_b, c2_b, y_b, bw_b, tol_w) for j in 0:L]
    a_cos = _dct1_from_vals(vals)
    taps_T = _taps_from_cosine_poly(a_cos, ftype, n_taps)
    taps64 = Float64.(taps_T)
    # An error at the rounding level of the target cannot be levelled further, and counts as level.
    goals = [(d=dq * _q_factor(ftype, w), wt=wq / _q_factor(ftype, w)) for (w, (dq, wq)) in zip(w_best, eval_dw_hat_w.(w_best))]
    top = maximum(g -> abs(g.d), goals)
    max_err_b <= 64 * eps(T) * top * minimum(g -> g.wt, goals) && (best_gap = 0.0)
    # A free transition band can reach thousands of times the passband, and the Float64 taps then lose the levelled error.
    # The gap reported is therefore that of these taps at the reference, and a loss there calls for more precision.
    for (w, g) in zip(w_best, goals)
        err = abs(g.d - _amplitude(taps64, ftype, w))
        gap = err <= 64 * eps(Float64) * top ? 0.0 : Float64(g.wt * err / max(abs(rho_b), T(floatmin(Float64)))) - 1.0
        best_gap = max(best_gap, gap)
    end
    return FilipRemezResult{T}(
        taps_T, taps64, ftype, Float64(abs(rho_b)), Float64(max_err_b),
        best_gap, iters, T === Float64 ? 53 : precision(BigFloat), Float64.(w_best), used_single,
    )
end

include("FilipRemezExtrema.jl")

end # module FilipRemez
