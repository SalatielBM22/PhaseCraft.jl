# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module FilipRemez

using LinearAlgebra

export RemezBand,
    FilipRemezResult,
    design_filip_remez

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
end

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
        0.0 <= b.w_lo < b.w_hi <= π || throw(ArgumentError("Band $idx invalid edges [$(b.w_lo), $(b.w_hi)]"))
        b.w_lo > prev_hi || throw(ArgumentError("Remez bands must be strictly disjoint and ordered"))
        prev_hi = b.w_hi
        if ftype in (:type2, :type3) && b.w_hi >= π - 1e-12 && abs(b.desired(π)) > 1e-12
            throw(ArgumentError("Structural zero at w = pi forbids non-zero desired gain for $ftype"))
        end
        if ftype in (:type3, :type4) && b.w_lo <= 1e-12 && abs(b.desired(0.0)) > 1e-12
            throw(ArgumentError("Structural zero at w = 0 forbids non-zero desired gain for $ftype"))
        end
    end
end

function _barycentric_weights(x::Vector{T})::Vector{T} where {T<:AbstractFloat}
    m = length(x)
    w = ones(T, m)
    @inbounds for k in 1:m
        p = one(T)
        xk = x[k]
        for j in 1:m
            j == k && continue
            p *= T(2) * (xk - x[j])
        end
        w[k] = inv(p)
    end
    mx = maximum(abs, w)
    mx > zero(T) && (w ./= mx)
    return w
end

function _barycentric_eval(xq::T, x_nodes::Vector{T}, y_nodes::Vector{T}, b_weights::Vector{T})::T where {T<:AbstractFloat}
    num = zero(T)
    den = zero(T)
    @inbounds for k in eachindex(x_nodes)
        d = xq - x_nodes[k]
        abs(d) <= eps(T) * T(16) && return y_nodes[k]
        t = b_weights[k] / d
        num += t * y_nodes[k]
        den += t
    end
    return num / den
end

function _colleague_proxy_extrema(err_fn::Function, a::T, b::T; n_proxy::Int=8)::Vector{T} where {T<:AbstractFloat}
    mid = (a + b) / T(2)
    half = (b - a) / T(2)
    half <= eps(T) * T(64) && return T[]

    fvals = T[err_fn(mid + half * cos(T(j) * T(π) / T(n_proxy))) for j in 0:n_proxy]
    c = zeros(T, n_proxy + 1)
    @inbounds for k in 0:n_proxy
        s = T(0.5) * fvals[1] + T(0.5) * (isodd(k) ? -fvals[end] : fvals[end])
        for j in 1:(n_proxy - 1)
            s += fvals[j + 1] * cos(T(k * j) * T(π) / T(n_proxy))
        end
        ck = (T(2) / T(n_proxy)) * s
        c[k + 1] = (k == 0 || k == n_proxy) ? T(0.5) * ck : ck
    end

    deg = n_proxy - 1
    d = zeros(T, deg + 1)
    d[deg + 1] = T(2) * T(n_proxy) * c[n_proxy + 1]
    deg >= 1 && (d[deg] = T(2) * T(n_proxy - 1) * c[n_proxy])
    for k in (deg - 1):-1:1
        d[k] = d[k + 2] + T(2) * T(k) * c[k + 1]
    end
    d[1] *= T(0.5)

    lead = deg + 1
    scale_d = maximum(abs, d)
    scale_d <= eps(T) * T(16) && return T[]
    while lead > 2 && abs(d[lead]) <= T(1e-12) * scale_d
        lead -= 1
    end
    m = lead - 1
    m < 1 && return T[]

    roots_u = if m == 1
        r0 = -Float64(d[1]) / Float64(d[2])
        abs(r0) <= 1.0 ? [r0] : Float64[]
    else
        C = zeros(Float64, m, m)
        C[1, 2] = 1.0
        for j in 2:(m - 1)
            C[j, j - 1] = 0.5
            C[j, j + 1] = 0.5
        end
        C[m, m - 1] = 0.5
        inv_2dm = 1.0 / (2.0 * Float64(d[m + 1]))
        for j in 1:m
            C[m, j] -= Float64(d[j]) * inv_2dm
        end
        Float64[real(z) for z in eigvals(C) if abs(imag(z)) < 1e-6 && -1.0 <= real(z) <= 1.0]
    end

    out = T[]
    for u in roots_u
        xq = clamp(mid + half * T(u), a, b)
        h_br = min(half * T(0.05), min(xq - a, b - xq))
        if h_br > eps(T) * T(16)
            xl, xm, xr = xq - h_br, xq, xq + h_br
            for _ in 1:6
                el, em, er = abs(err_fn(xl)), abs(err_fn(xm)), abs(err_fn(xr))
                denom = (xl - xm) * (el - er) - (xl - xr) * (el - em)
                if abs(denom) > eps(T) * T(16)
                    num = (xl - xm)^2 * (el - er) - (xl - xr)^2 * (el - em)
                    x_new = clamp(xl - T(0.5) * num / denom, a, b)
                    abs(err_fn(x_new)) >= em && (xm = x_new)
                end
                h_br *= T(0.4)
                xl, xr = max(a, xm - h_br), min(b, xm + h_br)
            end
            xq = xm
        end
        push!(out, xq)
    end
    return out
end

function _recover_cosine_coeffs_clenshaw(P_eval::Function, L::Int, ::Type{T})::Vector{T} where {T<:AbstractFloat}
    vals = T[P_eval(cos(T(j) * T(π) / T(L))) for j in 0:L]
    a = zeros(T, L + 1)
    @inbounds for k in 0:L
        s = T(0.5) * vals[1] + T(0.5) * (isodd(k) ? -vals[end] : vals[end])
        for j in 1:(L - 1)
            s += vals[j + 1] * cos(T(k * j) * T(π) / T(L))
        end
        ak = (T(2) / T(L)) * s
        a[k + 1] = (k == 0 || k == L) ? T(0.5) * ak : ak
    end
    return a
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

function _init_reference_nodes(x_bands::Vector{Tuple{T, T, RemezBand}}, n_ref::Int)::Vector{T} where {T<:AbstractFloat}
    total_len = sum(xb[2] - xb[1] for xb in x_bands)
    counts = Int[]
    rem = n_ref
    for (idx, (xa, xb, _)) in enumerate(x_bands)
        if idx == length(x_bands)
            push!(counts, rem)
        else
            k = clamp(round(Int, n_ref * Float64((xb - xa) / total_len)), 2, rem - 2 * (length(x_bands) - idx))
            push!(counts, k)
            rem -= k
        end
    end
    x_ref = T[]
    for (idx, (xa, xb, _)) in enumerate(x_bands)
        k = counts[idx]
        for j in 0:(k - 1)
            u = k == 1 ? T(0.5) : T(0.5) * (one(T) - cos(T(j) * T(π) / T(k - 1)))
            push!(x_ref, xa + u * (xb - xa))
        end
    end
    return sort!(x_ref)
end

function _solve_filip_core(
    n_taps::Int,
    bands::Vector{RemezBand},
    ftype::Symbol,
    L::Int,
    ::Type{T};
    max_iter::Int=60,
    tol::Float64=1e-9,
)::FilipRemezResult{T} where {T<:AbstractFloat}
    n_ref = L + 2
    x_bands = Tuple{T, T, RemezBand}[]
    for b in reverse(bands)
        w_lo = (ftype in (:type3, :type4) && b.w_lo == 0.0) ? 1e-6 : b.w_lo
        w_hi = (ftype in (:type2, :type3) && b.w_hi >= π - 1e-12) ? π - 1e-6 : b.w_hi
        push!(x_bands, (cos(T(w_hi)), cos(T(w_lo)), b))
    end
    x_ref = _init_reference_nodes(x_bands, n_ref)

    function eval_dw_hat(x::T)
        w = acos(clamp(x, -one(T), one(T)))
        q = _q_factor(ftype, w)
        wf = Float64(w)
        for (xa, xb, b) in x_bands
            if xa - T(1e-12) <= x <= xb + T(1e-12)
                return (T(b.desired(wf)) / q, T(b.weight(wf)) * q)
            end
        end
        b = x_bands[1][3]
        return (T(b.desired(wf)) / q, T(b.weight(wf)) * q)
    end

    rho, max_err, gap, iters = zero(T), T(Inf), Inf, 0
    x_interp, y_interp, bw_interp = x_ref[1:(L + 1)], zeros(T, L + 1), ones(T, L + 1)

    for iter in 1:max_iter
        iters = iter
        bw = _barycentric_weights(x_ref)
        D_ref = Vector{T}(undef, n_ref)
        W_ref = Vector{T}(undef, n_ref)
        @inbounds for k in 1:n_ref
            D_ref[k], W_ref[k] = eval_dw_hat(x_ref[k])
        end
        num = zero(T); den = zero(T)
        @inbounds for k in 1:n_ref
            sgn = isodd(k) ? one(T) : -one(T)
            num += bw[k] * D_ref[k]
            den += sgn * bw[k] / W_ref[k]
        end
        rho = num / den

        x_interp = x_ref[1:(L + 1)]
        y_interp = T[D_ref[k] - (isodd(k) ? one(T) : -one(T)) * rho / W_ref[k] for k in 1:(L + 1)]
        bw_interp = _barycentric_weights(x_interp)

        err_fn(x::T) = begin
            Dh, Wh = eval_dw_hat(x)
            Wh * (Dh - _barycentric_eval(x, x_interp, y_interp, bw_interp))
        end

        cand_x = T[]
        for (xa, xb, _) in x_bands
            pts = T[xa]
            for xr in x_ref; (xa < xr < xb) && push!(pts, xr); end
            push!(pts, xb); sort!(unique!(pts))
            push!(cand_x, xa, xb)
            for s in 1:(length(pts) - 1)
                append!(cand_x, _colleague_proxy_extrema(err_fn, pts[s], pts[s + 1]; n_proxy=8))
                push!(cand_x, T(0.5) * (pts[s] + pts[s + 1]))
            end
        end
        sort!(cand_x)
        uniq_x = T[cand_x[1]]
        for x in cand_x[2:end]; (x - uniq_x[end] > T(1e-11)) && push!(uniq_x, x); end
        uniq_e = T[err_fn(x) for x in uniq_x]

        alt_x, alt_e = T[], T[]
        for i in eachindex(uniq_x)
            ei = uniq_e[i]
            abs(ei) <= eps(T) * T(16) && continue
            if isempty(alt_x) || sign(ei) != sign(alt_e[end])
                push!(alt_x, uniq_x[i]); push!(alt_e, ei)
            elseif abs(ei) > abs(alt_e[end])
                alt_x[end] = uniq_x[i]; alt_e[end] = ei
            end
        end
        while length(alt_x) > n_ref
            if length(alt_x) == n_ref + 1
                if abs(alt_e[1]) < abs(alt_e[end])
                    popfirst!(alt_x); popfirst!(alt_e)
                else
                    pop!(alt_x); pop!(alt_e)
                end
            else
                idx = argmin([min(abs(alt_e[i]), abs(alt_e[i + 1])) for i in 1:(length(alt_e) - 1)])
                deleteat!(alt_x, idx:(idx + 1)); deleteat!(alt_e, idx:(idx + 1))
            end
        end

        max_err = isempty(alt_e) ? abs(rho) : maximum(abs, alt_e)
        gap = abs(rho) > zero(T) ? Float64((max_err - abs(rho)) / abs(rho)) : Float64(max_err)
        length(alt_x) == n_ref && (x_ref = alt_x)
        (gap < tol && iter >= 2) && break
    end

    a_cos = _recover_cosine_coeffs_clenshaw(x -> _barycentric_eval(x, x_interp, y_interp, bw_interp), L, T)
    taps_T = _taps_from_cosine_poly(a_cos, ftype, n_taps)
    omegas_ext = sort!(Float64[acos(clamp(Float64(x), -1.0, 1.0)) for x in x_ref])
    return FilipRemezResult{T}(
        taps_T, Float64.(taps_T), ftype, Float64(abs(rho)), Float64(max_err),
        gap, iters, T === Float64 ? 53 : precision(BigFloat), omegas_ext,
    )
end

"""
    design_filip_remez(n_taps, bands; symmetry=:even, max_iter=60, tol=1e-9,
                       target_stopband_delta=1e-3, precision_bits=0) -> FilipRemezResult

Filip (2016, ACM TOMS 43(1)) Improved Parks-McClellan / Remez Exchange across Linear-Phase
Types I-IV with automatic `BigFloat(256)` promotion when `target_stopband_delta < 1e-8`.
"""
function design_filip_remez(
    n_taps::Int,
    bands::AbstractVector{RemezBand};
    symmetry::Symbol=:even,
    max_iter::Int=60,
    tol::Float64=1e-9,
    target_stopband_delta::Float64=1e-3,
    precision_bits::Int=0,
)
    ftype, L = _classify_type(n_taps, symmetry)
    _validate_bands(bands, ftype)
    if (precision_bits > 64) || (target_stopband_delta < 1e-8)
        bits = max(precision_bits, 256)
        return setprecision(BigFloat, bits) do
            _solve_filip_core(n_taps, collect(bands), ftype, L, BigFloat; max_iter=max_iter, tol=tol)
        end
    end
    r = _solve_filip_core(n_taps, collect(bands), ftype, L, Float64; max_iter=max_iter, tol=tol)
    # Float64 exchange breaks down once the minimax error nears ~1e-6 (leveling gap ~1e16): redo in BigFloat(256)
    (isfinite(r.leveling_gap) && r.leveling_gap <= 1e-3) && return r
    return setprecision(BigFloat, 256) do
        _solve_filip_core(n_taps, collect(bands), ftype, L, BigFloat; max_iter=max_iter, tol=tol)
    end
end

end # module FilipRemez
