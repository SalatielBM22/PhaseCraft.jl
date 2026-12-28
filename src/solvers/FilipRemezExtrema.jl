# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Included by FilipRemez: start references (uniform, approximate Fekete points, reference scaling), extrema scan & parabolic/golden
# refinement, deterministic 1-point Remez exchange fallback, fast DCT-I, precision ladder,
# Type-II/III parity promotion, and LP/HP/BP/BS/Multiband/Diff/Hilbert helpers.

# Guaranteed >= 2 reference nodes per band with uniform spacing in angular omega. On one band that covers [0, pi] these are the
# Chebyshev nodes; with several bands the share of each band drifts from the final one as L grows (Filip, 2016, Table I).
function _init_reference_nodes_omega(w_bands::Vector{Tuple{T, T, RemezBand}}, n_ref::Int)::Vector{T} where {T<:AbstractFloat}
    n_bands = length(w_bands)
    n_ref >= 2 * n_bands || throw(ArgumentError(
        "n_taps too small for $n_bands bands: need at least $(2 * n_bands) reference nodes (got $n_ref)"
    ))
    total_len = sum(wb[2] - wb[1] for wb in w_bands)
    counts = Int[]
    rem = n_ref
    for (idx, (wa, wb, _)) in enumerate(w_bands)
        if idx == n_bands
            push!(counts, rem)
        else
            k = clamp(round(Int, n_ref * Float64((wb - wa) / total_len)), 2, rem - 2 * (n_bands - idx))
            push!(counts, k)
            rem -= k
        end
    end
    w_ref = T[]
    for (idx, (wa, wb, _)) in enumerate(w_bands)
        k = counts[idx]
        for j in 0:(k - 1)
            u = k == 1 ? T(0.5) : T(j) / T(k - 1)
            push!(w_ref, wa + u * (wb - wa))
        end
    end
    return sort!(w_ref)
end

# Approximate Fekete points (Filip, 2016, Alg. 2): the L + 2 points that a pivoted QR picks from the weighted cosine basis, sampled
# on L + 2 Chebyshev nodes of each band.
function _fekete_reference(w_bands::Vector{Tuple{Float64, Float64, RemezBand}}, n_ref::Int, ftype::Symbol)::Vector{Float64}
    w, wt = Float64[], Float64[]
    for (wa, wb, b) in w_bands
        ca, cb = cos(wa), cos(wb)
        for j in 0:(n_ref - 1)
            x = (ca + cb) / 2 + (ca - cb) / 2 * cospi(j / (n_ref - 1))
            push!(w, clamp(acos(clamp(x, -1.0, 1.0)), wa, wb))
            push!(wt, b.weight(w[end]) * _q_factor(ftype, w[end]))
        end
    end
    basis = [wt[i] * cos(k * w[i]) for k in 0:(n_ref - 1), i in eachindex(w)]
    return sort!(w[qr!(basis, ColumnNorm()).p[1:n_ref]])
end

# Reference scaling (Filip, 2016, Sec. 4.3): every band keeps the share of nodes that it has in the half-degree solution `old`. Here
# they are resampled by linear interpolation in the node index, instead of adding new nodes between the old ones.
function _scaled_reference(old::Vector{Float64}, w_bands::Vector{Tuple{Float64, Float64, RemezBand}}, n_ref::Int)::Vector{Float64}
    parts = [filter(w -> wa - 1e-9 <= w <= wb + 1e-9, old) for (wa, wb, _) in w_bands]
    share = [n_ref * length(p) / length(old) for p in parts]
    counts = max.(floor.(Int, share), 2)
    while sum(counts) < n_ref
        counts[argmax(share .- counts)] += 1
    end
    while sum(counts) > n_ref
        counts[argmax([c > 2 ? c - s : -Inf for (c, s) in zip(counts, share)])] -= 1
    end
    out = Float64[]
    for (p, c, (wa, wb, _)) in zip(parts, counts, w_bands)
        q = length(p) >= 2 ? p : [wa, wb]
        for t in range(1, length(q); length=c)
            k = min(floor(Int, t), length(q) - 1)
            push!(out, q[k] + (t - k) * (q[k + 1] - q[k]))
        end
    end
    return out
end

# Fekete points cost O(L^3), so above L = 300 (measured; the article suggests 500) the half-degree problem is solved first.
function _start_reference(bands::Vector{RemezBand}, ftype::Symbol, L::Int)::Vector{Float64}
    w_bands = _working_bands(bands, ftype, Float64)
    n_ref = L + 2
    uniform = _init_reference_nodes_omega(w_bands, n_ref)
    w = if L <= 300
        _fekete_reference(w_bands, n_ref, ftype)
    else
        half = L >> 1
        n_half = ftype == :type1 ? 2half + 1 : ftype == :type3 ? 2half + 3 : 2half + 2
        r = _solve_filip_core(n_half, bands, ftype, half, Float64; w_start=_start_reference(bands, ftype, half))
        _scaled_reference(r.extrema_omega, w_bands, n_ref)
    end
    # In a band of about 1e-8 rad the samples coincide, and an exchange over repeated nodes levels to a wrong filter
    return all(>(1e-13), diff(w)) ? w : uniform
end

# Safeguarded parabolic + golden-section peak refinement directly in angular omega (at most 8 evals).
function _refine_peak_omega(err_w::Function, w_l::T, w_m::T, w_r::T, e_m::T)::Tuple{T, T} where {T<:AbstractFloat}
    inv_phi = T(0.3819660112501051) # (3 - sqrt(5)) / 2
    a, b, xm, em_raw = w_l, w_r, w_m, e_m
    sg = sign(e_m)
    fm = abs(e_m)
    tol_br = eps(T) * T(64)
    ea, eb = sg * err_w(a), sg * err_w(b)
    for _ in 1:6
        (b - a) <= tol_br * max(one(T), abs(xm)) && break
        denom = (a - xm) * (ea - eb) - (a - b) * (ea - fm)
        xn = if abs(denom) > eps(T) * T(16)
            num = (a - xm)^2 * (ea - eb) - (a - b)^2 * (ea - fm)
            cand = a - T(0.5) * num / denom
            (a < cand < b) ? cand : (xm - a > b - xm ? xm - inv_phi * (xm - a) : xm + inv_phi * (b - xm))
        else
            xm - a > b - xm ? xm - inv_phi * (xm - a) : xm + inv_phi * (b - xm)
        end
        en_raw = err_w(xn)
        fn = sg * en_raw
        if fn >= fm
            xn < xm ? ((b, eb) = (xm, fm)) : ((a, ea) = (xm, fm))
            xm, em_raw, fm = xn, en_raw, fn
        else
            xn < xm ? ((a, ea) = (xn, fn)) : ((b, eb) = (xn, fn))
        end
    end
    return xm, em_raw
end

# Angular-omega grid per band (linear in omega, min 64 pts) merged with reference midpoints
# so neither ultra-narrow DC bands nor dense passband-edge Chebyshev layers are missed.
function _scan_extrema_omega(
    err_w::Function,
    w_bands::Vector{Tuple{T, T, RemezBand}},
    w_ref::Vector{T},
    rho::T,
    tol_w::T;
    grid_density::Int=8,
) where {T<:AbstractFloat}
    n_ref = length(w_ref)
    cand_w = T[]
    cand_e = T[]
    for (wa, wb, _) in w_bands
        ref_in = T[w for w in w_ref if wa - tol_w <= w <= wb + tol_w]
        n_pts = max(64, ceil(Int, grid_density * max(length(ref_in), 2)))
        wg = T[wa + (wb - wa) * T(j) / T(n_pts - 1) for j in 0:(n_pts - 1)]
        # A peak close to a band edge would hide inside the first or the last cell of the grid
        near = T[(wg[2] - wa) / T(2)^s for s in 1:8]
        pts = vcat(wg, ref_in, wa .+ near, wb .- near)
        for s in 1:(length(ref_in) - 1)
            push!(pts, T(0.5) * (ref_in[s] + ref_in[s + 1]))
        end
        sort!(pts)
        uniq = T[pts[1]]
        for w in pts[2:end]
            (w - uniq[end] > tol_w) && push!(uniq, w)
        end
        ev = T[err_w(w) for w in uniq]
        push!(cand_w, uniq[1]); push!(cand_e, ev[1])
        @inbounds for j in 2:(length(uniq) - 1)
            # Signed comparison: a small lobe beside a much larger one of opposite sign is still an extremum
            sg = sign(ev[j])
            aj = abs(ev[j])
            if aj >= sg * ev[j - 1] && aj >= sg * ev[j + 1] && aj > eps(T) * T(16)
                wr, er = _refine_peak_omega(err_w, uniq[j - 1], uniq[j], uniq[j + 1], ev[j])
                push!(cand_w, wr); push!(cand_e, er)
            end
        end
        length(uniq) >= 2 && (push!(cand_w, uniq[end]); push!(cand_e, ev[end]))
    end

    # Deduplicate candidates while keeping exact sign alternation with peak magnitude.
    perm = sortperm(cand_w)
    cw, ce = cand_w[perm], cand_e[perm]
    uw, ue = T[], T[]
    for i in eachindex(cw)
        if isempty(uw) || cw[i] - uw[end] > tol_w
            push!(uw, cw[i]); push!(ue, ce[i])
        elseif abs(ce[i]) > abs(ue[end])
            uw[end] = cw[i]; ue[end] = ce[i]
        end
    end

    alt_w, alt_e = T[], T[]
    for i in eachindex(uw)
        ei = ue[i]
        abs(ei) <= eps(T) * T(16) && continue
        if isempty(alt_w) || sign(ei) != sign(alt_e[end])
            push!(alt_w, uw[i]); push!(alt_e, ei)
        elseif abs(ei) > abs(alt_e[end])
            alt_w[end] = uw[i]; alt_e[end] = ei
        end
    end
    while length(alt_w) > n_ref
        if length(alt_w) == n_ref + 1
            if abs(alt_e[1]) < abs(alt_e[end])
                popfirst!(alt_w); popfirst!(alt_e)
            else
                pop!(alt_w); pop!(alt_e)
            end
        else
            # The pair whose larger peak is the smallest: the global extremum always stays
            idx = argmin([max(abs(alt_e[i]), abs(alt_e[i + 1])) for i in 1:(length(alt_e) - 1)])
            deleteat!(alt_w, idx:(idx + 1)); deleteat!(alt_e, idx:(idx + 1))
        end
    end
    return alt_w, alt_e, uw, ue
end

# Classic 1-point Remez exchange preserving strict length, monotonicity, and sign alternation.
function _single_point_exchange(
    w_ref::Vector{T},
    e_ref::Vector{T},
    cand_w::Vector{T},
    cand_e::Vector{T},
    rho::T,
    tol_w::T,
)::Union{Nothing, Vector{T}} where {T<:AbstractFloat}
    order = sortperm(abs.(cand_e); rev=true)
    thresh = abs(rho) * (one(T) + T(1e-12))
    for idx in order
        wp, ep = cand_w[idx], cand_e[idx]
        abs(ep) <= thresh && return nothing
        any(wk -> abs(wp - wk) <= tol_w, w_ref) && continue
        out = copy(w_ref)
        sp = sign(ep)
        if wp < w_ref[1]
            if sp == sign(e_ref[1])
                out[1] = wp
            else
                pushfirst!(out, wp); pop!(out)
            end
            return out
        elseif wp > w_ref[end]
            if sp == sign(e_ref[end])
                out[end] = wp
            else
                push!(out, wp); popfirst!(out)
            end
            return out
        else
            j = searchsortedlast(w_ref, wp)
            (1 <= j < length(w_ref)) || continue
            out[sp == sign(e_ref[j]) ? j : j + 1] = wp
            return out
        end
    end
    return nothing
end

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
            i < j && ((buf[i], buf[j]) = (buf[j], buf[i]))
            m = N2 >> 1
            while m >= 1 && j > m
                j -= m; m >>= 1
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
        return T[(k == 0 || k == L) ? T(0.5) * real(buf[k + 1]) * inv_L : real(buf[k + 1]) * inv_L for k in 0:L]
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

_min_transition_rad(bands::AbstractVector{RemezBand})::Float64 =
    length(bands) < 2 ? Inf : minimum(bands[i + 1].w_lo - bands[i].w_hi for i in 1:(length(bands) - 1))

"""
    design_filip_remez(n_taps, bands; symmetry=:even, max_iter=60, tol=1e-9,
                       target_stopband_delta=1e-3, target_stopband_db=0.0,
                       precision_bits=0, auto_adjust_parity=false) -> FilipRemezResult

Parks-McClellan exchange after Filip (2016, ACM TOMS 43(1), Article 7) and Pachón & Trefethen (2009, read as Oxford report
08/20 of 2008) for Linear-Phase Types I-IV, with nodes in angular omega. The levelled error and the second barycentric formula use
the same weights on all `L + 2` nodes. The first reference comes from approximate Fekete points for `L <= 300` and from reference
scaling above that; if the `Float64` exchange is not level from there, it starts again from uniform nodes.

Precision: `Float64` first. If only the taps lose the levelled error, they are computed again in `BigFloat(128)` at the same
reference; if the exchange does, it goes on in `BigFloat(128)` from the best `Float64` reference, and then starts again in `BigFloat(256)`. `precision_bits` in the result
is the precision of the taps, and `iterations` counts the exchange steps. Transitions under 2e-3 rad and
deep targets always get a `BigFloat` exchange.

Different from Filip (2016): extrema come from a dense scan with safeguarded parabolic/golden-section refinement, not from
colleague-matrix eigenvalues; a 2-cycle or a stall moves on to single-point exchanges; the stopping gap is relative to the
levelled error and much smaller. Throws `ErrorException` if the error is still not level to 1 percent.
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
    if precision_bits > 64
        bits = max(precision_bits, 128)
        return _require_level(setprecision(BigFloat, bits) do
            _solve_filip_core(n_eff, bvec, ftype, L, BigFloat; max_iter=max_iter, tol=tol)
        end)
    end
    need_bf256 = (sb_db > 180.0) || (target_stopband_delta < 1e-9)
    need_bf128 = (min_tr < 2e-3) || (sb_db > 140.0) || (target_stopband_delta < 1e-8)
    esc_tol = max(tol * 100.0, 1e-6)
    best = nothing
    better(r) = best === nothing || (isfinite(r.leveling_gap) && (!isfinite(best.leveling_gap) || r.leveling_gap < best.leveling_gap))
    if !need_bf256
        # The Float64 exchange also runs when its result may not be used: BigFloat(128) then starts from its reference
        w128 = _start_reference(bvec, ftype, L)
        gap128 = 1e-2
        for w_start in (w128, nothing)
            r64 = _solve_filip_core(n_eff, bvec, ftype, L, Float64; max_iter=max_iter, tol=tol, w_start=w_start)
            gap = r64.max_error / r64.delta - 1.0
            gap < gap128 && ((w128, gap128) = (r64.extrema_omega, gap))
            if need_bf128
                gap <= esc_tol && break
                continue
            end
            (isfinite(r64.leveling_gap) && r64.leveling_gap <= esc_tol) && return r64
            better(r64) && (best = r64)
            # The interpolant is ill-conditioned in the free transition bands, so a level exchange can still lose the taps in Float64
            gap <= esc_tol || continue
            r = setprecision(() -> _solve_filip_core(n_eff, bvec, ftype, L, BigFloat; level=r64), BigFloat, 128)
            r.leveling_gap <= esc_tol && return r
        end
        r128 = setprecision(BigFloat, 128) do
            _solve_filip_core(n_eff, bvec, ftype, L, BigFloat; max_iter=max_iter, tol=tol, w_start=w128)
        end
        better(r128) && (best = r128)
        (isfinite(r128.leveling_gap) && r128.leveling_gap <= esc_tol) && return r128
    end
    r256 = setprecision(BigFloat, 256) do
        _solve_filip_core(n_eff, bvec, ftype, L, BigFloat; max_iter=max_iter, tol=tol)
    end
    better(r256) && (best = r256)
    return _require_level(best)
end

function _require_level(r::FilipRemezResult)
    r.leveling_gap <= 1e-2 && return r
    big_tap, times = maximum(abs, r.taps_f64), round(1.0 + r.leveling_gap; sigdigits=3)
    cause = r.max_error > 1.01 * r.delta ? "the exchange did not converge" :
        "Float64 taps cannot hold it: the largest is $(round(big_tap; sigdigits=3)). Narrow a free transition band, use fewer taps or lower the weights"
    throw(ErrorException("Remez exchange did not level the error for n_taps = $(length(r.taps_f64)): " *
        "the largest error is $times times the declared $(round(r.delta; sigdigits=3)), and $cause"))
end

function design_remez_lowpass(n_taps::Int, wp::Real, ws::Real; pb_weight::Real=1.0, sb_weight::Real=1.0, auto_adjust_parity::Bool=false, kw...)
    0.0 < wp < ws < π || throw(ArgumentError("Lowpass requires 0 < wp < ws < pi"))
    return design_filip_remez(n_taps, [RemezBand(0.0, wp, 1.0, pb_weight), RemezBand(ws, Float64(π), 0.0, sb_weight)]; symmetry=:even, auto_adjust_parity=auto_adjust_parity, kw...)
end

function design_remez_highpass(n_taps::Int, ws::Real, wp::Real; sb_weight::Real=1.0, pb_weight::Real=1.0, auto_adjust_parity::Bool=false, kw...)
    0.0 < ws < wp < π || throw(ArgumentError("Highpass requires 0 < ws < wp < pi"))
    return design_filip_remez(n_taps, [RemezBand(0.0, ws, 0.0, sb_weight), RemezBand(wp, Float64(π), 1.0, pb_weight)]; symmetry=:even, auto_adjust_parity=auto_adjust_parity, kw...)
end

function design_remez_bandpass(n_taps::Int, ws1::Real, wp1::Real, wp2::Real, ws2::Real; w_s1::Real=1.0, w_p::Real=1.0, w_s2::Real=1.0, auto_adjust_parity::Bool=false, kw...)
    0.0 < ws1 < wp1 < wp2 < ws2 < π || throw(ArgumentError("Bandpass requires 0 < ws1 < wp1 < wp2 < ws2 < pi"))
    return design_filip_remez(n_taps, [RemezBand(0.0, ws1, 0.0, w_s1), RemezBand(wp1, wp2, 1.0, w_p), RemezBand(ws2, Float64(π), 0.0, w_s2)]; symmetry=:even, auto_adjust_parity=auto_adjust_parity, kw...)
end

function design_remez_bandstop(n_taps::Int, wp1::Real, ws1::Real, ws2::Real, wp2::Real; w_p1::Real=1.0, w_s::Real=1.0, w_p2::Real=1.0, auto_adjust_parity::Bool=false, kw...)
    0.0 < wp1 < ws1 < ws2 < wp2 < π || throw(ArgumentError("Bandstop requires 0 < wp1 < ws1 < ws2 < wp2 < pi"))
    return design_filip_remez(n_taps, [RemezBand(0.0, wp1, 1.0, w_p1), RemezBand(ws1, ws2, 0.0, w_s), RemezBand(wp2, Float64(π), 1.0, w_p2)]; symmetry=:even, auto_adjust_parity=auto_adjust_parity, kw...)
end

function design_remez_multiband(n_taps::Int, edges::AbstractVector{<:Real}, gains::AbstractVector{<:Real}, weights::AbstractVector{<:Real}; symmetry::Symbol=:even, auto_adjust_parity::Bool=false, kw...)
    nb = length(gains)
    (nb >= 1 && length(edges) == 2 * nb && length(weights) == nb) ||
        throw(ArgumentError("Multiband requires length(edges) == 2*length(gains) and length(weights) == length(gains)"))
    return design_filip_remez(n_taps, [RemezBand(edges[2i - 1], edges[2i], gains[i], weights[i]) for i in 1:nb]; symmetry=symmetry, auto_adjust_parity=auto_adjust_parity, kw...)
end

function design_remez_differentiator(n_taps::Int; w_lo::Real=0.0, w_hi::Real=Float64(π), slope::Real=1.0, weight_mode::Symbol=:inverse_freq, auto_adjust_parity::Bool=false, kw...)
    0.0 <= w_lo < w_hi <= Float64(π) + 1e-15 || throw(ArgumentError("Require 0 <= w_lo < w_hi <= pi"))
    weight_mode in (:inverse_freq, :uniform) || throw(ArgumentError("weight_mode must be :inverse_freq or :uniform"))
    sl = Float64(slope)
    wf = weight_mode == :inverse_freq ? (w -> 1.0 / max(w, 1e-3)) : (_ -> 1.0)
    return design_filip_remez(n_taps, [RemezBand(Float64(w_lo), min(Float64(w_hi), Float64(π)), w -> sl * w, wf)]; symmetry=:odd, auto_adjust_parity=auto_adjust_parity, kw...)
end

function design_remez_hilbert(n_taps::Int, w_lo::Real, w_hi::Real; sign::Real=-1.0, weight::Real=1.0, auto_adjust_parity::Bool=false, kw...)
    0.0 < w_lo < w_hi <= Float64(π) + 1e-15 || throw(ArgumentError("Hilbert requires 0 < w_lo < w_hi <= pi"))
    s = Float64(sign)
    abs(s) == 1.0 || throw(ArgumentError("Hilbert sign must be +1.0 or -1.0"))
    return design_filip_remez(n_taps, [RemezBand(Float64(w_lo), min(Float64(w_hi), Float64(π)), s, Float64(weight))]; symmetry=:odd, auto_adjust_parity=auto_adjust_parity, kw...)
end
