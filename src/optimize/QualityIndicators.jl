# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Exact deterministic Pareto front quality indicators (Hypervolume via recursive HSO; IGD+).
# Included by MCDM: reuses `filter_nondominated`.

function _hv_2d(P::AbstractMatrix{Float64}, r1::Float64, r2::Float64)::Float64
    n = size(P, 1)
    n == 0 && return 0.0
    perm = sortperm(1:n; by=i -> (P[i, 1], P[i, 2]))
    hv = 0.0
    prev_y = r2
    @inbounds for idx in perm
        x = P[idx, 1]
        y = P[idx, 2]
        if y < prev_y
            hv += (r1 - x) * (prev_y - y)
            prev_y = y
        end
    end
    return hv
end

function _hv_recursive(P::AbstractMatrix{Float64}, ref::AbstractVector{Float64})::Float64
    n, m = size(P)
    n == 0 && return 0.0
    if m == 1
        lo = Inf
        @inbounds for i in 1:n
            v = P[i, 1]
            v < lo && (lo = v)
        end
        return ref[1] - lo
    elseif m == 2
        return _hv_2d(P, ref[1], ref[2])
    end

    # Reduce dominated points before slicing when m == 3 to keep 4D HSO compact and fast.
    work = if m == 3 && n > 1
        nd = filter_nondominated(P; dedup_tol=0.0)
        P[nd, :]
    else
        P
    end
    nw = size(work, 1)
    perm = sortperm(1:nw; by=i -> work[i, m])
    sorted = work[perm, :]
    ref_sub = @view ref[1:(m - 1)]

    hv = 0.0
    i = 1
    while i <= nw
        z_cur = sorted[i, m]
        last_eq = i
        while last_eq < nw && sorted[last_eq + 1, m] == z_cur
            last_eq += 1
        end
        z_next = last_eq < nw ? sorted[last_eq + 1, m] : ref[m]
        dz = z_next - z_cur
        if dz > 0.0
            hv += dz * _hv_recursive(@view(sorted[1:last_eq, 1:(m - 1)]), ref_sub)
        end
        i = last_eq + 1
    end
    return hv
end

"""
    hypervolume(F::AbstractMatrix{<:Real}, ref::AbstractVector{<:Real}) -> Float64

Exact Lebesgue hypervolume (minimization) dominated by rows of `F` and bounded above by `ref`,
computed deterministically for `1 <= m <= 4` objectives via recursive Hypervolume by Slicing
Objectives (HSO; While et al., 2006, *IEEE Trans. Evol. Comput.* 10(1):29–38) reducing to an
`O(n log n)` 2D sweep. Points with any coordinate `>= ref[j]` contribute zero. Throws `ArgumentError`
on non-finite inputs, dimension mismatches, or `m > 4`.
"""
function hypervolume(F::AbstractMatrix{<:Real}, ref::AbstractVector{<:Real})::Float64
    n, m = size(F)
    length(ref) == m || throw(ArgumentError("ref length ($(length(ref))) must match number of objectives ($m)"))
    1 <= m <= 4 || throw(ArgumentError("Exact hypervolume supports 1 to 4 objectives (got m=$m)"))
    all(isfinite, ref) || throw(ArgumentError("hypervolume reference point must be finite"))
    n == 0 && return 0.0

    r = Float64.(ref)
    Fm = Float64.(F)
    all(isfinite, Fm) || throw(ArgumentError("hypervolume objective matrix must contain only finite values"))

    keep = Int[]
    @inbounds for i in 1:n
        inside = true
        for j in 1:m
            if !(Fm[i, j] < r[j])
                inside = false
                break
            end
        end
        inside && push!(keep, i)
    end
    isempty(keep) && return 0.0

    F_valid = Fm[keep, :]
    nd = filter_nondominated(F_valid; dedup_tol=0.0)
    return _hv_recursive(F_valid[nd, :], r)
end

"""
    igd_plus(front::AbstractMatrix{<:Real}, ref_front::AbstractMatrix{<:Real}) -> Float64

Exact Modified Inverted Generational Distance (IGD+; Ishibuchi et al., 2015, *EMO*, LNCS 9019,
pp. 110–125) for minimization: `mean_{z in ref_front} min_{a in front} ||max(a - z, 0)||_2`.
Returns `0.0` when every reference point is weakly dominated by `front`.
"""
function igd_plus(front::AbstractMatrix{<:Real}, ref_front::AbstractMatrix{<:Real})::Float64
    na, ma = size(front)
    nz, mz = size(ref_front)
    ma == mz || throw(ArgumentError("front ($ma cols) and ref_front ($mz cols) objective dimensions must match"))
    na >= 1 || throw(ArgumentError("front cannot be empty"))
    nz >= 1 || throw(ArgumentError("ref_front cannot be empty"))

    A = Float64.(front)
    Z = Float64.(ref_front)
    all(isfinite, A) || throw(ArgumentError("front must contain only finite values"))
    all(isfinite, Z) || throw(ArgumentError("ref_front must contain only finite values"))

    total = 0.0
    @inbounds for i in 1:nz
        best_d2 = Inf
        for k in 1:na
            d2 = 0.0
            for j in 1:ma
                diff = A[k, j] - Z[i, j]
                if diff > 0.0
                    d2 += diff * diff
                end
            end
            if d2 < best_d2
                best_d2 = d2
                best_d2 == 0.0 && break
            end
        end
        total += sqrt(best_d2)
    end
    return total / Float64(nz)
end
