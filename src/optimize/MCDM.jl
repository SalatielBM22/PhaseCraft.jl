# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module MCDM

using LinearAlgebra
using Statistics

export MCDMReport,
    filter_nondominated,
    normalize_utopia_nadir,
    select_knee_point,
    select_topsis,
    select_vikor,
    select_chebyshev_asf,
    gum_uncertainty_propagation,
    run_mcdm_selection,
    hypervolume,
    igd_plus

struct MCDMReport
    n_candidates::Int
    n_objectives::Int
    utopia::Vector{Float64}
    nadir::Vector{Float64}
    weights::Vector{Float64}
    knee_idx::Int
    knee_distances::Vector{Float64}
    topsis_idx::Int
    topsis_scores::Vector{Float64}
    vikor_idx::Int
    vikor_q::Vector{Float64}
    vikor_acceptable_advantage::Bool
    asf_idx::Int
    asf_scores::Vector{Float64}
    consensus_idx::Int
    consensus_method::Symbol
    winner_asf_u_c::Float64
    winner_asf_U_k2::Float64
end

"""
    filter_nondominated(F::AbstractMatrix{Float64}; dedup_tol=1e-10) -> Vector{Int}

Return indices of strictly non-dominated rows in `F` (assuming minimization of all columns),
removing near-duplicate objective vectors within `dedup_tol` in L∞ norm.
"""
function filter_nondominated(F::AbstractMatrix{Float64}; dedup_tol::Float64=1e-10)::Vector{Int}
    n, m = size(F)
    n == 0 && return Int[]
    is_nd = trues(n)
    @inbounds for i in 1:n
        !is_nd[i] && continue
        for j in 1:n
            i == j && continue
            !is_nd[j] && continue
            # Check if j dominates i (j <= i in all and j < i in at least one)
            all_le = true
            any_lt = false
            max_diff = 0.0
            for k in 1:m
                d = F[j, k] - F[i, k]
                ad = abs(d)
                if ad > max_diff
                    max_diff = ad
                end
                if d > 0.0
                    all_le = false
                    dedup_tol <= 0.0 && break
                elseif d < 0.0
                    any_lt = true
                end
            end
            if max_diff <= dedup_tol
                # Deduplicate: keep smaller index
                if j < i
                    is_nd[i] = false
                    break
                end
            elseif all_le && any_lt
                is_nd[i] = false
                break
            end
        end
    end
    return findall(is_nd)
end

"""
    normalize_utopia_nadir(F::AbstractMatrix{Float64}) -> (F_norm, utopia, nadir)

Normalize objective matrix `F` (n × m, minimization) to `[0, 1]` using utopia (`min`)
and nadir (`max`) vectors, safely guarding degenerate zero-span objectives.
"""
function normalize_utopia_nadir(F::AbstractMatrix{Float64})
    n, m = size(F)
    utopia = Vector{Float64}(undef, m)
    nadir = Vector{Float64}(undef, m)
    F_norm = Matrix{Float64}(undef, n, m)
    @inbounds for j in 1:m
        lo = Inf
        hi = -Inf
        for i in 1:n
            v = F[i, j]
            if v < lo
                lo = v
            end
            if v > hi
                hi = v
            end
        end
        utopia[j] = lo
        nadir[j] = hi
        span = hi - lo
        if span <= 1e-12
            for i in 1:n
                F_norm[i, j] = 0.0
            end
        else
            inv_span = 1.0 / span
            for i in 1:n
                F_norm[i, j] = (F[i, j] - lo) * inv_span
            end
        end
    end
    return F_norm, utopia, nadir
end

"""
    select_knee_point(F::AbstractMatrix{Float64}) -> (best_idx, distances)

Select the Pareto knee point as the solution with maximum signed distance below the
utopia-extreme hyperplane in utopia/nadir-normalized objective space (Das, 1999, *Struct. Optim.*
18:107–115; CHIM). Falls back to minimum Euclidean distance to the utopia point when degenerate.
"""
function select_knee_point(F::AbstractMatrix{Float64})
    n, m = size(F)
    n == 1 && return (1, [0.0])
    F_norm, _, _ = normalize_utopia_nadir(F)

    # Identify extreme points (minimizing each objective)
    ext_idx = Vector{Int}(undef, m)
    for j in 1:m
        ext_idx[j] = argmin(@view F_norm[:, j])
    end

    # Construct extreme hyperplane normal n_vec via QR (no normal equations)
    E = Matrix{Float64}(undef, m, m)
    for j in 1:m
        for k in 1:m
            E[j, k] = F_norm[ext_idx[j], k]
        end
    end

    # Hyperplane equation: dot(a, x) = 1. Solve E * a = ones(m) via Householder QR if well-conditioned.
    use_hyperplane = false
    a_norm = zeros(Float64, m)
    rhs_val = 0.0
    if m >= 2
        F_qr = qr(E)
        R = F_qr.R
        min_diag = minimum(abs.(diag(R)))
        max_diag = maximum(abs.(diag(R)))
        if max_diag > 0.0 && (min_diag / max_diag) > 1e-9
            a = F_qr \ ones(Float64, m)
            na = norm(a)
            if na > 1e-12 && all(isfinite, a) && all(>=(0.0), a)
                a_norm .= a ./ na
                rhs_val = 1.0 / na
                use_hyperplane = true
            end
        end
    end

    dists = Vector{Float64}(undef, n)
    if use_hyperplane
        # Signed distance toward utopia (positive means convex bulge below extreme hyperplane)
        @inbounds for i in 1:n
            s = 0.0
            for k in 1:m
                s += a_norm[k] * F_norm[i, k]
            end
            dists[i] = rhs_val - s
        end
        best_idx = argmax(dists)
    else
        # Fallback: negative Euclidean distance to utopia (0, ..., 0)
        @inbounds for i in 1:n
            s = 0.0
            for k in 1:m
                s += F_norm[i, k]^2
            end
            dists[i] = -sqrt(s)
        end
        best_idx = argmax(dists)
    end
    return best_idx, dists
end

"""
    select_topsis(F::AbstractMatrix{Float64}, weights::AbstractVector{Float64}) -> (best_idx, closeness)

TOPSIS (Technique for Order of Preference by Similarity to Ideal Solution; Hwang & Yoon, 1981)
on utopia/nadir-normalized objectives (minimization). Higher closeness coefficient `C_i ∈ [0, 1]` is better.
"""
function select_topsis(F::AbstractMatrix{Float64}, weights::AbstractVector{Float64})
    n, m = size(F)
    length(weights) == m || throw(ArgumentError("weights length must match objectives ($m)"))
    w = Float64.(weights) ./ sum(weights)
    F_norm, _, _ = normalize_utopia_nadir(F)

    closeness = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        d_pos2 = 0.0
        d_neg2 = 0.0
        for j in 1:m
            v = w[j] * F_norm[i, j]
            # PIS is 0, NIS is w[j]
            d_pos2 += v * v
            d_neg2 += (w[j] - v)^2
        end
        d_pos = sqrt(d_pos2)
        d_neg = sqrt(d_neg2)
        denom = d_pos + d_neg
        closeness[i] = denom > 1e-15 ? (d_neg / denom) : 1.0
    end
    return argmax(closeness), closeness
end

"""
    select_vikor(F::AbstractMatrix{Float64}, weights::AbstractVector{Float64}; v::Float64=0.5)

VIKOR compromise ranking method (`S_i` group utility, `R_i` individual regret, `Q_i` compromise index;
Opricovic & Tzeng, 2004, *EJOR* 156(2):445–455). Lower `Q_i` is better. Checks acceptable advantage.
"""
function select_vikor(
    F::AbstractMatrix{Float64},
    weights::AbstractVector{Float64};
    v::Float64=0.5,
)
    n, m = size(F)
    length(weights) == m || throw(ArgumentError("weights length must match objectives ($m)"))
    w = Float64.(weights) ./ sum(weights)
    F_norm, _, _ = normalize_utopia_nadir(F)

    S = Vector{Float64}(undef, n)
    R = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        si = 0.0
        ri = -Inf
        for j in 1:m
            val = w[j] * F_norm[i, j]
            si += val
            if val > ri
                ri = val
            end
        end
        S[i] = si
        R[i] = ri
    end

    S_star, S_minus = extrema(S)
    R_star, R_minus = extrema(R)
    Q = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        t_s = (S_minus - S_star) > 1e-15 ? (S[i] - S_star) / (S_minus - S_star) : 0.0
        t_r = (R_minus - R_star) > 1e-15 ? (R[i] - R_star) / (R_minus - R_star) : 0.0
        Q[i] = v * t_s + (1.0 - v) * t_r
    end

    perm = sortperm(Q)
    best_idx = perm[1]
    dq = n > 1 ? 1.0 / (n - 1) : 0.0
    acceptable_adv = n == 1 || (Q[perm[2]] - Q[perm[1]] >= dq)
    return best_idx, Q, S, R, acceptable_adv
end

"""
    select_chebyshev_asf(F::AbstractMatrix{Float64}, weights::AbstractVector{Float64}; rho::Float64=1e-4)

Augmented Chebyshev Achievement Scalarizing Function (ASF; Wierzbicki, 1980) targeting the utopia point:
`ASF(i) = max_j (w_j * F_norm[i, j]) + rho * sum_j (w_j * F_norm[i, j])`. Lower is better.
"""
function select_chebyshev_asf(
    F::AbstractMatrix{Float64},
    weights::AbstractVector{Float64};
    rho::Float64=1e-4,
)
    n, m = size(F)
    length(weights) == m || throw(ArgumentError("weights length must match objectives ($m)"))
    w = Float64.(weights) ./ sum(weights)
    F_norm, _, _ = normalize_utopia_nadir(F)

    asf = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        mx = -Inf
        sm = 0.0
        for j in 1:m
            val = w[j] * F_norm[i, j]
            if val > mx
                mx = val
            end
            sm += val
        end
        asf[i] = mx + rho * sm
    end
    return argmin(asf), asf
end

"""
    gum_uncertainty_propagation(sensitivities, std_uncertainties; k=2.0) -> (u_c, U_expanded)

Simplified **uncorrelated Type-B GUM** propagation (`k = 2.0`, JCGM 100:2008, §5.1):
`u_c = sqrt(sum((c_i * u_i)^2))`, `U = k * u_c`. Does **not** include inter-objective covariances
or Welch–Satterthwaite effective degrees of freedom.
"""
function gum_uncertainty_propagation(
    sensitivities::AbstractVector{Float64},
    std_uncertainties::AbstractVector{Float64};
    k::Float64=2.0,
)::Tuple{Float64, Float64}
    length(sensitivities) == length(std_uncertainties) ||
        throw(ArgumentError("sensitivities and std_uncertainties must have identical length"))
    s2 = 0.0
    @inbounds for i in eachindex(sensitivities)
        term = sensitivities[i] * std_uncertainties[i]
        s2 += term * term
    end
    u_c = sqrt(s2)
    return (u_c, k * u_c)
end

"""
    run_mcdm_selection(F, weights; obj_uncertainties=nothing, v=0.5, rho=1e-4) -> MCDMReport

Run Knee Point, TOPSIS, VIKOR, and Augmented Chebyshev ASF on a non-dominated Pareto front `F`,
determine the consensus winner (majority vote across the 4 methods, tie-broken by TOPSIS/ASF),
and propagates simplified uncorrelated Type-B GUM uncertainty (`k = 2.0`, no covariances or
Welch–Satterthwaite degrees of freedom) onto the winner's scalarized ASF score.
"""
function run_mcdm_selection(
    F::AbstractMatrix{Float64},
    weights::AbstractVector{Float64};
    obj_uncertainties::Union{Nothing, AbstractVector{Float64}}=nothing,
    v::Float64=0.5,
    rho::Float64=1e-4,
)::MCDMReport
    n, m = size(F)
    n >= 1 || throw(ArgumentError("Cannot run MCDM on an empty Pareto front"))
    w = Float64.(weights) ./ sum(weights)
    F_norm, utopia, nadir = normalize_utopia_nadir(F)

    knee_idx, knee_dists = select_knee_point(F)
    topsis_idx, topsis_scores = select_topsis(F, w)
    vikor_idx, vikor_q, _, _, vikor_adv = select_vikor(F, w; v=v)
    asf_idx, asf_scores = select_chebyshev_asf(F, w; rho=rho)

    # Consensus via Borda / vote tally across the 4 methods (tie-break: ASF -> TOPSIS -> VIKOR -> Knee)
    votes = Dict{Int, Int}()
    for idx in (asf_idx, topsis_idx, vikor_idx, knee_idx)
        votes[idx] = get(votes, idx, 0) + 1
    end
    best_votes = maximum(values(votes))
    consensus_idx = asf_idx
    consensus_method = :chebyshev_asf
    if best_votes >= 2
        # Pick highest-vote candidate (tie-break by lowest ASF score)
        tied = [idx for (idx, cnt) in votes if cnt == best_votes]
        consensus_idx = tied[argmin([asf_scores[i] for i in tied])]
        consensus_method = :consensus_majority
    else
        consensus_idx = topsis_idx
        consensus_method = :topsis_tiebreak
    end

    # GUM uncertainty propagation on the consensus winner's ASF score
    u_vec = obj_uncertainties === nothing ? fill(1e-3, m) : Float64.(obj_uncertainties)
    sens = Vector{Float64}(undef, m)
    # Identify active max term in ASF for partial derivative ∂ASF/∂f_j
    j_max = argmax([w[j] * F_norm[consensus_idx, j] for j in 1:m])
    for j in 1:m
        raw_span = nadir[j] - utopia[j]
        d_fnorm_df = raw_span > 1e-12 ? (1.0 / raw_span) : (1.0 / max(abs(utopia[j]), 1.0))
        coeff = (j == j_max ? w[j] : 0.0) + rho * w[j]
        sens[j] = coeff * d_fnorm_df
    end
    u_c, U_k2 = gum_uncertainty_propagation(sens, u_vec; k=2.0)

    return MCDMReport(
        n,
        m,
        utopia,
        nadir,
        w,
        knee_idx,
        knee_dists,
        topsis_idx,
        topsis_scores,
        vikor_idx,
        vikor_q,
        vikor_adv,
        asf_idx,
        asf_scores,
        consensus_idx,
        consensus_method,
        u_c,
        U_k2,
    )
end

include("QualityIndicators.jl")

end # module MCDM
