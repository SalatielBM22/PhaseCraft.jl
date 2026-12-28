# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# 100% deterministic two-stage multi-objective search:
#   Stage A: low-discrepancy Sobol QMC global sweep (Joe & Kuo, 2008 via Sobol.jl)
#   Stage B: deterministic coordinate pattern search around Pareto frontier anchors (:SOBOL_REFINE)

const SUPPORTED_MOO_ALGORITHMS = (:SOBOL_QMC, :SOBOL_REFINE)

function _validate_moo_algorithm(algorithm::Symbol)::Symbol
    algorithm in SUPPORTED_MOO_ALGORITHMS || throw(ArgumentError(
        "Unsupported algorithm :$algorithm. Use :SOBOL_QMC or :SOBOL_REFINE."
    ))
    return algorithm
end

# Sobol' low-discrepancy sequence with Joe & Kuo (2008) direction numbers via Sobol.jl
function _sobol_matrix(lb::Vector{Float64}, ub::Vector{Float64}, n_pts::Int)::Matrix{Float64}
    d = length(lb)
    seq = SobolSeq(lb, ub)
    Sobol.next!(seq) # Sobol.jl already omits the origin; this drops its first point, the center of the box
    X = Matrix{Float64}(undef, n_pts, d)
    @inbounds for i in 1:n_pts
        pt = Sobol.next!(seq)
        for j in 1:d
            X[i, j] = clamp(pt[j], lb[j], ub[j])
        end
    end
    return X
end

function _select_refine_anchors(
    all_F::Matrix{Float64},
    all_G::Matrix{Float64},
    feas_mask::BitVector,
    mcdm_weights::Vector{Float64};
    max_anchors::Int=3,
)::Vector{Int}
    n, m = size(all_F)
    feas_idx = findall(feas_mask)
    if isempty(feas_idx)
        viols = [sum(max.(0.0, @view all_G[i, :])) for i in 1:n]
        perm = sortperm(1:n; by=i -> (viols[i], i))
        return perm[1:min(max_anchors, length(perm))]
    end
    F_pool = all_F[feas_idx, :]
    nd_local = filter_nondominated(F_pool)
    nd_global = feas_idx[nd_local]
    F_nd = all_F[nd_global, :]
    rep = run_mcdm_selection(F_nd, mcdm_weights)

    ordered = Int[
        nd_global[rep.consensus_idx],
        nd_global[rep.knee_idx],
        nd_global[rep.topsis_idx],
        nd_global[rep.asf_idx],
    ]
    for j in 1:m
        push!(ordered, nd_global[argmin(@view F_nd[:, j])])
    end
    anchors = Int[]
    for idx in ordered
        if !(idx in anchors)
            push!(anchors, idx)
            length(anchors) >= max_anchors && break
        end
    end
    return anchors
end

function _deterministic_qmc_search(
    eval_batch,
    lb::Vector{Float64},
    ub::Vector{Float64},
    ::Type{T};
    algorithm::Symbol=:SOBOL_QMC,
    pop_size::Int=40,
    f_calls_limit::Int=320,
    mcdm_weights::Vector{Float64},
    n_objectives::Int,
    n_constraints::Int,
)::Vector{T} where {T}
    _validate_moo_algorithm(algorithm)
    pop_size >= 1 || throw(ArgumentError("pop_size must be >= 1"))
    f_calls_limit >= 1 || throw(ArgumentError("f_calls_limit must be >= 1"))
    d = length(lb)
    span = ub .- lb

    budget = max(f_calls_limit, pop_size)
    n_global = algorithm === :SOBOL_REFINE ? max(pop_size, round(Int, 0.70 * budget)) : budget
    X_global = _sobol_matrix(lb, ub, n_global)

    all_cands = T[]
    sizehint!(all_cands, budget)
    seen = Set{Vector{Float64}}()
    sizehint!(seen, budget)

    # Stage A: Global deterministic Sobol QMC sweep, evaluated in chunks of pop_size
    offset = 1
    while offset <= n_global
        last_i = min(offset + pop_size - 1, n_global)
        chunk = Matrix{Float64}(@view X_global[offset:last_i, :])
        evs = eval_batch(chunk)
        for i in 1:size(chunk, 1)
            push!(seen, collect(Float64, @view chunk[i, :]))
            push!(all_cands, evs[i])
        end
        offset = last_i + 1
    end

    algorithm === :SOBOL_REFINE || return all_cands

    # Stage B: Deterministic coordinate pattern search around non-dominated frontier anchors
    rem = budget - length(all_cands)
    step = 0.12
    min_step = 0.015
    while rem > 0 && step >= min_step
        n_cur = length(all_cands)
        all_F = Matrix{Float64}(undef, n_cur, n_objectives)
        all_G = Matrix{Float64}(undef, n_cur, n_constraints)
        feas_mask = BitVector(undef, n_cur)
        @inbounds for i in 1:n_cur
            c = all_cands[i]
            for j in 1:n_objectives
                all_F[i, j] = c.objectives[j]
            end
            for j in 1:n_constraints
                all_G[i, j] = c.constraints[j]
            end
            feas_mask[i] = c.feasible
        end

        anchors = _select_refine_anchors(all_F, all_G, feas_mask, mcdm_weights; max_anchors=3)
        props = Vector{Vector{Float64}}()
        for a_idx in anchors
            x0 = all_cands[a_idx].x
            for j in 1:d
                for sgn in (-1.0, 1.0)
                    length(props) >= rem && break
                    cand_x = copy(x0)
                    cand_x[j] = clamp(cand_x[j] + sgn * step * span[j], lb[j], ub[j])
                    if !(cand_x in seen)
                        push!(seen, cand_x)
                        push!(props, cand_x)
                    end
                end
                length(props) >= rem && break
            end
            length(props) >= rem && break
        end

        if isempty(props)
            step *= 0.5
            continue
        end

        X_ref = Matrix{Float64}(undef, length(props), d)
        @inbounds for i in eachindex(props), j in 1:d
            X_ref[i, j] = props[i][j]
        end
        append!(all_cands, eval_batch(X_ref))
        rem = budget - length(all_cands)
        step *= 0.5
    end

    return all_cands
end
