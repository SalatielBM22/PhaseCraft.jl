# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Deterministic multi-seed Hypervolume statistics over run_moo_compiler

struct MultiSeedStats
    algorithm::Symbol
    seeds::Vector{UInt64}
    hv_values::Vector{Float64}
    hv_mean::Float64
    hv_std::Float64
    hv_median::Float64
    hv_iqr::Float64
    feasible_ratios::Vector{Float64}
    elapsed_mean_s::Float64
    best_run::MOOResult
end

"""
    run_moo_multiseed(spec; seeds, algorithm=:NSGA2, kwargs...) -> MultiSeedStats

Run deterministic multi-seed statistical evaluation and report Hypervolume summary statistics.
"""
function run_moo_multiseed(
    spec::FIRDesignSpec;
    seeds::Vector{UInt64}=UInt64[spec.seed, spec.seed + 1, spec.seed + 2],
    algorithm::Symbol=:NSGA2,
    kwargs...,
)::MultiSeedStats
    runs = MOOResult[]
    for s in seeds
        push!(runs, run_moo_compiler(spec; algorithm=algorithm, seed=s, kwargs...))
    end
    hvs = Float64[r.hypervolume for r in runs]
    feas = Float64[count(r.feasible_mask) / max(length(r.feasible_mask), 1) for r in runs]
    times = Float64[r.elapsed_s for r in runs]
    q25 = quantile(hvs, 0.25)
    q75 = quantile(hvs, 0.75)
    best_idx = argmax(hvs)
    return MultiSeedStats(
        algorithm,
        seeds,
        hvs,
        mean(hvs),
        length(hvs) > 1 ? std(hvs) : 0.0,
        median(hvs),
        q75 - q25,
        feas,
        mean(times),
        runs[best_idx],
    )
end
