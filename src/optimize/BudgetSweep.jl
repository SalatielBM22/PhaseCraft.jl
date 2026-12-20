# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Deterministic evaluation-budget sweep statistics over run_moo_compiler

struct BudgetSweepStats
    algorithm::Symbol
    budgets::Vector{Int}
    hv_values::Vector{Float64}
    feasible_ratios::Vector{Float64}
    elapsed_s::Vector{Float64}
    runs::Vector{MOOResult}
    best_run::MOOResult
end

"""
    run_moo_budget_sweep(spec; budgets=[64, 128, 256], algorithm=:SOBOL_QMC, kwargs...) -> BudgetSweepStats

Evaluate deterministic QMC convergence across increasing evaluation budgets `budgets`
and report Hypervolume, feasible ratio, and runtime for each budget.
"""
function run_moo_budget_sweep(
    spec::FIRDesignSpec;
    budgets::Vector{Int}=[64, 128, 256],
    algorithm::Symbol=:SOBOL_QMC,
    kwargs...,
)::BudgetSweepStats
    isempty(budgets) && throw(ArgumentError("budgets cannot be empty"))
    _validate_moo_algorithm(algorithm)
    runs = MOOResult[]
    for b in budgets
        push!(runs, run_moo_compiler(spec; algorithm=algorithm, f_calls_limit=b, kwargs...))
    end
    hvs = Float64[r.hypervolume for r in runs]
    feas = Float64[count(r.feasible_mask) / max(length(r.feasible_mask), 1) for r in runs]
    times = Float64[r.elapsed_s for r in runs]
    best_idx = argmax(hvs)
    return BudgetSweepStats(
        algorithm,
        copy(budgets),
        hvs,
        feas,
        times,
        runs,
        runs[best_idx],
    )
end
