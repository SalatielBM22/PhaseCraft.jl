# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module OptimizationMOO

using AllocCheck
using LinearAlgebra
using Sobol
using Statistics
using ..Spec
using ..SpectralFFTL
using ..Synthesis
using ..BatchedSpectral: BatchedSpectralPlan, eval_batch_freq_and_gd!
using ..MCDM
using ..ConvexAutocorr: design_convex_autocorr_magnitude
using ..PhaseEngine: factor_minimum_phase_orchard_willson

export EvalWorkerBuffer,
    CandidateEval,
    MOOResult,
    BudgetSweepStats,
    SUPPORTED_MOO_ALGORITHMS,
    compute_metrics_hot!,
    verify_compute_metrics_hot!,
    compute_true_peak_4x_dbtp!,
    decode_decision_vector,
    evaluate_candidate,
    run_moo_compiler,
    run_moo_budget_sweep,
    score_quantized_taps,
    stopband_start_hz,
    PolishResult,
    polish_pareto_winner

include("HotMetrics.jl")
include("DeterministicSearch.jl")
include("MOORunner.jl")
include("BudgetSweep.jl")
include("MemeticPolish.jl")

end # module OptimizationMOO
