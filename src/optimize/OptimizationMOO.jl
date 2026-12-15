# SPDX-License-Identifier: MPL-2.0
module OptimizationMOO

using AllocCheck
using LinearAlgebra
using Metaheuristics
using Random
using Sobol
using Statistics
using ..Spec
using ..SpectralFFTL
using ..Synthesis
using ..MCDM

export EvalWorkerBuffer,
    CandidateEval,
    MOOResult,
    MultiSeedStats,
    compute_metrics_hot!,
    verify_compute_metrics_hot!,
    compute_true_peak_4x_dbtp!,
    decode_decision_vector,
    evaluate_candidate,
    run_moo_compiler,
    run_moo_multiseed

include("HotMetrics.jl")
include("MOORunner.jl")

end # module OptimizationMOO
