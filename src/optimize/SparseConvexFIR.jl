# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module SparseConvexFIR

using LinearAlgebra
using Printf
using Statistics
using ..Spec
using ..SpectralFFTL
using ..FixedPoint: QFormatSpec, compute_l1_acc_bits, default_sample_format, quantize_qmn
using ..PolynomialRoots: fir_zeros
using ..Synthesis
using ..MCDM
using ..OptimizationMOO
using ..OptimizationMOO: _deterministic_qmc_search, _validate_moo_algorithm

export SparseConvexResult,
    SparseFIRCandidate,
    SparseFIRMOOResult,
    convex_sparse_fir_fista,
    compute_fir_zeros_and_poles,
    run_sparse_fir_moo,
    export_sv_sparse_fir,
    export_sv_sparse_fir_tdm

include("../solvers/SparseFISTA.jl")
include("SparseFIRMOO.jl")
include("../export/SparseFirSystemVerilog.jl")

end # module SparseConvexFIR
