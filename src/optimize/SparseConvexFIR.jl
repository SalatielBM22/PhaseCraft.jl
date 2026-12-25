# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module SparseConvexFIR

using LinearAlgebra
using Printf
using Statistics
using ..Spec
using ..SpectralFFTL
using ..FixedPoint: quantize_q1_17
using ..PolynomialRoots: fir_zeros
using ..Synthesis
using ..MCDM
using ..OptimizationMOO
using ..OptimizationMOO: _deterministic_qmc_search, _validate_moo_algorithm

export SparseConvexResult,
    SparseFPGACandidate,
    SparseFPGAMOOResult,
    quantize_q1_17,
    convex_sparse_fir_fista,
    compute_fir_zeros_and_poles,
    run_sparse_fpga_moo,
    export_fpga_sv_sparse_fir,
    export_fpga_sv_sparse_fir_tdm

include("../solvers/SparseFISTA.jl")
include("SparseFPGAMOO.jl")
include("../export/SparseFirSystemVerilog.jl")

end # module SparseConvexFIR
