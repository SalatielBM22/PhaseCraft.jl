# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module PhaseCraft

# Layer 0: Core Contracts, Spectral Primitives & Acoustic Importers
include("core/Spec.jl")
include("core/SpectralFFTL.jl")
include("core/BatchedSpectral.jl")
include("core/Contracts.jl")
include("io/AcousticImporters.jl")

# Layer 1: Quantization, Phase Engine, Window Catalog & Synthesis Solvers
include("quantize/FixedPoint.jl")
include("phase/PhaseEngine.jl")
include("solvers/WindowCatalog.jl")
include("solvers/Synthesis.jl")
include("solvers/ParametricEQ.jl")
include("solvers/ParametricPhaseEQ.jl")
include("solvers/CrossoversAndPhase.jl")
include("solvers/FilipRemez.jl")
include("solvers/ConvexAutocorr.jl")
include("solvers/SparseAndFWL.jl")
include("solvers/ComplexSOCP.jl")
include("quantize/CSDSearch.jl")

# Layer 1b: Multirate & ASRC Synthesis
include("multirate/HalfBandAndCIC.jl")
include("multirate/FarrowAndSplines.jl")
include("multirate/IfirAndFrm.jl")

# Layer 2: Multi-Objective Optimization & MCDM
include("optimize/MCDM.jl")
include("optimize/OptimizationMOO.jl")
include("analysis/PolynomialRoots.jl")
include("optimize/SparseConvexFIR.jl")

# Layer 3: Independent Verification & Certification
include("verify/OracleBMOA.jl")
include("verify/PlantValidation.jl")
include("verify/ContinuousBounds.jl")
include("phase/TfsAndApodizing.jl")

# Layer 4: Exporters & Declarative CLI Runner
include("export/ImpulseWriters.jl")
include("export/MetrologyExport.jl")
include("export/ManifestV0Exporter.jl")
include("export/CodegenCommon.jl")
include("export/CodegenRust.jl")
include("export/CodegenRustDoubleSingle.jl")
include("multirate/MultistageCascade.jl")
include("multirate/MultistageDecimator.jl")
include("multirate/FractionalDelayIIR.jl")
include("multirate/LagrangeAndSincInterp.jl")
include("multirate/QuinticOMOMS.jl")
include("quantize/PsychoacousticNoiseShaper.jl")
include("export/CodegenSystemVerilog.jl")
include("export/CodegenAmaranth.jl")
include("solvers/ParametricWorkbench.jl")
include("core/AutoPlanner.jl")
include("export/ExportGate.jl")

# Layer 5: Direct DDSP (exact adjoints + L-BFGS proposals, deterministic certification)
include("diff/AdjointFFTL.jl")
include("diff/DiffFIRMultiPoint.jl")
include("diff/DiffIIRBiquads.jl")

# Canonical Realization Analysis, Multi-Way Crossovers, Warped FIR, SDR/PFB & IIR Fixed-Point Audit
include("analysis/RealizationAnalysis.jl")
include("solvers/WarpedFIR.jl")
include("solvers/MultiWayCrossover.jl")
include("multirate/PulseShapingAndPFB.jl")
include("verify/IIRFixedPointAudit.jl")
include("export/RealizedDatasets.jl")
include("export/LatexExport.jl")
include("export/PlotsABNT.jl")
include("export/GlobalExporter.jl")

# CLI: offline environment doctor & declarative recipes over every layer
include("cli/Doctor.jl")
include("cli/RecipeRunner.jl")

using .Doctor: run_doctor
using .RecipeRunner: check_recipe, compile_recipe, list_workflows, verify_manifest

# Public API, in the order of use. Everything else is reached by module, e.g. `PhaseCraft.FilipRemez.design_remez_lowpass`.
export run_doctor, list_workflows, check_recipe, compile_recipe, verify_manifest

end # module PhaseCraft
