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

using LinearAlgebra
using .Spec
using .SpectralFFTL
using .BatchedSpectral
using .Contracts
using .AcousticImporters
using .FixedPoint
using .PhaseEngine
using .WindowCatalog
using .Synthesis
using .ParametricEQ
using .ParametricPhaseEQ
using .CrossoversAndPhase
using .FilipRemez
using .ConvexAutocorr
using .SparseAndFWL
using .ComplexSOCP
using .CSDSearch
using .HalfBandAndCIC
using .FarrowAndSplines
using .IfirAndFrm
using .MCDM
using .OptimizationMOO
using .PolynomialRoots
using .SparseConvexFIR
using .OracleBMOA
using .PlantValidation
using .ContinuousBounds
using .TfsAndApodizing
using .MetrologyExport
using .ManifestV0Exporter
using .CodegenCommon
using .CodegenRust
using .CodegenRustDoubleSingle
using .MultistageCascade
using .MultistageDecimator
using .FractionalDelayIIR
using .LagrangeAndSincInterp
using .QuinticOMOMS
using .PsychoacousticNoiseShaper
using .CodegenSystemVerilog
using .CodegenAmaranth
using .ParametricWorkbench
using .AutoPlanner
using .ExportGate
using .PlotsABNT
using .AdjointFFTL
using .DiffFIRMultiPoint
using .DiffIIRBiquads
using .RealizationAnalysis
using .WarpedFIR
using .MultiWayCrossover
using .PulseShapingAndPFB
using .IIRFixedPointAudit
using .RealizedDatasets
using .LatexExport
using .GlobalExporter
using .Doctor
using .RecipeRunner

export Spec,
    SpectralFFTL,
    BatchedSpectral,
    Contracts,
    AcousticImporters,
    FixedPoint,
    PhaseEngine,
    WindowCatalog,
    Synthesis,
    ParametricEQ,
    ParametricPhaseEQ,
    CrossoversAndPhase,
    FilipRemez,
    ConvexAutocorr,
    SparseAndFWL,
    ComplexSOCP,
    CSDSearch,
    HalfBandAndCIC,
    FarrowAndSplines,
    IfirAndFrm,
    MCDM,
    OptimizationMOO,
    PolynomialRoots,
    SparseConvexFIR,
    OracleBMOA,
    PlantValidation,
    ContinuousBounds,
    TfsAndApodizing,
    MetrologyExport,
    ManifestV0Exporter,
    CodegenCommon,
    CodegenRust,
    CodegenRustDoubleSingle,
    MultistageCascade,
    MultistageDecimator,
    FractionalDelayIIR,
    LagrangeAndSincInterp,
    QuinticOMOMS,
    PsychoacousticNoiseShaper,
    CodegenSystemVerilog,
    CodegenAmaranth,
    ParametricWorkbench,
    AutoPlanner,
    ExportGate,
    PlotsABNT,
    AdjointFFTL,
    DiffFIRMultiPoint,
    DiffIIRBiquads,
    RealizationAnalysis,
    WarpedFIR,
    MultiWayCrossover,
    PulseShapingAndPFB,
    IIRFixedPointAudit,
    RealizedDatasets,
    LatexExport,
    GlobalExporter,
    Doctor,
    RecipeRunner,
    compile_fir_pipeline,
    kolmogorov_trapezoidal_minphase_oracle

"""
    compile_fir_pipeline(spec, out_dir; algorithm=:SOBOL_QMC, pop_size=40, f_calls_limit=320,
                         n_objectives=3, seed=spec.seed, run_bigfloat_oracle=true, render_plots=true) -> NamedTuple

End-to-end offline constraint-based FIR compiler pipeline. `render_plots=true` needs CairoMakie to be loaded.
"""
function compile_fir_pipeline(
    spec::FIRDesignSpec,
    out_dir::AbstractString;
    algorithm::Symbol=:SOBOL_QMC,
    pop_size::Int=40,
    f_calls_limit::Int=320,
    n_objectives::Int=3,
    seed::UInt64=spec.seed,
    run_bigfloat_oracle::Bool=true,
    render_plots::Bool=true,
)
    validate_spec(spec)
    render_plots && require_plot_renderer()
    mkpath(out_dir)

    moo = run_moo_compiler(
        spec;
        algorithm=algorithm,
        pop_size=pop_size,
        f_calls_limit=f_calls_limit,
        n_objectives=n_objectives,
        seed=seed,
    )

    bf_rel_err = NaN
    if run_bigfloat_oracle
        n_fft_bf = next_pow2(max(length(moo.winner.taps_q), 256))
        ws_bf = SpectralWorkspace(n_fft_bf)
        padded = zeros(Float64, n_fft_bf)
        padded[1:length(moo.winner.taps_q)] .= moo.winner.taps_q
        H_f64 = eval_freq_response!(Vector{ComplexF64}(undef, ws_bf.n_rfft), ws_bf, moo.winner.taps_q)
        H_bf = bigfloat_fft_oracle(padded; bits=256)
        H_ref = ComplexF64.(H_bf[1:(ws_bf.n_rfft)])
        bf_rel_err = norm(H_f64 .- H_ref) / max(norm(H_ref), 1e-30)
    end

    exports = export_all_artifacts(spec, moo, out_dir; stem=spec.name, bigfloat_rel_err=bf_rel_err)
    plots = render_plots ? generate_abnt_plots(spec, moo, out_dir; prefix=spec.name) : nothing

    return (
        spec=spec,
        moo=moo,
        bigfloat_rel_err=bf_rel_err,
        exports=exports,
        plots=plots,
    )
end

end # module PhaseCraft
