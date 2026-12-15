module ScientificFIRCompiler

include("Spec.jl")
include("SpectralFFTL.jl")
include("Contracts.jl")
include("PhaseEngine.jl")
include("Synthesis.jl")
include("MCDM.jl")
include("OptimizationMOO.jl")
include("SparseConvexFIR.jl")
include("MetrologyExport.jl")
include("PlantValidation.jl")
include("ExportGate.jl")
include("PlotsABNT.jl")

using LinearAlgebra
using .Spec
using .SpectralFFTL
using .Contracts
using .PhaseEngine
using .Synthesis
using .MCDM
using .OptimizationMOO
using .SparseConvexFIR
using .MetrologyExport
using .PlantValidation
using .ExportGate
using .PlotsABNT

export Spec,
    SpectralFFTL,
    Contracts,
    PhaseEngine,
    Synthesis,
    MCDM,
    OptimizationMOO,
    SparseConvexFIR,
    MetrologyExport,
    PlantValidation,
    ExportGate,
    PlotsABNT,
    compile_fir_pipeline

"""
    compile_fir_pipeline(spec, out_dir; algorithm=:NSGA2, pop_size=40, f_calls_limit=320,
                         n_objectives=3, seed=spec.seed, run_bigfloat_oracle=true) -> NamedTuple

End-to-end offline constraint-based FIR compiler pipeline.
"""
function compile_fir_pipeline(
    spec::FIRDesignSpec,
    out_dir::AbstractString;
    algorithm::Symbol=:NSGA2,
    pop_size::Int=40,
    f_calls_limit::Int=320,
    n_objectives::Int=3,
    seed::UInt64=spec.seed,
    run_bigfloat_oracle::Bool=true,
)
    validate_spec(spec)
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
    plots = generate_abnt_plots(spec, moo, out_dir; prefix=spec.name)

    return (
        spec=spec,
        moo=moo,
        bigfloat_rel_err=bf_rel_err,
        exports=exports,
        plots=plots,
    )
end

end # module ScientificFIRCompiler
