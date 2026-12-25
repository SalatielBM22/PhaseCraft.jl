# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module RecipeRunner

using JSON3
using LinearAlgebra
using Printf
using Random
using Statistics
using TOML
using WAV
using ..Spec
using ..SpectralFFTL
using ..Synthesis
using ..MCDM
using ..OptimizationMOO
using ..SparseConvexFIR
using ..MetrologyExport
using ..PlotsABNT
using ..Contracts: CodegenTargetFormat, CODEGEN_RUST_FIR, CODEGEN_RUST_FIR_DS32,
    CODEGEN_SV_PKG, CODEGEN_SV_FIR, CODEGEN_AMARANTH_FIR,
    REPHASE_WAV_F32, REPHASE_WAV_F64, REPHASE_TXT_ASCII
using ..ManifestV0Exporter: verify_manifest_v0, write_manifest_v0
using ..CodegenCommon: validate_spdx_license, sanitize_snake_ident
using ..ExportGate: assert_export_allowed, certify_manifest_continuous_passband, certify_manifest_continuous_stopband,
    export_codegen_bundle, export_rephase_bundle
using ..GlobalExporter: canonicalize_export_targets, check_export_capabilities, export_global_targets

export load_recipe_dict,
    parse_recipe_codegen_config,
    build_spec_from_recipe,
    emit_manifest_v0_bundle,
    estimate_dsp_slices,
    CANONICAL_WORKFLOWS,
    normalize_recipe,
    validate_solver_feasibility,
    list_workflows,
    check_recipe,
    compile_recipe,
    verify_manifest

include("RecipeNormalizer.jl")
include("MultirateHandlers.jl")
include("FractionalDelayHandlers.jl")
include("AcousticWarpedHandlers.jl")
include("FirIirHandlers.jl")
include("PhasePolicyHandler.jl")

"""
    build_spec_from_recipe(recipe::AbstractDict, base_dir::AbstractString) -> FIRDesignSpec

Construct a validated `FIRDesignSpec` from a declarative recipe, applying optional phase-unit
conversion (`deg` -> `rad`) and level alignment over `align_band_hz`.
"""
function build_spec_from_recipe(recipe::AbstractDict, base_dir::AbstractString)::FIRDesignSpec
    d = Dict{String, Any}(String(k) => v for (k, v) in recipe)
    if haskey(d, "constraints") && d["constraints"] isa AbstractDict
        c_copy = Dict{String, Any}(String(k) => v for (k, v) in d["constraints"])
        q = uppercase(String(get(c_copy, "quantization", "Q1.23")))
        # Only sparse FIR gets here with these: it quantizes to [representation].format and never reads this field
        q in ("Q1.15", "Q1.17") && (c_copy["quantization"] = "Q1.23")
        d["constraints"] = c_copy
    end

    spec = Spec._build_spec_from_dict(d, base_dir)
    meas = spec.measured
    if lowercase(String(get(recipe, "measured_phase_unit", "rad"))) == "deg" && meas.phase_rad !== nothing
        meas = FrequencyResponse(meas.freqs_hz, meas.mag_db, meas.phase_rad .* (π / 180.0))
    end

    targ = spec.target
    if haskey(recipe, "align_band_hz")
        ab = recipe["align_band_hz"]
        length(ab) == 2 || throw(ArgumentError("align_band_hz must have 2 elements [f_lo, f_hi]"))
        f_ref = exp.(range(log(Float64(ab[1])), log(Float64(ab[2])); length=128))
        off_db = mean(makima_interp(targ.freqs_hz, targ.mag_db, f_ref) .- makima_interp(meas.freqs_hz, meas.mag_db, f_ref))
        targ = FrequencyResponse(targ.freqs_hz, targ.mag_db .- off_db, targ.phase_rad)
    end

    return FIRDesignSpec(spec.name, meas, targ, spec.constraints, spec.eq_policy, spec.phase_classes, spec.seed)
end

const _EXPORT_CODEGEN_MAP = Dict{String, Vector{CodegenTargetFormat}}(
    "rust_no_std" => [CODEGEN_RUST_FIR],
    "rust_ds32" => [CODEGEN_RUST_FIR_DS32],
    "systemverilog" => [CODEGEN_SV_PKG, CODEGEN_SV_FIR],
    "amaranth" => [CODEGEN_AMARANTH_FIR],
)
const _NON_CODEGEN_EXPORT_TARGETS = Set(["manifest", "wav", "txt_rephase", "coe", "mem", "plots", "latex"])

"""
    parse_recipe_codegen_config(recipe::AbstractDict) -> (targets::Vector{CodegenTargetFormat}, spdx_license::String)

Parse `[export].targets` and `[export].spdx_license` from a declarative TOML/JSON recipe
(`spec/compiler-recipe.schema.json`) into `CodegenTargetFormat` entries.
"""
function parse_recipe_codegen_config(recipe::AbstractDict)::Tuple{Vector{CodegenTargetFormat}, String}
    exp_cfg = get(recipe, "export", Dict{String, Any}())
    spdx = validate_spdx_license(String(get(exp_cfg, "spdx_license", "MPL-2.0")))
    targets = CodegenTargetFormat[]
    seen = Set{CodegenTargetFormat}()
    for raw in get(exp_cfg, "targets", String[])
        k = lowercase(String(raw))
        if haskey(_EXPORT_CODEGEN_MAP, k)
            for t in _EXPORT_CODEGEN_MAP[k]
                if !(t in seen)
                    push!(targets, t)
                    push!(seen, t)
                end
            end
        elseif !(k in _NON_CODEGEN_EXPORT_TARGETS)
            throw(ArgumentError("Unsupported export target '$raw'"))
        end
    end
    return targets, spdx
end

"""
    compile_recipe(recipe_path::AbstractString, out_dir::AbstractString; render_plots=true)

Validate a declarative TOML/JSON recipe against `spec/compiler-recipe.schema.json` and execute it on one of the
6 recipe workflows (`CANONICAL_WORKFLOWS`). Figures need CairoMakie to be loaded;
`render_plots=false` skips them, including the `"plots"` export target.
"""
function compile_recipe(recipe_path::AbstractString, out_dir::AbstractString; render_plots::Bool=true)
    recipe = normalize_recipe(check_recipe(recipe_path))
    workflow = String(recipe["canonical_workflow"])
    base_dir = dirname(abspath(recipe_path))
    if "plots" in lowercase.(String.(get(get(recipe, "export", Dict{String, Any}()), "targets", String[])))
        render_plots ? require_plot_renderer() : filter!(t -> lowercase(String(t)) != "plots", recipe["export"]["targets"])
    end
    tgts, spdx = parse_recipe_codegen_config(recipe)

    if workflow == "ACOUSTIC_WORKBENCH"
        if haskey(recipe, "multiway_crossover") || Int(get(recipe["spec"], "ways", 1)) >= 2
            return _run_multiway_recipe(recipe, base_dir, out_dir, tgts, spdx)
        end
        return _run_parametric_workbench_recipe(recipe, base_dir, out_dir)
    elseif workflow == "MULTIRATE_FIR"
        return _run_multirate_fir_recipe(recipe, base_dir, out_dir, tgts, spdx)
    elseif workflow == "FRACTIONAL_DELAY"
        return _run_fractional_delay_recipe(recipe, base_dir, out_dir, tgts, spdx)
    elseif workflow == "IIR_SYNTHESIS"
        return _run_diff_iir_recipe(recipe, base_dir, out_dir, tgts, spdx)
    elseif workflow == "WARPED_FIR"
        return _run_wfir_recipe(recipe, base_dir, out_dir, tgts, spdx)
    end

    # FIR_SYNTHESIS orthogonal dispatch: [phase] × solver.resolved_method × representation.sparsity.mode
    sm = String(recipe["solver"]["resolved_method"])
    sp_mode = lowercase(String(recipe["representation"]["sparsity"]["mode"]))
    if haskey(recipe, "phase") && !(sm in ("adjoint_grad", "milp", "csd_local_search", "kyp_sdp", "convex_lp", "wls_qr"))
        return _run_phase_policy_fir_recipe(recipe, base_dir, out_dir, tgts, spdx)
    elseif sm == "adjoint_grad"
        return _run_diff_fir_recipe(recipe, base_dir, out_dir, tgts, spdx)
    elseif sm == "convex_socp"
        return _run_low_delay_recipe(recipe, base_dir, out_dir, tgts, spdx)
    elseif sm in ("milp", "csd_local_search")
        return _run_fwl_csd_recipe(recipe, base_dir, out_dir, tgts, spdx)
    elseif sm in ("kyp_sdp", "convex_lp")
        return _run_convex_autocorr_recipe(recipe, out_dir, tgts, spdx, sm)
    elseif sm == "wls_qr"
        return _run_wls_qr_recipe(recipe, out_dir, tgts, spdx)
    elseif !(sm in ("sobol_qmc", "sobol_refine"))
        throw(ArgumentError(
            "Unsupported FIR_SYNTHESIS solver.method '$sm' without [phase] policy (expected auto, sobol_qmc, sobol_refine, convex_lp, convex_socp, kyp_sdp, milp, csd_local_search, adjoint_grad, or wls_qr)"
        ))
    end

    spec = build_spec_from_recipe(recipe, base_dir)
    if sp_mode != "none"
        return _run_sparse_fir_recipe(recipe, spec, out_dir; render_plots=render_plots)
    end
    return _run_fir_moo_recipe(recipe, spec, out_dir; render_plots=render_plots)
end

"""
    verify_manifest(path::AbstractString) -> Dict{String, Any}

Read a delivered coefficient manifest and check it without the recipe: schema, SHA-256 of payload and integer
coefficients, tap counts, L1 norm and accumulator width. Throws on the first mismatch. The response limits of the
recipe are checked by `compile_recipe`, not here.
"""
function verify_manifest(path::AbstractString)::Dict{String, Any}
    isfile(path) || throw(ArgumentError("Manifest file not found: $path"))
    manifest = JSON3.read(read(path, String), Dict{String, Any})
    verify_manifest_v0(manifest)
    return manifest
end

end # module RecipeRunner
