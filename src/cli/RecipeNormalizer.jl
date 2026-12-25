# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Included by RecipeRunner: canonical 6-workflow catalog, JSON Schema validation,
# orthogonal [spec]/[solver]/[phase]/[representation]/[export] normalization,
# AutoPlanner solver budget checks, and shared recipe-parsing helpers.

using JSONSchema
using ..AutoPlanner: SOLVER_ORDER_BUDGETS, plan_solver_budget
using ..FixedPoint: QFormatSpec

const RECIPE_SCHEMA_PATH = normpath(joinpath(@__DIR__, "..", "..", "spec", "compiler-recipe.schema.json"))

const CANONICAL_WORKFLOWS = [
    "FIR_SYNTHESIS" => "FIR filter from a target response or band edges, dense or sparse, any phase class",
    "IIR_SYNTHESIS" => "Recursive filter (second-order sections or state-variable) with stability and limit-cycle checks",
    "MULTIRATE_FIR" => "Decimation, interpolation and narrow-transition FIR (CIC + compensation, half-band, IFIR, FRM, multistage, rational)",
    "FRACTIONAL_DELAY" => "Fractional delay and arbitrary-ratio resampling (Farrow, all-pass, spline)",
    "WARPED_FIR" => "FIR on a Bark/ERB-warped frequency axis, for low-frequency resolution with few taps",
    "ACOUSTIC_WORKBENCH" => "Loudspeaker and headphone correction: parametric EQ, phase EQ, crossovers, Linkwitz transform",
]

const CANONICAL_WORKFLOW_SET = Set(first.(CANONICAL_WORKFLOWS))
const _SUPPORTED_PHASE_POLICIES = Set(["linear", "minimum", "maximum", "natural", "mixed_tfs", "apodizing", "low_delay"])
const _SUPPORTED_OQ_POLICIES = Set(["round_half_to_even", "tpdf_dither", "psychoacoustic_noise_shaper"])

"""`list_workflows() -> Vector{Pair{String,String}}`: the 6 recipe workflows."""
list_workflows() = copy(CANONICAL_WORKFLOWS)

"""
    load_recipe_dict(path::AbstractString) -> Dict{String, Any}

Load a declarative TOML or JSON compiler recipe conforming to `spec/compiler-recipe.schema.json`.
"""
function load_recipe_dict(path::AbstractString)::Dict{String, Any}
    isfile(path) || throw(ArgumentError("Recipe file not found: $path"))
    if endswith(lowercase(path), ".json")
        return JSON3.read(read(path, String), Dict{String, Any})
    else
        r = TOML.tryparsefile(path)
        r isa TOML.ParserError && throw(ArgumentError("$path is not valid TOML: " * sprint(showerror, r)))
        return r
    end
end

"""
    check_recipe(path; schema_path=RECIPE_SCHEMA_PATH) -> Dict{String, Any}

Check a TOML/JSON recipe without designing anything: `spec/compiler-recipe.schema.json`, then contradictory or unused
options. Throws `ArgumentError` with the first problem and returns the recipe as written.
"""
function check_recipe(path::AbstractString; schema_path::AbstractString=RECIPE_SCHEMA_PATH)
    recipe = load_recipe_dict(path)
    schema = JSONSchema.Schema(JSON3.read(read(schema_path, String), Dict{String, Any}))
    issue = JSONSchema.validate(schema, recipe)
    issue === nothing || throw(ArgumentError("Recipe $path violates compiler-recipe.schema.json: $issue"))
    normalize_recipe(recipe)
    return recipe
end

function _copy_dict(x)::Dict{String, Any}
    x isa AbstractDict || return Dict{String, Any}()
    return Dict{String, Any}(String(k) => v for (k, v) in x)
end

_block(recipe, key) = get(recipe, key, Dict{String, Any}())

function _req(d::AbstractDict, key::AbstractString, block::AbstractString)
    haskey(d, key) || throw(ArgumentError("Recipe [$block] is missing required key '$key'"))
    return d[key]
end

_edges(a) = (π * Float64(_req(a, "passband_edge", "advanced_fir")), π * Float64(_req(a, "stopband_edge", "advanced_fir")))
_resolve(base_dir, p) = isabspath(String(p)) ? String(p) : joinpath(base_dir, String(p))
_write_json(path, d) = (open(io -> JSON3.pretty(io, d), path, "w"); path)
_mr(recipe::AbstractDict) = get(recipe, "multirate", Dict{String, Any}())
_mr_require(mr::AbstractDict, key::AbstractString) = _req(mr, key, "multirate")
_dequantize(taps_int::Vector{Int64}, q::QFormatSpec) = Float64.(taps_int) ./ exp2(q.frac_bits)
_fs_in(recipe::AbstractDict) = round(Int, Float64(_req(get(recipe, "constraints", Dict{String, Any}()), "fs_hz", "constraints")))
_families(mr::AbstractDict) = String[String(f) for f in get(mr, "silicon_families", ["XC7A50T"])]

function _parse_qformat(s::AbstractString)::QFormatSpec
    m = match(r"^Q(\d+)\.(\d+)$", s)
    m === nothing && throw(ArgumentError("Invalid fixed-point format '$s' (expected Qm.n)"))
    return QFormatSpec(parse(Int, m[1]), parse(Int, m[2]))
end

function _target_db(recipe, base_dir, f)
    t = String(get(recipe, "target", "FLAT"))
    u = uppercase(t)
    u == "HARMAN" && return harman_target_db(f)
    u == "DIFFUSE_FIELD" && return diffuse_field_target_db(f)
    u == "FLAT" && return zeros(length(f))
    fr = load_fr_csv(_resolve(base_dir, t))
    return makima_interp(fr.freqs_hz, fr.mag_db, f)
end

function _normalize_output_quantizer!(rep_d::Dict{String, Any}, d::AbstractDict)
    raw = get(rep_d, "output_quantizer", nothing)
    raw isa AbstractDict || return nothing
    oq = _copy_dict(raw)
    pol = lowercase(String(get(oq, "policy", "round_half_to_even")))
    pol in _SUPPORTED_OQ_POLICIES || throw(ArgumentError(
        "Unsupported [representation.output_quantizer].policy '$pol' (allowed: $(join(sort!(collect(_SUPPORTED_OQ_POLICIES)), ", ")))"
    ))
    tb = Int(get(oq, "target_bits", pol == "psychoacoustic_noise_shaper" ? 16 : 24))
    8 <= tb <= 24 || throw(ArgumentError("[representation.output_quantizer].target_bits must lie in 8..24 (got $tb)"))
    ntf_ord = Int(get(oq, "ntf_order", 9))
    1 <= ntf_ord <= 12 || throw(ArgumentError("[representation.output_quantizer].ntf_order must lie in 1..12 (got $ntf_ord)"))
    gmax = Float64(get(oq, "max_ntf_gain_db", 14.0))
    (isfinite(gmax) && 1.0 <= gmax <= 30.0) || throw(ArgumentError("[representation.output_quantizer].max_ntf_gain_db must lie in [1.0, 30.0] dB (got $gmax)"))
    oq["policy"] = pol
    oq["target_bits"] = tb
    oq["ntf_order"] = ntf_ord
    oq["max_ntf_gain_db"] = gmax
    oq["dither"] = Bool(get(oq, "dither", true))
    oq["seed"] = UInt64(get(oq, "seed", get(d, "seed", 20260401)))
    rep_d["output_quantizer"] = oq
    return oq
end

"""
    validate_solver_feasibility(workflow, solver_method, n_taps, rep_format="Q1.23";
                                spec_dict=Dict(), allow_large_order=false, time_limit_s=nothing) -> String

Enforce the 3-band solver order budgets from `AutoPlanner.plan_solver_budget`
(`auto` / explicit with warning / physical guard unlocked by `allow_large_order=true`)
and deterministically resolve `solver_method == "auto"`.
"""
function validate_solver_feasibility(
    workflow::AbstractString,
    solver_method::AbstractString,
    n_taps::Union{Nothing, Int},
    rep_format::AbstractString="Q1.23";
    spec_dict::AbstractDict=Dict{String, Any}(),
    allow_large_order::Bool=false,
    time_limit_s::Union{Nothing, Real}=nothing,
    has_complex_or_low_delay::Bool=false,
)::String
    plan = plan_solver_budget(
        workflow, solver_method, n_taps;
        rep_format=rep_format,
        target_mode=String(get(spec_dict, "target_mode", "single")),
        has_complex_or_low_delay=has_complex_or_low_delay,
        allow_large_order=allow_large_order,
        time_limit_s=time_limit_s,
    )
    return plan.resolved_method
end

function _infer_n_taps(d::AbstractDict)::Union{Nothing, Int}
    if haskey(d, "n_taps") && d["n_taps"] !== nothing
        return Int(d["n_taps"])
    end
    c = get(d, "constraints", nothing)
    if c isa AbstractDict && haskey(c, "n_max") && c["n_max"] !== nothing
        return Int(c["n_max"])
    end
    return nothing
end

"""
    normalize_recipe(recipe::AbstractDict) -> Dict{String, Any}

Normalize a declarative recipe dictionary onto the 6 recipe workflows
(`CANONICAL_WORKFLOWS`) and orthogonal `[spec]`, `[solver]`, `[phase]`, `[representation]`,
and `[export]` blocks. Rejects any unknown workflow name with `ArgumentError`.
"""
function normalize_recipe(recipe::AbstractDict)::Dict{String, Any}
    d = _copy_dict(recipe)
    raw_wf = uppercase(String(get(d, "workflow", "FIR_SYNTHESIS")))
    raw_wf in CANONICAL_WORKFLOW_SET || throw(ArgumentError(
        "Unsupported recipe workflow '$raw_wf'. Valid workflows: $(join(first.(CANONICAL_WORKFLOWS), ", "))"
    ))

    spec_d = _copy_dict(get(d, "spec", nothing))
    solver_d = _copy_dict(get(d, "solver", nothing))
    rep_d = _copy_dict(get(d, "representation", nothing))
    exp_d = _copy_dict(get(d, "export", nothing))
    sp_d = _copy_dict(get(rep_d, "sparsity", nothing))

    has_explicit_phase = haskey(d, "phase") && d["phase"] isa AbstractDict
    phase_d = _copy_dict(get(d, "phase", nothing))
    if has_explicit_phase
        pol = lowercase(String(get(phase_d, "policy", "linear")))
        pol in _SUPPORTED_PHASE_POLICIES || throw(ArgumentError(
            "Unsupported [phase].policy '$pol' (allowed: $(join(sort!(collect(_SUPPORTED_PHASE_POLICIES)), ", ")))"
        ))
        phase_d["policy"] = pol
        if haskey(phase_d, "pd_lift_db") && phase_d["pd_lift_db"] !== nothing
            lift_db = Float64(phase_d["pd_lift_db"])
            (isfinite(lift_db) && lift_db <= -40.0) || throw(ArgumentError(
                "[phase].pd_lift_db must be finite and <= -40.0 dB (got $lift_db)"
            ))
            phase_d["pd_lift_db"] = lift_db
        end
    end

    c_d = _copy_dict(get(d, "constraints", nothing))
    opt_d = _copy_dict(get(d, "optimizer", nothing))
    mr_d = _copy_dict(get(d, "multirate", nothing))
    adv_d = _copy_dict(get(d, "advanced_fir", nothing))
    dd_d = _copy_dict(get(d, "direct_ddsp", nothing))
    n_taps = _infer_n_taps(d)

    if !haskey(spec_d, "target_mode")
        spec_d["target_mode"] = haskey(dd_d, "synthetic_positions") || haskey(dd_d, "measurement_files") ? "multipoint" : "single"
    end
    if !haskey(rep_d, "format")
        rep_d["format"] = String(get(adv_d, "coeff_format", get(mr_d, "coeff_format", get(c_d, "quantization", "Q1.23"))))
    elseif startswith(rep_d["format"], "Q")
        for (b, blk) in (("advanced_fir", adv_d), ("multirate", mr_d))
            isempty(blk) || get!(blk, "coeff_format", rep_d["format"]) == rep_d["format"] || throw(ArgumentError(
                "[representation].format = $(rep_d["format"]) and [$b].coeff_format = $(blk["coeff_format"]) contradict each other; keep one"))
        end
    end
    get!(sp_d, "mode", "none")
    rep_d["sparsity"] = sp_d
    if !haskey(rep_d, "rust_layout")
        rep_d["rust_layout"] = "auto"
    end
    _normalize_output_quantizer!(rep_d, d)

    if !haskey(solver_d, "method")
        if raw_wf == "FIR_SYNTHESIS"
            solver_d["method"] = haskey(adv_d, "target_delay") ? "convex_socp" : "auto"
        elseif raw_wf == "IIR_SYNTHESIS"
            solver_d["method"] = "adjoint_grad"
        else
            solver_d["method"] = "auto"
        end
    end
    for k in ("algorithm", "pop_size", "f_calls_limit")
        haskey(opt_d, k) || continue
        get!(solver_d, k, opt_d[k]) == opt_d[k] || throw(ArgumentError(
            "[solver].$k = $(solver_d[k]) and [optimizer].$k = $(opt_d[k]) contradict each other; keep one"))
    end
    if solver_d["method"] in ("sobol_qmc", "sobol_refine")
        alg = uppercase(String(solver_d["method"]))
        get!(solver_d, "algorithm", alg) == alg || throw(ArgumentError(
            "[solver].method = \"$(solver_d["method"])\" contradicts algorithm = \"$(solver_d["algorithm"])\"; keep one"))
    end

    allow_large = Bool(get(solver_d, "allow_large_order", false))
    tl_req = get(solver_d, "time_limit_s", nothing)
    has_cx_ld = haskey(adv_d, "target_delay") || (has_explicit_phase && phase_d["policy"] == "low_delay")
    budget_plan = plan_solver_budget(
        raw_wf, String(solver_d["method"]), n_taps;
        rep_format=String(rep_d["format"]),
        target_mode=String(get(spec_d, "target_mode", "single")),
        has_complex_or_low_delay=has_cx_ld,
        allow_large_order=allow_large,
        time_limit_s=tl_req,
    )
    solver_d["resolved_method"] = budget_plan.resolved_method
    solver_d["budget_band"] = String(budget_plan.band)
    solver_d["warnings"] = budget_plan.warnings
    solver_d["allow_large_order"] = allow_large
    if sp_d["mode"] == "none"
        ignored = vcat(["[representation.sparsity].$k" for k in ("min_zeros", "threshold_db") if haskey(sp_d, k)],
            ["[export].$k" for k in ("rtl_architecture", "module_name") if haskey(exp_d, k)])
        isempty(ignored) || throw(ArgumentError("$(join(ignored, ", ")) only apply when [representation.sparsity].mode is not \"none\""))
        # These searches judge the quantized taps, so they must quantize to the format that is exported
        if raw_wf == "FIR_SYNTHESIS" && !has_explicit_phase && budget_plan.resolved_method in ("sobol_qmc", "sobol_refine", "adjoint_grad")
            fmt = uppercase(String(rep_d["format"]))
            ok = budget_plan.resolved_method == "adjoint_grad" ? ("Q1.23", "Q1.31") : ("Q1.23", "Q1.31", "FLOAT32", "FLOAT64", "DS32")
            fmt in ok || throw(ArgumentError("The dense $(budget_plan.resolved_method) design supports the formats $(join(ok, ", ")), not $fmt; " *
                "[representation.sparsity] with a Sobol search supports other Qm.n formats"))
            judged = fmt == "DS32" ? "FLOAT64" : fmt
            uppercase(String(get!(c_d, "quantization", judged))) == judged || throw(ArgumentError(
                "[constraints].quantization = $(c_d["quantization"]) and [representation].format = $fmt contradict each other; keep one"))
        end
    elseif raw_wf != "FIR_SYNTHESIS" || has_explicit_phase || !(budget_plan.resolved_method in ("sobol_qmc", "sobol_refine"))
        throw(ArgumentError("[representation.sparsity] needs workflow FIR_SYNTHESIS with solver.method sobol_qmc or sobol_refine and no [phase] block"))
    else
        ignored = vcat(Bool(get(d, "memetic_polish", false)) ? ["memetic_polish"] : String[],
            haskey(opt_d, "spectral_backend") ? ["[optimizer].spectral_backend"] : String[],
            uppercase(String(get(c_d, "quantization", rep_d["format"]))) == uppercase(String(rep_d["format"])) ? String[] :
                ["[constraints].quantization, which contradicts [representation].format"],
            any(p -> !startswith(uppercase(String(p)), "MINIMUM"), get(d, "phase_classes", String[])) ? ["phase_classes other than MINIMUM_*"] : String[],
            "systemverilog" in lowercase.(String.(get(exp_d, "targets", String[]))) ? String[] :
                ["[export].$k without the systemverilog target" for k in ("rtl_architecture", "module_name") if haskey(exp_d, k)])
        isempty(ignored) || throw(ArgumentError("Sparse FIR design does not use $(join(ignored, ", "))"))
    end
    if has_explicit_phase && raw_wf == "FIR_SYNTHESIS" &&
       budget_plan.resolved_method in ("adjoint_grad", "milp", "csd_local_search", "kyp_sdp", "convex_lp", "wls_qr")
        throw(ArgumentError("[phase] is not used by solver.method = \"$(budget_plan.resolved_method)\"; remove one of them"))
    end
    budget_plan.time_limit_s !== nothing && (solver_d["time_limit_s"] = budget_plan.time_limit_s)
    budget_plan.fallback_method !== nothing && (solver_d["fallback_method"] = budget_plan.fallback_method)

    targets = String[]
    if haskey(exp_d, "targets")
        seen = Set{String}()
        for raw_t in exp_d["targets"]
            t = lowercase(String(raw_t))
            if !(t in seen)
                push!(targets, t)
                push!(seen, t)
            end
        end
        exp_d["targets"] = targets
    end
    if uppercase(String(rep_d["format"])) == "DS32"
        fp_rtl = [t for t in targets if t in ("systemverilog", "amaranth", "coe", "mem")]
        isempty(fp_rtl) || throw(ArgumentError(
            "representation.format='DS32' is incompatible with fixed-point RTL target(s) $(join(fp_rtl, ", ")); use an explicit Qm.n representation.format for RTL or emit rust_no_std/rust_ds32"
        ))
    end

    d["workflow"] = raw_wf
    d["spec"] = spec_d
    isempty(c_d) || (d["constraints"] = c_d)
    d["solver"] = solver_d
    d["representation"] = rep_d
    d["export"] = exp_d
    has_explicit_phase && (d["phase"] = phase_d)
    !isempty(mr_d) && (d["multirate"] = mr_d)
    !isempty(adv_d) && (d["advanced_fir"] = adv_d)
    return d
end
