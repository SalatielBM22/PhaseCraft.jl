# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Included by RecipeRunner: the 6 workflows, recipe checks (JSON Schema, method, formats, unused options)
# and the parsing helpers shared by the handlers.

using JSONSchema
using ..AutoPlanner: plan_solver_budget
using ..FixedPoint: QFormatSpec, default_sample_format

const RECIPE_SCHEMA_PATH = normpath(joinpath(@__DIR__, "..", "..", "spec", "compiler-recipe.schema.json"))

# Longest minimum-phase recipe: the exact Schur-Cohn step-down is O(N^2) in 256-bit arithmetic
const MAX_MINPHASE_TAPS = 4096

const CANONICAL_WORKFLOWS = [
    "FIR_SYNTHESIS" => "FIR filter from a target response or band edges, dense or sparse, any phase class",
    "IIR_SYNTHESIS" => "Recursive filter (second-order sections or state-variable) with stability and limit-cycle checks",
    "MULTIRATE_FIR" => "Decimation, interpolation and narrow-transition FIR (CIC + compensation, half-band, IFIR, FRM, multistage, rational)",
    "FRACTIONAL_DELAY" => "Fractional delay and arbitrary-ratio resampling (Farrow, all-pass, spline)",
    "WARPED_FIR" => "FIR on a Bark/ERB-warped frequency axis, for low-frequency resolution with few taps",
    "ACOUSTIC_WORKBENCH" => "Loudspeaker and headphone correction: parametric EQ, phase EQ, crossovers, Linkwitz transform",
]

const CANONICAL_WORKFLOW_SET = Set(first.(CANONICAL_WORKFLOWS))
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

_edges(recipe) = Tuple(π * Float64(_req(recipe["specification"], k, "specification")) for k in ("passband_edge", "stopband_edge"))
_resolve(base_dir, p) = isabspath(String(p)) ? String(p) : joinpath(base_dir, String(p))
_write_json(path, d) = (open(io -> JSON3.pretty(io, d), path, "w"); path)
_dequantize(taps_int::Vector{Int64}, q::QFormatSpec) = Float64.(taps_int) ./ exp2(q.frac_bits)
_fs_in(recipe::AbstractDict) = round(Int, Float64(_req(_block(recipe, "specification"), "fs_hz", "specification")))
_families(recipe::AbstractDict) = String[String(f) for f in get(_block(recipe, "export"), "silicon_families", ["XC7A50T"])]

function _parse_qformat(s::AbstractString)::QFormatSpec
    m = match(r"^Q(\d+)\.(\d+)$", s)
    m === nothing && throw(ArgumentError("Invalid fixed-point format '$s' (expected Qm.n)"))
    return QFormatSpec(parse(Int, m[1]), parse(Int, m[2]))
end

# Manifest v0.1.0 stores integers only: the format that holds each coefficient format there
_manifest_coeff_format(s::AbstractString)::QFormatSpec =
    _parse_qformat(s in ("FLOAT64", "DS32") ? "Q1.31" : s == "FLOAT32" ? "Q1.23" : s)

function _target_db(recipe, base_dir, f)
    t = String(get(_block(recipe, "specification"), "target", "FLAT"))
    u = uppercase(t)
    u == "HARMAN" && return harman_target_db(f)
    u == "DIFFUSE_FIELD" && return diffuse_field_target_db(f)
    u == "FLAT" && return zeros(length(f))
    fr = load_fr_csv(_resolve(base_dir, t))
    return makima_interp(fr.freqs_hz, fr.mag_db, f)
end

function _normalize_output_quantizer!(quant::Dict{String, Any}, seed)
    raw = get(quant, "output_quantizer", nothing)
    raw isa AbstractDict || return nothing
    oq = _copy_dict(raw)
    pol = lowercase(String(get(oq, "policy", "round_half_to_even")))
    pol in _SUPPORTED_OQ_POLICIES || throw(ArgumentError(
        "Unsupported [quantization.output_quantizer].policy '$pol' (allowed: $(join(sort!(collect(_SUPPORTED_OQ_POLICIES)), ", ")))"
    ))
    tb = Int(get(oq, "target_bits", pol == "psychoacoustic_noise_shaper" ? 16 : 24))
    8 <= tb <= 24 || throw(ArgumentError("[quantization.output_quantizer].target_bits must lie in 8..24 (got $tb)"))
    ntf_ord = Int(get(oq, "ntf_order", 9))
    1 <= ntf_ord <= 12 || throw(ArgumentError("[quantization.output_quantizer].ntf_order must lie in 1..12 (got $ntf_ord)"))
    gmax = Float64(get(oq, "max_ntf_gain_db", 14.0))
    (isfinite(gmax) && 1.0 <= gmax <= 30.0) || throw(ArgumentError("[quantization.output_quantizer].max_ntf_gain_db must lie in [1.0, 30.0] dB (got $gmax)"))
    oq["policy"] = pol
    oq["target_bits"] = tb
    oq["ntf_order"] = ntf_ord
    oq["max_ntf_gain_db"] = gmax
    oq["dither"] = Bool(get(oq, "dither", true))
    oq["seed"] = UInt64(get(oq, "seed", seed))
    quant["output_quantizer"] = oq
    return oq
end

# Realizations that not every target can hold; the others take all targets
const _ROUTE_IR_CLASS = Dict(:iir => :iir_sos, :allpass => :allpass_iir, :omoms5 => :omoms_spline, :warped => :warped_fir)
const _RTL_TARGETS = ("systemverilog", "amaranth", "coe", "mem")
const _SEARCH_FORMATS = ("Q1.23", "Q1.31", "FLOAT32", "FLOAT64", "DS32")
# Coefficient formats of the routes that do not take every Qm.n: the first three judge the filter in a fixed set of formats
const _ROUTE_FORMATS = Dict(:sobol => _SEARCH_FORMATS, :adjoint_grad => ("Q1.23", "Q1.31"), :iir => ("Q2.30",))
const _FLOAT_FORMATS = Dict(:phase_policy => ("FLOAT32", "FLOAT64", "DS32"), :sparse => ("FLOAT32", "FLOAT64", "DS32"), :multistage => ("DS32",))

function _check_coeff_format(fmt::String, route::Symbol, label, targets)
    ok = get(_ROUTE_FORMATS, route, nothing)
    if ok === nothing
        floats = get(_FLOAT_FORMATS, route, ())
        fmt in floats || occursin(r"^Q\d+\.\d+$", fmt) || throw(ArgumentError(
            "$label needs [quantization].coeff_format as Qm.n$(isempty(floats) ? "" : " or " * join(floats, ", ")), not $fmt"))
    elseif !(fmt in ok)
        throw(ArgumentError("$label supports [quantization].coeff_format $(join(ok, ", ")), not $fmt" *
            (route === :sobol ? "; [quantization.sparsity] supports other Qm.n formats" : "")))
    end
    rtl = filter(in(_RTL_TARGETS), targets)
    fmt in ("DS32", "FLOAT32", "FLOAT64") && !isempty(rtl) && throw(ArgumentError(
        "[quantization].coeff_format = \"$fmt\" is incompatible with the fixed-point target(s) $(join(rtl, ", ")); use a Qm.n format"))
end

# The desired response comes from one place; a second one would be ignored
function _check_single_response(spec::AbstractDict, route::Symbol)
    route in (:phase_policy, :iir, :warped) || return
    phase = _block(spec, "phase")
    given = String[k for k in ("passband_edge", "parametric_eq", "rew_filters_file") if haskey(spec, k)]
    haskey(_block(spec, "measurement"), "file") && push!(given, "measurement.file")
    haskey(phase, "reference_iir_prototype") && (phase["policy"] != "natural" || isempty(given)) &&
        push!(given, "phase.reference_iir_prototype")
    haskey(spec, "target") && !("measurement.file" in given) && push!(given, "target")
    length(given) == 1 || throw(ArgumentError(isempty(given) ?
        "[specification] does not say which response the filter must have" :
        "[specification] gives more than one desired response: $(join(given, ", ")). Keep one"))
    given == ["target"] && route !== :warped && throw(ArgumentError("[specification].target needs measurement.file here"))
    haskey(spec, "passband_edge") == haskey(spec, "stopband_edge") || throw(ArgumentError(
        "[specification] needs passband_edge and stopband_edge together"))
    given[1] in ("passband_edge", "phase.reference_iir_prototype") && any(k -> haskey(spec, k), ("band_low_hz", "band_high_hz")) &&
        throw(ArgumentError("[specification].band_low_hz and band_high_hz do not apply; the desired response here is $(given[1])"))
    # Options that belong to one kind of response
    for (from, keys) in (
        ("measurement.file", ("max_boost_db", "max_cut_db", "align_band_hz", "measurement.phase_unit")),
        ("parametric_eq", ("preamp_db",)),
        ("passband_edge", ("max_passband_ripple_db", "min_stopband_atten_db")))
        (from in given || (from == "parametric_eq" && "rew_filters_file" in given)) && continue
        idle = filter(k -> haskey(k == "measurement.phase_unit" ? _block(spec, "measurement") : spec, last(split(k, "."))), collect(keys))
        isempty(idle) || throw(ArgumentError("[specification].$(join(idle, ", ")) needs $from; the desired response here is $(given[1])"))
    end
end

function _check_phase(phase::Dict{String, Any}, spec::AbstractDict, method::String)
    policy = lowercase(String(_req(phase, "policy", "specification.phase")))
    policy in PHASE_POLICIES || throw(ArgumentError(
        "Unsupported [specification.phase].policy '$policy' (allowed: $(join(PHASE_POLICIES, ", ")))"))
    phase["policy"] = policy
    from_iir = policy == "natural" && haskey(phase, "reference_iir_prototype")
    allowed = from_iir ? ("blend_alpha",) : get(_PHASE_OPTIONS, policy, ())
    unused = ["[specification.phase].$k" for k in keys(phase)
        if !(k in ("policy", "reference_iir_prototype")) && !(k in allowed)]
    haskey(spec, "target_delay_samples") && policy != "low_delay" && push!(unused, "[specification].target_delay_samples")
    isempty(unused) || throw(ArgumentError("Phase policy \"$policy\" does not use $(join(sort!(unused), ", "))"))
    lift = get(phase, "pd_lift_db", -100.0)
    (isfinite(lift) && lift <= -40.0) || throw(ArgumentError(
        "[specification.phase].pd_lift_db must be finite and <= -40.0 dB (got $lift)"))
    method == "auto" || (method == "remez" && haskey(spec, "passband_edge") && !from_iir && policy in ("linear", "minimum", "maximum", "natural")) ||
        throw(ArgumentError("[specification.phase] chooses the design method. Leave out [design].method = \"$method\"; " *
            "only \"remez\" is accepted, with band edges and policy linear, minimum, maximum or natural (without reference_iir_prototype)"))
end

# Options that the route reads only together with another one
function _refuse_idle_options(d::AbstractDict, route::Symbol, targets)
    spec, des, quant, exp_d = (d[b] for b in RECIPE_BLOCKS)
    refuse(idle, why) = throw(ArgumentError("$idle has no effect here: $why"))
    measurement = _block(spec, "measurement")
    measured = haskey(measurement, "file")
    route === :phase_policy && haskey(des, "eq_policy") && !measured && refuse("[design.eq_policy]", "it needs [specification.measurement].file")
    route === :iir && get(des, "phase_weight", 0.0) > 0 && measured &&
        refuse("[design].phase_weight", "a measured response gives no target phase")
    route === :wls_qr && haskey(des, "lp") && get(des, "irls_iters", 0) == 0 && refuse("[design].lp", "it needs irls_iters above 0")
    if route === :workbench
        measured || isempty(measurement) || refuse("[specification.measurement].$(first(keys(measurement)))", "it needs file")
        planned = get(des, "auto_taps", false) || get(des, "auto_fft", false) || haskey(spec, "target_sample_rates_hz")
        haskey(des, "f_res_hz") && !planned && refuse("[design].f_res_hz", "it needs auto_taps, auto_fft or target_sample_rates_hz")
        haskey(des, "window") && !planned && !(get(des, "method", "auto") in ("auto", "windowed")) &&
            refuse("[design.window]", "only method \"windowed\" uses it")
    end
    rust = :rust_no_std in canonicalize_export_targets(targets)
    haskey(exp_d, "rust_layout") && (!rust || get(quant, "coeff_format", "") == "DS32") &&
        refuse("[export].rust_layout", "it needs the rust_no_std target and a coeff_format other than DS32")
end

# Sizes and rates that no design of the route accepts
function _check_sizes(spec::AbstractDict, des::AbstractDict, route::Symbol)
    refuse(msg) = throw(ArgumentError(msg))
    wp, ws = get(spec, "passband_edge", 0.0), get(spec, "stopband_edge", 1.0)
    wp < ws || refuse("[specification].passband_edge = $wp must be below stopband_edge = $ws")
    route === :half_band && des["n_taps"] % 4 != 3 && refuse("half_band needs [design].n_taps = 4K - 1, got $(des["n_taps"])")
    route === :lagrange_farrow && get(des, "farrow_degree", 3) > 5 && refuse("lagrange_farrow supports [design].farrow_degree 1 to 5")
    r = get(_block(spec, "cic"), "rate_change", 1)
    r == 1 || round(Int, spec["fs_hz"]) % r == 0 || refuse("[specification.cic].rate_change = $r does not divide fs_hz = $(spec["fs_hz"])")
    route === :rational_sinc && !(get(_block(des, "window"), "kind", "kaiser") in ("kaiser", "albrecht")) &&
        refuse("rational_sinc supports [design.window].kind \"kaiser\" or \"albrecht\"")
    # These magnitude splits have no causal analog prototype, so only linear phase reproduces them
    split(x, mode) = get(x, "family", "") in ("brickwall", "hermite_c2", "horbach_keele") && mode != "linear" &&
        refuse("Crossover family \"$(x["family"])\" needs phase_mode \"linear\"")
    foreach(x -> split(x, get(x, "phase_mode", "linear")), get(spec, "crossovers", ()))
    split(_block(spec, "multiway_crossover"), get(des, "phase_mode", "linear"))
    m = _block(spec, "measurement")
    haskey(m, "weights") && length(m["weights"]) != length(get(m, "files", ())) &&
        refuse("[specification.measurement].weights needs one value per entry of files")
end

function _check_search(des::AbstractDict, route::Symbol)
    lo, hi = Int(get(des, "n_min", 63)), Int(get(des, "n_max", 511))
    lo <= hi || throw(ArgumentError("[design].n_min = $lo is above [design].n_max = $hi"))
    n_obj = route === :sparse ? 4 : Int(get(des, "n_objectives", 3))
    w = get(des, "mcdm_weights", nothing)
    w === nothing || length(w) == n_obj || throw(ArgumentError("[design].mcdm_weights needs $n_obj values, one per objective, got $(length(w))"))
end

"""
    normalize_recipe(recipe::AbstractDict) -> Dict{String, Any}

Resolve the design method of a recipe and refuse what the design would not honour: options that the method does not
read, number formats that it cannot judge, and sizes above its limit. Returns a copy with the four blocks
`specification`, `design`, `quantization` and `export` present; `[design]` gains `resolved_method`, `budget_band` and `warnings`.
"""
function normalize_recipe(recipe::AbstractDict)::Dict{String, Any}
    d = _copy_dict(recipe)
    foreach(b -> d[b] = _copy_dict(get(d, b, nothing)), RECIPE_BLOCKS)
    spec, des, quant, exp_d = (d[b] for b in RECIPE_BLOCKS)
    wf = String(_req(d, "workflow", "top level"))
    wf in CANONICAL_WORKFLOW_SET || throw(ArgumentError(
        "Unsupported recipe workflow '$wf'. Valid workflows: $(join(first.(CANONICAL_WORKFLOWS), ", "))"))

    measurement = _block(spec, "measurement")
    has_phase = haskey(spec, "phase")
    method = String(get(des, "method", wf == "FRACTIONAL_DELAY" ? "modified_farrow" : "auto"))
    methods = get(_METHODS, wf, ("auto",))
    method in methods || throw(ArgumentError("$wf does not support [design].method = \"$method\" (allowed: $(join(methods, ", ")))"))
    plan = nothing
    if wf == "IIR_SYNTHESIS"
        method = "adjoint_grad"
    elseif wf == "FIR_SYNTHESIS" && !(has_phase && method == "auto")
        plan = plan_solver_budget(method, haskey(des, "n_taps") ? Int(des["n_taps"]) : nothing;
            multipoint=haskey(measurement, "files") || haskey(measurement, "synthetic_positions"),
            low_delay=haskey(spec, "target_delay_samples"),
            allow_large_order=Bool(get(des, "allow_large_order", false)), time_limit_s=get(des, "time_limit_s", nothing))
        method = plan.resolved_method
    end
    if has_phase && wf == "FIR_SYNTHESIS"
        spec["phase"] = _copy_dict(spec["phase"])
        _check_phase(spec["phase"], spec, method)
        pha = spec["phase"]
        (pha["policy"] in ("minimum", "maximum") || pha["policy"] == "natural" && !haskey(pha, "reference_iir_prototype")) &&
            get(des, "n_taps", 0) > MAX_MINPHASE_TAPS && throw(ArgumentError(
                "Phase policy \"$(pha["policy"])\" is certified up to $MAX_MINPHASE_TAPS taps, got n_taps=$(des["n_taps"])"))
    end

    route = _recipe_route(wf, d, method)
    label = wf == "MULTIRATE_FIR" ? "$wf with topology \"$(des["topology"])\"" :
        route === :phase_policy ? "$wf with a phase policy" : method == "auto" ? wf : "$wf with method \"$method\""
    route === :sparse && (label = "Sparse $label")
    _refuse_unused_options(d, route, label)
    _check_required_options(d, route, label)
    _check_single_response(spec, route)

    quant["sparsity"] = merge(Dict{String, Any}("mode" => "none"), _block(quant, "sparsity"))
    _normalize_output_quantizer!(quant, get(des, "seed", 20260401))
    targets = haskey(exp_d, "targets") ? unique(lowercase.(String.(exp_d["targets"]))) : String[]
    haskey(exp_d, "targets") && (exp_d["targets"] = targets)
    haskey(_DEFAULT_COEFF, route) && get!(quant, "coeff_format", _DEFAULT_COEFF[route])
    haskey(quant, "coeff_format") && _check_coeff_format(String(quant["coeff_format"]), route, label, targets)
    for k in ("coeff_format", "input_format", "output_format", "lambda_format")
        startswith(String(get(quant, k, "")), "Q") && _parse_qformat(String(quant[k]))
    end
    # A sparse search without files writes no manifest, and only the manifest limits the accumulator
    if route in (:multistage, :workbench, :multiway, :phase_policy) || "input_format" in RECIPE_ROUTES[route]["quantization"] &&
        !(route === :sparse && isempty(targets) && !haskey(quant, "output_quantizer"))
        q_c = _manifest_coeff_format(String(get(quant, "coeff_format", "Q1.23")))
        q_in = haskey(quant, "input_format") ? _parse_qformat(String(quant["input_format"])) :
            route in (:sparse, :phase_policy) ? default_sample_format(q_c) : QFormatSpec(1, route in (:multistage, :cic_comp) ? 15 : 23)
        q_c.frac_bits + q_in.frac_bits <= 47 || throw(ArgumentError("$label: the accumulator holds 47 fractional bits, but coefficients have " *
            "$(q_c.frac_bits) and samples $(q_in.frac_bits) (Q$(q_in.int_bits).$(q_in.frac_bits)). Choose a shorter format in [quantization]"))
    end
    check_export_capabilities(get(_ROUTE_IR_CLASS, route, :fir_single), canonicalize_export_targets(targets))
    _check_sizes(spec, des, route)
    _refuse_idle_options(d, route, targets)
    route in (:sobol, :sparse) && _check_search(des, route)
    route === :multiway && !(method in ("auto", "windowed")) && throw(ArgumentError(
        "$label: a multi-way crossover supports only [design].method = \"windowed\""))
    route in (:multiway, :warped) && get(des, "phase_mode", "minimum") == "mixed" && throw(ArgumentError(
        "$label supports [design].phase_mode linear or minimum, not mixed"))
    if route === :sparse
        _manifest_coeff_format(quant["coeff_format"]).total_bits <= 48 || throw(ArgumentError(
            "Sparse FIR needs [quantization].coeff_format with at most 48 bits in total, got $(quant["coeff_format"])"))
        rtl_only = [k for k in ("rtl_architecture", "module_name") if haskey(exp_d, k)]
        isempty(rtl_only) || "systemverilog" in targets || throw(ArgumentError(
            "[export].$(join(rtl_only, ", ")) needs the systemverilog target"))
    end

    des["resolved_method"] = method
    if plan !== nothing
        des["budget_band"] = String(plan.band)
        des["warnings"] = plan.warnings
        plan.time_limit_s === nothing || (des["time_limit_s"] = plan.time_limit_s)
        plan.fallback_method === nothing || (des["fallback_method"] = plan.fallback_method)
    end
    return d
end
