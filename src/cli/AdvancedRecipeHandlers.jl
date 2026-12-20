# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Included by RecipeRunner: MULTIRATE_NARROWBAND, LOW_DELAY_SOCP, FWL_CSD, DIFF_FIR_MULTIPOINT
# and DIFF_IIR_BIQUADS, plus the workflow catalog and recipe schema validation used by bin/phasecraft.jl.
# Every handler only parses the recipe and calls the existing solver / certification / export modules.

using JSONSchema
using ..IfirAndFrm: select_narrowband_topology, design_ifir, design_frm
using ..ComplexSOCP: design_low_delay_fir_socp
using ..CSDSearch: CSDFWLResult, design_fwl_auto
using ..DiffFIRMultiPoint: SpatialObservation, DiffFIRContract, optimize_fir_multipoint_ddsp, diff_fir_to_manifest_v0
using ..DiffIIRBiquads: fit_sos_ddsp, certify_sos, export_sos_rust_const
using ..ParametricEQ: from_rew_filter_bank, eval_eq_bank_response

const RECIPE_SCHEMA_PATH = normpath(joinpath(@__DIR__, "..", "..", "spec", "compiler-recipe.schema.json"))

"""`list_workflows() -> Vector{Pair{String,String}}`: the 6 canonical domain-contract recipe workflows."""
list_workflows() = copy(CANONICAL_WORKFLOWS)

"""
    validate_recipe(path; schema_path=RECIPE_SCHEMA_PATH) -> Dict{String,Any}

Validate a TOML/JSON recipe against `spec/compiler-recipe.schema.json` without running it.
Throws `ArgumentError` with the first schema violation.
"""
function validate_recipe(path::AbstractString; schema_path::AbstractString=RECIPE_SCHEMA_PATH)
    recipe = load_recipe_dict(path)
    schema = JSONSchema.Schema(JSON3.read(read(schema_path, String), Dict{String, Any}))
    issue = JSONSchema.validate(schema, recipe)
    issue === nothing || throw(ArgumentError("Recipe $path violates compiler-recipe.schema.json: $issue"))
    return recipe
end

_block(recipe, key) = get(recipe, key, Dict{String, Any}())
function _req(d::AbstractDict, key::AbstractString, block::AbstractString)
    haskey(d, key) || throw(ArgumentError("Recipe [$block] is missing required key '$key'"))
    return d[key]
end
_edges(a) = (π * Float64(_req(a, "passband_edge", "advanced_fir")), π * Float64(_req(a, "stopband_edge", "advanced_fir")))
_resolve(base_dir, p) = isabspath(String(p)) ? String(p) : joinpath(base_dir, String(p))
_write_json(path, d) = (open(io -> JSON3.pretty(io, d), path, "w"); path)

# Shared tail of the four lowpass workflows: realized metrics on the quantized taps, fail-closed attenuation,
# manifest v0 + .mem/.coe + codegen (emit_manifest_v0_bundle) and a JSON report
function _emit_lowpass(recipe, out_dir, targets, spdx, wf, taps_int, q_coeff, wp, ws; synthesis, report,
        quantization_method="ROUND_HALF_TO_EVEN")
    a = _block(recipe, "advanced_fir")
    name = String(recipe["name"])
    m = _measure_lowpass_db(_dequantize(taps_int, q_coeff), wp, ws)
    _check_min_atten(recipe, m.atten_db)
    sym = taps_int == reverse(taps_int) ? "EVEN_SYMMETRIC" : "NONE"
    fs = _fs_in(recipe)
    out = emit_manifest_v0_bundle(recipe, out_dir, name; topology=sym == "NONE" ? "FIR_TRANSPOSED" : "FIR_SYMMETRIC_FOLDED",
        synthesis=synthesis, quantization_method=quantization_method, fs_in=fs, fs_out=fs,
        q_in=_parse_qformat(get(a, "input_format", "Q1.23")), q_coeff=q_coeff,
        q_out=_parse_qformat(get(a, "output_format", "Q1.23")), banks=[ManifestBankSpec("$(lowercase(wf))_main", sym, taps_int)],
        ripple_db=m.ripple_db, atten_db=m.atten_db, targets=targets, spdx=spdx, families=_families(a))
    rep = merge(Dict{String, Any}(
        "workflow" => wf, "canonical_workflow" => wf,
        "legacy_alias" => get(recipe, "legacy_alias", nothing),
        "n_taps" => length(taps_int), "coeff_format" => get(a, "coeff_format", "Q1.23"),
        "quantized_passband_ripple_db" => m.ripple_db, "quantized_stopband_atten_db" => m.atten_db), report)
    ret = merge((workflow=wf, canonical_workflow=wf, legacy_alias=get(recipe, "legacy_alias", nothing),
        realized=m, report_path=_write_json(joinpath(out_dir, "$(name)_report.json"), rep)), out)
    gx = _apply_global_export(recipe, ret, out_dir; stem=name, ir_class=:fir_single, spdx=spdx,
        fs_hz=Float64(fs), manifest=out.manifest, recipe_result=ret)
    return merge(ret, (global_exports=gx,))
end

# MULTIRATE_FIR (IFIR / FRM): the manifest bank is the equivalent single-stage response (what Codegen realizes);
# the stage taps and multiplier accounting of the cascaded structure go to the JSON report
function _run_narrowband_recipe(recipe, base_dir, out_dir, targets, spdx)
    a = _block(recipe, "advanced_fir")
    wp, ws = _edges(a)
    dp, ds = Float64(_req(a, "delta_p", "advanced_fir")), Float64(_req(a, "delta_s", "advanced_fir"))
    mode = lowercase(String(get(a, "mode", get(_mr(recipe), "topology", "auto"))))
    topo = select_narrowband_topology(wp, ws; mode=mode)
    frm = topo === :frm
    k = get(a, "interpolation_factor", nothing)
    r = frm ? design_frm(wp, ws, dp, ds; M=k) : design_ifir(wp, ws, dp, ds; L=k)
    q = _parse_qformat(get(a, "coeff_format", "Q1.23"))
    taps_int = quantize_taps_to_int64(0.5 .* (r.taps_eq .+ reverse(r.taps_eq)), q) # exact Type I up to f64 convolution
    st = frm ? Dict{String, Any}("M" => r.M, "case" => String(r.case), "prototype_taps" => r.prototype_taps,
        "mask_a_taps" => r.mask_a_taps, "mask_c_taps" => r.mask_c_taps, "n_multipliers_frm" => r.n_multipliers_frm) :
        Dict{String, Any}("L" => r.L, "model_taps" => r.model_taps, "mask_taps" => r.mask_taps,
        "n_multipliers_ifir" => r.n_multipliers_ifir)
    rep = merge(st, Dict{String, Any}("mode" => mode, "topology" => String(topo),
        "equivalent_taps" => r.equivalent_taps,
        "n_multipliers_single_stage_est" => r.n_multipliers_single_stage_est,
        "multiplier_savings_ratio" => r.multiplier_savings_ratio, "design_passband_ripple_db" => r.realized_pb_ripple_db,
        "design_stopband_atten_db" => r.realized_sb_atten_db,
        "realization_note" => "manifest bank = equivalent single-stage taps; stage taps above realize the cascaded structure"))
    wf = "MULTIRATE_FIR"
    return merge(_emit_lowpass(recipe, out_dir, targets, spdx, wf, taps_int, q, wp, ws; synthesis="FILIP_REMEZ", report=rep),
        (design=r, topology=topo))
end

function _run_low_delay_recipe(recipe, base_dir, out_dir, targets, spdx)
    a = _block(recipe, "advanced_fir")
    wp, ws = _edges(a)
    N = Int(_req(recipe, "n_taps", "recipe"))
    d = Float64(_req(a, "target_delay", "advanced_fir"))
    r = design_low_delay_fir_socp(N, (wp, ws), d; pb_weight=Float64(get(a, "pb_weight", 1.0)), sb_weight=Float64(get(a, "sb_weight", 1.0)))
    q = _parse_qformat(get(a, "coeff_format", "Q1.23"))
    taps_int = quantize_taps_to_int64(r.taps, q)
    h = _dequantize(taps_int, q)
    H(w, g) = sum(g(n) * h[n] * cis(-w * (n - 1)) for n in eachindex(h))
    gd_err = maximum(w -> abs(real(H(w, n -> n - 1) / H(w, _ -> 1)) - d), range(0.0, wp; length=256)) # Re{FFT(n h)/FFT(h)}
    rep = Dict{String, Any}("solver_method" => "convex_socp", "target_delay_samples" => d,
        "linear_phase_delay_samples" => (N - 1) / 2,
        "quantized_max_group_delay_err_samples" => gd_err, "design_max_group_delay_err_samples" => r.max_gd_err_samples,
        "design_max_phase_err_rad" => r.max_phase_err_rad, "socp_delta" => r.delta, "solver_status" => r.solver_status)
    return merge(_emit_lowpass(recipe, out_dir, targets, spdx, "FIR_SYNTHESIS", taps_int, q, wp, ws;
        synthesis="COMPLEX_SOCP_LOW_DELAY", report=rep), (design=r, solver_method="convex_socp"))
end

function _run_fwl_csd_recipe(recipe, base_dir, out_dir, targets, spdx)
    a = _block(recipe, "advanced_fir")
    sol_d = _block(recipe, "solver")
    wp, ws = _edges(a)
    q = _parse_qformat(get(a, "coeff_format", "Q1.15"))
    tl = Float64(get(sol_d, "time_limit_s", 60.0))
    sm = String(get(sol_d, "resolved_method", "csd_local_search"))
    n_taps = Int(_req(recipe, "n_taps", "recipe"))
    r = design_fwl_auto(n_taps, wp, ws, q;
        milp_max_taps=(sm == "milp" ? max(n_taps, 81) : 81),
        max_spt=Int(get(a, "max_spt", 3)),
        pb_weight=Float64(get(a, "pb_weight", 1.0)), sb_weight=Float64(get(a, "sb_weight", 1.0)),
        time_limit_sec=tl)
    r isa CSDFWLResult || throw(ArgumentError("FIR_SYNTHESIS (CSD/FWL) expected a CSD local-search result"))
    fb_used = sm == "milp" && n_taps > 81
    rep = Dict{String, Any}("solver_method" => sm, "time_limit_s" => tl,
        "fallback_used" => fb_used,
        "fallback_method" => fb_used ? get(sol_d, "fallback_method", "convex_lp+csd_local_search") : nothing,
        "max_spt" => r.max_spt, "total_spt_terms" => r.total_spt_terms,
        "adders_estimate" => r.adders_estimate, "scale_alpha" => r.scale_alpha,
        "csd_stopband_atten_db_rel_alpha" => r.stopband_atten_db,
        "direct_rounding_stopband_atten_db" => r.direct_stopband_atten_db, "gain_db_vs_direct" => r.gain_db_vs_direct,
        "csd_digits_lsb_first" => [Int.(d) for d in r.csd_digits])
    return merge(_emit_lowpass(recipe, out_dir, targets, spdx, "FIR_SYNTHESIS", r.taps_int, q, wp, ws; synthesis="FWL_MILP",
        quantization_method="CSD_MCM_EXACT", report=rep), (design=r, solver_method=sm))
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

# Deterministic smoke-test scene: shared 60 Hz mode + 2.5 kHz dip, per-position ripple, and a -20 dB
# low-coherence (γ² = 0.25) null at 120 Hz on position 3
function _synthetic_positions(n::Int)
    f = exp.(range(log(20.0), log(20_000.0); length=480))
    bell(x, f0, g, Q) = g / (1 + (Q * (x / f0 - f0 / x))^2)
    base = [bell(x, 60.0, 8.0, 4.0) + bell(x, 2500.0, -4.0, 1.2) for x in f]
    return [SpatialObservation("synthetic_p$k", copy(f), base .+ 0.8 .* sin.(log.(f) .* 3.1 .+ k) .+
        (k == 3 ? [bell(x, 120.0, -20.0, 8.0) for x in f] : 0.0), nothing,
        [k == 3 && abs(log(x / 120.0)) < 0.15 ? 0.25 : 0.95 for x in f], 1.0) for k in 1:n]
end

function _observations(dd, base_dir)
    files = get(dd, "measurement_files", Any[])
    isempty(files) && return _synthetic_positions(Int(_req(dd, "synthetic_positions", "direct_ddsp")))
    w = Float64.(get(dd, "measurement_weights", ones(length(files))))
    length(w) == length(files) || throw(ArgumentError("[direct_ddsp] measurement_weights must match measurement_files"))
    return map(enumerate(files)) do (i, p)
        m = load_measurement_auto(_resolve(base_dir, p))
        SpatialObservation(splitext(basename(String(p)))[1], m.response.freqs_hz, m.response.mag_db, m.response.phase_rad,
            m.coherence, w[i])
    end
end

const _DIFF_FIR_KEYS = (:min_coherence, :schroeder_hz, :max_modal_boost_db, :spatial_variance_weight, :max_boost_db,
    :max_cut_db, :peak_anchor_index, :excursion_hpf_hz)
const _DIFF_FIR_CONSTRAINT_KEYS = (:band_low_hz, :band_high_hz, :max_group_delay_ms, :max_preringing_db, :max_true_peak_dbtp)

function _run_diff_fir_recipe(recipe, base_dir, out_dir, targets, spdx)
    mkpath(out_dir)
    dd, c = _block(recipe, "direct_ddsp"), _block(recipe, "constraints")
    name = String(recipe["name"])
    fs = Float64(_req(c, "fs_hz", "constraints"))
    tf = exp.(range(log(20.0), log(0.49 * fs); length=512))
    kw = Dict{Symbol, Any}(k => dd[String(k)] for k in _DIFF_FIR_KEYS if haskey(dd, String(k)))
    merge!(kw, Dict{Symbol, Any}(k => c[String(k)] for k in _DIFF_FIR_CONSTRAINT_KEYS if haskey(c, String(k))))
    contract = DiffFIRContract(; fs_hz=fs, n_taps=Int(get(recipe, "n_taps", 511)), n_fft=Int(get(dd, "n_fft", 8192)),
        observations=_observations(dd, base_dir), target_freqs_hz=tf, target_mag_db=_target_db(recipe, base_dir, tf),
        quantization=Spec.parse_quantization_mode(String(get(c, "quantization", "Q1.23"))),
        seed=UInt64(get(recipe, "seed", 20260401)), kw...)
    res = optimize_fir_multipoint_ddsp(contract; phase=Symbol(lowercase(String(get(dd, "phase", "minimum")))),
        n_outer=Int(get(dd, "n_outer", 4)), iterations=Int(get(dd, "iterations", 150)))
    m = diff_fir_to_manifest_v0(res; manifest_id="$(name)_v0", project_scope=uppercase(String(get(recipe, "projectScope", "SHARED"))))
    mpath = write_manifest_v0(joinpath(out_dir, "$(name).manifest.json"), m)
    rp = export_rephase_bundle(m, out_dir, name; formats=(REPHASE_WAV_F32, REPHASE_WAV_F64, REPHASE_TXT_ASCII))
    cg = isempty(targets) ? nothing : export_codegen_bundle(m, out_dir, name; targets=targets, spdx_license=spdx)
    cert(x) = Dict{String, Any}(String(f) => getfield(x, f) for f in fieldnames(typeof(x)) if f != :taps_q)
    rep = Dict{String, Any}("workflow" => "FIR_SYNTHESIS", "canonical_workflow" => "FIR_SYNTHESIS",
        "legacy_alias" => get(recipe, "legacy_alias", nothing), "solver_method" => "adjoint_grad",
        "target_mode" => "multipoint", "phase" => String(res.phase), "accepted" => res.accepted,
        "warm_start" => cert(res.warm), "proposal" => cert(res.opt), "diagnostics" => res.diagnostics,
        "lambdas" => res.lambdas, "plant_validation_status" => string(res.plant.status),
        "observations" => [o.id for o in contract.observations])
    rpath = _write_json(joinpath(out_dir, "$(name)_report.json"), rep)
    ret = (workflow="FIR_SYNTHESIS", canonical_workflow="FIR_SYNTHESIS",
        legacy_alias=get(recipe, "legacy_alias", nothing), solver_method="adjoint_grad",
        result=res, manifest=m, manifest_path=mpath, rephase=rp, codegen=cg, report_path=rpath)
    gx = _apply_global_export(recipe, ret, out_dir; stem=name, ir_class=:fir_single, spdx=spdx,
        fs_hz=fs, manifest=m, recipe_result=ret)
    return merge(ret, (global_exports=gx,))
end

# DIFF_IIR_BIQUADS target: a REW filter bank, the recipe's parametric_eq bands, or a level-aligned correction curve
function _iir_target(recipe, base_dir, f)
    rew = get(recipe, "rew_filters_file", nothing)
    bands = rew !== nothing && !isempty(String(rew)) ? from_rew_filter_bank(load_rew_filters(_resolve(base_dir, rew))) :
        _parse_eq_bands(recipe)
    if !isempty(bands)
        H = eval_eq_bank_response(bands, f; preamp_db=Float64(get(recipe, "preamp_db", 0.0)))
        return 20 .* log10.(abs.(H)), angle.(H)
    end
    mf = get(recipe, "measurement_file", nothing)
    mf === nothing && throw(ArgumentError("DIFF_IIR_BIQUADS needs rew_filters_file, parametric_eq or measurement_file"))
    m = load_measurement_auto(_resolve(base_dir, mf)).response
    e = _target_db(recipe, base_dir, f) .- makima_interp(m.freqs_hz, m.mag_db, f)
    eq = _block(recipe, "eq_policy")
    return clamp.(e .- sum(e) / length(e), Float64(get(eq, "max_cut_db", -12.0)), Float64(get(eq, "max_boost_db", 6.0))), nothing
end

function _run_diff_iir_recipe(recipe, base_dir, out_dir, targets, spdx)
    # Fail-closed check BEFORE creating files if caller requested incompatible RTL targets
    exp_raw = get(get(recipe, "export", Dict{String, Any}()), "targets", String[])
    if !isempty(exp_raw)
        check_export_capabilities(:iir_sos, canonicalize_export_targets(exp_raw))
    end
    mkpath(out_dir)
    dd, c = _block(recipe, "direct_ddsp"), _block(recipe, "constraints")
    name = String(recipe["name"])
    fs = Float64(_req(c, "fs_hz", "constraints"))
    lo, hi = Float64(get(c, "band_low_hz", 20.0)), min(Float64(get(c, "band_high_hz", 20_000.0)), 0.45 * fs)
    f = exp.(range(log(lo), log(hi); length=Int(get(dd, "n_grid", 512))))
    T, phi = _iir_target(recipe, base_dir, f)
    pw = Float64(get(dd, "phase_weight", 0.0))
    res = fit_sos_ddsp(f, T, fs; target_phase_rad=pw > 0 ? phi : nothing, band_low_hz=lo, band_high_hz=hi,
        parametrization=Symbol(lowercase(String(get(dd, "parametrization", "pole_zero_polar")))),
        n_sections=Int(get(dd, "n_sections", 4)), minimum_phase=Bool(get(dd, "minimum_phase", true)),
        r_max=Float64(get(dd, "r_max", 0.998)), phase_weight=pw, iterations=Int(get(dd, "iterations", 800)),
        n_starts=Int(get(dd, "n_starts", 3)), seed=UInt64(get(recipe, "seed", 20260401)))
    cert = certify_sos(res, f, T; band_low_hz=lo, band_high_hz=hi)
    cert.pole_margin_ok || throw(ArgumentError("Fitted cascade pole radius $(cert.max_pole_radius) > r_max $(res.r_max)"))
    max_err = Float64(get(dd, "max_erb_err_db", Inf))
    cert.erb_err_q_db <= max_err || throw(ArgumentError("Q2.30 ERB error $(cert.erb_err_q_db) dB > max_erb_err_db $max_err"))
    rs = export_sos_rust_const(res, joinpath(out_dir, sanitize_snake_ident(name; prefix="sos_") * ".rs");
        module_name=name, spdx_license=spdx)
    secs(v) = [Dict{String, Any}(String(k) => getfield(s, k) for k in fieldnames(typeof(s))) for s in v]
    rep = Dict{String, Any}("workflow" => "IIR_SYNTHESIS", "canonical_workflow" => "IIR_SYNTHESIS",
        "legacy_alias" => get(recipe, "legacy_alias", nothing), "parametrization" => String(res.parametrization),
        "fs_hz" => fs, "gain" => res.gain, "sections" => secs(res.sections), "cytomic_svf" => secs(res.svf),
        "fit_err_db" => res.fit_err_db, "erb_err_db" => cert.erb_err_db, "erb_err_q2_30_db" => cert.erb_err_q_db,
        "max_pole_radius" => cert.max_pole_radius, "max_pole_radius_q" => cert.max_pole_radius_q, "r_max" => res.r_max,
        "oracle_bits" => cert.oracle_bits, "rel_l2_f64_vs_bigfloat" => cert.rel_l2_f64, "rel_l2_f32_vs_bigfloat" => cert.rel_l2_f32,
        "denormal_free_f32" => cert.denormal_free_f32, "q2_30_sections" => secs(cert.sections_q), "q2_30_gain" => cert.gain_q)
    fp_aud = _maybe_run_iir_fp_audit(dd, res, fs)
    fp_aud !== nothing && (rep["fixed_point_state_audit"] = _iir_fp_audit_dict(fp_aud))
    rpath = _write_json(joinpath(out_dir, "$(name)_report.json"), rep)
    ret = (workflow="IIR_SYNTHESIS", canonical_workflow="IIR_SYNTHESIS",
        legacy_alias=get(recipe, "legacy_alias", nothing), result=res, certification=cert,
        fixed_point_audit=fp_aud, rust_path=rs, report_path=rpath, manifest_path=nothing)
    gx = _apply_global_export(recipe, (res, cert), out_dir; stem=name, ir_class=:iir_sos, spdx=spdx,
        fs_hz=fs, recipe_result=ret)
    mpath = (gx !== nothing && haskey(gx, :manifest)) ? gx[:manifest][1] : nothing
    return merge(ret, (manifest_path=mpath, global_exports=gx))
end

const _ADVANCED_HANDLERS = Dict(
    "IIR_SYNTHESIS" => _run_diff_iir_recipe,
)
