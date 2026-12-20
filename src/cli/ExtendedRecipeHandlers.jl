# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Included by RecipeRunner: MULTI_WAY_CROSSOVER, WARPED_FIR,
# plus the optional fixed-point IIR limit-cycle audit helper invoked by DIFF_IIR_BIQUADS.

using ..MultiWayCrossover: CrossoverWaySpec, MultiWayCrossoverSpec, compile_multiway_crossover,
    multiway_to_manifest_v0, export_multiway_rephase
using ..WarpedFIR: bark_warping_lambda, design_wfir, certify_wfir, export_wfir_rust_const
using ..IIRFixedPointAudit: IIRFixedPointAuditResult, audit_iir_fixed_point

function _parse_linkwitz_list(raw)::Vector{LinkwitzTransformSpec}
    return LinkwitzTransformSpec[
        LinkwitzTransformSpec(
            l["f0_hz"], l["q0"], l["fp_hz"], l["qp"];
            phase_mode=Symbol(lowercase(String(get(l, "phase_mode", "minimum")))),
            max_boost_db=Float64(get(l, "max_boost_db", 18.0)),
            clamp_boost=Bool(get(l, "clamp_boost", false)),
        ) for l in raw
    ]
end

function _maybe_run_iir_fp_audit(dd::AbstractDict, res, fs::Float64)::Union{Nothing, IIRFixedPointAuditResult}
    cfg = get(dd, "fixed_point_state_audit", nothing)
    (cfg === nothing || cfg === false) && return nothing
    if cfg isa AbstractDict && !Bool(get(cfg, "enabled", true))
        return nothing
    end
    d = cfg isa AbstractDict ? cfg : Dict{String, Any}()
    return audit_iir_fixed_point(
        res.sections, res.gain, fs;
        q_state=_parse_qformat(String(get(d, "q_state", "Q1.23"))),
        q_coeff=_parse_qformat(String(get(d, "q_coeff", "Q2.30"))),
        requant=Symbol(lowercase(String(get(d, "requant", "round_half_to_even")))),
        overflow=Symbol(lowercase(String(get(d, "overflow", "symmetric_saturate")))),
        error_feedback=Symbol(lowercase(String(get(d, "error_feedback", "second_order_exact")))),
        bits=256,
    )
end

function _iir_fp_audit_dict(a::IIRFixedPointAuditResult)::Dict{String, Any}
    return Dict{String, Any}(
        "q_state" => "Q$(a.q_state.int_bits).$(a.q_state.frac_bits)",
        "q_coeff" => "Q$(a.q_coeff.int_bits).$(a.q_coeff.frac_bits)",
        "requant" => String(a.requant),
        "overflow" => String(a.overflow),
        "error_feedback" => String(a.error_feedback),
        "zero_input_tail_peak_lsb" => a.zero_input_tail_peak_lsb,
        "zero_input_limit_cycle_free" => a.zero_input_limit_cycle_free,
        "overload_recovery_tail_peak_lsb" => a.overload_recovery_tail_peak_lsb,
        "overflow_limit_cycle_free" => a.overflow_limit_cycle_free,
        "tone_sqnr_db" => a.tone_sqnr_db,
        "tone_sqnr_no_ef_db" => a.tone_sqnr_no_ef_db,
        "ef_noise_reduction_db" => a.ef_noise_reduction_db,
        "tone_spurious_sfdr_db" => a.tone_spurious_sfdr_db,
        "oracle_bits" => a.oracle_bits,
    )
end

function _run_multiway_recipe(recipe, base_dir, out_dir, targets, spdx)
    mkpath(out_dir)
    mw, c = _block(recipe, "multiway_crossover"), _block(recipe, "constraints")
    win = _block(recipe, "window")
    name = String(recipe["name"])
    fs = Float64(_req(c, "fs_hz", "constraints"))
    xfs = Float64[Float64(v) for v in _req(mw, "crossover_freqs_hz", "multiway_crossover")]
    raw_ways = get(mw, "ways", Any[])
    ways = isempty(raw_ways) ? [CrossoverWaySpec("way_$i") for i in 1:(length(xfs) + 1)] : CrossoverWaySpec[
        CrossoverWaySpec(
            String(w["name"]);
            gain_db=Float64(get(w, "gain_db", 0.0)),
            acoustic_delay_ms=Float64(get(w, "acoustic_delay_ms", 0.0)),
            polarity_invert=Bool(get(w, "polarity_invert", false)),
            eq_bands=_parse_eq_bands(w),
            phase_bands=_parse_phase_bands(w),
            linkwitz_transforms=_parse_linkwitz_list(get(w, "linkwitz_transforms", Any[])),
        ) for w in raw_ways
    ]
    spec = MultiWayCrossoverSpec(
        name; fs_hz=fs, n_taps=Int(get(recipe, "n_taps", 1025)), n_fft=Int(get(mw, "n_fft", 0)),
        crossover_freqs_hz=xfs,
        family=Symbol(lowercase(String(get(mw, "family", "linkwitz_riley")))),
        order=Int(get(mw, "order", 4)),
        phase_mode=Symbol(lowercase(String(get(mw, "phase_mode", "linear")))),
        ways=ways,
        synthesis_method=Symbol(lowercase(String(get(mw, "synthesis_method", "windowed")))),
        window_kind=Symbol(lowercase(String(get(win, "kind", "albrecht_6")))),
        window_beta=Float64(get(win, "beta", 6.5)),
        window_alpha=Float64(get(win, "alpha", 0.25)),
        quantization=_parse_qformat(String(get(c, "quantization", "Q1.23"))),
        band_low_hz=Float64(get(c, "band_low_hz", 20.0)),
        band_high_hz=get(c, "band_high_hz", nothing),
        seed=UInt64(get(recipe, "seed", 20260401)),
    )
    res = compile_multiway_crossover(spec)
    max_rip = Float64(get(mw, "max_sum_ripple_db", Inf))
    res.sum_audit.max_sum_ripple_db <= max_rip || throw(ArgumentError(
        "Quantized multi-way acoustic sum ripple $(round(res.sum_audit.max_sum_ripple_db; digits=3)) dB > max_sum_ripple_db=$max_rip dB"))
    scope = uppercase(String(get(recipe, "projectScope", "SHARED")))
    m = multiway_to_manifest_v0(res; manifest_id="$(name)_v0", project_scope=scope)
    mpath = write_manifest_v0(joinpath(out_dir, "$(name).manifest.json"), m)
    rp = export_multiway_rephase(res, out_dir; formats=(REPHASE_WAV_F32, REPHASE_TXT_ASCII))
    cg = isempty(targets) ? nothing : export_codegen_bundle(m, out_dir, name; targets=targets, spdx_license=spdx)
    sa = res.sum_audit
    rep = Dict{String, Any}(
        "workflow" => "ACOUSTIC_WORKBENCH", "canonical_workflow" => "ACOUSTIC_WORKBENCH",
        "legacy_alias" => get(recipe, "legacy_alias", nothing),
        "family" => String(spec.family), "order" => spec.order,
        "phase_mode" => String(spec.phase_mode), "crossover_freqs_hz" => xfs,
        "ways" => [Dict{String, Any}("name" => w.spec.name, "polarity_applied" => w.auto_polarity_sign,
            "delay_comp_ms" => w.applied_delay_ms, "true_peak_4x_dbtp" => w.analysis.time.true_peak_4x_dbtp,
            "preringing_db" => w.analysis.time.preringing_db) for w in res.ways],
        "acoustic_sum" => Dict{String, Any}(
            "max_sum_ripple_db" => sa.max_sum_ripple_db,
            "rms_sum_err_db" => sa.rms_sum_err_db,
            "max_sum_gd_spread_ms" => sa.max_sum_gd_spread_ms,
            "shared_delay_samples" => sa.shared_delay_samples,
            "is_allpass_sum" => sa.is_allpass_sum,
            "passband_null_detected" => sa.passband_null_detected),
    )
    rpath = _write_json(joinpath(out_dir, "$(name)_report.json"), rep)
    ret = (workflow="ACOUSTIC_WORKBENCH", canonical_workflow="ACOUSTIC_WORKBENCH",
        legacy_alias=get(recipe, "legacy_alias", nothing), ways=length(res.ways),
        result=res, manifest=m, manifest_path=mpath, rephase=rp, codegen=cg, report_path=rpath)
    gx = _apply_global_export(recipe, ret, out_dir; stem=name, ir_class=:fir_multibank, spdx=spdx,
        fs_hz=fs, manifest=m, recipe_result=ret)
    return merge(ret, (global_exports=gx,))
end

function _wfir_target_db(recipe, base_dir, f)
    bands = _parse_eq_bands(recipe)
    if !isempty(bands)
        H = eval_eq_bank_response(bands, f; preamp_db=Float64(get(recipe, "preamp_db", 0.0)))
        return 20.0 .* log10.(max.(abs.(H), 1e-12))
    end
    mf = get(recipe, "measurement_file", nothing)
    if mf !== nothing && !isempty(String(mf))
        m = load_measurement_auto(_resolve(base_dir, mf)).response
        e = _target_db(recipe, base_dir, f) .- makima_interp(m.freqs_hz, m.mag_db, f)
        eq = _block(recipe, "eq_policy")
        return clamp.(e .- sum(e) / length(e), Float64(get(eq, "max_cut_db", -12.0)), Float64(get(eq, "max_boost_db", 6.0)))
    end
    return _target_db(recipe, base_dir, f)
end

function _run_wfir_recipe(recipe, base_dir, out_dir, targets, spdx)
    mkpath(out_dir)
    wf, c = _block(recipe, "warped_fir"), _block(recipe, "constraints")
    name = String(recipe["name"])
    fs = Float64(_req(c, "fs_hz", "constraints"))
    lo, hi = Float64(get(c, "band_low_hz", 20.0)), min(Float64(get(c, "band_high_hz", 20_000.0)), 0.48 * fs)
    f = exp.(range(log(lo), log(hi); length=Int(get(wf, "n_grid", 512))))
    targ_db = _wfir_target_db(recipe, base_dir, f)
    lam_raw = get(wf, "lambda", "bark")
    lam = (lam_raw isa AbstractString && lowercase(String(lam_raw)) == "bark") ? bark_warping_lambda(fs) : Float64(lam_raw)
    res = design_wfir(f, targ_db, fs;
        n_taps=Int(get(recipe, "n_taps", 64)), lambda=lam,
        phase_mode=Symbol(lowercase(String(get(wf, "phase_mode", "minimum")))),
        band_low_hz=lo, band_high_hz=hi, use_wls_qr=Bool(get(wf, "use_wls_qr", true)))
    q_c = _parse_qformat(String(get(wf, "coeff_format", "Q1.23")))
    q_l = _parse_qformat(String(get(wf, "lambda_format", "Q1.23")))
    cert = certify_wfir(res, f, targ_db; coeff_format=q_c, lambda_format=q_l, bits=256)
    max_err = Float64(get(wf, "max_erb_err_db", Inf))
    cert.erb_err_q_db <= max_err || throw(ArgumentError(
        "Quantized WFIR ERB error $(round(cert.erb_err_q_db; digits=3)) dB > max_erb_err_db=$max_err dB"))
    rs = export_wfir_rust_const(res, joinpath(out_dir, sanitize_snake_ident(name; prefix="wfir_") * ".rs");
        module_name=name, coeff_format=q_c, spdx_license=spdx)
    rep = Dict{String, Any}(
        "workflow" => "WARPED_FIR", "canonical_workflow" => "WARPED_FIR",
        "legacy_alias" => get(recipe, "legacy_alias", nothing), "fs_hz" => fs, "n_taps" => length(res.weights),
        "lambda" => res.lambda, "lambda_q" => cert.lambda_q, "turning_point_hz" => res.turning_point_hz,
        "phase_mode" => String(res.phase_mode), "coeff_format" => "Q$(q_c.int_bits).$(q_c.frac_bits)",
        "erb_err_f64_db" => cert.erb_err_f64_db, "erb_err_q_db" => cert.erb_err_q_db,
        "rel_l2_f64_vs_bigfloat" => cert.rel_l2_f64, "rel_l2_f32_vs_bigfloat" => cert.rel_l2_f32,
        "denormal_free_f32" => cert.denormal_free_f32, "oracle_bits" => cert.oracle_bits,
    )
    rpath = _write_json(joinpath(out_dir, "$(name)_report.json"), rep)
    ret = (workflow="WARPED_FIR", canonical_workflow="WARPED_FIR",
        legacy_alias=get(recipe, "legacy_alias", nothing), result=res, certification=cert,
        rust_path=rs, report_path=rpath, manifest_path=nothing)
    gx = _apply_global_export(recipe, (res, cert), out_dir; stem=name, ir_class=:warped_fir, spdx=spdx,
        fs_hz=fs, recipe_result=ret)
    mpath = (gx !== nothing && haskey(gx, :manifest)) ? gx[:manifest][1] : nothing
    return merge(ret, (manifest_path=mpath, global_exports=gx))
end

const _EXTENDED_HANDLERS = Dict(
    "WARPED_FIR" => _run_wfir_recipe,
)
