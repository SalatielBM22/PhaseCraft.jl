# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Included by RecipeRunner: ACOUSTIC_WORKBENCH (single-way parametric & multi-way crossover)
# and WARPED_FIR handlers, plus shared EQ/phase/Linkwitz band parsers.

using ..AcousticImporters: load_measurement_auto, load_wav_measurement, load_rew_filters
using ..ParametricEQ: EQGainAlgorithm, EQ_CONSTANT_Q, EQ_PROPORTIONAL_Q, EQ_CONSTANT_SHAPE, EQ_RAISED_COSINE,
    EQBandKind, BAND_PEAKING, BAND_LOW_SHELF, BAND_HIGH_SHELF, BAND_NOTCH, BAND_TILT,
    ParametricEQBand, eval_eq_bank_response
using ..ParametricPhaseEQ: PhaseBandKind, PHASE_BELL, PHASE_SHELF, GROUP_DELAY_BELL, ParametricPhaseBand
using ..CrossoversAndPhase: CrossoverSpec, AllpassSection, LinkwitzTransformSpec
using ..ParametricWorkbench: WorkbenchSpec, compile_parametric_workbench, workbench_to_manifest_v0, _active_band_mask
using ..AutoPlanner: AutoPlanConfig, estimate_auto_f_res, plan_filter_dimensions, compile_multirate_set
using ..MultiWayCrossover: CrossoverWaySpec, MultiWayCrossoverSpec, compile_multiway_crossover,
    multiway_to_manifest_v0, export_multiway_rephase
using ..WarpedFIR: bark_warping_lambda, design_wfir, certify_wfir, export_wfir_rust_const

function _parse_eq_bands(block::AbstractDict)::Vector{ParametricEQBand}
    kind_map = Dict("peaking" => BAND_PEAKING, "low_shelf" => BAND_LOW_SHELF, "high_shelf" => BAND_HIGH_SHELF, "notch" => BAND_NOTCH, "tilt" => BAND_TILT)
    alg_map = Dict("constant_q" => EQ_CONSTANT_Q, "proportional_q" => EQ_PROPORTIONAL_Q, "constant_shape" => EQ_CONSTANT_SHAPE, "raised_cosine" => EQ_RAISED_COSINE)
    return ParametricEQBand[
        ParametricEQBand(
            kind_map[lowercase(String(b["kind"]))], b["fc_hz"], b["gain_db"], get(b, "q", 1.0 / sqrt(2.0));
            algorithm=alg_map[lowercase(String(get(b, "algorithm", "constant_q")))],
            phase_mode=Symbol(lowercase(String(get(b, "phase_mode", "minimum")))),
            enabled=Bool(get(b, "enabled", true)),
        ) for b in get(block, "parametric_eq", Any[])
    ]
end

function _parse_phase_bands(block::AbstractDict)::Vector{ParametricPhaseBand}
    kind_map = Dict("phase_bell" => PHASE_BELL, "phase_shelf" => PHASE_SHELF, "group_delay_bell" => GROUP_DELAY_BELL)
    return ParametricPhaseBand[
        ParametricPhaseBand(
            kind_map[lowercase(String(b["kind"]))], b["fc_hz"];
            phase_deg=get(b, "phase_deg", 0.0),
            delay_ms=get(b, "delay_ms", 0.0),
            q=get(b, "q", 1.0 / sqrt(2.0)),
            shape=Symbol(lowercase(String(get(b, "shape", "raised_cosine")))),
            enabled=Bool(get(b, "enabled", true)),
        ) for b in get(block, "parametric_phase", Any[])
    ]
end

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

function _run_parametric_workbench_recipe(recipe::AbstractDict, base_dir::AbstractString, out_dir::AbstractString)
    rspec, rdes, rqnt, rexp = _block(recipe, "specification"), _block(recipe, "design"), _block(recipe, "quantization"), _block(recipe, "export")
    mea = _block(rspec, "measurement")
    name = String(get(recipe, "name", "acoustic_workbench"))
    fs_hz = Float64(get(rspec, "fs_hz", 48_000.0))
    n_taps = Int(get(rdes, "n_taps", 1025))
    synth_m = rdes["resolved_method"] == "auto" ? :windowed : Symbol(rdes["resolved_method"])
    win_cfg = _block(rdes, "window")
    win_kind = Symbol(lowercase(String(get(win_cfg, "kind", "albrecht_6"))))

    meas_f = get(mea, "file", nothing)
    meas = if meas_f !== nothing && !isempty(String(meas_f))
        mp = _resolve(base_dir, meas_f)
        if endswith(lowercase(mp), ".wav")
            load_wav_measurement(mp; channel=Int(get(mea, "ir_channel", 1)),
                gate_left_ms=get(mea, "ir_gate_left_ms", nothing),
                gate_right_ms=get(mea, "ir_gate_right_ms", nothing)).record
        else
            load_measurement_auto(mp)
        end
    else
        nothing
    end
    rew_f = get(rspec, "rew_filters_file", nothing)
    rew_bank = (rew_f !== nothing && !isempty(String(rew_f))) ? load_rew_filters(_resolve(base_dir, rew_f)) : nothing

    xos = CrossoverSpec[
        CrossoverSpec(
            Symbol(lowercase(String(x["family"]))), Symbol(lowercase(String(x["pass_type"]))),
            Int(x["order"]), x["fc_hz"];
            fc_high_hz=get(x, "fc_high_hz", nothing),
            phase_mode=Symbol(lowercase(String(get(x, "phase_mode", "linear")))),
            hk_ratio=get(x, "hk_ratio", 1.5), hk_atten_db=get(x, "hk_atten_db", -6.0),
        ) for x in get(rspec, "crossovers", Any[])
    ]
    aps = AllpassSection[
        AllpassSection(Int(a["order"]), a["fc_hz"]; q=get(a, "q", 1.0 / sqrt(2.0)), invert_phase=Bool(get(a, "invert_phase", false)))
        for a in get(rspec, "allpass_sections", Any[])
    ]

    wb_kw = (; fs_hz=fs_hz, synthesis_method=synth_m, window_kind=win_kind,
        window_beta=Float64(get(win_cfg, "beta", 6.5)),
        window_atten_db=Float64(get(win_cfg, "atten_db", 70.0)),
        window_alpha=Float64(get(win_cfg, "alpha", 0.5)),
        window_nw=Float64(get(win_cfg, "nw", 3.0)),
        preamp_db=Float64(get(rspec, "preamp_db", 0.0)),
        measurement=meas, rew_filters=rew_bank,
        eq_bands=_parse_eq_bands(rspec), phase_bands=_parse_phase_bands(rspec),
        crossovers=xos, linkwitz_transforms=_parse_linkwitz_list(get(rspec, "linkwitz_transforms", Any[])),
        allpass_sections=aps,
        min_coherence=Float64(get(mea, "min_coherence", 0.80)),
        coherence_transition=Float64(get(mea, "coherence_transition", 0.10)),
        coherence_model=Symbol(lowercase(String(get(mea, "coherence_model", "raised_cosine")))),
        coherence_n_averages=Int(get(mea, "coherence_n_averages", 16)),
        max_phase_std_deg=Float64(get(mea, "max_phase_std_deg", 10.0)),
        max_induced_gd_ms=get(rspec, "max_induced_gd_ms", nothing),
        excess_phase_bulk_delay_ms=get(mea, "excess_phase_bulk_delay_ms", nothing),
        excess_phase_alpha=Float64(get(mea, "excess_phase_alpha", 0.75)),
        excess_phase_fdw_cycles=get(mea, "excess_phase_fdw_cycles", 6.0),
        band_low_hz=Float64(get(rspec, "band_low_hz", 20.0)),
        band_high_hz=get(rspec, "band_high_hz", nothing),
        seed=UInt64(get(rdes, "seed", 20260401)),
    )
    wb = WorkbenchSpec(name; wb_kw..., n_taps=n_taps)
    gd_ms = get(rspec, "max_group_delay_ms", nothing)
    ap = AutoPlanConfig(; f_res_hz=get(rdes, "f_res_hz", nothing), max_group_delay_ms=gd_ms)
    plan = nothing
    if Bool(get(rdes, "auto_taps", false)) || Bool(get(rdes, "auto_fft", false))
        f_res = ap.f_res_hz === nothing ? estimate_auto_f_res(wb; config=ap) : ap.f_res_hz
        plan = plan_filter_dimensions(fs_hz; f_res_hz=f_res, window_kind=win_kind, window_beta=wb.window_beta,
            phase_mode=synth_m in (:minphase_kolmogorov, :minphase_dhct) ? :minimum : :linear, max_group_delay_ms=gd_ms, config=ap)
        wb = WorkbenchSpec(name; wb_kw...,
            n_taps=Bool(get(rdes, "auto_taps", false)) ? plan.recommended_n_taps : n_taps,
            n_fft=Bool(get(rdes, "auto_fft", false)) ? plan.recommended_n_fft : 0,
            synthesis_method=plan.escalate_to_minphase ? :minphase_kolmogorov : synth_m)
    end
    res = compile_parametric_workbench(wb)
    scope = uppercase(String(get(rexp, "project_scope", "SHARED")))
    tgts, spdx = parse_recipe_codegen_config(recipe)
    q_c = _parse_qformat(String(get(rqnt, "coeff_format", "Q4.20")))
    function emit(r, stem)
        m = workbench_to_manifest_v0(r; manifest_id="$(stem)_v0", project_scope=scope, coeff_format=q_c)
        p = write_manifest_v0(joinpath(out_dir, "$(stem).manifest.json"), m)
        rp = export_rephase_bundle(m, out_dir, stem; formats=(REPHASE_WAV_F32, REPHASE_WAV_F64, REPHASE_TXT_ASCII))
        cg = isempty(tgts) ? nothing : export_codegen_bundle(m, out_dir, stem; targets=tgts, spdx_license=spdx)
        return (manifest=m, manifest_path=p, rephase=rp, codegen=cg)
    end
    rates = get(rspec, "target_sample_rates_hz", nothing)
    others = rates === nothing ? nothing : compile_multirate_set(wb, Float64.(rates); auto_plan=ap)
    for r in (res, (e.result for e in something(others, ()))...)
        gd_ms === nothing && break
        ws = SpectralWorkspace(r.spec.n_fft)
        gd = group_delay_samples!(Vector{Float64}(undef, ws.n_rfft), ws, _dequantize(quantize_taps_to_int64(r.taps_f64, q_c), q_c))
        worst = 1000.0 * maximum(abs, gd[_active_band_mask(r.spec, r.freqs_hz, r.H_target)]; init=0.0) / r.spec.fs_hz
        worst <= gd_ms || throw(ArgumentError(
            "Group delay $(round(worst; digits=3)) ms at $(r.spec.fs_hz) Hz > max_group_delay_ms = $gd_ms"))
    end
    main = emit(res, name)
    rate_set = others === nothing ? nothing : map(others) do e
        merge((fs_hz=e.fs_hz, plan=e.plan, result=e.result), emit(e.result, "$(name)_$(round(Int, e.fs_hz))hz"))
    end
    ret = (workflow="ACOUSTIC_WORKBENCH", ways=1,
        result=res, manifest=main.manifest, manifest_path=main.manifest_path,
        rephase=main.rephase, codegen=main.codegen, auto_plan=plan, rate_set=rate_set)
    gx = _apply_global_export(recipe, ret, out_dir; stem=name, ir_class=:fir_single, spdx=spdx,
        fs_hz=fs_hz, manifest=main.manifest, recipe_result=ret)
    return merge(ret, (global_exports=gx,))
end

function _run_multiway_recipe(recipe, base_dir, out_dir, targets, spdx)
    rspec, rdes, rqnt, rexp = _block(recipe, "specification"), _block(recipe, "design"), _block(recipe, "quantization"), _block(recipe, "export")
    mw = _block(rspec, "multiway_crossover")
    win = _block(rdes, "window")
    name = String(recipe["name"])
    fs = Float64(_req(rspec, "fs_hz", "specification"))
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
        name; fs_hz=fs, n_taps=Int(get(rdes, "n_taps", 1025)), n_fft=Int(get(rdes, "n_fft", 0)),
        crossover_freqs_hz=xfs,
        family=Symbol(lowercase(String(get(mw, "family", "linkwitz_riley")))),
        order=Int(get(mw, "order", 4)),
        phase_mode=Symbol(lowercase(String(get(rdes, "phase_mode", "linear")))),
        ways=ways,
        synthesis_method=rdes["resolved_method"] == "auto" ? :windowed : Symbol(rdes["resolved_method"]),
        window_kind=Symbol(lowercase(String(get(win, "kind", "albrecht_6")))),
        window_beta=Float64(get(win, "beta", 6.5)),
        window_alpha=Float64(get(win, "alpha", 0.25)),
        quantization=_parse_qformat(String(get(rqnt, "coeff_format", "Q1.23"))),
        band_low_hz=Float64(get(rspec, "band_low_hz", 20.0)),
        band_high_hz=get(rspec, "band_high_hz", nothing),
        seed=UInt64(get(rdes, "seed", 20260401)),
    )
    res = compile_multiway_crossover(spec)
    max_rip = Float64(get(rspec, "max_sum_ripple_db", Inf))
    res.sum_audit.max_sum_ripple_db <= max_rip || throw(ArgumentError(
        "Quantized multi-way acoustic sum ripple $(round(res.sum_audit.max_sum_ripple_db; digits=3)) dB > max_sum_ripple_db=$max_rip dB"))
    scope = uppercase(String(get(rexp, "project_scope", "SHARED")))
    m = multiway_to_manifest_v0(res; manifest_id="$(name)_v0", project_scope=scope)
    assert_export_allowed(m) # fail-closed schema/SHA-256/L1 gate before disk write
    mpath = write_manifest_v0(joinpath(out_dir, "$(name).manifest.json"), m)
    rp = export_multiway_rephase(res, out_dir; formats=(REPHASE_WAV_F32, REPHASE_TXT_ASCII))
    cg = isempty(targets) ? nothing : export_codegen_bundle(m, out_dir, name; targets=targets, spdx_license=spdx)
    sa = res.sum_audit
    rep = Dict{String, Any}(
        "workflow" => "ACOUSTIC_WORKBENCH",
        "family" => String(spec.family), "order" => spec.order,
        "phase_mode" => String(spec.phase_mode), "crossover_freqs_hz" => xfs,
        "ways" => [Dict{String, Any}("name" => w.spec.name, "polarity_applied" => w.auto_polarity_sign,
            "delay_comp_ms" => w.applied_delay_ms, "true_peak_4x_dbtp" => w.analysis.time.true_peak_4x_dbtp,
            "preringing_db" => w.analysis.time.preringing_db) for w in res.ways],
        "acoustic_sum" => Dict{String, Any}(
            "max_sum_ripple_db" => sa.max_sum_ripple_db, "rms_sum_err_db" => sa.rms_sum_err_db,
            "max_sum_gd_spread_ms" => sa.max_sum_gd_spread_ms, "shared_delay_samples" => sa.shared_delay_samples,
            "is_allpass_sum" => sa.is_allpass_sum, "passband_null_detected" => sa.passband_null_detected),
    )
    rpath = _write_json(joinpath(out_dir, "$(name)_report.json"), rep)
    ret = (workflow="ACOUSTIC_WORKBENCH", ways=length(res.ways),
        result=res, manifest=m, manifest_path=mpath, rephase=rp, codegen=cg, report_path=rpath)
    gx = _apply_global_export(recipe, ret, out_dir; stem=name, ir_class=:fir_multibank, spdx=spdx,
        fs_hz=fs, manifest=m, recipe_result=ret)
    return merge(ret, (global_exports=gx,))
end

function _wfir_target_db(recipe, base_dir, f)
    rspec = _block(recipe, "specification")
    bands = _parse_eq_bands(rspec)
    if !isempty(bands)
        H = eval_eq_bank_response(bands, f; preamp_db=Float64(get(rspec, "preamp_db", 0.0)))
        return 20.0 .* log10.(max.(abs.(H), 1e-12))
    end
    mf = get(_block(rspec, "measurement"), "file", nothing)
    if mf !== nothing && !isempty(String(mf))
        m = load_measurement_auto(_resolve(base_dir, mf)).response
        e = _target_db(recipe, base_dir, f) .- makima_interp(m.freqs_hz, m.mag_db, f)
        return clamp.(e .- sum(e) / length(e), Float64(get(rspec, "max_cut_db", -12.0)), Float64(get(rspec, "max_boost_db", 6.0)))
    end
    return _target_db(recipe, base_dir, f)
end

function _run_wfir_recipe(recipe, base_dir, out_dir, targets, spdx)
    rspec, rdes, rqnt = _block(recipe, "specification"), _block(recipe, "design"), _block(recipe, "quantization")
    _check_targets(recipe, :warped_fir)
    name = String(recipe["name"])
    fs = Float64(_req(rspec, "fs_hz", "specification"))
    lo, hi = Float64(get(rspec, "band_low_hz", 20.0)), min(Float64(get(rspec, "band_high_hz", 20_000.0)), 0.48 * fs)
    f = exp.(range(log(lo), log(hi); length=Int(get(rdes, "n_grid", 512))))
    targ_db = _wfir_target_db(recipe, base_dir, f)
    lam_raw = get(rdes, "lambda", "bark")
    lam = (lam_raw isa AbstractString && lowercase(String(lam_raw)) == "bark") ? bark_warping_lambda(fs) : Float64(lam_raw)
    res = design_wfir(f, targ_db, fs;
        n_taps=Int(get(rdes, "n_taps", 64)), lambda=lam,
        phase_mode=Symbol(lowercase(String(get(rdes, "phase_mode", "minimum")))),
        band_low_hz=lo, band_high_hz=hi, use_wls_qr=Bool(get(rdes, "use_wls_qr", true)))
    q_c = _parse_qformat(String(get(rqnt, "coeff_format", "Q1.23")))
    q_l = _parse_qformat(String(get(rqnt, "lambda_format", "Q1.23")))
    cert = certify_wfir(res, f, targ_db; coeff_format=q_c, lambda_format=q_l, bits=256)
    max_err = Float64(get(rspec, "max_erb_rms_error_db", Inf))
    cert.erb_err_q_db <= max_err || throw(ArgumentError(
        "Quantized WFIR ERB error $(round(cert.erb_err_q_db; digits=3)) dB > max_erb_rms_error_db=$max_err dB"))
    mkpath(out_dir)
    rs = export_wfir_rust_const(res, joinpath(out_dir, sanitize_snake_ident(name; prefix="wfir_") * ".rs");
        module_name=name, coeff_format=q_c, spdx_license=spdx)
    rep = Dict{String, Any}(
        "workflow" => "WARPED_FIR",
        "fs_hz" => fs, "n_taps" => length(res.weights),
        "lambda" => res.lambda, "lambda_q" => cert.lambda_q, "turning_point_hz" => res.turning_point_hz,
        "phase_mode" => String(res.phase_mode), "coeff_format" => "Q$(q_c.int_bits).$(q_c.frac_bits)",
        "erb_err_f64_db" => cert.erb_err_f64_db, "erb_err_q_db" => cert.erb_err_q_db,
        "rel_l2_f64_vs_bigfloat" => cert.rel_l2_f64, "rel_l2_f32_vs_bigfloat" => cert.rel_l2_f32,
        "denormal_free_f32" => cert.denormal_free_f32, "oracle_bits" => cert.oracle_bits,
    )
    rpath = _write_json(joinpath(out_dir, "$(name)_report.json"), rep)
    ret = (workflow="WARPED_FIR",
        result=res, certification=cert, rust_path=rs, report_path=rpath, manifest_path=nothing)
    gx = _apply_global_export(recipe, (res, cert), out_dir; stem=name, ir_class=:warped_fir, spdx=spdx,
        fs_hz=fs, recipe_result=ret)
    mpath = (gx !== nothing && haskey(gx, :manifest)) ? gx[:manifest][1] : nothing
    return merge(ret, (manifest_path=mpath, global_exports=gx))
end
