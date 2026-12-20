# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Included by RecipeRunner: dispatches the new interpolator/multirate selections inside the
# canonical MULTIRATE_FIR (`rational_sinc`, `multistage`) and FRACTIONAL_DELAY
# (`lagrange_farrow`, `thiran_allpass`, `wls_allpass`, `omoms5`) workflows.

using ..LagrangeAndSincInterp: design_lagrange_farrow, design_rational_polyphase_sinc, resample_rational_polyphase
using ..FractionalDelayIIR: design_thiran_allpass, design_wls_allpass_fd, apply_allpass_fd
using ..OMOMSAndBsplinesExt: omoms5_poles, omoms5_prefilter, omoms5_eval, omoms5_kernel
using ..MultistageCascade: MultistageUpsamplerSpec, design_multistage_upsampler, cascade_to_manifest_v0
using ..MultistageDecimator: MultistageDecimatorSpec, design_multistage_decimator, cascade_decimator_to_manifest_v0

function _apply_global_export(recipe::AbstractDict, artifact, out_dir::AbstractString;
    stem::AbstractString, ir_class::Symbol, spdx::AbstractString, fs_hz::Float64=48_000.0,
    fs_out_hz::Float64=fs_hz, manifest=nothing, sampled_ir=nothing, recipe_result=nothing,
)
    exp_cfg = get(recipe, "export", Dict{String, Any}())
    raw_targets = get(exp_cfg, "targets", String[])
    rep_cfg = get(recipe, "representation", Dict{String, Any}())
    oq_cfg = get(rep_cfg, "output_quantizer", nothing)
    (isempty(raw_targets) && oq_cfg === nothing) && return nothing
    rust_layout = Symbol(lowercase(String(get(rep_cfg, "rust_layout", "auto"))))
    latex_style = Symbol(lowercase(String(get(exp_cfg, "latex_style", "ieee_en"))))
    rep_fmt = uppercase(String(get(rep_cfg, "format", "")))
    scope = uppercase(String(get(recipe, "projectScope", "SHARED")))
    eff_targets = isempty(raw_targets) ? ["manifest"] : raw_targets
    return export_global_targets(
        artifact, eff_targets, out_dir;
        stem=stem, ir_class=ir_class, spdx_license=spdx, rust_layout=rust_layout,
        latex_style=latex_style, fs_hz=fs_hz, fs_out_hz=fs_out_hz, rep_format=rep_fmt,
        output_quantizer=oq_cfg, manifest=manifest, project_scope=scope,
        sampled_ir=sampled_ir, recipe_result=recipe_result,
    )
end

function _run_rational_sinc_recipe(recipe::AbstractDict, out_dir::AbstractString, targets, spdx)
    mkpath(out_dir)
    mr = _mr(recipe)
    name = String(recipe["name"])
    fs_in = Float64(_fs_in(recipe))
    fs_out = Float64(_mr_require(mr, "output_sample_rate_hz"))
    L = Int(get(mr, "interp_factor", round(Int, fs_out)))
    M = Int(get(mr, "decim_factor", round(Int, fs_in)))
    win = Symbol(lowercase(String(get(mr, "window", "kaiser"))))
    adb = Float64(get(get(recipe, "constraints", Dict{String, Any}()), "min_stopband_atten_db", 120.0))
    tr = Float64(get(mr, "transition_ratio", 0.1))
    kp = Int(get(mr, "taps_per_phase", 0))
    res = design_rational_polyphase_sinc(L, M; window=win, target_stopband_db=adb, transition_ratio=tr, fs_in_hz=fs_in, taps_per_phase=kp)
    q_c = _parse_qformat(String(get(mr, "coeff_format", "Q1.23")))
    q_in = _parse_qformat(String(get(mr, "input_format", "Q1.23")))
    q_out = _parse_qformat(String(get(mr, "output_format", "Q1.23")))
    # Emit compact single-bank manifest for prototype (when <= 2048 taps) or polyphase branch 0 + full report
    taps_m = res.n_proto_taps <= 2048 ? res.prototype_f64 : res.branches[1]
    taps_int = quantize_taps_to_int64(taps_m, q_c)
    sym = taps_int == reverse(taps_int) ? "EVEN_SYMMETRIC" : "NONE"
    out = emit_manifest_v0_bundle(
        recipe, out_dir, name; topology=sym == "NONE" ? "FIR_POLYPHASE" : "FIR_SYMMETRIC_FOLDED",
        synthesis="FILIP_REMEZ", fs_in=round(Int, fs_in), fs_out=round(Int, fs_out),
        q_in=q_in, q_coeff=q_c, q_out=q_out, banks=[ManifestBankSpec("sinc_main", sym, taps_int)],
        ripple_db=0.0, atten_db=res.stopband_atten_db, targets=targets, spdx=spdx, families=_families(mr),
    )
    rep = Dict{String, Any}(
        "workflow" => "MULTIRATE_FIR", "canonical_workflow" => "MULTIRATE_FIR",
        "legacy_alias" => get(recipe, "legacy_alias", nothing), "topology" => "rational_sinc",
        "L" => res.spec.L, "M" => res.spec.M, "window" => String(res.spec.window),
        "n_proto_taps" => res.n_proto_taps, "taps_per_phase" => res.taps_per_phase,
        "max_phase_dc_err" => res.max_phase_dc_err, "stopband_atten_db" => res.stopband_atten_db,
        "certification_method" => String(res.certification_method),
    )
    rpath = _write_json(joinpath(out_dir, "$(name)_report.json"), rep)
    ret = merge((workflow="MULTIRATE_FIR", canonical_workflow="MULTIRATE_FIR",
        legacy_alias=get(recipe, "legacy_alias", nothing), topology=:rational_sinc,
        design=res, realized=(atten_db=res.stopband_atten_db, ripple_db=0.0), report_path=rpath), out)
    gx = _apply_global_export(recipe, ret, out_dir; stem=name, ir_class=:fir_single, spdx=spdx,
        fs_hz=fs_in, manifest=out.manifest, recipe_result=ret)
    return merge(ret, (global_exports=gx,))
end

function _run_multistage_recipe(recipe::AbstractDict, out_dir::AbstractString, targets, spdx)
    mkpath(out_dir)
    mr = _mr(recipe)
    rep_cfg = get(recipe, "representation", Dict{String, Any}())
    rep_fmt = uppercase(String(get(rep_cfg, "format", "Q1.23")))
    name = String(recipe["name"])
    fs_in = Float64(_fs_in(recipe))
    direction = lowercase(String(get(mr, "direction", "upsample")))
    direction in ("upsample", "downsample") || throw(ArgumentError("[multirate].direction must be 'upsample' or 'downsample' (got '$direction')"))
    adb = Float64(get(get(recipe, "constraints", Dict{String, Any}()), "min_stopband_atten_db", 215.0))
    q_c = rep_fmt == "DS32" ? QFormatSpec(1, 31) : _parse_qformat(String(get(mr, "coeff_format", rep_fmt in ("FLOAT64", "FLOAT32", "CSD") ? "Q1.23" : rep_fmt)))

    if direction == "downsample"
        dm_fac = Int(get(mr, "rate_factor", get(mr, "decim_factor", 4)))
        spec = MultistageDecimatorSpec(fs_in, dm_fac; target_stopband_db=adb)
        res = design_multistage_decimator(spec)
        m = cascade_decimator_to_manifest_v0(res; manifest_id="$(name)_v0", coeff_format=q_c)
        mpath = write_manifest_v0(joinpath(out_dir, "$(name).manifest.json"), m)
        rep = Dict{String, Any}(
            "workflow" => "MULTIRATE_FIR", "canonical_workflow" => "MULTIRATE_FIR",
            "legacy_alias" => get(recipe, "legacy_alias", nothing), "topology" => "multistage",
            "direction" => "downsample", "rate_factor" => dm_fac, "decim_factor" => dm_fac,
            "representation_format" => rep_fmt, "n_stages" => length(res.stages),
            "stage_taps" => [s.n_taps for s in res.stages], "total_dc_gain" => res.total_dc_gain,
            "composite_passband_ripple_db" => res.composite_passband_ripple_db,
            "composite_worst_alias_atten_db" => res.composite_worst_alias_atten_db,
            "composite_base_stopband_atten_db" => res.composite_base_stopband_atten_db,
            "oracle_bits" => res.oracle_bits,
        )
        ret = (workflow="MULTIRATE_FIR", canonical_workflow="MULTIRATE_FIR",
            legacy_alias=get(recipe, "legacy_alias", nothing), topology=:multistage, direction=:downsample,
            design=res, manifest=m, manifest_path=mpath)
        gx = _apply_global_export(recipe, res, out_dir; stem=name, ir_class=:fir_multibank, spdx=spdx,
            fs_hz=fs_in, fs_out_hz=res.fs_out_hz, manifest=m, recipe_result=ret)
        if gx !== nothing && haskey(gx, :output_quantizer)
            rep["output_quantizer"] = JSON3.read(read(gx[:output_quantizer][1], String), Dict{String, Any})
        end
        rpath = _write_json(joinpath(out_dir, "$(name)_report.json"), rep)
        return merge(ret, (report_path=rpath, report=rep, global_exports=gx))
    end

    up_fac = Int(get(mr, "rate_factor", get(mr, "upsample_factor", 4)))
    spec = MultistageUpsamplerSpec(fs_in, up_fac; target_stopband_db=adb)
    res = design_multistage_upsampler(spec)
    m = cascade_to_manifest_v0(res; manifest_id="$(name)_v0", coeff_format=q_c)
    mpath = write_manifest_v0(joinpath(out_dir, "$(name).manifest.json"), m)
    rep = Dict{String, Any}(
        "workflow" => "MULTIRATE_FIR", "canonical_workflow" => "MULTIRATE_FIR",
        "legacy_alias" => get(recipe, "legacy_alias", nothing), "topology" => "multistage",
        "direction" => "upsample", "rate_factor" => up_fac, "upsample_factor" => up_fac,
        "representation_format" => rep_fmt, "n_stages" => length(res.stages),
        "stage_taps" => [s.n_taps for s in res.stages],
        "composite_worst_image_atten_db" => res.composite_worst_image_atten_db,
        "composite_base_stopband_atten_db" => res.composite_base_stopband_atten_db,
        "oracle_bits" => res.oracle_bits,
    )
    ret = (workflow="MULTIRATE_FIR", canonical_workflow="MULTIRATE_FIR",
        legacy_alias=get(recipe, "legacy_alias", nothing), topology=:multistage, direction=:upsample,
        design=res, manifest=m, manifest_path=mpath)
    gx = _apply_global_export(recipe, res, out_dir; stem=name, ir_class=:fir_multibank, spdx=spdx,
        fs_hz=fs_in, fs_out_hz=res.fs_out_hz, manifest=m, recipe_result=ret)
    if gx !== nothing && haskey(gx, :output_quantizer)
        rep["output_quantizer"] = JSON3.read(read(gx[:output_quantizer][1], String), Dict{String, Any})
    end
    rpath = _write_json(joinpath(out_dir, "$(name)_report.json"), rep)
    return merge(ret, (report_path=rpath, report=rep, global_exports=gx))
end

function _run_lagrange_farrow_recipe(recipe::AbstractDict, out_dir::AbstractString, targets, spdx)
    mkpath(out_dir)
    mr = _mr(recipe)
    name = String(recipe["name"])
    P = Int(get(mr, "farrow_degree", 5))
    alpha = Float64(get(mr, "passband_edge", 0.22))
    n_images = Int(get(mr, "farrow_n_images", 4))
    lf = design_lagrange_farrow(P; alpha=alpha, n_images=n_images, n_phases_audit=128)
    q_c = _parse_qformat(String(get(mr, "coeff_format", "Q5.23")))
    banks = ManifestBankSpec[]
    for p in 0:P
        ti = quantize_taps_to_int64(lf.subfilters[p + 1], q_c)
        sym = iseven(p) ? (lf.is_even_length ? "EVEN_SYMMETRIC" : "NONE") : (lf.is_even_length ? "ODD_ANTISYMMETRIC" : "NONE")
        push!(banks, ManifestBankSpec("c$(p)", sym, ti))
    end
    fs_in = _fs_in(recipe)
    fs_out = Int(get(mr, "output_sample_rate_hz", fs_in))
    out = emit_manifest_v0_bundle(
        recipe, out_dir, name; topology="FARROW_MODIFIED", synthesis="VESMA_SARAMAKI_MODIFIED_FARROW",
        fs_in=fs_in, fs_out=fs_out, q_in=_parse_qformat(String(get(mr, "input_format", "Q1.23"))),
        q_coeff=q_c, q_out=_parse_qformat(String(get(mr, "output_format", "Q1.23"))),
        banks=banks, ripple_db=lf.passband_ripple_db, atten_db=-lf.worst_case_imaging_db,
        imaging_db=lf.worst_case_imaging_db, targets=targets, spdx=spdx, families=_families(mr),
    )
    rep = Dict{String, Any}(
        "workflow" => "FRACTIONAL_DELAY", "canonical_workflow" => "FRACTIONAL_DELAY",
        "legacy_alias" => get(recipe, "legacy_alias", nothing), "method" => "lagrange_farrow",
        "degree_P" => P, "n_taps" => lf.n_taps, "worst_case_imaging_db" => lf.worst_case_imaging_db,
        "passband_ripple_db" => lf.passband_ripple_db,
    )
    rpath = _write_json(joinpath(out_dir, "$(name)_report.json"), rep)
    ret = merge((workflow="FRACTIONAL_DELAY", canonical_workflow="FRACTIONAL_DELAY",
        legacy_alias=get(recipe, "legacy_alias", nothing), method=:lagrange_farrow, design=lf, report_path=rpath), out)
    gx = _apply_global_export(recipe, ret, out_dir; stem=name, ir_class=:farrow_bank, spdx=spdx,
        fs_hz=Float64(fs_in), manifest=out.manifest, recipe_result=ret)
    return merge(ret, (global_exports=gx,))
end

function _run_allpass_fd_recipe(recipe::AbstractDict, out_dir::AbstractString, method::Symbol)
    mkpath(out_dir)
    mr = _mr(recipe)
    name = String(recipe["name"])
    fs_hz = Float64(_fs_in(recipe))
    N = Int(get(mr, "order", get(recipe, "n_taps", 4)))
    D = Float64(get(mr, "target_delay", Float64(N) + 0.35))
    wp = π * Float64(get(mr, "passband_edge", 0.75))
    res = method === :wls_allpass ? design_wls_allpass_fd(N, D, wp) : design_thiran_allpass(N, D; wp_rad=wp)
    imp = zeros(Float64, 256); imp[1] = 1.0
    ir = apply_allpass_fd(imp, res)
    rep = Dict{String, Any}(
        "workflow" => "FRACTIONAL_DELAY", "canonical_workflow" => "FRACTIONAL_DELAY",
        "legacy_alias" => get(recipe, "legacy_alias", nothing), "method" => String(method),
        "order" => res.order, "delay_samples" => res.delay, "max_mag_dev" => res.max_mag_dev,
        "max_phase_delay_err" => res.max_phase_delay_err, "max_group_delay_err" => res.max_group_delay_err,
        "schur_cohn_status" => String(res.schur_cohn.status), "a" => res.a, "b" => res.b,
    )
    rpath = _write_json(joinpath(out_dir, "$(name)_report.json"), rep)
    spdx = validate_spdx_license(String(get(get(recipe, "export", Dict{String, Any}()), "spdx_license", "MPL-2.0")))
    ret = (workflow="FRACTIONAL_DELAY", canonical_workflow="FRACTIONAL_DELAY",
        legacy_alias=get(recipe, "legacy_alias", nothing), method=method, design=res,
        sampled_ir=ir, manifest_path=nothing, report_path=rpath)
    gx = _apply_global_export(recipe, res, out_dir; stem=name, ir_class=:allpass_iir, spdx=spdx,
        fs_hz=fs_hz, sampled_ir=ir, recipe_result=ret)
    mpath = (gx !== nothing && haskey(gx, :manifest)) ? gx[:manifest][1] : nothing
    return merge(ret, (manifest_path=mpath, global_exports=gx))
end

function _run_omoms5_recipe(recipe::AbstractDict, out_dir::AbstractString)
    mkpath(out_dir)
    name = String(recipe["name"])
    fs_hz = Float64(_fs_in(recipe))
    ts = range(-3.0, 3.0; length=257)
    ir = Float64[omoms5_kernel(Float64(t)) for t in ts]
    poles = omoms5_poles()
    rep = Dict{String, Any}(
        "workflow" => "FRACTIONAL_DELAY", "canonical_workflow" => "FRACTIONAL_DELAY",
        "legacy_alias" => get(recipe, "legacy_alias", nothing), "method" => "omoms5",
        "z1" => poles.z1, "z2" => poles.z2, "gain" => poles.gain,
        "q0" => poles.q0, "q1" => poles.q1, "q2" => poles.q2,
    )
    rpath = _write_json(joinpath(out_dir, "$(name)_report.json"), rep)
    spdx = validate_spdx_license(String(get(get(recipe, "export", Dict{String, Any}()), "spdx_license", "MPL-2.0")))
    ret = (workflow="FRACTIONAL_DELAY", canonical_workflow="FRACTIONAL_DELAY",
        legacy_alias=get(recipe, "legacy_alias", nothing), method=:omoms5, poles=poles,
        sampled_ir=ir, manifest_path=nothing, report_path=rpath)
    gx = _apply_global_export(recipe, ir, out_dir; stem=name, ir_class=:omoms_spline, spdx=spdx,
        fs_hz=fs_hz, sampled_ir=ir, recipe_result=ret)
    return merge(ret, (global_exports=gx,))
end
