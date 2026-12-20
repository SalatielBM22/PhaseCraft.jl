# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Included by RecipeRunner: FRACTIONAL_DELAY handlers
# (modified_farrow, transposed_farrow, lagrange_farrow, thiran_allpass, wls_allpass, omoms5).

using ..FarrowAndSplines: design_modified_farrow, design_transposed_farrow, verify_farrow_imaging
using ..LagrangeAndSincInterp: design_lagrange_farrow
using ..FractionalDelayIIR: design_thiran_allpass, design_wls_allpass_fd, apply_allpass_fd
using ..OMOMSAndBsplinesExt: omoms5_poles, omoms5_kernel

function _run_farrow_asrc_recipe(recipe::AbstractDict, out_dir::AbstractString, targets, spdx)
    mr = _mr(recipe)
    name = String(recipe["name"])
    fs_in = _fs_in(recipe)
    fs_out = Int(_mr_require(mr, "output_sample_rate_hz"))
    method = Symbol(lowercase(String(get(mr, "method", "modified_farrow"))))
    transposed = method === :transposed_farrow || (method === :modified_farrow && fs_out < fs_in)
    N = Int(_mr_require(recipe, "n_taps"))
    P = Int(_mr_require(mr, "farrow_degree"))
    alpha = Float64(_mr_require(mr, "passband_edge"))
    n_images = Int(get(mr, "farrow_n_images", 4))
    design = transposed ? design_transposed_farrow : design_modified_farrow
    far = design(N, P, alpha; n_images=n_images, n_phases_audit=128)
    q_coeff = _parse_qformat(get(mr, "coeff_format", "Q5.23"))
    banks = ManifestBankSpec[]
    for p in 0:P
        ti = quantize_taps_to_int64(far.subfilters[p + 1], q_coeff)
        sym = iseven(p) ? "EVEN_SYMMETRIC" : "ODD_ANTISYMMETRIC"
        ti == (iseven(p) ? 1 : -1) .* reverse(ti) || throw(ArgumentError("Quantization broke c$(p) $(sym)"))
        push!(banks, ManifestBankSpec("c$(p)", sym, ti))
    end
    subs_q = [_dequantize(b.taps_int, q_coeff) for b in banks]
    aud = verify_farrow_imaging(subs_q, alpha; n_phases=128, n_images=n_images, n_freq=max(64, 16 * N))
    max_img = Float64(get(mr, "max_imaging_db", -60.0))
    aud.worst_case_imaging_db <= max_img || throw(ArgumentError(
        "Quantized Farrow imaging $(round(aud.worst_case_imaging_db; digits=2)) dB > max_imaging_db=$(max_img) dB; widen coeff_format"
    ))
    out = emit_manifest_v0_bundle(
        recipe, out_dir, name; topology=transposed ? "FARROW_TRANSPOSED" : "FARROW_MODIFIED",
        synthesis=transposed ? "VESMA_SARAMAKI_TRANSPOSED_FARROW" : "VESMA_SARAMAKI_MODIFIED_FARROW",
        fs_in=fs_in, fs_out=fs_out,
        q_in=_parse_qformat(get(mr, "input_format", "Q1.23")), q_coeff=q_coeff,
        q_out=_parse_qformat(get(mr, "output_format", "Q1.23")), banks=banks,
        ripple_db=aud.passband_ripple_db, atten_db=-aud.worst_case_imaging_db, imaging_db=aud.worst_case_imaging_db,
        targets=targets, spdx=spdx, families=_families(mr),
    )
    ret = merge((workflow="FRACTIONAL_DELAY", canonical_workflow="FRACTIONAL_DELAY",
        method=transposed ? :transposed_farrow : :modified_farrow, design=far, realized=aud), out)
    gx = _apply_global_export(recipe, ret, out_dir; stem=name, ir_class=:farrow_bank, spdx=spdx,
        fs_hz=Float64(fs_in), manifest=out.manifest, recipe_result=ret)
    return merge(ret, (global_exports=gx,))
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
        "method" => "lagrange_farrow", "degree_P" => P, "n_taps" => lf.n_taps,
        "worst_case_imaging_db" => lf.worst_case_imaging_db, "passband_ripple_db" => lf.passband_ripple_db,
    )
    rpath = _write_json(joinpath(out_dir, "$(name)_report.json"), rep)
    ret = merge((workflow="FRACTIONAL_DELAY", canonical_workflow="FRACTIONAL_DELAY",
        method=:lagrange_farrow, design=lf, report_path=rpath), out)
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
        "method" => String(method), "order" => res.order, "delay_samples" => res.delay,
        "max_mag_dev" => res.max_mag_dev, "max_phase_delay_err" => res.max_phase_delay_err,
        "max_group_delay_err" => res.max_group_delay_err,
        "schur_cohn_status" => String(res.schur_cohn.status), "a" => res.a, "b" => res.b,
    )
    rpath = _write_json(joinpath(out_dir, "$(name)_report.json"), rep)
    spdx = validate_spdx_license(String(get(get(recipe, "export", Dict{String, Any}()), "spdx_license", "MPL-2.0")))
    ret = (workflow="FRACTIONAL_DELAY", canonical_workflow="FRACTIONAL_DELAY",
        method=method, design=res, sampled_ir=ir, manifest_path=nothing, report_path=rpath)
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
        "method" => "omoms5", "z1" => poles.z1, "z2" => poles.z2, "gain" => poles.gain,
        "q0" => poles.q0, "q1" => poles.q1, "q2" => poles.q2,
    )
    rpath = _write_json(joinpath(out_dir, "$(name)_report.json"), rep)
    spdx = validate_spdx_license(String(get(get(recipe, "export", Dict{String, Any}()), "spdx_license", "MPL-2.0")))
    ret = (workflow="FRACTIONAL_DELAY", canonical_workflow="FRACTIONAL_DELAY",
        method=:omoms5, poles=poles, sampled_ir=ir, manifest_path=nothing, report_path=rpath)
    gx = _apply_global_export(recipe, ir, out_dir; stem=name, ir_class=:omoms_spline, spdx=spdx,
        fs_hz=fs_hz, sampled_ir=ir, recipe_result=ret)
    return merge(ret, (global_exports=gx,))
end

function _run_fractional_delay_recipe(recipe::AbstractDict, base_dir, out_dir::AbstractString, targets, spdx)
    mr = _mr(recipe)
    method = lowercase(String(get(mr, "method", "modified_farrow")))
    if method in ("modified_farrow", "transposed_farrow")
        return _run_farrow_asrc_recipe(recipe, out_dir, targets, spdx)
    elseif method == "lagrange_farrow"
        return _run_lagrange_farrow_recipe(recipe, out_dir, targets, spdx)
    elseif method == "thiran_allpass"
        return _run_allpass_fd_recipe(recipe, out_dir, :thiran_allpass)
    elseif method == "wls_allpass"
        return _run_allpass_fd_recipe(recipe, out_dir, :wls_allpass)
    elseif method == "omoms5"
        return _run_omoms5_recipe(recipe, out_dir)
    else
        throw(ArgumentError("Unsupported FRACTIONAL_DELAY method '$method' (expected modified_farrow, transposed_farrow, lagrange_farrow, thiran_allpass, wls_allpass, omoms5)"))
    end
end
