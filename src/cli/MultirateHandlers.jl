# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Included by RecipeRunner: MULTIRATE_FIR handlers (cic_comp, half_band, ifir, frm,
# rational_sinc, multistage upsample/downsample) and shared manifest/export helpers.
# Every verifiedMetrics entry is measured on the quantized taps, never on the f64 design.

using ..FixedPoint: compute_l1_acc_bits, estimate_dsp_slices
using ..PhaseEngine: certify_minphase_auto
using ..HalfBandAndCIC: CICSpec, cic_cascade_taps, cic_magnitude_response, design_cic_compensation_fir, design_halfband_vaidyanathan_nguyen
using ..IfirAndFrm: select_narrowband_topology, design_ifir, design_frm
using ..ContinuousBounds: bound_fir_band_continuous
using ..LagrangeAndSincInterp: design_rational_polyphase_sinc, _certify_sinc_stopband
using ..MultistageCascade: MultistageUpsamplerSpec, design_multistage_upsampler, cascade_to_manifest_v0
using ..MultistageDecimator: MultistageDecimatorSpec, design_multistage_decimator, cascade_decimator_to_manifest_v0
using ..OracleBMOA: run_bmoa_audit
using ..ManifestV0Exporter: ParhiScheduleSpec, ParhiFoldedEdge, SiliconResourceBudget, ManifestBankSpec,
    OracleProvenanceSpec, quantize_taps_to_int64, build_manifest_v0, export_verilog_memh, export_xilinx_coe

const _FOLDABLE_SYMMETRIES = ("EVEN_SYMMETRIC", "HALF_BAND_SYMMETRIC", "ODD_ANTISYMMETRIC")

function _apply_global_export(recipe::AbstractDict, artifact, out_dir::AbstractString;
    stem::AbstractString, ir_class::Symbol, spdx::AbstractString, fs_hz::Float64=48_000.0,
    fs_out_hz::Float64=fs_hz, manifest=nothing, sampled_ir=nothing, recipe_result=nothing,
)
    rqnt, rexp = _block(recipe, "quantization"), _block(recipe, "export")
    raw_targets = get(rexp, "targets", String[])
    oq_cfg = get(rqnt, "output_quantizer", nothing)
    (isempty(raw_targets) && oq_cfg === nothing) && return nothing
    rust_layout = Symbol(lowercase(String(get(rexp, "rust_layout", "auto"))))
    latex_style = Symbol(lowercase(String(get(rexp, "latex_style", "ieee_en"))))
    rep_fmt = uppercase(String(get(rqnt, "coeff_format", "Q1.23")))
    scope = uppercase(String(get(rexp, "project_scope", "SHARED")))
    eff_targets = isempty(raw_targets) && :manifest in EXPORT_CAPABILITY_MATRIX[ir_class] ? ["manifest"] : raw_targets
    return export_global_targets(
        artifact, eff_targets, out_dir;
        stem=stem, ir_class=ir_class, spdx_license=spdx, rust_layout=rust_layout,
        latex_style=latex_style, fs_hz=fs_hz, fs_out_hz=fs_out_hz, rep_format=rep_fmt,
        output_quantizer=oq_cfg, manifest=manifest, project_scope=scope,
        sampled_ir=sampled_ir, recipe_result=recipe_result,
    )
end

# Passband ripple (max/min, dB) and stopband attenuation (dB) of `plant(w) * |H(w)|` on a >= 16N dense grid
function _measure_lowpass_db(h::Vector{Float64}, wp::Float64, ws::Float64; plant=(_ -> 1.0))
    n_dense = max(16 * length(h), 2048)
    lo, hi, sb = Inf, 0.0, 0.0
    for k in 0:n_dense
        w = π * k / n_dense
        a = abs(sum(h[n + 1] * cis(-w * n) for n in 0:(length(h) - 1))) * plant(w)
        if w <= wp
            lo, hi = min(lo, a), max(hi, a)
        elseif w >= ws
            sb = max(sb, a)
        end
    end
    return (ripple_db=20.0 * log10(hi / max(lo, 1e-15)), atten_db=-20.0 * log10(max(sb, 1e-15)))
end

function _check_min_atten(recipe::AbstractDict, atten_db::Float64; default::Float64=0.0)
    rspec = _block(recipe, "specification")
    req = Float64(get(rspec, "min_stopband_atten_db", default))
    atten_db >= req || throw(ArgumentError(
        "Quantized realization stopband attenuation $(round(atten_db; digits=2)) dB < required $(req) dB"
    ))
end

"""
    emit_manifest_v0_bundle(recipe, out_dir, name; topology, synthesis, fs_in, fs_out, q_in, q_coeff, q_out,
                            banks, ripple_db, atten_db, imaging_db=nothing, schur_ref=nothing,
                            targets, spdx, families=["XC7A50T"], quantization_method="ROUND_HALF_TO_EVEN") -> NamedTuple

Run a 256-bit BMOA audit on every quantized bank, build/validate/write the v0.1.0 manifest,
and emit `.mem`/`.coe` ROMs plus the requested `Codegen*` targets.
"""
function emit_manifest_v0_bundle(
    recipe::AbstractDict, out_dir::AbstractString, name::AbstractString;
    topology::AbstractString, synthesis::AbstractString, fs_in::Int, fs_out::Int,
    q_in::QFormatSpec, q_coeff::QFormatSpec, q_out::QFormatSpec, banks::Vector{ManifestBankSpec},
    ripple_db::Float64, atten_db::Float64, imaging_db::Union{Nothing, Float64}=nothing,
    schur_ref::Union{Nothing, Float64}=nothing, targets::Vector{CodegenTargetFormat}, spdx::AbstractString,
    families::Vector{String}=String["XC7A50T"], quantization_method::AbstractString="ROUND_HALF_TO_EVEN",
    stopbands_rad::Union{Nothing, AbstractVector{<:Tuple{Real, Real}}}=nothing,
    max_stopband_db::Union{Nothing, Real}=nothing,
    passbands_rad::Union{Nothing, AbstractVector{<:Tuple{Real, Real}}}=nothing,
    max_passband_ripple_db::Union{Nothing, Real}=nothing, gain::Float64=1.0,
)
    rdes, rexp = _block(recipe, "design"), _block(recipe, "export")
    ulps = 0.0
    for b in banks
        a = run_bmoa_audit(_dequantize(b.taps_int, q_coeff); n_samples=max(128, length(b.taps_int) + 128), bits=256)
        ulps = max(ulps, a.worst_direct_ulps, a.worst_fma_ulps)
    end
    max_l1 = maximum(sum(abs(BigInt(t)) for t in b.taps_int; init=BigInt(0)) for b in banks)
    acc_frac = q_in.frac_bits + q_coeff.frac_bits
    acc_int = max(2, compute_l1_acc_bits(q_in.total_bits, max_l1) - acc_frac + 1)
    acc_int <= 32 && acc_int + acc_frac <= 54 || throw(ArgumentError("This filter needs an accumulator of $(acc_int + acc_frac) bits, " *
        "$acc_int of them before the point; the manifest holds 54 and 32. Choose a shorter [quantization].input_format or coeff_format"))
    q_acc = QFormatSpec(acc_int, acc_frac)

    fold = all(b.symmetry in _FOLDABLE_SYMMETRIES for b in banks)
    n_mult = sum(count(!=(0), fold ? b.taps_int[1:cld(length(b.taps_int), 2)] : b.taps_int) for b in banks)
    w_in_eff = q_in.total_bits + (fold ? 1 : 0)
    budgets = [SiliconResourceBudget(f, estimate_dsp_slices(f, w_in_eff, q_coeff.total_bits, n_mult), 0) for f in families]
    parhi = ParhiScheduleSpec("UNFOLDED_PARALLEL", 1, 1, nothing, 2, fold, false, ParhiFoldedEdge[], budgets)
    prov = OracleProvenanceSpec(
        "JULIA_BIGFLOAT", "PhaseCraft 0.1.0", 256, String(synthesis), String(quantization_method), 16,
        Int(get(rdes, "seed", 0)), ripple_db, atten_db, imaging_db, ulps, schur_ref,
    )
    manifest = build_manifest_v0(
        manifest_id="$(name)_v0", project_scope=uppercase(String(get(rexp, "project_scope", "SHARED"))),
        provenance=prov, topology=String(topology),
        input_sample_rate_hz=fs_in, output_sample_rate_hz=fs_out,
        fabric_clock_hz=Int(get(rexp, "fabric_clock_hz", 98_304_000)),
        input_format=q_in, coeff_format=q_coeff, accumulator_format=q_acc, output_format=q_out,
        rounding_mode="CONVERGENT_HALF_TO_EVEN", overflow_policy="SYMMETRIC_SATURATE",
        nominal_passband_gain_decimal=gain == 1.0 ? "1.0" : @sprintf("%.17f", gain), parhi_schedule=parhi, banks=banks,
    )
    # Fail-closed continuous stopband/passband gate BEFORE creating directories or writing any artifact bytes.
    assert_export_allowed(manifest; stopbands_rad=stopbands_rad, max_stopband_db=max_stopband_db,
        passbands_rad=passbands_rad, max_passband_ripple_db=max_passband_ripple_db)
    mkpath(out_dir)
    mpath = write_manifest_v0(joinpath(out_dir, "$(name).manifest.json"), manifest)
    mem = export_verilog_memh(manifest, joinpath(out_dir, "$(name).mem"))
    coe = export_xilinx_coe(manifest, joinpath(out_dir, "$(name).coe"))
    cg = isempty(targets) ? nothing : export_codegen_bundle(
        manifest, out_dir, name; targets=targets, spdx_license=spdx,
        stopbands_rad=stopbands_rad, max_stopband_db=max_stopband_db,
    )
    return (manifest=manifest, manifest_path=mpath, mem_path=mem, coe_path=coe, codegen=cg, max_oracle_ulps=ulps)
end

function _continuous_bound_report_dict(cert; certified_on="quantized_manifest_taps", gain::Float64=1.0)::Dict{String, Any}
    return Dict{String, Any}(
        "certified_on" => certified_on,
        "status" => String(cert.status),
        "passed" => cert.passed,
        "worst_upper_bound_db" => cert.worst_upper_bound_db,
        "nominal_worst_db" => cert.nominal_worst_db,
        "inter_sample_margin_db" => cert.inter_sample_margin_db,
        "bands" => [Dict{String, Any}(
            "w_lo_rad" => b.w_lo_rad,
            "w_hi_rad" => b.w_hi_rad,
            "n_fft" => b.n_fft,
            "nominal_max_db" => b.nominal_max_db,
            "upper_bound_db" => b.upper_bound_db,
            "inter_sample_margin_db" => b.inter_sample_margin_db,
            "stopband_atten_lower_db" => b.summary.continuous_stopband_atten_db + 20.0 * log10(gain), # counts from the passband
        ) for b in cert.bands],
        (String(k) => cert[k] for k in (:quantized_l1_norm, :min_acc_bits_l1_bound) if haskey(cert, k))..., # one manifest bank only
    )
end

# Peak-to-peak passband ripple limit (dB) from a recipe, or nothing (telemetry only)
function _passband_limit_db(recipe::AbstractDict)::Union{Nothing, Float64}
    rspec = _block(recipe, "specification")
    v = get(rspec, "max_passband_ripple_db", nothing)
    return v === nothing ? nothing : Float64(v)
end

function _continuous_passband_report_dict(cert; certified_on="quantized_manifest_taps")::Dict{String, Any}
    finite(x) = isfinite(x) ? x : nothing # JSON has no Inf (band containing a null)
    return Dict{String, Any}(
        "certified_on" => certified_on,
        "status" => String(cert.status),
        "passed" => cert.passed,
        "nominal_ripple_db" => finite(cert.nominal_ripple_db),
        "ripple_upper_bound_db" => finite(cert.worst_ripple_upper_db),
        "max_passband_ripple_db" => cert.max_passband_ripple_db,
        "bands_rad" => [[b.w_lo_rad, b.w_hi_rad] for b in cert.bands],
    )
end

# Shared tail for lowpass FIR workflows (IFIR/FRM, SOCP, CSD/FWL)
function _emit_lowpass(recipe, out_dir, targets, spdx, wf, taps_int, q_coeff, wp, ws; synthesis, report,
        quantization_method="ROUND_HALF_TO_EVEN", schur_ref::Union{Nothing, Float64}=nothing, gain::Float64=1.0)
    rspec, rqnt = _block(recipe, "specification"), _block(recipe, "quantization")
    name = String(recipe["name"])
    m = _measure_lowpass_db(_dequantize(taps_int, q_coeff) ./ gain, wp, ws) # attenuation counts from the passband
    _check_min_atten(recipe, m.atten_db)
    req_sb = Float64(get(rspec, "min_stopband_atten_db", 0.0))
    sb_bands = req_sb > 0.0 ? [(ws, Float64(π))] : nothing
    sb_max = req_sb > 0.0 ? 20.0 * log10(gain) - req_sb : nothing
    pb_bands, pb_max = [(0.0, wp)], _passband_limit_db(recipe)
    sym = taps_int == reverse(taps_int) ? "EVEN_SYMMETRIC" : "NONE"
    fs = _fs_in(recipe)
    out = emit_manifest_v0_bundle(recipe, out_dir, name; topology=sym == "NONE" ? "FIR_TRANSPOSED" : "FIR_SYMMETRIC_FOLDED",
        synthesis=synthesis, quantization_method=quantization_method, fs_in=fs, fs_out=fs,
        q_in=_parse_qformat(get(rqnt, "input_format", "Q1.23")), q_coeff=q_coeff,
        q_out=_parse_qformat(get(rqnt, "output_format", "Q1.23")), banks=[ManifestBankSpec("$(lowercase(wf))_main", sym, taps_int)],
        ripple_db=m.ripple_db, atten_db=m.atten_db, schur_ref=schur_ref, targets=targets, spdx=spdx, families=_families(recipe), gain=gain,
        stopbands_rad=sb_bands, max_stopband_db=sb_max, passbands_rad=pb_bands, max_passband_ripple_db=pb_max)
    cp = certify_manifest_continuous_passband(out.manifest, pb_bands; max_passband_ripple_db=pb_max)
    cb = certify_manifest_continuous_stopband(out.manifest, [(ws, Float64(π))];
        target_stopband_db=sb_max, fail_closed=(sb_max !== nothing))
    rep = merge(Dict{String, Any}(
        "workflow" => wf,
        "n_taps" => length(taps_int), "coeff_format" => "Q$(q_coeff.int_bits).$(q_coeff.frac_bits)",
        "quantized_passband_ripple_db" => m.ripple_db, "quantized_stopband_atten_db" => m.atten_db,
        "continuous_post_quantization_bound" => _continuous_bound_report_dict(cb; gain=gain),
        "continuous_passband_bound" => _continuous_passband_report_dict(cp)), report)
    ret = merge((workflow=wf,
        realized=m, continuous_bound=cb,
        report_path=_write_json(joinpath(out_dir, "$(name)_report.json"), rep)), out)
    gx = _apply_global_export(recipe, ret, out_dir; stem=name, ir_class=:fir_single, spdx=spdx,
        fs_hz=Float64(fs), manifest=out.manifest, recipe_result=ret)
    return merge(ret, (global_exports=gx,))
end

function _run_cic_comp_recipe(recipe::AbstractDict, out_dir::AbstractString, targets, spdx)
    rspec, rdes, rqnt = _block(recipe, "specification"), _block(recipe, "design"), _block(recipe, "quantization")
    name = String(recipe["name"])
    plant = _req(rspec, "cic", "specification")
    cic = CICSpec(Int(plant["stages"]), Int(plant["rate_change"]), Int(get(plant, "diff_delay", 1)), Int(get(plant, "input_bits", 16)))
    fs_in = _fs_in(recipe)
    fs_in % cic.rate_change_R == 0 || throw(ArgumentError("[specification].fs_hz must be divisible by [specification.cic].rate_change"))
    fs_out = Int(get(rspec, "output_sample_rate_hz", fs_in ÷ cic.rate_change_R))
    wp = π * Float64(_req(rspec, "passband_edge", "specification"))
    ws = π * Float64(_req(rspec, "stopband_edge", "specification"))
    comp = design_cic_compensation_fir(
        cic, Int(_req(rdes, "n_taps", "design")), wp, ws; method=:remez,
        pb_weight=Float64(get(rdes, "pb_weight", 1.0)), sb_weight=Float64(get(rdes, "sb_weight", 1.0)),
    )
    q_coeff = _parse_qformat(get(rqnt, "coeff_format", "Q2.16"))
    taps_int = quantize_taps_to_int64(comp.taps, q_coeff)
    taps_int == reverse(taps_int) || throw(ArgumentError("Quantization broke Type-I symmetry of the compensation FIR"))
    m = _measure_lowpass_db(_dequantize(taps_int, q_coeff), wp, ws; plant=w -> cic_magnitude_response(cic, w))
    _check_min_atten(recipe, m.atten_db)
    # The limits hold for the CIC and the compensator together, so the gate judges both as one FIR at the CIC input rate
    req_sb = Float64(get(rspec, "min_stopband_atten_db", 0.0))
    R, label = cic.rate_change_R, "CIC and quantized compensation FIR of $name"
    h_casc = cic_cascade_taps(cic, _dequantize(taps_int, q_coeff))
    cb = certify_taps_continuous_stopband(h_casc, [(ws / R, π / R)]; label=label,
        target_stopband_db=req_sb > 0.0 ? -req_sb : nothing, fail_closed=true, max_n_fft=1 << 22) # R times longer than the FIR
    cp = certify_taps_continuous_passband(h_casc, [(0.0, wp / R)]; label=label,
        max_passband_ripple_db=_passband_limit_db(recipe), fail_closed=true)
    out = emit_manifest_v0_bundle(
        recipe, out_dir, name; topology="FIR_SYMMETRIC_FOLDED", synthesis="FILIP_REMEZ",
        fs_in=fs_in, fs_out=fs_out,
        q_in=_parse_qformat(get(rqnt, "input_format", "Q1.15")), q_coeff=q_coeff,
        q_out=_parse_qformat(get(rqnt, "output_format", "Q1.23")),
        banks=[ManifestBankSpec("comp_fir_main", "EVEN_SYMMETRIC", taps_int)],
        ripple_db=m.ripple_db, atten_db=m.atten_db, targets=targets, spdx=spdx, families=_families(recipe),
    )
    on = "cic_cascade_of_quantized_manifest_taps"
    rep = Dict{String, Any}(
        "workflow" => "MULTIRATE_FIR",
        "topology" => "cic_comp", "n_taps" => length(taps_int),
        "quantized_passband_ripple_db" => m.ripple_db, "quantized_stopband_atten_db" => m.atten_db,
        "continuous_post_quantization_bound" => _continuous_bound_report_dict(cb; certified_on=on),
        "continuous_passband_bound" => _continuous_passband_report_dict(cp; certified_on=on),
    )
    rpath = _write_json(joinpath(out_dir, "$(name)_report.json"), rep)
    ret = merge((workflow="MULTIRATE_FIR",
        topology=:cic_comp, cic=cic, design=comp, realized=m, continuous_bound=cb, report_path=rpath), out)
    gx = _apply_global_export(recipe, ret, out_dir; stem=name, ir_class=:fir_single, spdx=spdx,
        fs_hz=Float64(fs_in), fs_out_hz=Float64(fs_out), manifest=out.manifest, recipe_result=ret)
    return merge(ret, (global_exports=gx,))
end

function _run_half_band_recipe(recipe::AbstractDict, out_dir::AbstractString, targets, spdx)
    rspec, rdes, rqnt = _block(recipe, "specification"), _block(recipe, "design"), _block(recipe, "quantization")
    name = String(recipe["name"])
    wp = π * Float64(_req(rspec, "passband_edge", "specification"))
    hb = design_halfband_vaidyanathan_nguyen(Int(_req(rdes, "n_taps", "design")), wp)
    q_coeff = _parse_qformat(get(rqnt, "coeff_format", "Q1.17"))
    taps_int = quantize_taps_to_int64(hb.taps, q_coeff)
    all(taps_int[i] == 0 for i in eachindex(hb.taps) if hb.taps[i] == 0.0) ||
        throw(ArgumentError("Quantization did not preserve the exact half-band zero taps"))
    taps_int == reverse(taps_int) || throw(ArgumentError("Quantization broke half-band symmetry"))
    m = _measure_lowpass_db(_dequantize(taps_int, q_coeff), wp, π - wp)
    _check_min_atten(recipe, m.atten_db)
    req_sb = Float64(get(rspec, "min_stopband_atten_db", 0.0))
    sb_bands = req_sb > 0.0 ? [(Float64(π) - wp, Float64(π))] : nothing
    sb_max = req_sb > 0.0 ? -req_sb : nothing
    pb_bands, pb_max = [(0.0, wp)], _passband_limit_db(recipe)
    fs_in = _fs_in(recipe)
    fs_out = Int(get(rspec, "output_sample_rate_hz", fs_in ÷ 2))
    out = emit_manifest_v0_bundle(
        recipe, out_dir, name; topology="FIR_HALF_BAND", synthesis="VAIDYANATHAN_NGUYEN_HALF_BAND",
        fs_in=fs_in, fs_out=fs_out,
        q_in=_parse_qformat(get(rqnt, "input_format", "Q1.23")), q_coeff=q_coeff,
        q_out=_parse_qformat(get(rqnt, "output_format", "Q1.23")),
        banks=[ManifestBankSpec("hb_main", "HALF_BAND_SYMMETRIC", taps_int)],
        ripple_db=m.ripple_db, atten_db=m.atten_db, targets=targets, spdx=spdx, families=_families(recipe),
        stopbands_rad=sb_bands, max_stopband_db=sb_max, passbands_rad=pb_bands, max_passband_ripple_db=pb_max,
    )
    cp = certify_manifest_continuous_passband(out.manifest, pb_bands; max_passband_ripple_db=pb_max)
    cb = certify_manifest_continuous_stopband(out.manifest, [(Float64(π) - wp, Float64(π))];
        target_stopband_db=sb_max, fail_closed=(sb_max !== nothing))
    rep = Dict{String, Any}(
        "workflow" => "MULTIRATE_FIR",
        "topology" => "half_band", "n_taps" => length(taps_int),
        "quantized_passband_ripple_db" => m.ripple_db, "quantized_stopband_atten_db" => m.atten_db,
        "continuous_post_quantization_bound" => _continuous_bound_report_dict(cb),
        "continuous_passband_bound" => _continuous_passband_report_dict(cp),
    )
    rpath = _write_json(joinpath(out_dir, "$(name)_report.json"), rep)
    ret = merge((workflow="MULTIRATE_FIR",
        topology=:half_band, design=hb, realized=m, continuous_bound=cb, report_path=rpath), out)
    gx = _apply_global_export(recipe, ret, out_dir; stem=name, ir_class=:fir_single, spdx=spdx,
        fs_hz=Float64(fs_in), fs_out_hz=Float64(fs_out), manifest=out.manifest, recipe_result=ret)
    return merge(ret, (global_exports=gx,))
end

function _run_narrowband_recipe(recipe::AbstractDict, base_dir, out_dir, targets, spdx)
    rdes, rqnt = _block(recipe, "design"), _block(recipe, "quantization")
    wp, ws = _edges(recipe)
    dp, ds = Float64(_req(rdes, "delta_p", "design")), Float64(_req(rdes, "delta_s", "design"))
    mode = lowercase(String(get(rdes, "topology", "auto")))
    topo = select_narrowband_topology(wp, ws; mode=mode)
    frm = topo === :frm
    k = get(rdes, "interpolation_factor", nothing)
    r = frm ? design_frm(wp, ws, dp, ds; M=k) : design_ifir(wp, ws, dp, ds; L=k)
    q = _parse_qformat(get(rqnt, "coeff_format", "Q1.23"))
    taps_int = quantize_taps_to_int64(0.5 .* (r.taps_eq .+ reverse(r.taps_eq)), q)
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
    return merge(_emit_lowpass(recipe, out_dir, targets, spdx, "MULTIRATE_FIR", taps_int, q, wp, ws; synthesis="FILIP_REMEZ", report=rep),
        (design=r, topology=topo))
end

function _run_rational_sinc_recipe(recipe::AbstractDict, out_dir::AbstractString, targets, spdx)
    rspec, rdes, rqnt = _block(recipe, "specification"), _block(recipe, "design"), _block(recipe, "quantization")
    name = String(recipe["name"])
    fs_in = Float64(_fs_in(recipe))
    fs_out = Float64(_req(rspec, "output_sample_rate_hz", "specification"))
    L = Int(get(rspec, "interp_factor", round(Int, fs_out)))
    M = Int(get(rspec, "decim_factor", round(Int, fs_in)))
    fs_in * L == fs_out * M || throw(ArgumentError(
        "[specification] interp_factor/decim_factor = $L/$M does not turn $fs_in Hz into $fs_out Hz"))
    win = Symbol(lowercase(String(get(_block(rdes, "window"), "kind", "kaiser"))))
    adb = Float64(get(rspec, "min_stopband_atten_db", 80.0))
    tr = Float64(get(rdes, "transition_ratio", 0.1))
    kp = Int(get(rdes, "taps_per_phase", 0))
    res = design_rational_polyphase_sinc(L, M; window=win, target_stopband_db=adb, transition_ratio=tr, fs_in_hz=fs_in, taps_per_phase=kp)
    q_c = _parse_qformat(String(get(rqnt, "coeff_format", "Q1.23")))
    q_in = _parse_qformat(String(get(rqnt, "input_format", "Q1.23")))
    q_out = _parse_qformat(String(get(rqnt, "output_format", "Q1.23")))
    taps_int = quantize_taps_to_int64(res.prototype_f64, q_c)
    h_q, ws = _dequantize(taps_int, q_c), π / max(res.spec.L, res.spec.M)
    atten_db, cert_method, _ = _certify_sinc_stopband(h_q, ws, adb, 256)
    _check_min_atten(recipe, atten_db; default=adb)
    ripple_db = bound_fir_band_continuous(h_q, 0.0, (1.0 - tr) * ws).continuous_passband_ripple_db
    sym = taps_int == reverse(taps_int) ? "EVEN_SYMMETRIC" : "NONE"
    out = emit_manifest_v0_bundle(
        recipe, out_dir, name; topology=sym == "NONE" ? "FIR_POLYPHASE" : "FIR_SYMMETRIC_FOLDED",
        synthesis="FILIP_REMEZ", fs_in=round(Int, fs_in), fs_out=round(Int, fs_out),
        q_in=q_in, q_coeff=q_c, q_out=q_out, banks=[ManifestBankSpec("sinc_main", sym, taps_int)],
        ripple_db=ripple_db, atten_db=atten_db, targets=targets, spdx=spdx, families=_families(recipe),
    )
    rep = Dict{String, Any}(
        "workflow" => "MULTIRATE_FIR",
        "topology" => "rational_sinc", "L" => res.spec.L, "M" => res.spec.M, "window" => String(res.spec.window),
        "n_proto_taps" => res.n_proto_taps, "taps_per_phase" => res.taps_per_phase,
        "max_phase_dc_err" => res.max_phase_dc_err, "quantized_stopband_atten_db" => atten_db, "quantized_passband_ripple_db" => ripple_db,
        "certification_method" => String(cert_method),
        "realization_note" => "the prototype has a DC gain of 1; the resampler multiplies its output by L to keep the level",
    )
    rpath = _write_json(joinpath(out_dir, "$(name)_report.json"), rep)
    ret = merge((workflow="MULTIRATE_FIR",
        topology=:rational_sinc, design=res, realized=(atten_db=atten_db, ripple_db=ripple_db), report_path=rpath), out)
    gx = _apply_global_export(recipe, ret, out_dir; stem=name, ir_class=:fir_single, spdx=spdx,
        fs_hz=fs_in, fs_out_hz=Float64(fs_out), manifest=out.manifest, recipe_result=ret)
    return merge(ret, (global_exports=gx,))
end

function _run_multistage_recipe(recipe::AbstractDict, out_dir::AbstractString, targets, spdx)
    rspec, rqnt = _block(recipe, "specification"), _block(recipe, "quantization")
    rep_fmt = uppercase(String(get(rqnt, "coeff_format", "Q1.23")))
    name = String(recipe["name"])
    fs_in = Float64(_fs_in(recipe))
    direction = lowercase(String(get(rspec, "direction", "upsample")))
    direction in ("upsample", "downsample") || throw(ArgumentError("[specification].direction must be 'upsample' or 'downsample' (got '$direction')"))
    adb = Float64(get(rspec, "min_stopband_atten_db", 80.0))
    q_c = rep_fmt == "DS32" ? QFormatSpec(1, 31) : _parse_qformat(rep_fmt)
    q_design = rep_fmt == "DS32" ? nothing : q_c # double-single Rust keeps the design taps to about 48 bits

    is_down = direction == "downsample"
    fac = Int(get(rspec, "rate_factor", 4))
    res = is_down ? design_multistage_decimator(MultistageDecimatorSpec(fs_in, fac; target_stopband_db=adb); coeff_format=q_design) :
        design_multistage_upsampler(MultistageUpsamplerSpec(fs_in, fac; target_stopband_db=adb); coeff_format=q_design)
    _check_min_atten(recipe, min(res.composite_base_stopband_atten_db, is_down ? res.composite_worst_alias_atten_db : res.composite_worst_image_atten_db); default=adb)
    scope = uppercase(String(get(_block(recipe, "export"), "project_scope", "SHARED")))
    m = is_down ? cascade_decimator_to_manifest_v0(res; manifest_id="$(name)_v0", project_scope=scope, coeff_format=q_c) :
        cascade_to_manifest_v0(res; manifest_id="$(name)_v0", project_scope=scope, coeff_format=q_c)
    assert_export_allowed(m) # fail-closed schema/SHA-256/L1 gate before disk write (composite stopband certified in BigFloat(256) above)
    mpath = write_manifest_v0(joinpath(out_dir, "$(name).manifest.json"), m)
    rep = Dict{String, Any}(
        "workflow" => "MULTIRATE_FIR",
        "topology" => "multistage", "direction" => direction, "rate_factor" => fac,
        (is_down ? "decim_factor" : "upsample_factor") => fac,
        "coeff_format" => rep_fmt, "n_stages" => length(res.stages),
        "stage_taps" => [s.n_taps for s in res.stages],
        "composite_base_stopband_atten_db" => res.composite_base_stopband_atten_db,
        "manifest_stopband_atten_db" => m["oracleProvenance"]["verifiedMetrics"]["stopbandAttenuationDb"],
        "oracle_bits" => res.oracle_bits,
    )
    if is_down
        rep["total_dc_gain"] = res.total_dc_gain
        rep["composite_passband_ripple_db"] = res.composite_passband_ripple_db
        rep["composite_worst_alias_atten_db"] = res.composite_worst_alias_atten_db
    else
        rep["composite_worst_image_atten_db"] = res.composite_worst_image_atten_db
    end
    ret = (workflow="MULTIRATE_FIR",
        topology=:multistage, direction=is_down ? :downsample : :upsample,
        design=res, manifest=m, manifest_path=mpath)
    gx = _apply_global_export(recipe, res, out_dir; stem=name, ir_class=:fir_multibank, spdx=spdx,
        fs_hz=fs_in, fs_out_hz=res.fs_out_hz, manifest=m, recipe_result=ret)
    if gx !== nothing && haskey(gx, :output_quantizer)
        rep["output_quantizer"] = JSON3.read(read(gx[:output_quantizer][1], String), Dict{String, Any})
    end
    rpath = _write_json(joinpath(out_dir, "$(name)_report.json"), rep)
    return merge(ret, (report_path=rpath, report=rep, global_exports=gx))
end

function _run_multirate_fir_recipe(recipe::AbstractDict, base_dir, out_dir::AbstractString, targets, spdx)
    topo = recipe["design"]["topology"] # checked by normalize_recipe
    if topo == "cic_comp"
        return _run_cic_comp_recipe(recipe, out_dir, targets, spdx)
    elseif topo == "half_band"
        return _run_half_band_recipe(recipe, out_dir, targets, spdx)
    elseif topo == "rational_sinc"
        return _run_rational_sinc_recipe(recipe, out_dir, targets, spdx)
    elseif topo == "multistage"
        return _run_multistage_recipe(recipe, out_dir, targets, spdx)
    end
    return _run_narrowband_recipe(recipe, base_dir, out_dir, targets, spdx) # auto, ifir, frm
end
