# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Included by RecipeRunner: MULTIRATE_CIC_COMP, MULTIRATE_HALF_BAND and FARROW_ASRC workflows, plus the
# shared manifest v0 + FPGA ROM (.mem/.coe) + codegen emission also used by SPARSE_FPGA_MOO.
# Every verifiedMetrics entry is measured on the quantized taps, never on the f64 design.

using ..FixedPoint: QFormatSpec, compute_l1_acc_bits, estimate_dsp_slices
using ..PhaseEngine: certify_minphase_auto
using ..HalfBandAndCIC: CICSpec, cic_magnitude_response, design_cic_compensation_fir, design_halfband_vaidyanathan_nguyen
using ..FarrowAndSplines: design_modified_farrow, design_transposed_farrow, verify_farrow_imaging
using ..OracleBMOA: run_bmoa_audit
using ..ManifestV0Exporter: ParhiScheduleSpec, ParhiFoldedEdge, SiliconResourceBudget, ManifestBankSpec,
    OracleProvenanceSpec, quantize_taps_to_int64, build_manifest_v0, export_verilog_memh, export_xilinx_coe

const _FOLDABLE_SYMMETRIES = ("EVEN_SYMMETRIC", "HALF_BAND_SYMMETRIC", "ODD_ANTISYMMETRIC")

function _parse_qformat(s::AbstractString)::QFormatSpec
    m = match(r"^Q(\d+)\.(\d+)$", s)
    m === nothing && throw(ArgumentError("Invalid fixed-point format '$s' (expected Qm.n)"))
    return QFormatSpec(parse(Int, m[1]), parse(Int, m[2]))
end

_mr(recipe::AbstractDict) = get(recipe, "multirate", Dict{String, Any}())

function _mr_require(mr::AbstractDict, key::AbstractString)
    haskey(mr, key) || throw(ArgumentError("Recipe [multirate] is missing required key '$key'"))
    return mr[key]
end

_dequantize(taps_int::Vector{Int64}, q::QFormatSpec) = Float64.(taps_int) ./ exp2(q.frac_bits) # exact below 2^53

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

"""
    emit_manifest_v0_bundle(recipe, out_dir, name; topology, synthesis, fs_in, fs_out, q_in, q_coeff, q_out,
                            banks, ripple_db, atten_db, imaging_db=nothing, schur_ref=nothing,
                            targets, spdx, budgets=nothing) -> NamedTuple

Run a 256-bit BMOA audit on every quantized bank (`maxOracleErrorUlps` = worst Muller fractional ULP of the
direct and FMA kernels; the catastrophic-cancellation family can drive it far above the ~1e-16 relative L2
error on near-zero outputs), build/validate/write the v0.1.0 manifest, and emit
`.mem`/`.coe` ROMs plus the requested `Codegen*` targets. The schedule declares symmetry pre-adder folding
when every bank is symmetric, and the DSP budget counts the realized non-zero multipliers.
"""
function emit_manifest_v0_bundle(
    recipe::AbstractDict, out_dir::AbstractString, name::AbstractString;
    topology::AbstractString, synthesis::AbstractString, fs_in::Int, fs_out::Int,
    q_in::QFormatSpec, q_coeff::QFormatSpec, q_out::QFormatSpec, banks::Vector{ManifestBankSpec},
    ripple_db::Float64, atten_db::Float64, imaging_db::Union{Nothing, Float64}=nothing,
    schur_ref::Union{Nothing, Float64}=nothing, targets::Vector{CodegenTargetFormat}, spdx::AbstractString,
    families::Vector{String}=String["XC7A50T"], quantization_method::AbstractString="ROUND_HALF_TO_EVEN",
)
    mkpath(out_dir)
    ulps = 0.0
    for b in banks
        a = run_bmoa_audit(_dequantize(b.taps_int, q_coeff); n_samples=max(128, length(b.taps_int) + 128), bits=256)
        ulps = max(ulps, a.worst_direct_ulps, a.worst_fma_ulps)
    end
    max_l1 = maximum(sum(abs(BigInt(t)) for t in b.taps_int; init=BigInt(0)) for b in banks)
    acc_frac = q_in.frac_bits + q_coeff.frac_bits
    q_acc = QFormatSpec(max(2, compute_l1_acc_bits(q_in.total_bits, max_l1) - acc_frac + 1), acc_frac)

    fold = all(b.symmetry in _FOLDABLE_SYMMETRIES for b in banks)
    n_mult = sum(count(!=(0), fold ? b.taps_int[1:cld(length(b.taps_int), 2)] : b.taps_int) for b in banks)
    w_in_eff = q_in.total_bits + (fold ? 1 : 0) # the pre-adder widens the multiplicand by one bit
    budgets = [SiliconResourceBudget(f, estimate_dsp_slices(f, w_in_eff, q_coeff.total_bits, n_mult), 0) for f in families]
    parhi = ParhiScheduleSpec("UNFOLDED_PARALLEL", 1, 1, nothing, 2, fold, false, ParhiFoldedEdge[], budgets)
    prov = OracleProvenanceSpec(
        "JULIA_BIGFLOAT", "PhaseCraft 0.1.0", 256, String(synthesis), String(quantization_method), 16,
        Int(get(recipe, "seed", 0)), ripple_db, atten_db, imaging_db, ulps, schur_ref,
    )
    mr = _mr(recipe)
    manifest = build_manifest_v0(
        manifest_id="$(name)_v0", project_scope=uppercase(String(get(recipe, "projectScope", "SHARED"))),
        provenance=prov, topology=String(topology),
        input_sample_rate_hz=fs_in, output_sample_rate_hz=fs_out,
        fabric_clock_hz=Int(get(mr, "fabric_clock_hz", 98_304_000)),
        input_format=q_in, coeff_format=q_coeff, accumulator_format=q_acc, output_format=q_out,
        rounding_mode="CONVERGENT_HALF_TO_EVEN", overflow_policy="SYMMETRIC_SATURATE",
        parhi_schedule=parhi, banks=banks,
    )
    mpath = write_manifest_v0(joinpath(out_dir, "$(name).manifest.json"), manifest)
    mem = export_verilog_memh(manifest, joinpath(out_dir, "$(name).mem"))
    coe = export_xilinx_coe(manifest, joinpath(out_dir, "$(name).coe"))
    cg = isempty(targets) ? nothing : export_codegen_bundle(manifest, out_dir, name; targets=targets, spdx_license=spdx)
    return (manifest=manifest, manifest_path=mpath, mem_path=mem, coe_path=coe, codegen=cg, max_oracle_ulps=ulps)
end

function _check_min_atten(recipe::AbstractDict, atten_db::Float64)
    c = get(recipe, "constraints", Dict{String, Any}())
    req = Float64(get(c, "min_stopband_atten_db", 0.0))
    atten_db >= req || throw(ArgumentError(
        "Quantized realization stopband attenuation $(round(atten_db; digits=2)) dB < required $(req) dB"
    ))
end

_fs_in(recipe::AbstractDict) = round(Int, Float64(_mr_require(get(recipe, "constraints", Dict{String, Any}()), "fs_hz")))
_families(mr::AbstractDict) = String[String(f) for f in get(mr, "silicon_families", ["XC7A50T"])]

function _run_cic_comp_recipe(recipe::AbstractDict, out_dir::AbstractString, targets, spdx)
    mr = _mr(recipe)
    name = String(recipe["name"])
    cic = CICSpec(
        Int(_mr_require(mr, "cic_stages")), Int(_mr_require(mr, "cic_rate_change")),
        Int(get(mr, "cic_diff_delay", 1)), Int(get(mr, "cic_input_bits", 16)),
    )
    fs_in = _fs_in(recipe)
    fs_in % cic.rate_change_R == 0 || throw(ArgumentError("constraints.fs_hz must be divisible by cic_rate_change"))
    wp = π * Float64(_mr_require(mr, "passband_edge"))
    ws = π * Float64(_mr_require(mr, "stopband_edge"))
    comp = design_cic_compensation_fir(
        cic, Int(_mr_require(recipe, "n_taps")), wp, ws; method=:remez,
        pb_weight=Float64(get(mr, "pb_weight", 1.0)), sb_weight=Float64(get(mr, "sb_weight", 1.0)),
    )
    q_coeff = _parse_qformat(get(mr, "coeff_format", "Q2.16"))
    taps_int = quantize_taps_to_int64(comp.taps, q_coeff)
    taps_int == reverse(taps_int) || throw(ArgumentError("Quantization broke Type-I symmetry of the compensation FIR"))
    m = _measure_lowpass_db(_dequantize(taps_int, q_coeff), wp, ws; plant=w -> cic_magnitude_response(cic, w))
    _check_min_atten(recipe, m.atten_db)
    out = emit_manifest_v0_bundle(
        recipe, out_dir, name; topology="FIR_SYMMETRIC_FOLDED", synthesis="FILIP_REMEZ",
        fs_in=fs_in, fs_out=Int(get(mr, "output_sample_rate_hz", fs_in ÷ cic.rate_change_R)),
        q_in=_parse_qformat(get(mr, "input_format", "Q1.15")), q_coeff=q_coeff,
        q_out=_parse_qformat(get(mr, "output_format", "Q1.23")),
        banks=[ManifestBankSpec("comp_fir_main", "EVEN_SYMMETRIC", taps_int)],
        ripple_db=m.ripple_db, atten_db=m.atten_db, targets=targets, spdx=spdx, families=_families(mr),
    )
    ret = merge((workflow="MULTIRATE_FIR", canonical_workflow="MULTIRATE_FIR",
        legacy_alias=get(recipe, "legacy_alias", nothing), topology=:cic_comp, cic=cic, design=comp, realized=m), out)
    gx = _apply_global_export(recipe, ret, out_dir; stem=name, ir_class=:fir_single, spdx=spdx,
        fs_hz=Float64(fs_in), manifest=out.manifest, recipe_result=ret)
    return merge(ret, (global_exports=gx,))
end

function _run_half_band_recipe(recipe::AbstractDict, out_dir::AbstractString, targets, spdx)
    mr = _mr(recipe)
    name = String(recipe["name"])
    wp = π * Float64(_mr_require(mr, "passband_edge"))
    hb = design_halfband_vaidyanathan_nguyen(Int(_mr_require(recipe, "n_taps")), wp)
    q_coeff = _parse_qformat(get(mr, "coeff_format", "Q1.17"))
    taps_int = quantize_taps_to_int64(hb.taps, q_coeff)
    # Vaidyanathan-Nguyen structural zeros must survive quantization exactly
    all(taps_int[i] == 0 for i in eachindex(hb.taps) if hb.taps[i] == 0.0) ||
        throw(ArgumentError("Quantization did not preserve the exact half-band zero taps"))
    taps_int == reverse(taps_int) || throw(ArgumentError("Quantization broke half-band symmetry"))
    m = _measure_lowpass_db(_dequantize(taps_int, q_coeff), wp, π - wp)
    _check_min_atten(recipe, m.atten_db)
    fs_in = _fs_in(recipe)
    out = emit_manifest_v0_bundle(
        recipe, out_dir, name; topology="FIR_HALF_BAND", synthesis="VAIDYANATHAN_NGUYEN_HALF_BAND",
        fs_in=fs_in, fs_out=Int(get(mr, "output_sample_rate_hz", fs_in ÷ 2)),
        q_in=_parse_qformat(get(mr, "input_format", "Q1.23")), q_coeff=q_coeff,
        q_out=_parse_qformat(get(mr, "output_format", "Q1.23")),
        banks=[ManifestBankSpec("hb_main", "HALF_BAND_SYMMETRIC", taps_int)],
        ripple_db=m.ripple_db, atten_db=m.atten_db, targets=targets, spdx=spdx, families=_families(mr),
    )
    ret = merge((workflow="MULTIRATE_FIR", canonical_workflow="MULTIRATE_FIR",
        legacy_alias=get(recipe, "legacy_alias", nothing), topology=:half_band, design=hb, realized=m), out)
    gx = _apply_global_export(recipe, ret, out_dir; stem=name, ir_class=:fir_single, spdx=spdx,
        fs_hz=Float64(fs_in), manifest=out.manifest, recipe_result=ret)
    return merge(ret, (global_exports=gx,))
end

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
        legacy_alias=get(recipe, "legacy_alias", nothing), method=transposed ? :transposed_farrow : :modified_farrow,
        design=far, realized=aud), out)
    gx = _apply_global_export(recipe, ret, out_dir; stem=name, ir_class=:farrow_bank, spdx=spdx,
        fs_hz=Float64(fs_in), manifest=out.manifest, recipe_result=ret)
    return merge(ret, (global_exports=gx,))
end

function _run_multirate_fir_recipe(recipe::AbstractDict, base_dir, out_dir::AbstractString, targets, spdx)
    mr = _mr(recipe)
    topo = lowercase(String(get(mr, "topology", haskey(mr, "cic_stages") ? "cic_comp" : (haskey(mr, "delta_p") ? "auto" : "half_band"))))
    if topo == "cic_comp"
        return _run_cic_comp_recipe(recipe, out_dir, targets, spdx)
    elseif topo == "half_band"
        return _run_half_band_recipe(recipe, out_dir, targets, spdx)
    elseif topo == "rational_sinc"
        return _run_rational_sinc_recipe(recipe, out_dir, targets, spdx)
    elseif topo == "multistage"
        return _run_multistage_recipe(recipe, out_dir, targets, spdx)
    elseif topo in ("auto", "ifir", "frm")
        return _run_narrowband_recipe(recipe, base_dir, out_dir, targets, spdx)
    else
        throw(ArgumentError("Unsupported MULTIRATE_FIR topology '$topo' (expected auto, cic_comp, half_band, ifir, frm, rational_sinc, multistage)"))
    end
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

const _MULTIRATE_HANDLERS = Dict(
    "MULTIRATE_FIR" => _run_multirate_fir_recipe,
    "FRACTIONAL_DELAY" => _run_fractional_delay_recipe,
)

# SPARSE_FPGA_MOO manifest: Q1.17 integers straight from the sparse solver; no stopband in an EQ target (0 dB claimed)
function _emit_sparse_manifest(recipe::AbstractDict, sp, w, fs_hz::Float64, out_dir::AbstractString, targets, spdx)
    taps_int = Int64.(sp.q17_ints)
    sym = taps_int == reverse(taps_int) ? "EVEN_SYMMETRIC" : "NONE"
    q17 = QFormatSpec(1, 17)
    sc = certify_minphase_auto(_dequantize(taps_int, q17); bits=256)
    fs = round(Int, fs_hz)
    return emit_manifest_v0_bundle(
        recipe, out_dir, String(recipe["name"]); topology=sym == "NONE" ? "FIR_TRANSPOSED" : "FIR_SYMMETRIC_FOLDED",
        synthesis="SPARSE_REWEIGHTED_L1", fs_in=fs, fs_out=fs,
        q_in=QFormatSpec(1, 23), q_coeff=q17, q_out=QFormatSpec(1, 23),
        banks=[ManifestBankSpec("sparse_main", sym, taps_int)],
        ripple_db=w.max_band_err_db, atten_db=0.0,
        schur_ref=sc.status == :strictly_minimum_phase ? sc.max_reflection_coeff : nothing,
        targets=targets, spdx=spdx,
    )
end
