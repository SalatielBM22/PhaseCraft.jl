# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module GlobalExporter

using JSON3
using Printf
using WAV
using ..Contracts: REPHASE_WAV_F32, REPHASE_WAV_F64, REPHASE_TXT_ASCII
using ..FixedPoint: QFormatSpec, compute_l1_acc_bits, estimate_dsp_slices
using ..ManifestV0Exporter: ManifestBankSpec, OracleProvenanceSpec, ParhiFoldedEdge, ParhiScheduleSpec,
    SiliconResourceBudget, build_manifest_v0, export_verilog_memh, export_xilinx_coe, verify_manifest_v0, write_manifest_v0
using ..CodegenCommon: validate_spdx_license, sanitize_snake_ident, sanitize_pascal_ident
using ..CodegenRust: export_rust_fir
using ..CodegenRustDoubleSingle: export_rust_fir_double_single
using ..MultistageCascade: MultistageCascadeResult, export_rust_multistage_cascade_ds
using ..MultistageDecimator: MultistageDecimatorResult, export_rust_multistage_decimator_ds
using ..CodegenSystemVerilog: export_sv_fir, export_sv_coeffs_pkg
using ..CodegenAmaranth: export_amaranth_fir
using ..ExportGate: export_rephase_bundle
using ..DiffIIRBiquads: SOSFitResult, SOSCertification, export_sos_rust_const, eval_svf_time_domain
using ..WarpedFIR: WFIRDesignResult, WFIRCertification, eval_wfir_time_domain, export_wfir_rust_const
using ..FractionalDelayIIR: ThiranAllpassResult, WlsAllpassResult, apply_allpass_fd
using ..LatexExport: export_latex_bundle, export_latex_bundle_from_recipe_result
using ..PlotsABNT: generate_abnt_plots_from_recipe_result

export ALL_EXPORT_TARGETS,
    EXPORT_CAPABILITY_MATRIX,
    canonicalize_export_targets,
    check_export_capabilities,
    build_sos_manifest_v0,
    export_global_targets

include("OutputQuantizer.jl")

const ALL_EXPORT_TARGETS = (
    :manifest, :wav, :txt_rephase, :rust_no_std, :rust_ds32,
    :systemverilog, :amaranth, :coe, :mem, :plots, :latex,
)

const EXPORT_CAPABILITY_MATRIX = Dict{Symbol, Tuple{Vararg{Symbol}}}(
    :fir_single => ALL_EXPORT_TARGETS,
    :fir_multibank => ALL_EXPORT_TARGETS,
    :farrow_bank => ALL_EXPORT_TARGETS,
    :iir_sos => (:manifest, :wav, :txt_rephase, :rust_no_std, :plots, :latex),
    :allpass_iir => (:manifest, :wav, :txt_rephase, :rust_no_std, :plots, :latex),
    :warped_fir => (:manifest, :wav, :txt_rephase, :rust_no_std, :plots, :latex),
    :omoms_spline => (:wav, :txt_rephase, :plots, :latex),
)

const _TARGET_ALIASES = Dict{String, Symbol}(
    "manifest" => :manifest, "manifest_v0" => :manifest,
    "wav" => :wav, "wav_f32" => :wav, "wav_f64" => :wav,
    "txt_rephase" => :txt_rephase, "rephase_txt" => :txt_rephase, "txt" => :txt_rephase,
    "rust_no_std" => :rust_no_std, "rust_fir" => :rust_no_std, "rust" => :rust_no_std,
    "rust_ds32" => :rust_ds32, "rust_fir_ds32" => :rust_ds32,
    "systemverilog" => :systemverilog, "sv_fir" => :systemverilog, "sv" => :systemverilog, "sv_pkg" => :systemverilog,
    "amaranth" => :amaranth, "amaranth_fir" => :amaranth,
    "coe" => :coe, "mem" => :mem,
    "plots" => :plots, "latex" => :latex,
)

function canonicalize_export_targets(raw_targets)::Vector{Symbol}
    out = Symbol[]
    seen = Set{Symbol}()
    for r in raw_targets
        k = lowercase(String(r))
        haskey(_TARGET_ALIASES, k) || throw(ArgumentError(
            "Unsupported export target '$r'. Valid targets: $(join(String.(ALL_EXPORT_TARGETS), ", "))"
        ))
        sym = _TARGET_ALIASES[k]
        if !(sym in seen)
            push!(out, sym); push!(seen, sym)
        end
    end
    return out
end

function check_export_capabilities(ir_class::Symbol, targets::AbstractVector{Symbol})
    haskey(EXPORT_CAPABILITY_MATRIX, ir_class) || throw(ArgumentError("Unknown IR class ':$ir_class'"))
    allowed = EXPORT_CAPABILITY_MATRIX[ir_class]
    unsupported = Symbol[t for t in targets if !(t in allowed)]
    if !isempty(unsupported)
        throw(ArgumentError(
            "Export target(s) $(join(String.(unsupported), ", ")) are incompatible with IR class ':$ir_class'. " *
            "Supported targets for ':$ir_class': $(join(String.(allowed), ", "))."
        ))
    end
    return nothing
end

function _bank_single_manifest(base_m::AbstractDict, bank_dict::AbstractDict, stem::AbstractString)
    p = base_m["payload"]
    fp = p["fixedPoint"]
    q_in = QFormatSpec(Int(fp["inputFormat"]["intBits"]), Int(fp["inputFormat"]["fracBits"]))
    q_c = QFormatSpec(Int(fp["coeffFormat"]["intBits"]), Int(fp["coeffFormat"]["fracBits"]))
    q_out = QFormatSpec(Int(fp["outputFormat"]["intBits"]), Int(fp["outputFormat"]["fracBits"]))
    taps = Int64.(bank_dict["tapsInt"])
    sym = String(bank_dict["symmetry"])
    max_l1 = sum(abs(BigInt(t)) for t in taps; init=BigInt(0))
    acc_frac = q_in.frac_bits + q_c.frac_bits
    q_acc = QFormatSpec(max(2, compute_l1_acc_bits(q_in.total_bits, max_l1) - acc_frac + 1), acc_frac)
    fold = sym in ("EVEN_SYMMETRIC", "HALF_BAND_SYMMETRIC", "ODD_ANTISYMMETRIC")
    n_mult = count(!=(Int64(0)), fold ? taps[1:cld(length(taps), 2)] : taps)
    parhi = ParhiScheduleSpec(
        "UNFOLDED_PARALLEL", 1, 1, nothing, 2, fold, false, ParhiFoldedEdge[],
        [SiliconResourceBudget("XC7A50T", estimate_dsp_slices("XC7A50T", q_in.total_bits + (fold ? 1 : 0), q_c.total_bits, n_mult), 0)],
    )
    op = base_m["oracleProvenance"]
    vm = op["verifiedMetrics"]
    prov = OracleProvenanceSpec(
        String(op["producerLanguage"]), String(op["producerVersion"]), Int(op["oraclePrecisionBits"]),
        String(op["synthesisMethod"]), String(op["quantizationMethod"]), Int(op["realizedDenseGridFactor"]),
        get(op, "seed", nothing), Float64(vm["passbandRippleDb"]), Float64(vm["stopbandAttenuationDb"]),
        get(vm, "worstCaseImagingDb", nothing), Float64(vm["maxOracleErrorUlps"]), get(vm, "schurCohnMaxReflection", nothing),
    )
    clk = p["clocking"]
    topo = fold ? "FIR_SYMMETRIC_FOLDED" : "FIR_TRANSPOSED"
    return build_manifest_v0(
        manifest_id=String(stem), project_scope=String(base_m["projectScope"]), provenance=prov, topology=topo,
        input_sample_rate_hz=Int(clk["inputSampleRateHz"]), output_sample_rate_hz=Int(clk["outputSampleRateHz"]),
        fabric_clock_hz=Int(clk["fabricClockHz"]), input_format=q_in, coeff_format=q_c, accumulator_format=q_acc,
        output_format=q_out, rounding_mode=String(fp["roundingMode"]), overflow_policy=String(fp["overflowPolicy"]),
        parhi_schedule=parhi, banks=[ManifestBankSpec(String(bank_dict["bankId"]), sym, taps)],
    )
end

function _build_aux_manifest_v0(
    stem::AbstractString, scope::AbstractString, topology::AbstractString, synthesis::AbstractString,
    fs_hz::Float64, q_c::QFormatSpec, banks::Vector{ManifestBankSpec};
    oracle_bits::Int=256, ripple_db::Float64=0.0, schur_ref::Union{Nothing, Float64}=nothing,
    seed::Union{Nothing, Int}=nothing,
)::Dict{String, Any}
    q_in = q_c.frac_bits > 24 ? QFormatSpec(1, 15) : QFormatSpec(1, 23)
    max_l1 = maximum(sum(abs(BigInt(t)) for t in b.taps_int; init=BigInt(0)) for b in banks)
    acc_frac = q_in.frac_bits + q_c.frac_bits
    q_acc = QFormatSpec(max(2, min(54 - acc_frac, compute_l1_acc_bits(q_in.total_bits, max_l1) - acc_frac + 1)), acc_frac)
    fs = max(1, round(Int, fs_hz))
    prov = OracleProvenanceSpec("JULIA_BIGFLOAT", "PhaseCraft 0.1.0", oracle_bits, String(synthesis),
        "ROUND_HALF_TO_EVEN", 16, seed, ripple_db, 0.0, nothing, 0.0, schur_ref)
    parhi = ParhiScheduleSpec("UNFOLDED_PARALLEL", 1, 1, nothing, 2, false, false,
        ParhiFoldedEdge[], [SiliconResourceBudget("XC7A50T", 0, 0)])
    return build_manifest_v0(
        manifest_id=String(stem), project_scope=String(scope), provenance=prov, topology=String(topology),
        input_sample_rate_hz=fs, output_sample_rate_hz=fs, fabric_clock_hz=max(fs, 98_304_000),
        input_format=q_in, coeff_format=q_c, accumulator_format=q_acc, output_format=q_in,
        rounding_mode="CONVERGENT_HALF_TO_EVEN", overflow_policy="SYMMETRIC_SATURATE",
        parhi_schedule=parhi, banks=banks,
    )
end

function _quantize_vec(vals, q_c::QFormatSpec)::Vector{Int64}
    scale = exp2(q_c.frac_bits)
    q_max = Int64((BigInt(1) << (q_c.total_bits - 1)) - 1)
    q_min = Int64(-(BigInt(1) << (q_c.total_bits - 1)))
    return Int64[clamp(round(Int64, Float64(v) * scale, RoundNearest), q_min, q_max) for v in vals]
end

function build_sos_manifest_v0(
    res::SOSFitResult, cert::SOSCertification;
    manifest_id::AbstractString="iir_sos_v0", project_scope::AbstractString="SHARED", seed::Union{Nothing, Int}=nothing,
)::Dict{String, Any}
    q_c = cert.qformat
    banks = [ManifestBankSpec("sos_$(i - 1)", "NONE", _quantize_vec((s.b0, s.b1, s.b2, s.a1, s.a2), q_c))
             for (i, s) in enumerate(cert.sections_q)]
    topo = res.parametrization === :cytomic_svf ? "SVF_CYTOMIC_CSLOW" : "IIR_SOS_CSLOW"
    # Frozen v0.1.0 synthesisMethod enum (see spec/README.md); overall gain_q is persisted in companion *_report.json.
    return _build_aux_manifest_v0(manifest_id, project_scope, topo, "IRLS_PCLS", res.fs_hz, q_c, banks;
        oracle_bits=cert.oracle_bits, ripple_db=Float64(cert.erb_err_q_db), seed=seed)
end

function _write_sampled_ir(out_dir::AbstractString, stem::AbstractString, ir::Vector{Float64}, fs_hz::Float64, targets::Vector{Symbol})
    paths = Dict{Symbol, Vector{String}}()
    if :wav in targets
        p64, p32 = joinpath(out_dir, "$(stem)_f64.wav"), joinpath(out_dir, "$(stem)_f32.wav")
        wavwrite(reshape(ir, :, 1), p64; Fs=max(1, round(Int, fs_hz)), nbits=64, compression=WAVE_FORMAT_IEEE_FLOAT)
        wavwrite(reshape(Float32.(ir), :, 1), p32; Fs=max(1, round(Int, fs_hz)), nbits=32, compression=WAVE_FORMAT_IEEE_FLOAT)
        paths[:wav] = [p64, p32]
    end
    if :txt_rephase in targets
        pt = joinpath(out_dir, "$(stem)_rephase.txt")
        open(io -> foreach(v -> @printf(io, "%.15e\n", v), ir), pt, "w")
        paths[:txt_rephase] = [pt]
    end
    return paths
end

function _export_allpass_rust(res::Union{ThiranAllpassResult, WlsAllpassResult}, path::AbstractString, spdx::String)
    mkpath(dirname(abspath(path)))
    open(path, "w") do io
        # REUSE-IgnoreStart
        println(io, "// SPDX-License-Identifier: ", spdx, "\n#![no_std]\n#![forbid(unsafe_code)]\n")
        # REUSE-IgnoreEnd
        println(io, "pub const ORDER: usize = ", res.order, ";\npub const TARGET_DELAY_SAMPLES: f64 = ", repr(res.delay), "_f64;")
        println(io, "pub const A_COEFFS: [f64; ", length(res.a), "] = [", join(["$(repr(v))_f64" for v in res.a], ", "), "];")
        println(io, "pub const B_COEFFS: [f64; ", length(res.b), "] = [", join(["$(repr(v))_f64" for v in res.b], ", "), "];")
    end
    return String(path)
end

function _build_allpass_manifest(res::Union{ThiranAllpassResult, WlsAllpassResult}, stem::AbstractString, fs_hz::Float64, scope::String)
    q_c = QFormatSpec(2, 30)
    sr = res.schur_cohn.status == :strictly_minimum_phase ? res.schur_cohn.max_reflection_coeff : nothing
    # Frozen v0.1.0 synthesisMethod enum (see spec/README.md).
    return _build_aux_manifest_v0("$(stem)_v0", scope, "IIR_SOS_CSLOW", "HOUSEHOLDER_QR_WLS", fs_hz, q_c,
        [ManifestBankSpec("allpass_a", "NONE", _quantize_vec(res.a, q_c))]; schur_ref=sr)
end

function _build_wfir_manifest(res::WFIRDesignResult, cert::WFIRCertification, stem::AbstractString, scope::String)
    q_c = cert.coeff_format
    # Frozen v0.1.0 synthesisMethod enum (see spec/README.md); warping parameter lambda_q is persisted in companion *_report.json.
    return _build_aux_manifest_v0("$(stem)_v0", scope, "FIR_TRANSPOSED", "HOUSEHOLDER_QR_WLS", res.fs_hz, q_c,
        [ManifestBankSpec("wfir_weights", "NONE", _quantize_vec(cert.weights_q, q_c))];
        oracle_bits=cert.oracle_bits, ripple_db=Float64(cert.erb_err_q_db))
end

"""
    export_global_targets(artifact, targets, out_dir; stem, ir_class, spdx_license="MPL-2.0",
                          rust_layout=:auto, latex_style=:ieee_en, fs_hz=48_000.0,
                          manifest=nothing, project_scope="SHARED", sampled_ir=nothing,
                          recipe_result=nothing) -> Dict{Symbol, Vector{String}}

Centralized orthogonal exporter enforcing `EXPORT_CAPABILITY_MATRIX` fail-closed before writing
any output file. Supports single-bank FIR, multi-bank FIR (iterating per bank/way/stage for RTL
and Rust codegen), Farrow banks, IIR/SVF, all-pass fractional delay, warped FIR, and O-MOMS5.
"""
function export_global_targets(
    artifact, raw_targets, out_dir::AbstractString;
    stem::AbstractString, ir_class::Symbol, spdx_license::AbstractString="MPL-2.0",
    rust_layout::Symbol=:auto, latex_style::Symbol=:ieee_en, fs_hz::Float64=48_000.0,
    fs_out_hz::Float64=fs_hz, rep_format::AbstractString="",
    output_quantizer::Union{Nothing, AbstractDict}=nothing,
    manifest::Union{Nothing, AbstractDict}=nothing, project_scope::AbstractString="SHARED",
    sampled_ir::Union{Nothing, Vector{Float64}}=nothing, recipe_result=nothing,
)::Dict{Symbol, Vector{String}}
    targets = canonicalize_export_targets(raw_targets)
    check_export_capabilities(ir_class, targets) # fail-closed BEFORE creating files
    is_ds32 = uppercase(String(rep_format)) == "DS32"
    if is_ds32
        fp_rtl = Symbol[t for t in targets if t in (:systemverilog, :amaranth, :coe, :mem)]
        isempty(fp_rtl) || throw(ArgumentError(
            "representation.format='DS32' is incompatible with fixed-point RTL target(s) $(join(String.(fp_rtl), ", ")); specify an explicit Qm.n hardware coeff_format or emit rust_no_std"
        ))
    end
    spdx = validate_spdx_license(spdx_license)
    isempty(targets) && return Dict{Symbol, Vector{String}}()
    mkpath(out_dir)
    emitted = Dict{Symbol, Vector{String}}()
    if ir_class in (:fir_single, :fir_multibank, :farrow_bank)
        m = manifest !== nothing ? manifest : throw(ArgumentError("IR class ':$ir_class' requires verified manifest"))
        verify_manifest_v0(m)
        banks = m["payload"]["banks"]
        :manifest in targets && (emitted[:manifest] = [write_manifest_v0(joinpath(out_dir, "$(stem).manifest.json"), m)])
        :mem in targets && (emitted[:mem] = [export_verilog_memh(m, joinpath(out_dir, "$(stem).mem"))])
        :coe in targets && (emitted[:coe] = [export_xilinx_coe(m, joinpath(out_dir, "$(stem).coe"))])
        if :wav in targets || :txt_rephase in targets
            fmts = Tuple(v for v in ((:wav in targets ? (REPHASE_WAV_F32, REPHASE_WAV_F64) : ())..., (:txt_rephase in targets ? (REPHASE_TXT_ASCII,) : ())...))
            rp = export_rephase_bundle(m, out_dir, stem; formats=fmts)
            :wav in targets && (emitted[:wav] = String[rp.paths[REPHASE_WAV_F32], rp.paths[REPHASE_WAV_F64]])
            :txt_rephase in targets && (emitted[:txt_rephase] = String[rp.paths[REPHASE_TXT_ASCII]])
        end
        if :rust_no_std in targets
            rp_out = if is_ds32
                if artifact isa MultistageDecimatorResult
                    export_rust_multistage_decimator_ds(artifact, joinpath(out_dir, "$(sanitize_snake_ident(stem))_decim_ds32.rs"); struct_name="$(stem)DecimDs", spdx_license=spdx)
                elseif artifact isa MultistageCascadeResult
                    export_rust_multistage_cascade_ds(artifact, joinpath(out_dir, "$(sanitize_snake_ident(stem))_upsamp_ds32.rs"); struct_name="$(stem)UpsampDs", spdx_license=spdx)
                else
                    export_rust_fir_double_single(m, joinpath(out_dir, "$(sanitize_snake_ident(stem))_fir_ds32.rs"); module_name="$(stem)_ds32", spdx_license=spdx)
                end
            else
                export_rust_fir(m, joinpath(out_dir, "$(sanitize_snake_ident(stem))_fir.rs"); module_name=stem, spdx_license=spdx, rust_layout=rust_layout)
            end
            emitted[:rust_no_std] = [rp_out]
        end
        if :rust_ds32 in targets
            dp_out = if artifact isa MultistageDecimatorResult
                export_rust_multistage_decimator_ds(artifact, joinpath(out_dir, "$(sanitize_snake_ident(stem))_decim_ds32.rs"); struct_name="$(stem)DecimDs", spdx_license=spdx)
            elseif artifact isa MultistageCascadeResult
                export_rust_multistage_cascade_ds(artifact, joinpath(out_dir, "$(sanitize_snake_ident(stem))_upsamp_ds32.rs"); struct_name="$(stem)UpsampDs", spdx_license=spdx)
            else
                export_rust_fir_double_single(m, joinpath(out_dir, "$(sanitize_snake_ident(stem))_fir_ds32.rs"); module_name="$(stem)_ds32", spdx_license=spdx)
            end
            emitted[:rust_ds32] = [dp_out]
        end
        if :systemverilog in targets
            svs = String[]
            if ir_class === :fir_multibank && length(banks) > 1
                for b in banks
                    bstem = "$(stem)_$(sanitize_snake_ident(String(b["bankId"])))"
                    bm = _bank_single_manifest(m, b, "$(bstem)_v0")
                    push!(svs, export_sv_coeffs_pkg(bm, joinpath(out_dir, "$(bstem)_pkg.sv"); spdx_license=spdx))
                    push!(svs, export_sv_fir(bm, joinpath(out_dir, "$(bstem)_fir.sv"); spdx_license=spdx))
                end
            else
                push!(svs, export_sv_coeffs_pkg(m, joinpath(out_dir, "$(stem)_pkg.sv"); spdx_license=spdx))
                push!(svs, export_sv_fir(m, joinpath(out_dir, "$(stem)_fir.sv"); spdx_license=spdx))
            end
            emitted[:systemverilog] = svs
        end
        if :amaranth in targets
            ams = String[]
            if ir_class === :fir_multibank && length(banks) > 1
                for b in banks
                    bstem = "$(stem)_$(sanitize_snake_ident(String(b["bankId"])))"
                    push!(ams, export_amaranth_fir(_bank_single_manifest(m, b, "$(bstem)_v0"), joinpath(out_dir, "$(bstem)_amaranth.py"); spdx_license=spdx))
                end
            else
                push!(ams, export_amaranth_fir(m, joinpath(out_dir, "$(stem)_amaranth.py"); spdx_license=spdx))
            end
            emitted[:amaranth] = ams
        end
    elseif ir_class === :iir_sos
        sos_res, cert = artifact
        if :manifest in targets
            m = manifest !== nothing ? manifest : build_sos_manifest_v0(sos_res, cert; manifest_id="$(stem)_v0", project_scope=String(project_scope))
            emitted[:manifest] = [write_manifest_v0(joinpath(out_dir, "$(stem).manifest.json"), m)]
        end
        if :rust_no_std in targets
            emitted[:rust_no_std] = [export_sos_rust_const(sos_res, joinpath(out_dir, sanitize_snake_ident(stem; prefix="sos_") * ".rs");
                module_name=stem, spdx_license=spdx)]
        end
        if :wav in targets || :txt_rephase in targets
            ir = sampled_ir !== nothing ? sampled_ir : begin
                imp = zeros(Float64, 1024); imp[1] = 1.0
                eval_svf_time_domain(sos_res.svf, imp; T=Float64)
            end
            merge!(emitted, _write_sampled_ir(out_dir, stem, ir, sos_res.fs_hz, targets))
        end
    elseif ir_class === :allpass_iir
        ap_res = artifact
        if :manifest in targets
            m = manifest !== nothing ? manifest : _build_allpass_manifest(ap_res, stem, fs_hz, String(project_scope))
            emitted[:manifest] = [write_manifest_v0(joinpath(out_dir, "$(stem).manifest.json"), m)]
        end
        if :rust_no_std in targets
            emitted[:rust_no_std] = [_export_allpass_rust(ap_res, joinpath(out_dir, sanitize_snake_ident(stem; prefix="ap_") * ".rs"), spdx)]
        end
        if :wav in targets || :txt_rephase in targets
            ir = sampled_ir !== nothing ? sampled_ir : begin
                imp = zeros(Float64, 256); imp[1] = 1.0
                apply_allpass_fd(imp, ap_res)
            end
            merge!(emitted, _write_sampled_ir(out_dir, stem, ir, fs_hz, targets))
        end
    elseif ir_class === :warped_fir
        wfir_res, cert = artifact
        if :manifest in targets
            m = manifest !== nothing ? manifest : _build_wfir_manifest(wfir_res, cert, stem, String(project_scope))
            emitted[:manifest] = [write_manifest_v0(joinpath(out_dir, "$(stem).manifest.json"), m)]
        end
        if :rust_no_std in targets
            emitted[:rust_no_std] = [export_wfir_rust_const(wfir_res, joinpath(out_dir, sanitize_snake_ident(stem; prefix="wfir_") * ".rs");
                module_name=stem, coeff_format=cert.coeff_format, spdx_license=spdx)]
        end
        if :wav in targets || :txt_rephase in targets
            ir = sampled_ir !== nothing ? sampled_ir : begin
                imp = zeros(Float64, 1024); imp[1] = 1.0
                eval_wfir_time_domain(cert.weights_q, cert.lambda_q, imp; T=Float64)
            end
            merge!(emitted, _write_sampled_ir(out_dir, stem, ir, wfir_res.fs_hz, targets))
        end
    elseif ir_class === :omoms_spline
        ir = sampled_ir !== nothing ? sampled_ir : throw(ArgumentError("IR class ':omoms_spline' requires sampled_ir"))
        merge!(emitted, _write_sampled_ir(out_dir, stem, ir, fs_hz, targets))
    end

    if output_quantizer !== nothing
        _apply_output_quantizer!(emitted, output_quantizer, fs_out_hz, out_dir, stem, targets, spdx; sampled_ir=sampled_ir)
    end
    if :plots in targets && recipe_result !== nothing
        generate_abnt_plots_from_recipe_result(recipe_result, out_dir, stem)
        emitted[:plots] = [out_dir]
    end
    if :latex in targets && recipe_result !== nothing
        lb = export_latex_bundle_from_recipe_result(recipe_result, joinpath(out_dir, "latex"), stem; style=latex_style)
        emitted[:latex] = [lb.metrics_tex_path, lb.datasheet_tex_path, lb.model_eq_tex_path, lb.pgfplots_standalone_path]
    end
    return emitted
end

end # module GlobalExporter
