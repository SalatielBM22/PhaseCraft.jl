# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module ExportGate

using Dates
using JSON3
using Printf
using Random
using WAV
using ..Contracts
using ..PlantValidation
using ..ContinuousBounds: ContinuousBandBound, bound_fir_band_continuous,
    certify_fir_stopband_continuous, summarize_continuous_bound
using ..MetrologyExport: abnt_round
using ..ManifestV0Exporter: DEFAULT_MANIFEST_SCHEMA_PATH, verify_manifest_v0
using ..CodegenRust: export_rust_coeffs, export_rust_fir
using ..CodegenRustDoubleSingle: export_rust_fir_double_single
using ..CodegenSystemVerilog: export_sv_coeffs_pkg, export_sv_fir
using ..CodegenAmaranth: export_amaranth_coeffs, export_amaranth_fir

export RePhaseExportReceipt,
    CodegenExportReceipt,
    assert_export_allowed,
    certify_manifest_continuous_passband,
    certify_manifest_continuous_stopband,
    certify_taps_continuous_passband,
    certify_taps_continuous_stopband,
    export_rephase_artifact,
    export_rephase_bundle,
    export_codegen_artifact,
    export_codegen_bundle

include("RePhaseWriters.jl")

struct RePhaseExportReceipt
    paths::Dict{RePhaseExportFormat, String}
    manifest_path::String
    sha256::String
    crc32_hex::String
    gate_status::ValidationStatus
    forced_override::Bool
end

struct CodegenExportReceipt
    paths::Dict{CodegenTargetFormat, String}
    manifest_id::String
    payload_sha256::String
    taps_binary_sha256::String
    spdx_license::String
end

"""
    assert_export_allowed(report::PlantValidationReport, taps::AbstractVector{<:Real}; force::Bool=false) -> Nothing

Enforce the coefficient-bound, fail-closed production export gate for acoustic plant reports.
"""
function assert_export_allowed(
    report::PlantValidationReport,
    taps::AbstractVector{<:Real};
    force::Bool=false,
)::Nothing
    expected = report.implementation.coefficients_fingerprint_sha256
    actual = coefficients_fingerprint_sha256(taps)
    if isempty(expected) || expected != actual
        throw(ValidationArtifactMismatchError(
            "Validation report SHA-256 does not match the coefficient vector selected for export. Re-run validate_plant_closed_loop on the final taps.",
            expected,
            actual,
        ))
    end
    if report.status == VALIDATION_FAIL && !force
        codes = String[d.code for d in report.diagnostics if d.severity == DIAG_ERROR]
        detail = isempty(codes) ? "validation errors" : join(codes, ", ")
        throw(ProductionExportBlockedError(
            "Production export blocked: FIR realization failed closed-loop plant validation ($detail). Use force=true only for debug/research artifacts.",
            codes,
        ))
    end
    return nothing
end

"""
    certify_manifest_continuous_stopband(manifest, stopbands_rad; bank_index=1,
                                         target_stopband_db=nothing, fail_closed=false,
                                         schema_path=DEFAULT_MANIFEST_SCHEMA_PATH) -> NamedTuple

Verify continuous-frequency stopband envelopes (`ContinuousBounds`) directly on the **quantized**
integer taps reconstructed from a verified `v0.1.0` manifest (`h_q = tapsInt * 2^-fracBits`).
When `fail_closed=true` and `target_stopband_db !== nothing`, throws `ProductionExportBlockedError`
if any stopband upper bound exceeds `target_stopband_db` (dB gain, e.g. `-60.0`).
Without a target nothing is judged: `passed === nothing` and `status === :telemetry_only`.
"""
function certify_manifest_continuous_stopband(
    manifest::AbstractDict,
    stopbands_rad::AbstractVector{<:Tuple{Real,Real}};
    bank_index::Int=1,
    target_stopband_db::Union{Nothing,Real}=nothing,
    fail_closed::Bool=false,
    schema_path::AbstractString=DEFAULT_MANIFEST_SCHEMA_PATH,
)
    verify_manifest_v0(manifest; schema_path=schema_path)
    banks = manifest["payload"]["banks"]
    1 <= bank_index <= length(banks) || throw(BoundsError(banks, bank_index))
    cf = manifest["payload"]["fixedPoint"]["coeffFormat"]
    frac_bits = Int(cf["fracBits"])
    taps_int = Int64.(banks[bank_index]["tapsInt"])
    h_q = Float64.(taps_int) ./ exp2(frac_bits) # exact for <= 53-bit signed fixed-point taps
    cert = certify_taps_continuous_stopband(h_q, stopbands_rad;
        label="quantized manifest bank $(banks[bank_index]["bankId"])", target_stopband_db=target_stopband_db, fail_closed=fail_closed)
    return merge(cert, (quantized_l1_norm=sum(abs, h_q),
        min_acc_bits_l1_bound=Int(manifest["payload"]["bitGrowthAndGain"]["minAccBitsL1Bound"])))
end

"""
    certify_taps_continuous_stopband(h, stopbands_rad; label, target_stopband_db=nothing, fail_closed=false,
                                     n_fft=0, max_n_fft=262_144) -> NamedTuple

The certificate of `certify_manifest_continuous_stopband` for a response that is not one manifest bank, such as a
CIC cascade (`cic_cascade_taps`). `label` names the filter in the error; the grid options are those of
`certify_fir_stopband_continuous`.
"""
function certify_taps_continuous_stopband(
    h_q::Vector{Float64},
    stopbands_rad::AbstractVector{<:Tuple{Real,Real}};
    label::AbstractString,
    target_stopband_db::Union{Nothing,Real}=nothing,
    fail_closed::Bool=false,
    n_fft::Int=0,
    max_n_fft::Int=262_144,
)
    isempty(stopbands_rad) && throw(ArgumentError("stopbands_rad must contain at least one (w_lo, w_hi) band"))
    req_db = target_stopband_db === nothing ? nothing : Float64(target_stopband_db)

    band_results = NamedTuple[]
    worst_upper_db = -Inf
    nominal_worst_db = -Inf
    bad_band = (0.0, 0.0)
    for (w_lo_r, w_hi_r) in stopbands_rad
        w_lo, w_hi = Float64(w_lo_r), Float64(w_hi_r)
        min_atten_req = if req_db !== nothing
            -req_db
        else
            b0 = bound_fir_band_continuous(h_q, w_lo, w_hi)
            g0_db = b0.grid_max_mag > 1e-15 ? 20.0 * log10(b0.grid_max_mag) : -300.0
            clamp(-g0_db, 40.0, 180.0)
        end
        b = certify_fir_stopband_continuous(h_q, w_lo, w_hi, min_atten_req; n_fft=n_fft, max_n_fft=max_n_fft).bound
        nom_db = b.grid_max_mag > 1e-15 ? 20.0 * log10(b.grid_max_mag) : -300.0
        up_db = b.continuous_upper_db
        if up_db > worst_upper_db
            worst_upper_db = up_db
            bad_band = (w_lo, w_hi)
        end
        nom_db > nominal_worst_db && (nominal_worst_db = nom_db)
        push!(band_results, (
            w_lo_rad=w_lo,
            w_hi_rad=w_hi,
            n_fft=b.n_fft,
            nominal_max_db=nom_db,
            upper_bound_db=up_db,
            inter_sample_margin_db=max(0.0, up_db - nom_db),
            summary=summarize_continuous_bound(b; digits=4),
        ))
    end
    passed = req_db === nothing ? nothing : (worst_upper_db <= req_db)
    if fail_closed && passed === false
        throw(ProductionExportBlockedError(
            "Production export blocked: $label " *
            "violated continuous stopband bound in [$(round(bad_band[1]; digits=4)), $(round(bad_band[2]; digits=4))] rad/sample: " *
            "upper bound $(round(worst_upper_db; digits=3)) dB > max allowed $(req_db) dB",
            ["CONTINUOUS_STOPBAND_VIOLATION"],
        ))
    end
    return (
        passed=passed,
        status=_certificate_status(passed),
        worst_upper_bound_db=worst_upper_db,
        nominal_worst_db=nominal_worst_db,
        inter_sample_margin_db=max(0.0, worst_upper_db - nominal_worst_db),
        bands=band_results,
    )
end

_certificate_status(passed::Union{Nothing,Bool})::Symbol =
    passed === nothing ? :telemetry_only : (passed ? :certified_pass : :certified_fail)

"""
    certify_manifest_continuous_passband(manifest, passbands_rad; bank_index=1,
                                         max_passband_ripple_db=nothing, fail_closed=false,
                                         schema_path=DEFAULT_MANIFEST_SCHEMA_PATH) -> NamedTuple

Passband counterpart of `certify_manifest_continuous_stopband`: bounds the peak-to-peak ripple
`20*log10(max|H| / min|H|)` of the quantized taps over every `ω` of each band. The ratio is
gain-invariant, so an overall gain offset is not detected. With `fail_closed=true` and a limit,
throws `ProductionExportBlockedError` if any ripple upper bound exceeds `max_passband_ripple_db`.
"""
function certify_manifest_continuous_passband(
    manifest::AbstractDict,
    passbands_rad::AbstractVector{<:Tuple{Real,Real}};
    bank_index::Int=1,
    max_passband_ripple_db::Union{Nothing,Real}=nothing,
    fail_closed::Bool=false,
    schema_path::AbstractString=DEFAULT_MANIFEST_SCHEMA_PATH,
)
    verify_manifest_v0(manifest; schema_path=schema_path)
    h_q, _, bank_id = _extract_manifest_bank(manifest, bank_index)
    return certify_taps_continuous_passband(h_q, passbands_rad; label="quantized manifest bank $bank_id",
        max_passband_ripple_db=max_passband_ripple_db, fail_closed=fail_closed)
end

"""
    certify_taps_continuous_passband(h, passbands_rad; label, max_passband_ripple_db=nothing, fail_closed=false) -> NamedTuple

Passband counterpart of `certify_taps_continuous_stopband`.
"""
function certify_taps_continuous_passband(
    h_q::Vector{Float64},
    passbands_rad::AbstractVector{<:Tuple{Real,Real}};
    label::AbstractString,
    max_passband_ripple_db::Union{Nothing,Real}=nothing,
    fail_closed::Bool=false,
)
    isempty(passbands_rad) && throw(ArgumentError("passbands_rad must contain at least one (w_lo, w_hi) band"))
    bands = map(passbands_rad) do (w_lo, w_hi)
        # 64N grid: the Peano margin falls as 1/n_fft^2, keeping it far below usual ripple limits
        b = bound_fir_band_continuous(h_q, w_lo, w_hi; n_fft=max(16_384, 64 * length(h_q)))
        nom_db = b.grid_min_mag > 0.0 ? 20.0 * log10(b.grid_max_mag / b.grid_min_mag) : Inf
        (w_lo_rad=Float64(w_lo), w_hi_rad=Float64(w_hi), n_fft=b.n_fft,
            nominal_ripple_db=nom_db, ripple_upper_db=b.continuous_passband_ripple_db)
    end
    worst = argmax(b -> b.ripple_upper_db, bands)
    limit = max_passband_ripple_db === nothing ? nothing : Float64(max_passband_ripple_db)
    passed = limit === nothing ? nothing : worst.ripple_upper_db <= limit
    if fail_closed && passed === false
        throw(ProductionExportBlockedError(
            "Production export blocked: $label violated continuous passband ripple in " *
            "[$(round(worst.w_lo_rad; digits=4)), $(round(worst.w_hi_rad; digits=4))] rad/sample: " *
            "upper bound $(round(worst.ripple_upper_db; sigdigits=4)) dB > max allowed $limit dB",
            ["CONTINUOUS_PASSBAND_VIOLATION"],
        ))
    end
    return (
        passed=passed,
        status=_certificate_status(passed),
        worst_ripple_upper_db=worst.ripple_upper_db,
        nominal_ripple_db=maximum(b.nominal_ripple_db for b in bands),
        max_passband_ripple_db=limit,
        bands=bands,
    )
end

"""
    assert_export_allowed(manifest::AbstractDict; schema_path=DEFAULT_MANIFEST_SCHEMA_PATH,
                          stopbands_rad=nothing, max_stopband_db=nothing,
                          passbands_rad=nothing, max_passband_ripple_db=nothing, bank_index=1) -> Nothing

Fail-closed export gate for verified `dsp-coeff-manifest.schema.json` (v0.1.0) manifests.
When both `stopbands_rad` and `max_stopband_db` are provided, also enforces continuous
post-quantization stopband bounds via `certify_manifest_continuous_stopband`. A
`max_passband_ripple_db` limit is likewise enforced over `passbands_rad`, which it requires.
"""
function assert_export_allowed(
    manifest::AbstractDict;
    schema_path::AbstractString=DEFAULT_MANIFEST_SCHEMA_PATH,
    stopbands_rad::Union{Nothing,AbstractVector{<:Tuple{Real,Real}}}=nothing,
    max_stopband_db::Union{Nothing,Real}=nothing,
    passbands_rad::Union{Nothing,AbstractVector{<:Tuple{Real,Real}}}=nothing,
    max_passband_ripple_db::Union{Nothing,Real}=nothing,
    bank_index::Int=1,
)::Nothing
    verify_manifest_v0(manifest; schema_path=schema_path)
    if stopbands_rad !== nothing && max_stopband_db !== nothing
        certify_manifest_continuous_stopband(
            manifest, stopbands_rad;
            bank_index=bank_index, target_stopband_db=max_stopband_db,
            fail_closed=true, schema_path=schema_path,
        )
    end
    if max_passband_ripple_db !== nothing
        passbands_rad === nothing && throw(ArgumentError("max_passband_ripple_db requires passbands_rad"))
        certify_manifest_continuous_passband(
            manifest, passbands_rad;
            bank_index=bank_index, max_passband_ripple_db=max_passband_ripple_db,
            fail_closed=true, schema_path=schema_path,
        )
    end
    return nothing
end

function export_rephase_artifact(
    taps::AbstractVector{<:Real},
    report::PlantValidationReport,
    format::RePhaseExportFormat,
    out_dir::AbstractString,
    stem::AbstractString;
    force::Bool=false,
    seed::UInt64=UInt64(20260401),
    array_name::String="fir_coefficients",
    channels::Int=1,
    taps_right::Union{Nothing,AbstractVector{<:Real}}=nothing,
)::String
    assert_export_allowed(report, taps; force=force)
    h_l, h_r = _resolve_channels(Float64.(taps), channels, taps_right)
    impl = report.implementation
    crc_hex = @sprintf("0x%08X", impl.coefficients_crc32)
    extra = String[
        "Non-zero taps: $(impl.n_nonzero)",
        "Closed-Loop ERB RMS Error: $(abnt_round(report.weighted_erb_rms_mag_err_db, 3)) dB",
        "Max Group Delay: $(abnt_round(report.phase_audit.gd_max_ms, 3)) ms",
        "Schur-Cohn ($(report.phase_audit.schur_cohn.bits)-bit): $(report.phase_audit.schur_cohn.status)",
    ]
    return _dispatch_rephase_write(
        h_l, h_r, impl.fs_hz, format, out_dir, stem, seed,
        p -> _write_c_header_lines(h_l, p, array_name, impl.fs_hz, impl.coefficients_fingerprint_sha256, crc_hex, extra),
    )
end

function export_rephase_bundle(
    taps::AbstractVector{<:Real},
    report::PlantValidationReport,
    out_dir::AbstractString,
    stem::AbstractString;
    formats=(REPHASE_WAV_F32, REPHASE_WAV_F64, REPHASE_WAV_PCM24, REPHASE_TXT_ASCII),
    force::Bool=false,
    seed::UInt64=UInt64(20260401),
    array_name::String="fir_coefficients",
    channels::Int=1,
    taps_right::Union{Nothing,AbstractVector{<:Real}}=nothing,
)::RePhaseExportReceipt
    assert_export_allowed(report, taps; force=force)
    mkpath(out_dir)
    paths = Dict{RePhaseExportFormat, String}(
        fmt => export_rephase_artifact(
            taps, report, fmt, out_dir, stem;
            force=force, seed=seed, array_name=array_name, channels=channels, taps_right=taps_right,
        ) for fmt in formats
    )
    manifest_path, crc_hex = _write_plant_qualification_json(
        report, paths, out_dir, stem, force, taps_right === nothing ? channels : 2
    )
    return RePhaseExportReceipt(
        paths, manifest_path, report.implementation.coefficients_fingerprint_sha256, crc_hex, report.status, force
    )
end

function export_rephase_artifact(
    manifest::AbstractDict,
    format::RePhaseExportFormat,
    out_dir::AbstractString,
    stem::AbstractString;
    bank_index::Int=1,
    channels::Int=1,
    taps_right::Union{Nothing,AbstractVector{<:Real}}=nothing,
    seed::UInt64=UInt64(20260401),
    array_name::String="fir_coefficients",
    schema_path::AbstractString=DEFAULT_MANIFEST_SCHEMA_PATH,
    stopbands_rad::Union{Nothing,AbstractVector{<:Tuple{Real,Real}}}=nothing,
    max_stopband_db::Union{Nothing,Real}=nothing,
)::String
    assert_export_allowed(manifest; schema_path=schema_path,
        stopbands_rad=stopbands_rad, max_stopband_db=max_stopband_db, bank_index=bank_index)
    taps_f64, fs_hz, bank_id = _extract_manifest_bank(manifest, bank_index)
    h_l, h_r = _resolve_channels(taps_f64, channels, taps_right)
    sha = String(manifest["integrity"]["payloadSha256"])
    crc_hex = @sprintf("0x%08X", coefficients_crc32(h_l))
    cf = manifest["payload"]["fixedPoint"]["coeffFormat"]
    extra = String[
        "Manifest ID: $(manifest["manifestId"]) (Scope: $(manifest["projectScope"]))",
        "Topology: $(manifest["payload"]["topology"]) | Bank: $(bank_id)",
        "Fixed-Point Coeff Format: Q$(cf["intBits"]).$(cf["fracBits"]) ($(cf["totalBits"])-bit signed)",
        "tapsBinarySha256: $(manifest["integrity"]["tapsBinarySha256"])",
    ]
    return _dispatch_rephase_write(
        h_l, h_r, fs_hz, format, out_dir, stem, seed,
        p -> _write_c_header_lines(h_l, p, array_name, fs_hz, sha, crc_hex, extra),
    )
end

function export_rephase_bundle(
    manifest::AbstractDict,
    out_dir::AbstractString,
    stem::AbstractString;
    bank_index::Int=1,
    formats=(REPHASE_WAV_F32, REPHASE_WAV_F64, REPHASE_WAV_PCM32, REPHASE_TXT_ASCII),
    channels::Int=1,
    taps_right::Union{Nothing,AbstractVector{<:Real}}=nothing,
    seed::UInt64=UInt64(20260401),
    array_name::String="fir_coefficients",
    schema_path::AbstractString=DEFAULT_MANIFEST_SCHEMA_PATH,
    stopbands_rad::Union{Nothing,AbstractVector{<:Tuple{Real,Real}}}=nothing,
    max_stopband_db::Union{Nothing,Real}=nothing,
)::RePhaseExportReceipt
    assert_export_allowed(manifest; schema_path=schema_path,
        stopbands_rad=stopbands_rad, max_stopband_db=max_stopband_db, bank_index=bank_index)
    mkpath(out_dir)
    taps_f64, fs_hz, bank_id = _extract_manifest_bank(manifest, bank_index)
    paths = Dict{RePhaseExportFormat, String}(
        fmt => export_rephase_artifact(
            manifest, fmt, out_dir, stem;
            bank_index=bank_index, channels=channels, taps_right=taps_right,
            seed=seed, array_name=array_name, schema_path=schema_path,
        ) for fmt in formats
    )
    sha = String(manifest["integrity"]["payloadSha256"])
    crc_hex = @sprintf("0x%08X", coefficients_crc32(taps_f64))
    qual_path = joinpath(out_dir, "$(stem)_manifest_qualification.json")
    qual = Dict(
        "format_family" => "rePhase_from_dsp_coeff_manifest_v0",
        "generated_utc" => Dates.format(now(UTC), dateformat"yyyy-mm-ddTHH:MM:SSZ"),
        "manifestId" => manifest["manifestId"], "projectScope" => manifest["projectScope"],
        "topology" => manifest["payload"]["topology"], "bankId" => bank_id,
        "outputSampleRateHz" => round(Int, fs_hz), "channels" => taps_right === nothing ? channels : 2,
        "payloadSha256" => sha, "tapsBinarySha256" => manifest["integrity"]["tapsBinarySha256"],
        "crc32_f32_le" => crc_hex, "artifacts" => Dict(string(k) => basename(v) for (k, v) in paths),
    )
    open(qual_path, "w") do io
        JSON3.pretty(io, qual)
    end
    return RePhaseExportReceipt(paths, qual_path, sha, crc_hex, VALIDATION_PASS, false)
end

"""
    export_codegen_artifact(manifest, target::CodegenTargetFormat, out_dir, stem;
                            spdx_license="MPL-2.0", sv_interface=:valid_ready,
                            schema_path=DEFAULT_MANIFEST_SCHEMA_PATH) -> String

Fail-closed gated drop-in code generator dispatching a verified v0.1.0 manifest to
Rust (`no_std`), vendor-neutral SystemVerilog, or Amaranth HDL (`amaranth.lib.wiring`).
"""
function export_codegen_artifact(
    manifest::AbstractDict,
    target::CodegenTargetFormat,
    out_dir::AbstractString,
    stem::AbstractString;
    spdx_license::AbstractString="MPL-2.0",
    sv_interface::Symbol=:valid_ready,
    schema_path::AbstractString=DEFAULT_MANIFEST_SCHEMA_PATH,
    stopbands_rad::Union{Nothing,AbstractVector{<:Tuple{Real,Real}}}=nothing,
    max_stopband_db::Union{Nothing,Real}=nothing,
    bank_index::Int=1,
)::String
    assert_export_allowed(manifest; schema_path=schema_path,
        stopbands_rad=stopbands_rad, max_stopband_db=max_stopband_db, bank_index=bank_index)
    mkpath(out_dir)
    if target == CODEGEN_RUST_COEFFS
        return export_rust_coeffs(manifest, joinpath(out_dir, "$(stem)_coeffs.rs"); spdx_license=spdx_license, schema_path=schema_path)
    elseif target == CODEGEN_RUST_FIR
        return export_rust_fir(manifest, joinpath(out_dir, "$(stem)_fir.rs"); spdx_license=spdx_license, schema_path=schema_path)
    elseif target == CODEGEN_RUST_FIR_DS32
        return export_rust_fir_double_single(manifest, joinpath(out_dir, "$(stem)_fir_ds32.rs"); spdx_license=spdx_license, schema_path=schema_path)
    elseif target == CODEGEN_SV_PKG
        return export_sv_coeffs_pkg(manifest, joinpath(out_dir, "$(stem)_pkg.sv"); spdx_license=spdx_license, schema_path=schema_path)
    elseif target == CODEGEN_SV_FIR
        return export_sv_fir(manifest, joinpath(out_dir, "$(stem)_fir.sv"); spdx_license=spdx_license, interface=sv_interface, schema_path=schema_path)
    elseif target == CODEGEN_AMARANTH_COEFFS
        return export_amaranth_coeffs(manifest, joinpath(out_dir, "$(stem)_coeffs.py"); spdx_license=spdx_license, schema_path=schema_path)
    elseif target == CODEGEN_AMARANTH_FIR
        return export_amaranth_fir(manifest, joinpath(out_dir, "$(stem)_fir.py"); spdx_license=spdx_license, schema_path=schema_path)
    else
        throw(ArgumentError("Unsupported CodegenTargetFormat: $target"))
    end
end

function export_codegen_bundle(
    manifest::AbstractDict,
    out_dir::AbstractString,
    stem::AbstractString;
    targets=(CODEGEN_RUST_FIR, CODEGEN_SV_PKG, CODEGEN_SV_FIR, CODEGEN_AMARANTH_FIR),
    spdx_license::AbstractString="MPL-2.0",
    sv_interface::Symbol=:valid_ready,
    schema_path::AbstractString=DEFAULT_MANIFEST_SCHEMA_PATH,
    stopbands_rad::Union{Nothing,AbstractVector{<:Tuple{Real,Real}}}=nothing,
    max_stopband_db::Union{Nothing,Real}=nothing,
    bank_index::Int=1,
)::CodegenExportReceipt
    assert_export_allowed(manifest; schema_path=schema_path,
        stopbands_rad=stopbands_rad, max_stopband_db=max_stopband_db, bank_index=bank_index)
    paths = Dict{CodegenTargetFormat, String}(
        t => export_codegen_artifact(
            manifest, t, out_dir, stem;
            spdx_license=spdx_license, sv_interface=sv_interface, schema_path=schema_path,
        ) for t in targets
    )
    return CodegenExportReceipt(
        paths,
        String(manifest["manifestId"]),
        String(manifest["integrity"]["payloadSha256"]),
        String(manifest["integrity"]["tapsBinarySha256"]),
        String(spdx_license),
    )
end

end # module ExportGate
