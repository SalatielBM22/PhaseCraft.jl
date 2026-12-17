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
using ..MetrologyExport: abnt_round
using ..ManifestV0Exporter: DEFAULT_MANIFEST_SCHEMA_PATH, verify_manifest_v0
using ..CodegenRust: export_rust_coeffs, export_rust_fir
using ..CodegenRustDoubleSingle: export_rust_fir_double_single
using ..CodegenSystemVerilog: export_sv_coeffs_pkg, export_sv_fir
using ..CodegenAmaranth: export_amaranth_coeffs, export_amaranth_fir

export RePhaseExportReceipt,
    CodegenExportReceipt,
    assert_export_allowed,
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
    assert_export_allowed(manifest::AbstractDict; schema_path=DEFAULT_MANIFEST_SCHEMA_PATH) -> Nothing

Fail-closed export gate for verified `dsp-coeff-manifest.schema.json` (v0.1.0) SDR/multirate manifests.
"""
function assert_export_allowed(
    manifest::AbstractDict;
    schema_path::AbstractString=DEFAULT_MANIFEST_SCHEMA_PATH,
)::Nothing
    verify_manifest_v0(manifest; schema_path=schema_path)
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
)::String
    assert_export_allowed(manifest; schema_path=schema_path)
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
)::RePhaseExportReceipt
    assert_export_allowed(manifest; schema_path=schema_path)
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
)::String
    assert_export_allowed(manifest; schema_path=schema_path)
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
)::CodegenExportReceipt
    assert_export_allowed(manifest; schema_path=schema_path)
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
