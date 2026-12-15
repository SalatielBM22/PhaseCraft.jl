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

export RePhaseExportReceipt,
    assert_export_allowed,
    export_rephase_artifact,
    export_rephase_bundle

"""
    RePhaseExportReceipt

Structured receipt returned by gated industry-standard (rePhase) exporters.
"""
struct RePhaseExportReceipt
    paths::Dict{RePhaseExportFormat, String}
    manifest_path::String
    sha256::String
    crc32_hex::String
    gate_status::ValidationStatus
    forced_override::Bool
end

"""
    assert_export_allowed(report::PlantValidationReport, taps::AbstractVector{<:Real}; force::Bool=false) -> Nothing

Enforce the coefficient-bound, fail-closed production export gate:
1. Always verifies `coefficients_fingerprint_sha256(taps) == report.implementation.coefficients_fingerprint_sha256`.
   Throws `ValidationArtifactMismatchError` on mismatch (NEVER bypassed by `force=true`).
2. Blocks export with `ProductionExportBlockedError` if `report.status == VALIDATION_FAIL && !force`.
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

# ---------------------------------------------------------------------------
# Industry-standard rePhase writers (NO SMIR v2)
# ---------------------------------------------------------------------------

function _write_tpdf_pcm_wav(
    taps::Vector{Float64},
    fs_hz::Float64,
    path::String,
    nbits::Int,
    seed::UInt64,
)::String
    rng = MersenneTwister(seed)
    lsb = 2.0^(-(nbits - 1))
    dithered = Vector{Float64}(undef, length(taps))
    @inbounds for i in eachindex(taps)
        # 2 LSB peak-to-peak TPDF dither (Lipshitz, Wannamaker & Vanderkooy 1992)
        tpdf = (rand(rng) - rand(rng)) * lsb
        dithered[i] = clamp(taps[i] + tpdf, -1.0, 1.0 - lsb)
    end
    WAV.wavwrite(reshape(dithered, :, 1), path; Fs=fs_hz, nbits=nbits, compression=WAV.WAVE_FORMAT_PCM)
    return path
end

function _write_c_header(
    taps::Vector{Float64},
    report::PlantValidationReport,
    path::String,
    array_name::String,
)::String
    impl = report.implementation
    crc_hex = @sprintf("0x%08X", impl.coefficients_crc32)
    guard = uppercase(replace(array_name, r"[^A-Za-z0-9]" => "_")) * "_H"
    open(path, "w") do io
        println(io, "/*")
        println(io, " * ScientificFIRCompiler - Gated FIR Coefficients Header")
        println(io, " * Generated UTC: ", Dates.format(now(UTC), dateformat"yyyy-mm-ddTHH:MM:SSZ"))
        println(io, " * Sample Rate: ", impl.fs_hz, " Hz")
        println(io, " * Taps: ", impl.n_taps, " (non-zero: ", impl.n_nonzero, ")")
        println(io, " * Closed-Loop ERB RMS Error: ", abnt_round(report.weighted_erb_rms_mag_err_db, 3), " dB")
        println(io, " * Max Group Delay: ", abnt_round(report.phase_audit.gd_max_ms, 3), " ms")
        println(io, " * Schur-Cohn ($(report.phase_audit.schur_cohn.bits)-bit): ", report.phase_audit.schur_cohn.status)
        println(io, " * SHA-256 (f64 LE): ", impl.coefficients_fingerprint_sha256)
        println(io, " * CRC32   (f32 LE): ", crc_hex)
        println(io, " */")
        println(io, "#ifndef ", guard)
        println(io, "#define ", guard)
        println(io, "#include <stdint.h>")
        println(io, "#define FIR_N_TAPS ", impl.n_taps)
        println(io, "#define FIR_SAMPLE_RATE_HZ ", round(Int, impl.fs_hz))
        println(io, "#define FIR_SHA256 \"", impl.coefficients_fingerprint_sha256, "\"")
        println(io, "#define FIR_CRC32 ", crc_hex, "U")
        println(io, "static const float ", array_name, "[FIR_N_TAPS] = {")
        for (i, v) in enumerate(taps)
            if (i - 1) % 6 == 0
                print(io, "    ")
            end
            @printf(io, "%.9ef", Float32(v))
            if i < length(taps)
                print(io, ", ")
            end
            if i % 6 == 0 || i == length(taps)
                println(io)
            end
        end
        println(io, "};")
        println(io, "#endif /* ", guard, " */")
    end
    return path
end

"""
    export_rephase_artifact(taps, report, format, out_dir, stem; force=false, seed=UInt64(20260401), array_name="fir_coefficients") -> String

Gate-checked export of a single industry-standard (rePhase-compatible) FIR artifact:
- `REPHASE_WAV_F32`   : 32-bit IEEE float WAV (rePhase / EqualizerAPO / CamillaDSP / Roon)
- `REPHASE_WAV_F64`   : 64-bit IEEE float WAV (HQPlayer / mastering archival)
- `REPHASE_WAV_PCM24` : 24-bit PCM WAV with 2 LSB TPDF dither
- `REPHASE_WAV_PCM16` : 16-bit PCM WAV with 2 LSB TPDF dither
- `REPHASE_TXT_ASCII` : ASCII `.txt` (1 IEEE float tap per line, rePhase text format)
- `REPHASE_BIN_F32`   : raw little-endian IEEE Float32 binary
- `REPHASE_BIN_F64`   : raw little-endian IEEE Float64 binary
- `REPHASE_C_HEADER`  : C99/C++20 `.h` static const float array with SHA-256 & CRC32
"""
function export_rephase_artifact(
    taps::AbstractVector{<:Real},
    report::PlantValidationReport,
    format::RePhaseExportFormat,
    out_dir::AbstractString,
    stem::AbstractString;
    force::Bool=false,
    seed::UInt64=UInt64(20260401),
    array_name::String="fir_coefficients",
)::String
    assert_export_allowed(report, taps; force=force)
    mkpath(out_dir)
    h = Float64.(taps)
    fs_hz = report.implementation.fs_hz

    if format == REPHASE_WAV_F32
        p = joinpath(out_dir, "$(stem)_rephase_f32.wav")
        WAV.wavwrite(reshape(Float32.(h), :, 1), p; Fs=fs_hz, nbits=32, compression=WAV.WAVE_FORMAT_IEEE_FLOAT)
        return p
    elseif format == REPHASE_WAV_F64
        p = joinpath(out_dir, "$(stem)_rephase_f64.wav")
        WAV.wavwrite(reshape(h, :, 1), p; Fs=fs_hz, nbits=64, compression=WAV.WAVE_FORMAT_IEEE_FLOAT)
        return p
    elseif format == REPHASE_WAV_PCM24
        p = joinpath(out_dir, "$(stem)_rephase_pcm24.wav")
        return _write_tpdf_pcm_wav(h, fs_hz, p, 24, seed)
    elseif format == REPHASE_WAV_PCM16
        p = joinpath(out_dir, "$(stem)_rephase_pcm16.wav")
        return _write_tpdf_pcm_wav(h, fs_hz, p, 16, seed)
    elseif format == REPHASE_TXT_ASCII
        p = joinpath(out_dir, "$(stem)_rephase.txt")
        open(p, "w") do io
            for v in h
                @printf(io, "%.17g\n", v)
            end
        end
        return p
    elseif format == REPHASE_BIN_F32
        p = joinpath(out_dir, "$(stem)_rephase_f32.bin")
        open(p, "w") do io
            for v in h
                write(io, htol(Float32(v)))
            end
        end
        return p
    elseif format == REPHASE_BIN_F64
        p = joinpath(out_dir, "$(stem)_rephase_f64.bin")
        open(p, "w") do io
            for v in h
                write(io, htol(v))
            end
        end
        return p
    elseif format == REPHASE_C_HEADER
        p = joinpath(out_dir, "$(stem)_fir_coeffs.h")
        return _write_c_header(h, report, p, array_name)
    else
        throw(ArgumentError("Unsupported RePhaseExportFormat: $format"))
    end
end

"""
    export_rephase_bundle(taps, report, out_dir, stem;
                          formats=(REPHASE_WAV_F32, REPHASE_WAV_F64, REPHASE_WAV_PCM24, REPHASE_TXT_ASCII),
                          force=false, seed=UInt64(20260401), array_name="fir_coefficients") -> RePhaseExportReceipt

Gate-checked export of a complete industry-standard rePhase bundle plus ABNT NBR 5891
JSON qualification manifest (strictly without SMIR v2).
"""
function export_rephase_bundle(
    taps::AbstractVector{<:Real},
    report::PlantValidationReport,
    out_dir::AbstractString,
    stem::AbstractString;
    formats=(REPHASE_WAV_F32, REPHASE_WAV_F64, REPHASE_WAV_PCM24, REPHASE_TXT_ASCII),
    force::Bool=false,
    seed::UInt64=UInt64(20260401),
    array_name::String="fir_coefficients",
)::RePhaseExportReceipt
    assert_export_allowed(report, taps; force=force)
    mkpath(out_dir)

    paths = Dict{RePhaseExportFormat, String}()
    for fmt in formats
        paths[fmt] = export_rephase_artifact(
            taps,
            report,
            fmt,
            out_dir,
            stem;
            force=force,
            seed=seed,
            array_name=array_name,
        )
    end

    impl = report.implementation
    crc_hex = @sprintf("0x%08X", impl.coefficients_crc32)
    manifest_path = joinpath(out_dir, "$(stem)_qualification.json")
    manifest = Dict(
        "format_family" => "rePhase_industry_standard",
        "generated_utc" => Dates.format(now(UTC), dateformat"yyyy-mm-ddTHH:MM:SSZ"),
        "gate_status" => string(report.status),
        "forced_override" => force,
        "implementation" => Dict(
            "n_taps" => impl.n_taps,
            "n_nonzero" => impl.n_nonzero,
            "fs_hz" => impl.fs_hz,
            "l1_norm" => abnt_round(impl.l1_norm, 6),
            "headroom_db" => abnt_round(impl.headroom_db, 3),
            "true_peak_4x_dbtp" => abnt_round(impl.true_peak_4x_dbtp, 3),
            "sha256_f64_le" => impl.coefficients_fingerprint_sha256,
            "crc32_f32_le" => crc_hex,
        ),
        "closed_loop_metrics" => Dict(
            "worst_max_abs_mag_err_db" => abnt_round(report.worst_max_abs_mag_err_db, 3),
            "weighted_rms_mag_err_db" => abnt_round(report.weighted_rms_mag_err_db, 3),
            "weighted_erb_rms_mag_err_db" => abnt_round(report.weighted_erb_rms_mag_err_db, 3),
            "gd_mean_ms" => abnt_round(report.phase_audit.gd_mean_ms, 3),
            "gd_max_ms" => abnt_round(report.phase_audit.gd_max_ms, 3),
            "gd_variation_ms" => abnt_round(report.phase_audit.gd_variation_ms, 3),
            "pre_ringing_db" => abnt_round(report.time_audit.pre_ringing_db, 3),
            "schur_cohn_status" => string(report.phase_audit.schur_cohn.status),
            "schur_cohn_bits" => report.phase_audit.schur_cohn.bits,
        ),
        "diagnostics" => [
            Dict(
                "code" => d.code,
                "severity" => string(d.severity),
                "message" => d.message,
                "measured" => abnt_round(d.measured, 4),
                "limit" => abnt_round(d.limit, 4),
            ) for d in report.diagnostics
        ],
        "artifacts" => Dict(string(k) => basename(v) for (k, v) in paths),
    )
    open(manifest_path, "w") do io
        JSON3.pretty(io, manifest)
    end

    return RePhaseExportReceipt(
        paths,
        manifest_path,
        impl.coefficients_fingerprint_sha256,
        crc_hex,
        report.status,
        force,
    )
end

end # module ExportGate
