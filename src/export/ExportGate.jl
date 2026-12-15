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

Fail-closed export gate for verified `dsp-coeff-manifest.schema.json` (v0.1.0) SDR/multirate
manifests without requiring an acoustic transducer plant.
"""
function assert_export_allowed(
    manifest::AbstractDict;
    schema_path::AbstractString=DEFAULT_MANIFEST_SCHEMA_PATH,
)::Nothing
    verify_manifest_v0(manifest; schema_path=schema_path)
    return nothing
end

# ---------------------------------------------------------------------------
# Industry-standard rePhase writers (mono + stereo/dual-mono, NO SMIR v2)
# ---------------------------------------------------------------------------

function _resolve_channels(
    h_left::Vector{Float64},
    channels::Int,
    taps_right::Union{Nothing,AbstractVector{<:Real}},
)::Tuple{Vector{Float64}, Union{Nothing,Vector{Float64}}}
    channels in (1, 2) || throw(ArgumentError("WAV channels must be 1 (mono) or 2 (stereo/dual-mono), got $channels"))
    if taps_right !== nothing
        length(taps_right) == length(h_left) || throw(ArgumentError(
            "Stereo right channel length ($(length(taps_right))) != left channel length ($(length(h_left)))"
        ))
        return h_left, Float64.(taps_right)
    elseif channels == 2
        return h_left, copy(h_left)
    end
    return h_left, nothing
end

function _tpdf_dither_channel(taps::Vector{Float64}, nbits::Int, seed::UInt64)::Vector{Float64}
    rng = MersenneTwister(seed)
    lsb = ldexp(1.0, -(nbits - 1))
    dithered = Vector{Float64}(undef, length(taps))
    @inbounds for i in eachindex(taps)
        # 2 LSB peak-to-peak TPDF dither (Lipshitz, Wannamaker & Vanderkooy 1992)
        tpdf = (rand(rng) - rand(rng)) * lsb
        dithered[i] = clamp(taps[i] + tpdf, -1.0, 1.0 - lsb)
    end
    return dithered
end

function _write_tpdf_pcm_wav(
    h_left::Vector{Float64},
    h_right::Union{Nothing,Vector{Float64}},
    fs_hz::Float64,
    path::String,
    nbits::Int,
    seed::UInt64,
)::String
    dl = _tpdf_dither_channel(h_left, nbits, seed)
    mat = if h_right === nothing
        reshape(dl, :, 1)
    else
        # Independent seed for right channel so stereo TPDF floor is uncorrelated
        dr = _tpdf_dither_channel(h_right, nbits, seed ⊻ UInt64(0x9E3779B97F4A7C15))
        hcat(dl, dr)
    end
    WAV.wavwrite(mat, path; Fs=fs_hz, nbits=nbits, compression=WAV.WAVE_FORMAT_PCM)
    return path
end

function _write_raw_int_bin(
    ::Type{T},
    h_left::Vector{Float64},
    h_right::Union{Nothing,Vector{Float64}},
    path::String,
    seed::UInt64,
)::String where {T<:Union{Int16,Int32}}
    nbits = 8 * sizeof(T)
    scale = ldexp(1.0, nbits - 1)
    lo = Int64(typemin(T))
    hi = Int64(typemax(T))
    rng_l = MersenneTwister(seed)
    rng_r = MersenneTwister(seed ⊻ UInt64(0x9E3779B97F4A7C15))
    open(path, "w") do io
        for i in eachindex(h_left)
            tpdf_l = rand(rng_l) - rand(rng_l)
            ql = T(clamp(round(Int64, h_left[i] * scale + tpdf_l, RoundNearest), lo, hi))
            write(io, htol(ql))
            if h_right !== nothing
                tpdf_r = rand(rng_r) - rand(rng_r)
                qr = T(clamp(round(Int64, h_right[i] * scale + tpdf_r, RoundNearest), lo, hi))
                write(io, htol(qr))
            end
        end
    end
    return path
end

function _write_c_header_lines(
    taps::Vector{Float64},
    path::String,
    array_name::String,
    fs_hz::Float64,
    sha256_hex::String,
    crc_hex::String,
    extra_comments::Vector{String},
)::String
    guard = uppercase(replace(array_name, r"[^A-Za-z0-9]" => "_")) * "_H"
    open(path, "w") do io
        println(io, "/*")
        println(io, " * ScientificFIRCompiler - Gated FIR Coefficients Header")
        println(io, " * Generated UTC: ", Dates.format(now(UTC), dateformat"yyyy-mm-ddTHH:MM:SSZ"))
        println(io, " * Sample Rate: ", fs_hz, " Hz")
        println(io, " * Taps: ", length(taps))
        for line in extra_comments
            println(io, " * ", line)
        end
        println(io, " * SHA-256: ", sha256_hex)
        println(io, " * CRC32 (f32 LE): ", crc_hex)
        println(io, " */")
        println(io, "#ifndef ", guard)
        println(io, "#define ", guard)
        println(io, "#include <stdint.h>")
        println(io, "#define FIR_N_TAPS ", length(taps))
        println(io, "#define FIR_SAMPLE_RATE_HZ ", round(Int, fs_hz))
        println(io, "#define FIR_SHA256 \"", sha256_hex, "\"")
        println(io, "#define FIR_CRC32 ", crc_hex, "U")
        println(io, "static const float ", array_name, "[FIR_N_TAPS] = {")
        for (i, v) in enumerate(taps)
            (i - 1) % 6 == 0 && print(io, "    ")
            @printf(io, "%.9ef", Float32(v))
            i < length(taps) && print(io, ", ")
            (i % 6 == 0 || i == length(taps)) && println(io)
        end
        println(io, "};")
        println(io, "#endif /* ", guard, " */")
    end
    return path
end

function _dispatch_rephase_write(
    h_left::Vector{Float64},
    h_right::Union{Nothing,Vector{Float64}},
    fs_hz::Float64,
    format::RePhaseExportFormat,
    out_dir::AbstractString,
    stem::AbstractString,
    seed::UInt64,
    c_header_fn::Function,
)::String
    mkpath(out_dir)
    if format == REPHASE_WAV_F32
        p = joinpath(out_dir, "$(stem)_rephase_f32.wav")
        mat = h_right === nothing ? reshape(Float32.(h_left), :, 1) : hcat(Float32.(h_left), Float32.(h_right))
        WAV.wavwrite(mat, p; Fs=fs_hz, nbits=32, compression=WAV.WAVE_FORMAT_IEEE_FLOAT)
        return p
    elseif format == REPHASE_WAV_F64
        p = joinpath(out_dir, "$(stem)_rephase_f64.wav")
        mat = h_right === nothing ? reshape(h_left, :, 1) : hcat(h_left, h_right)
        WAV.wavwrite(mat, p; Fs=fs_hz, nbits=64, compression=WAV.WAVE_FORMAT_IEEE_FLOAT)
        return p
    elseif format == REPHASE_WAV_PCM32
        p = joinpath(out_dir, "$(stem)_rephase_pcm32.wav")
        return _write_tpdf_pcm_wav(h_left, h_right, fs_hz, p, 32, seed)
    elseif format == REPHASE_WAV_PCM24
        p = joinpath(out_dir, "$(stem)_rephase_pcm24.wav")
        return _write_tpdf_pcm_wav(h_left, h_right, fs_hz, p, 24, seed)
    elseif format == REPHASE_WAV_PCM16
        p = joinpath(out_dir, "$(stem)_rephase_pcm16.wav")
        return _write_tpdf_pcm_wav(h_left, h_right, fs_hz, p, 16, seed)
    elseif format == REPHASE_TXT_ASCII
        p = joinpath(out_dir, "$(stem)_rephase.txt")
        open(p, "w") do io
            for v in h_left
                @printf(io, "%.17g\n", v)
            end
        end
        return p
    elseif format == REPHASE_BIN_F32
        p = joinpath(out_dir, "$(stem)_rephase_f32.bin")
        open(p, "w") do io
            for i in eachindex(h_left)
                write(io, htol(Float32(h_left[i])))
                h_right !== nothing && write(io, htol(Float32(h_right[i])))
            end
        end
        return p
    elseif format == REPHASE_BIN_F64
        p = joinpath(out_dir, "$(stem)_rephase_f64.bin")
        open(p, "w") do io
            for i in eachindex(h_left)
                write(io, htol(h_left[i]))
                h_right !== nothing && write(io, htol(h_right[i]))
            end
        end
        return p
    elseif format == REPHASE_BIN_INT32
        p = joinpath(out_dir, "$(stem)_rephase_int32.bin")
        return _write_raw_int_bin(Int32, h_left, h_right, p, seed)
    elseif format == REPHASE_BIN_INT16
        p = joinpath(out_dir, "$(stem)_rephase_int16.bin")
        return _write_raw_int_bin(Int16, h_left, h_right, p, seed)
    elseif format == REPHASE_C_HEADER
        p = joinpath(out_dir, "$(stem)_fir_coeffs.h")
        return c_header_fn(p)
    else
        throw(ArgumentError("Unsupported RePhaseExportFormat: $format"))
    end
end

"""
    export_rephase_artifact(taps, report, format, out_dir, stem;
                            force=false, seed=UInt64(20260401), array_name="fir_coefficients",
                            channels=1, taps_right=nothing) -> String

Gate-checked export of a single industry-standard (rePhase-compatible) FIR artifact
(mono, dual-mono when `channels=2`, or stereo when `taps_right` is supplied).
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

"""
    export_rephase_bundle(taps, report, out_dir, stem;
                          formats=(REPHASE_WAV_F32, REPHASE_WAV_F64, REPHASE_WAV_PCM24, REPHASE_TXT_ASCII),
                          force=false, seed=UInt64(20260401), array_name="fir_coefficients",
                          channels=1, taps_right=nothing) -> RePhaseExportReceipt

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
    channels::Int=1,
    taps_right::Union{Nothing,AbstractVector{<:Real}}=nothing,
)::RePhaseExportReceipt
    assert_export_allowed(report, taps; force=force)
    mkpath(out_dir)

    paths = Dict{RePhaseExportFormat, String}()
    for fmt in formats
        paths[fmt] = export_rephase_artifact(
            taps, report, fmt, out_dir, stem;
            force=force, seed=seed, array_name=array_name, channels=channels, taps_right=taps_right,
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
        "channels" => taps_right === nothing ? channels : 2,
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
        paths, manifest_path, impl.coefficients_fingerprint_sha256, crc_hex, report.status, force
    )
end

function _extract_manifest_bank(manifest::AbstractDict, bank_index::Int)
    payload = manifest["payload"]
    banks = payload["banks"]
    1 <= bank_index <= length(banks) || throw(BoundsError(banks, bank_index))
    frac_bits = Int(payload["fixedPoint"]["coeffFormat"]["fracBits"])
    taps_int = banks[bank_index]["tapsInt"]
    taps_f64 = Float64[Float64(Int64(t)) / ldexp(1.0, frac_bits) for t in taps_int]
    fs_hz = Float64(payload["clocking"]["outputSampleRateHz"])
    return taps_f64, fs_hz, String(banks[bank_index]["bankId"])
end

"""
    export_rephase_artifact(manifest::AbstractDict, format, out_dir, stem;
                            bank_index=1, channels=1, taps_right=nothing,
                            seed=UInt64(20260401), array_name="fir_coefficients",
                            schema_path=DEFAULT_MANIFEST_SCHEMA_PATH) -> String

Non-breaking `ExportGate` overload for SDR/multirate filters validated via a
`dsp-coeff-manifest.schema.json` (v0.1.0) manifest without requiring an acoustic plant.
"""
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

"""
    export_rephase_bundle(manifest::AbstractDict, out_dir, stem; ...) -> RePhaseExportReceipt

Non-breaking `ExportGate` bundle overload for verified `dsp-coeff-manifest.schema.json`
SDR/multirate realizations without requiring an acoustic plant.
"""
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

    paths = Dict{RePhaseExportFormat, String}()
    for fmt in formats
        paths[fmt] = export_rephase_artifact(
            manifest, fmt, out_dir, stem;
            bank_index=bank_index, channels=channels, taps_right=taps_right,
            seed=seed, array_name=array_name, schema_path=schema_path,
        )
    end

    sha = String(manifest["integrity"]["payloadSha256"])
    crc_hex = @sprintf("0x%08X", coefficients_crc32(taps_f64))
    qual_path = joinpath(out_dir, "$(stem)_manifest_qualification.json")
    qual = Dict(
        "format_family" => "rePhase_from_dsp_coeff_manifest_v0",
        "generated_utc" => Dates.format(now(UTC), dateformat"yyyy-mm-ddTHH:MM:SSZ"),
        "manifestId" => manifest["manifestId"],
        "projectScope" => manifest["projectScope"],
        "topology" => manifest["payload"]["topology"],
        "bankId" => bank_id,
        "outputSampleRateHz" => round(Int, fs_hz),
        "channels" => taps_right === nothing ? channels : 2,
        "payloadSha256" => sha,
        "tapsBinarySha256" => manifest["integrity"]["tapsBinarySha256"],
        "crc32_f32_le" => crc_hex,
        "artifacts" => Dict(string(k) => basename(v) for (k, v) in paths),
    )
    open(qual_path, "w") do io
        JSON3.pretty(io, qual)
    end
    return RePhaseExportReceipt(paths, qual_path, sha, crc_hex, VALIDATION_PASS, false)
end

end # module ExportGate
