# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Gated impulse-response export (11 formats, mono or stereo). Included by ExportGate.jl.

"""
Files of one export. `paths` maps each format to its files: one, except stereo text (`_L.txt`, `_R.txt`).
"""
struct ImpulseExportReceipt
    paths::Dict{ImpulseExportFormat, Vector{String}}
    manifest_path::String
    sha256::String
    crc32_hex::String
    gate_status::ValidationStatus
    forced_override::Bool
end

"""Rate in Hz at which the taps of bank `k` of a manifest payload run, which for a rate converter need not be the input or the output rate."""
function manifest_bank_rate_hz(payload::AbstractDict, k::Int)::Float64
    fs_in, fs_out = Float64(payload["clocking"]["inputSampleRateHz"]), Float64(payload["clocking"]["outputSampleRateHz"])
    topo, bank_id = String(payload["topology"]), String(payload["banks"][k]["bankId"])
    # Decimator stage k runs at fs_in / 2^(k-1), upsampler stage k (from 0) at fs_in * 2^k
    startswith(bank_id, "stage") && return fs_in * exp2(fs_in > fs_out ? 1 - k : k - 1)
    bank_id == "sinc_main" && return Float64(lcm(Int(fs_in), Int(fs_out))) # a rational resampler filters at L * fs_in
    topo == "FIR_HALF_BAND" && return max(fs_in, fs_out)
    # The taps of a branch lie one sample per channel apart, also when the bank is oversampled
    startswith(bank_id, "pfb_ch_") && return fs_in / length(payload["banks"])
    # A folded decimator and the sub-filters of a transposed Farrow run at the output rate
    return topo == "FARROW_TRANSPOSED" || (topo == "FIR_SYMMETRIC_FOLDED" && fs_in > fs_out) ? fs_out : fs_in
end

function _extract_manifest_bank(manifest::AbstractDict, bank_index::Int)
    payload = manifest["payload"]
    banks = payload["banks"]
    1 <= bank_index <= length(banks) || throw(BoundsError(banks, bank_index))
    frac_bits = Int(payload["fixedPoint"]["coeffFormat"]["fracBits"])
    taps_f64 = Float64[Float64(Int64(t)) / ldexp(1.0, frac_bits) for t in banks[bank_index]["tapsInt"]]
    return taps_f64, manifest_bank_rate_hz(payload, bank_index), String(banks[bank_index]["bankId"])
end

# What the file of `format` holds. A C header is exact unless it was asked for `float`.
_realized_taps(h, format, c_type, dither, seed) =
    format == IMPULSE_C_HEADER ? realize_impulse_taps(h, c_type == "float" ? IMPULSE_WAV_F32 : IMPULSE_WAV_F64) :
    realize_impulse_taps(h, format; dither=dither && haskey(_INTEGER_BITS, format), seed=seed)

function _artifact_records(chans, paths, c_type, dither, seed)::Dict{String,Any}
    return Dict{String,Any}(string(fmt) => begin
        real = [_realized_taps(h, fmt, c_type, dither, _channel_seed(seed, c)) for (c, h) in enumerate(chans)]
        bounds = Float64[b for b in map(impulse_error_bound_db, chans, real) if b !== nothing]
        Dict{String,Any}(
            "files" => basename.(files), "exact" => isempty(bounds), "dither" => dither && haskey(_INTEGER_BITS, fmt),
            "max_abs_tap_error" => maximum(maximum(abs, r .- h) for (h, r) in zip(chans, real)),
            "response_error_bound_db" => isempty(bounds) ? nothing : maximum(bounds),
        )
    end for (fmt, files) in paths)
end

function _write_artifacts(chans, fs_hz, formats, out_dir, stem, dither, seed, header::Function)
    if dither && !any(fmt -> haskey(_INTEGER_BITS, fmt), formats)
        throw(ArgumentError("dither=true has no effect: none of the formats is an integer format"))
    end
    # All files or none: a coefficient that does not fit one format must not leave the others behind
    formats = unique(formats)
    return mktempdir(mkpath(out_dir)) do tmp
        written = [fmt => fmt == IMPULSE_C_HEADER ? [header(joinpath(tmp, stem * _FILE_SUFFIX[fmt]))] :
            write_impulse_file(chans, fs_hz, fmt, tmp, stem; dither=dither && haskey(_INTEGER_BITS, fmt), seed=seed) for fmt in formats]
        Dict{ImpulseExportFormat, Vector{String}}(
            fmt => [mv(f, joinpath(out_dir, basename(f)); force=true) for f in files] for (fmt, files) in written)
    end
end

_header_floats(chans, c_type) = [c_type == "float" ? Float32.(realize_impulse_taps(h, IMPULSE_WAV_F32)) : realize_impulse_taps(h, IMPULSE_WAV_F64) for h in chans]

"""
    export_impulse_bundle(taps, report::PlantValidationReport, out_dir, stem; formats, channels=1, taps_right=nothing,
                          dither=false, c_type="double", force=false) -> ImpulseExportReceipt

Write validated floating-point taps. The report is bound to the taps by SHA-256; a failed report is refused unless
`force=true`. `c_type` is `"double"` or `"float"`. The qualification JSON states, for each file, whether it is exact
and otherwise a bound of its response error at every frequency.
"""
function export_impulse_bundle(
    taps::AbstractVector{<:Real},
    report::PlantValidationReport,
    out_dir::AbstractString,
    stem::AbstractString;
    formats=(IMPULSE_WAV_F32, IMPULSE_WAV_F64, IMPULSE_WAV_PCM24, IMPULSE_TXT_ASCII),
    force::Bool=false,
    dither::Bool=false,
    seed::UInt64=UInt64(20260401),
    c_type::String="double",
    array_name::String="fir_coefficients",
    channels::Int=1,
    taps_right::Union{Nothing,AbstractVector{<:Real}}=nothing,
)::ImpulseExportReceipt
    assert_export_allowed(report, taps; force=force)
    c_type in ("double", "float") || throw(ArgumentError("Floating-point taps need c_type \"double\" or \"float\", got \"$c_type\""))
    chans = _resolve_channels(Float64.(taps), channels, taps_right)
    impl = report.implementation
    crc_hex = @sprintf("0x%08X", impl.coefficients_crc32)
    sha = impl.coefficients_fingerprint_sha256
    header(p) = write_c_header(_header_floats(chans, c_type), c_type, p;
        array_name=array_name, fs_hz=impl.fs_hz, sha256=sha, crc32_hex=crc_hex, comments=String[
            "Non-zero taps: $(impl.n_nonzero)",
            "Closed-Loop ERB RMS Error: $(abnt_round(report.weighted_erb_rms_mag_err_db, 3)) dB",
            "Max Group Delay: $(abnt_round(report.phase_audit.gd_max_ms, 3)) ms",
            "Schur-Cohn ($(report.phase_audit.schur_cohn.bits)-bit): $(report.phase_audit.schur_cohn.status)",
        ])
    paths = _write_artifacts(chans, impl.fs_hz, formats, out_dir, stem, dither, seed, header)
    qual = Dict(
        "format_family" => "impulse_response_export",
        "generated_utc" => Dates.format(now(UTC), dateformat"yyyy-mm-ddTHH:MM:SSZ"),
        "gate_status" => string(report.status), "forced_override" => force, "channels" => length(chans),
        "implementation" => Dict(
            "n_taps" => impl.n_taps, "n_nonzero" => impl.n_nonzero, "fs_hz" => impl.fs_hz,
            "l1_norm" => abnt_round(impl.l1_norm, 6), "headroom_db" => abnt_round(impl.headroom_db, 3),
            "true_peak_4x_dbtp" => abnt_round(impl.true_peak_4x_dbtp, 3),
            "sha256_f64_le" => sha, "crc32_f32_le" => crc_hex,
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
            Dict("code" => d.code, "severity" => string(d.severity), "message" => d.message,
                 "measured" => abnt_round(d.measured, 4), "limit" => abnt_round(d.limit, 4))
            for d in report.diagnostics
        ],
        "artifacts" => _artifact_records(chans, paths, c_type, dither, seed),
    )
    qual_path = joinpath(out_dir, "$(stem)_qualification.json")
    open(io -> JSON3.pretty(io, qual), qual_path, "w")
    return ImpulseExportReceipt(paths, qual_path, sha, crc_hex, report.status, force)
end

# Raw Qm.n words of a channel, refusing one that is not on the grid of the manifest
function _manifest_words(h::Vector{Float64}, frac_bits::Int, total_bits::Int)::Vector{Int64}
    words = h .* ldexp(1.0, frac_bits)
    lim = ldexp(1.0, total_bits - 1)
    all(w -> isinteger(w) && -lim <= w < lim, words) || throw(ArgumentError(
        "taps_right is not quantized to the coefficient format of the manifest ($(total_bits) bits, $(frac_bits) fractional)"))
    return Int64.(words)
end

"""
    export_impulse_bundle(manifest, out_dir, stem; bank_index=1, formats, channels=1, taps_right=nothing, dither=false,
                          c_type="", stopbands_rad=nothing, max_stopband_db=nothing) -> ImpulseExportReceipt

Write one bank of a verified v0.1.0 manifest. The C header holds the integer words of the manifest in the smallest of
`int16_t`, `int32_t` and `int64_t`, or `c_type="float"` / `"double"`. With `stopbands_rad` and `max_stopband_db`, the
continuous stopband limit is enforced on the manifest and again on the coefficients of every file that is not exact.
"""
function export_impulse_bundle(
    manifest::AbstractDict,
    out_dir::AbstractString,
    stem::AbstractString;
    bank_index::Int=1,
    formats=(IMPULSE_WAV_F32, IMPULSE_WAV_F64, IMPULSE_WAV_PCM32, IMPULSE_TXT_ASCII),
    channels::Int=1,
    taps_right::Union{Nothing,AbstractVector{<:Real}}=nothing,
    dither::Bool=false,
    seed::UInt64=UInt64(20260401),
    c_type::String="",
    array_name::String="fir_coefficients",
    schema_path::AbstractString=DEFAULT_MANIFEST_SCHEMA_PATH,
    stopbands_rad::Union{Nothing,AbstractVector{<:Tuple{Real,Real}}}=nothing,
    max_stopband_db::Union{Nothing,Real}=nothing,
)::ImpulseExportReceipt
    assert_export_allowed(manifest; schema_path=schema_path,
        stopbands_rad=stopbands_rad, max_stopband_db=max_stopband_db, bank_index=bank_index)
    c_type in ("", "float", "double") || throw(ArgumentError("c_type must be \"float\", \"double\" or empty (manifest words)"))
    taps_f64, fs_hz, bank_id = _extract_manifest_bank(manifest, bank_index)
    chans = _resolve_channels(taps_f64, channels, taps_right)
    sha = String(manifest["integrity"]["payloadSha256"])
    crc_hex = @sprintf("0x%08X", coefficients_crc32(taps_f64))
    cf = manifest["payload"]["fixedPoint"]["coeffFormat"]
    frac_bits, total_bits = Int(cf["fracBits"]), Int(cf["totalBits"])
    if stopbands_rad !== nothing && max_stopband_db !== nothing
        for fmt in formats, (c, h) in enumerate(chans)
            h_file = _realized_taps(h, fmt, c_type, dither, _channel_seed(seed, c))
            h_file == taps_f64 || certify_taps_continuous_stopband(h_file, stopbands_rad;
                label="$fmt channel $c", target_stopband_db=max_stopband_db, fail_closed=true)
        end
    end
    header(p) = write_c_header(
        isempty(c_type) ? [_manifest_words(h, frac_bits, total_bits) for h in chans] : _header_floats(chans, c_type),
        isempty(c_type) ? (total_bits <= 16 ? "int16_t" : total_bits <= 32 ? "int32_t" : "int64_t") : c_type, p;
        array_name=array_name, fs_hz=fs_hz, sha256=sha, crc32_hex=crc_hex, frac_bits=isempty(c_type) ? frac_bits : nothing,
        comments=String[
            "Manifest ID: $(manifest["manifestId"]) (Scope: $(manifest["projectScope"]))",
            "Topology: $(manifest["payload"]["topology"]) | Bank: $(bank_id)",
            "Fixed-Point Coeff Format: Q$(cf["intBits"]).$(frac_bits) ($(total_bits)-bit signed)",
            "tapsBinarySha256: $(manifest["integrity"]["tapsBinarySha256"])",
        ])
    paths = _write_artifacts(chans, fs_hz, formats, out_dir, stem, dither, seed, header)
    qual_path = joinpath(out_dir, "$(stem)_manifest_qualification.json")
    qual = Dict(
        "format_family" => "impulse_response_export_from_dsp_coeff_manifest_v0",
        "generated_utc" => Dates.format(now(UTC), dateformat"yyyy-mm-ddTHH:MM:SSZ"),
        "manifestId" => manifest["manifestId"], "projectScope" => manifest["projectScope"],
        "topology" => manifest["payload"]["topology"], "bankId" => bank_id,
        "sampleRateHz" => round(Int, fs_hz), "channels" => length(chans),
        "payloadSha256" => sha, "tapsBinarySha256" => manifest["integrity"]["tapsBinarySha256"],
        "crc32_f32_le" => crc_hex, "artifacts" => _artifact_records(chans, paths, c_type, dither, seed),
    )
    open(io -> JSON3.pretty(io, qual), qual_path, "w")
    return ImpulseExportReceipt(paths, qual_path, sha, crc_hex, VALIDATION_PASS, false)
end
