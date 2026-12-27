# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
"""
Impulse-response files for convolvers and firmware: WAV, one-coefficient-per-line text, raw little-endian binary and
C headers. A file holds the coefficients it was given, or the nearest values its number format can represent; it never
adds noise, clips or drops a channel unless asked to.
"""
module ImpulseWriters

using Dates
using Printf
using Random
using WAV
using ..Contracts

export realize_impulse_taps, impulse_error_bound_db, write_impulse_file

const _FLOAT32_FORMATS = (IMPULSE_WAV_F32, IMPULSE_BIN_F32)
const _INTEGER_BITS = Dict(
    IMPULSE_WAV_PCM16 => 16, IMPULSE_WAV_PCM24 => 24, IMPULSE_WAV_PCM32 => 32,
    IMPULSE_BIN_INT16 => 16, IMPULSE_BIN_INT32 => 32,
)
const _FILE_SUFFIX = Dict(
    IMPULSE_WAV_F32 => "_impulse_f32.wav", IMPULSE_WAV_F64 => "_impulse_f64.wav",
    IMPULSE_WAV_PCM16 => "_impulse_pcm16.wav", IMPULSE_WAV_PCM24 => "_impulse_pcm24.wav",
    IMPULSE_WAV_PCM32 => "_impulse_pcm32.wav", IMPULSE_TXT_ASCII => "_impulse.txt",
    IMPULSE_BIN_F32 => "_impulse_f32.bin", IMPULSE_BIN_F64 => "_impulse_f64.bin",
    IMPULSE_BIN_INT16 => "_impulse_int16.bin", IMPULSE_BIN_INT32 => "_impulse_int32.bin",
    IMPULSE_C_HEADER => "_fir_coeffs.h",
)

"""
    realize_impulse_taps(taps, format; dither=false, seed=UInt64(20260401)) -> Vector{Float64}

The coefficients a file in `format` holds, as `Float64`. Integer formats round half to even onto `2^-(nbits-1)`, so
`Qm.n` taps with `n <= nbits-1` come back unchanged. `dither=true` adds 2 LSB peak-to-peak TPDF noise before the
rounding: it decorrelates the error of a word-length reduction and breaks the symmetry of a linear-phase filter.
A coefficient outside `[-1, 1)` does not fit an integer format and is refused instead of clipped.
"""
function realize_impulse_taps(
    taps::AbstractVector{<:Real},
    format::ImpulseExportFormat;
    dither::Bool=false,
    seed::UInt64=UInt64(20260401),
)::Vector{Float64}
    h = Float64.(taps)
    all(isfinite, h) || throw(ArgumentError("Impulse response has non-finite coefficients"))
    nbits = get(_INTEGER_BITS, format, nothing)
    if nbits === nothing
        dither && throw(ArgumentError("dither applies to the integer formats, not to $format"))
        format in _FLOAT32_FORMATS || return h
        h32 = Float64.(Float32.(h))
        all(isfinite, h32) || throw(ArgumentError("A coefficient overflows Float32 in $format"))
        return h32
    end
    scale = ldexp(1.0, nbits - 1)
    rng = MersenneTwister(seed)
    return map(h) do v
        q = round(v * scale + (dither ? rand(rng) - rand(rng) : 0.0), RoundNearest)
        -scale <= q <= scale - 1 || throw(ArgumentError(
            "Coefficient $v does not fit $format, which holds [-1, 1): export a floating-point format or scale the filter"))
        q / scale
    end
end

"""
    impulse_error_bound_db(taps, realized) -> Union{Nothing, Float64}

`20*log10(sum(abs, realized - taps))`, a bound of `|H_file(ω) - H(ω)|` at every frequency; `nothing` if the file is exact.
"""
function impulse_error_bound_db(taps::AbstractVector{<:Real}, realized::AbstractVector{Float64})::Union{Nothing,Float64}
    l1 = sum(abs, realized .- Float64.(taps); init=0.0)
    return l1 == 0.0 ? nothing : 20.0 * log10(l1)
end

function _resolve_channels(
    h_left::Vector{Float64},
    channels::Int,
    taps_right::Union{Nothing,AbstractVector{<:Real}},
)::Vector{Vector{Float64}}
    channels in (1, 2) || throw(ArgumentError("channels must be 1 (mono) or 2 (stereo/dual-mono), got $channels"))
    taps_right === nothing && return channels == 2 ? [h_left, h_left] : [h_left]
    length(taps_right) == length(h_left) || throw(ArgumentError(
        "Stereo right channel length ($(length(taps_right))) != left channel length ($(length(h_left)))"
    ))
    return [h_left, Float64.(taps_right)]
end

_channel_seed(seed::UInt64, channel::Int)::UInt64 = channel == 1 ? seed : seed ⊻ UInt64(0x9E3779B97F4A7C15)

"""
    write_impulse_file(channels, fs_hz, format, out_dir, stem; dither=false, seed) -> Vector{String}

Write one or two equal-length channels in any format except `IMPULSE_C_HEADER`. WAV and binary files interleave the
channels; text has one coefficient per line, so stereo becomes `_L.txt` and `_R.txt`. Returns the files written.
"""
function write_impulse_file(
    channels::Vector{Vector{Float64}},
    fs_hz::Real,
    format::ImpulseExportFormat,
    out_dir::AbstractString,
    stem::AbstractString;
    dither::Bool=false,
    seed::UInt64=UInt64(20260401),
)::Vector{String}
    realized = reduce(hcat, [realize_impulse_taps(h, format; dither=dither, seed=_channel_seed(seed, c)) for (c, h) in enumerate(channels)])
    path = joinpath(mkpath(out_dir), stem * _FILE_SUFFIX[format])
    nbits = get(_INTEGER_BITS, format, 0)
    # WAV.jl scales floating-point PCM input by 2^(nbits-1)-1; integers are stored as they are
    samples = nbits == 16 ? Int16.(realized .* 0x1p15) : nbits > 0 ? Int32.(realized .* ldexp(1.0, nbits - 1)) :
        format in _FLOAT32_FORMATS ? Float32.(realized) : realized
    if format == IMPULSE_TXT_ASCII
        root = first(splitext(path))
        names = length(channels) == 1 ? [path] : ["$(root)_L.txt", "$(root)_R.txt"]
        for (c, p) in enumerate(names)
            open(io -> foreach(v -> @printf(io, "%.17g\n", v), view(realized, :, c)), p, "w")
        end
        return names
    elseif format in (IMPULSE_WAV_F32, IMPULSE_WAV_F64, IMPULSE_WAV_PCM16, IMPULSE_WAV_PCM24, IMPULSE_WAV_PCM32)
        isinteger(fs_hz) || throw(ArgumentError("A WAV header holds an integer sample rate, got $fs_hz Hz"))
        WAV.wavwrite(samples, path; Fs=Int(fs_hz), nbits=nbits > 0 ? nbits : 8 * sizeof(eltype(samples)),
            compression=nbits > 0 ? WAV.WAVE_FORMAT_PCM : WAV.WAVE_FORMAT_IEEE_FLOAT)
    elseif format in (IMPULSE_BIN_F32, IMPULSE_BIN_F64, IMPULSE_BIN_INT16, IMPULSE_BIN_INT32)
        open(io -> write(io, htol.(permutedims(samples))), path, "w")
    else
        throw(ArgumentError("write_impulse_file does not write $format"))
    end
    return [path]
end

const _C_LITERAL = Dict(
    "float" => v -> @sprintf("%.8ef", v), "double" => v -> @sprintf("%.16e", v),
    "int16_t" => string, "int32_t" => v -> v == typemin(Int32) ? "(-2147483647 - 1)" : string(v),
    "int64_t" => v -> v == typemin(Int64) ? "(-INT64_C(9223372036854775807) - 1)" : (v < 0 ? "-INT64_C($(-v))" : "INT64_C($v)"),
)

"""
    write_c_header(channels, c_type, path; array_name, fs_hz, sha256, crc32_hex, frac_bits=nothing, comments=String[])

C header with one `static const c_type` array per channel (`_l` and `_r` for stereo). Integer arrays hold the raw
`Qm.n` words and define `FIR_COEFF_FRAC_BITS`: coefficient = word / 2^FIR_COEFF_FRAC_BITS.
"""
function write_c_header(
    channels::AbstractVector{<:AbstractVector},
    c_type::String,
    path::String;
    array_name::String,
    fs_hz::Real,
    sha256::String,
    crc32_hex::String,
    frac_bits::Union{Nothing,Int}=nothing,
    comments::Vector{String}=String[],
)::String
    literal = _C_LITERAL[c_type]
    guard = uppercase(replace(array_name, r"[^A-Za-z0-9]" => "_")) * "_H"
    names = length(channels) == 1 ? [array_name] : ["$(array_name)_l", "$(array_name)_r"]
    mkpath(dirname(abspath(path)))
    open(path, "w") do io
        println(io, "/*\n * PhaseCraft - Gated FIR Coefficients Header")
        println(io, " * Generated UTC: ", Dates.format(now(UTC), dateformat"yyyy-mm-ddTHH:MM:SSZ"))
        println(io, " * Sample Rate: ", fs_hz, " Hz\n * Taps: ", length(channels[1]))
        foreach(line -> println(io, " * ", replace(line, "*/" => "* /")), comments)
        println(io, " * SHA-256: ", sha256, "\n * CRC32 (first channel as f32 LE): ", crc32_hex, "\n */")
        println(io, "#ifndef ", guard, "\n#define ", guard, "\n#include <stdint.h>")
        println(io, "#define FIR_N_TAPS ", length(channels[1]))
        println(io, "#define FIR_SAMPLE_RATE_HZ ", isinteger(fs_hz) ? string(Int(fs_hz)) : repr(Float64(fs_hz)))
        println(io, "#define FIR_SHA256 \"", sha256, "\"\n#define FIR_CRC32 ", crc32_hex, "U")
        frac_bits === nothing || println(io, "#define FIR_COEFF_FRAC_BITS ", frac_bits)
        for (name, h) in zip(names, channels)
            println(io, "static const ", c_type, " ", name, "[FIR_N_TAPS] = {")
            foreach(row -> println(io, "    ", join(literal.(row), ", "), ","), Iterators.partition(h, 6))
            println(io, "};")
        end
        println(io, "#endif /* ", guard, " */")
    end
    return path
end

end # module ImpulseWriters
