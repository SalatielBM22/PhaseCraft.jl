# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module Spec

using TOML
using JSON3
using Printf

export FrequencyResponse,
    QuantizationMode,
    QUANT_FLOAT64,
    QUANT_FLOAT32,
    QUANT_Q1_23,
    QUANT_Q1_31,
    PhaseClass,
    PHASE_LINEAR,
    PHASE_MINIMUM_KOLMOGOROV,
    PHASE_MINIMUM_DHCT,
    PHASE_MIXED_KIRKEBY,
    PHASE_APODIZING,
    SmoothingMode,
    SMOOTH_NONE,
    SMOOTH_FRAC_OCTAVE,
    SMOOTH_ERB,
    SMOOTH_FDW,
    HardConstraints,
    EQPolicy,
    FIRDesignSpec,
    load_fr_csv,
    load_spec_toml,
    load_spec_json,
    validate_spec,
    default_band_high_hz,
    MAX_N_TAPS,
    harman_target_db,
    diffuse_field_target_db,
    flat_target_db,
    synthetic_transducer_fr

@enum QuantizationMode::UInt8 begin
    QUANT_FLOAT64 = 1
    QUANT_FLOAT32 = 2
    QUANT_Q1_23 = 3
    QUANT_Q1_31 = 4
end

@enum PhaseClass::UInt8 begin
    PHASE_LINEAR = 1
    PHASE_MINIMUM_KOLMOGOROV = 2
    PHASE_MINIMUM_DHCT = 3
    PHASE_MIXED_KIRKEBY = 4
    PHASE_APODIZING = 5
end

@enum SmoothingMode::UInt8 begin
    SMOOTH_NONE = 1
    SMOOTH_FRAC_OCTAVE = 2
    SMOOTH_ERB = 3
    SMOOTH_FDW = 4
end

"""
    FrequencyResponse(freqs_hz, mag_db, phase_rad=nothing)

Measured or target frequency response curve on a monotonically increasing frequency grid (Hz).
"""
struct FrequencyResponse
    freqs_hz::Vector{Float64}
    mag_db::Vector{Float64}
    phase_rad::Union{Nothing, Vector{Float64}}

    function FrequencyResponse(
        freqs_hz::Vector{Float64},
        mag_db::Vector{Float64},
        phase_rad::Union{Nothing, Vector{Float64}}=nothing,
    )
        n = length(freqs_hz)
        n >= 2 || throw(ArgumentError("FrequencyResponse requires at least 2 frequency points"))
        length(mag_db) == n || throw(ArgumentError("freqs_hz and mag_db length mismatch"))
        if phase_rad !== nothing
            length(phase_rad) == n || throw(ArgumentError("phase_rad length mismatch"))
        end
        for i in 2:n
            freqs_hz[i] > freqs_hz[i - 1] || throw(ArgumentError("freqs_hz must be strictly increasing"))
        end
        all(isfinite, freqs_hz) || throw(ArgumentError("freqs_hz contains non-finite values"))
        all(isfinite, mag_db) || throw(ArgumentError("mag_db contains non-finite values"))
        if phase_rad !== nothing
            all(isfinite, phase_rad) || throw(ArgumentError("phase_rad contains non-finite values"))
        end
        return new(freqs_hz, mag_db, phase_rad)
    end
end

"""
    HardConstraints

Explicit feasibility constraints (g_i(x) <= 0) enforced during synthesis and MOO.
"""
struct HardConstraints
    fs_hz::Float64
    n_min::Int
    n_max::Int
    max_group_delay_ms::Float64
    max_preringing_db::Float64
    max_band_error_db::Float64
    min_stopband_atten_db::Float64
    max_true_peak_dbtp::Float64
    band_low_hz::Float64
    band_high_hz::Float64
    quantization::QuantizationMode
end

"""
    EQPolicy

Perceptual smoothing, gain-ceiling, Kirkeby regularization, and normalization policy.
"""
struct EQPolicy
    smoothing_mode::SmoothingMode
    smoothing_fraction::Float64
    fdw_cycles::Float64
    max_boost_db::Float64
    max_cut_db::Float64
    kirkeby_beta_inband::Float64
    kirkeby_beta_outband::Float64
    ref_level_dbfs::Float64
    headroom_db::Float64
end

"""
    FIRDesignSpec

Complete immutable specification contract for offline constraint-based FIR compilation.
"""
struct FIRDesignSpec
    name::String
    measured::FrequencyResponse
    target::FrequencyResponse
    constraints::HardConstraints
    eq_policy::EQPolicy
    phase_classes::Vector{PhaseClass}
    seed::UInt64
end

function parse_quantization_mode(s::AbstractString)::QuantizationMode
    u = uppercase(strip(s))
    u == "FLOAT64" && return QUANT_FLOAT64
    u == "FLOAT32" && return QUANT_FLOAT32
    u == "Q1.23" && return QUANT_Q1_23
    u == "Q1.31" && return QUANT_Q1_31
    throw(ArgumentError("Unsupported quantization mode: $s"))
end

function parse_phase_class(s::AbstractString)::PhaseClass
    u = uppercase(strip(s))
    u == "LINEAR" && return PHASE_LINEAR
    u == "MINIMUM_KOLMOGOROV" && return PHASE_MINIMUM_KOLMOGOROV
    u == "MINIMUM_DHCT" && return PHASE_MINIMUM_DHCT
    u == "MIXED_KIRKEBY" && return PHASE_MIXED_KIRKEBY
    u == "APODIZING" && return PHASE_APODIZING
    throw(ArgumentError("Unsupported phase class: $s"))
end

function parse_smoothing_mode(s::AbstractString)::SmoothingMode
    u = uppercase(strip(s))
    u == "NONE" && return SMOOTH_NONE
    u == "FRAC_OCTAVE" && return SMOOTH_FRAC_OCTAVE
    u == "ERB" && return SMOOTH_ERB
    u == "FDW" && return SMOOTH_FDW
    throw(ArgumentError("Unsupported smoothing mode: $s"))
end

"""
    load_fr_csv(path::AbstractString) -> FrequencyResponse

Load frequency response from CSV with columns: `freq_hz,mag_db[,phase_rad]`.
Lines starting with `#` or non-numeric headers are skipped automatically.
"""
function load_fr_csv(path::AbstractString)::FrequencyResponse
    freqs = Float64[]
    mags = Float64[]
    phases = Float64[]
    has_phase = false
    open(path, "r") do io
        for raw_line in eachline(io)
            line = strip(raw_line)
            isempty(line) && continue
            startswith(line, "#") && continue
            parts = split(line, ',')
            length(parts) >= 2 || continue
            f = tryparse(Float64, strip(parts[1]))
            m = tryparse(Float64, strip(parts[2]))
            (f === nothing || m === nothing) && continue
            push!(freqs, f)
            push!(mags, m)
            if length(parts) >= 3
                p = tryparse(Float64, strip(parts[3]))
                if p !== nothing
                    has_phase = true
                    push!(phases, p)
                end
            end
        end
    end
    phase_vec = (has_phase && length(phases) == length(freqs)) ? phases : nothing
    return FrequencyResponse(freqs, mags, phase_vec)
end

"""
    harman_target_db(freqs_hz::AbstractVector{Float64}) -> Vector{Float64}

Original synthetic analytic approximation of an over-ear preference curve inspired by
Olive, Welti & Khonsaripour (2018) (dB, normalized near 1 kHz = 0 dB; not published Harman table data).
"""
function harman_target_db(freqs_hz::AbstractVector{Float64})::Vector{Float64}
    out = Vector{Float64}(undef, length(freqs_hz))
    @inbounds for i in eachindex(freqs_hz)
        f = max(freqs_hz[i], 1.0)
        # Low-shelf bass lift (+5.5 dB below ~105 Hz)
        bass = 5.5 / (1.0 + (f / 105.0)^2.2)
        # Pinna/ear-canal gain resonance centered near 3.0 kHz (+8.5 dB)
        x_pinna = log2(f / 3000.0)
        pinna = 8.5 * exp(-0.5 * (x_pinna / 0.85)^2)
        # Gentle upper treble tilt above 6000 Hz
        treble_tilt = f > 6000.0 ? -2.2 * log2(f / 6000.0) : 0.0
        out[i] = bass + pinna + treble_tilt
    end
    # Normalize reference at closest bin to 1 kHz
    idx_1k = argmin(abs.(freqs_hz .- 1000.0))
    ref = out[idx_1k]
    out .-= ref
    return out
end

"""
    diffuse_field_target_db(freqs_hz::AbstractVector{Float64}) -> Vector{Float64}

Original synthetic analytic approximation of a tilted diffuse-field perceptual target curve (-0.8 dB/oct).
"""
function diffuse_field_target_db(freqs_hz::AbstractVector{Float64})::Vector{Float64}
    out = Vector{Float64}(undef, length(freqs_hz))
    @inbounds for i in eachindex(freqs_hz)
        f = max(freqs_hz[i], 1.0)
        tilt = -0.8 * log2(f / 1000.0)
        x_pinna = log2(f / 3200.0)
        pinna = 7.5 * exp(-0.5 * (x_pinna / 0.75)^2)
        out[i] = tilt + pinna
    end
    idx_1k = argmin(abs.(freqs_hz .- 1000.0))
    out .-= out[idx_1k]
    return out
end

"""
    flat_target_db(freqs_hz::AbstractVector{Float64}) -> Vector{Float64}

Flat 0.0 dB target curve across all frequencies.
"""
flat_target_db(freqs_hz::AbstractVector{Float64})::Vector{Float64} = zeros(Float64, length(freqs_hz))

"""
    synthetic_transducer_fr(fs_hz=48000.0; n_points=512) -> FrequencyResponse

Generate a realistic synthetic electroacoustic transducer FR (headphone/monitor) with:
- low-frequency roll-off below 40 Hz,
- mid-bass enclosure resonance (+4.5 dB @ 120 Hz),
- upper-midrange resonance (+5.2 dB @ 3.2 kHz),
- narrow acoustic cancellation dip / null (-11.5 dB @ 6.4 kHz, testing Kirkeby regularization),
- treble breakup peak (+4.0 dB @ 11.5 kHz) and HF roll-off near Nyquist,
- plus synthetic linear delay + arctangent excess-phase term (illustrative, not Hilbert-coupled to `mag_db`).
"""
function synthetic_transducer_fr(fs_hz::Float64=48_000.0; n_points::Int=512)::FrequencyResponse
    f_min = 10.0
    f_max = 0.495 * fs_hz
    freqs = exp.(range(log(f_min), log(f_max); length=n_points))
    mag = Vector{Float64}(undef, n_points)
    phase = Vector{Float64}(undef, n_points)
    @inbounds for i in eachindex(freqs)
        f = freqs[i]
        # Low-frequency 2nd-order roll-off
        lf = -12.0 / (1.0 + (f / 32.0)^2.4)
        # Mid-bass bump
        mb = 4.5 * exp(-0.5 * (log2(f / 120.0) / 0.45)^2)
        # Pinna / driver peak
        p1 = 5.2 * exp(-0.5 * (log2(f / 3200.0) / 0.35)^2)
        # Narrow deep null (tests Kirkeby inversion regularization)
        null_dip = -11.5 * exp(-0.5 * (log2(f / 6400.0) / 0.11)^2)
        # Breakup peak
        p2 = 4.0 * exp(-0.5 * (log2(f / 11_500.0) / 0.22)^2)
        # HF roll-off
        hf = f > 16_000.0 ? -10.0 * ((f - 16_000.0) / (f_max - 16_000.0))^2 : 0.0
        mag[i] = lf + mb + p1 + null_dip + p2 + hf
        # Excess phase (mild acoustic delay + all-pass dispersion around crossover/null)
        w = 2π * f / fs_hz
        phase[i] = -1.5 * w - 0.8 * atan(2.0 * (f - 6400.0) / 1200.0)
    end
    idx_1k = argmin(abs.(freqs .- 1000.0))
    mag .-= mag[idx_1k]
    return FrequencyResponse(freqs, mag, phase)
end

function _build_spec_from_dict(d::AbstractDict, base_dir::AbstractString)::FIRDesignSpec
    block(x, k) = get(x, k, Dict{String, Any}())
    c, des = block(d, "specification"), block(d, "design")
    name = String(get(d, "name", "unnamed_fir_spec"))
    seed = UInt64(get(des, "seed", 20260401))

    # Measured FR
    meas_path = get(block(c, "measurement"), "file", nothing)
    measured = if meas_path !== nothing
        full = isabspath(meas_path) ? meas_path : joinpath(base_dir, meas_path)
        load_fr_csv(full)
    else
        synthetic_transducer_fr(Float64(get(c, "fs_hz", 48_000.0)))
    end

    # Target FR
    target_cfg = get(c, "target", "harman")
    target = if target_cfg isa AbstractString
        u = uppercase(strip(target_cfg))
        if u == "HARMAN"
            FrequencyResponse(copy(measured.freqs_hz), harman_target_db(measured.freqs_hz))
        elseif u == "DIFFUSE_FIELD"
            FrequencyResponse(copy(measured.freqs_hz), diffuse_field_target_db(measured.freqs_hz))
        elseif u == "FLAT"
            FrequencyResponse(copy(measured.freqs_hz), flat_target_db(measured.freqs_hz))
        else
            full = isabspath(target_cfg) ? target_cfg : joinpath(base_dir, target_cfg)
            load_fr_csv(full)
        end
    else
        throw(ArgumentError("Unsupported target specification: $target_cfg"))
    end

    fs_hz = Float64(get(c, "fs_hz", 48_000.0))
    constraints = HardConstraints(
        fs_hz,
        Int(get(des, "n_min", 63)),
        Int(get(des, "n_max", 511)),
        Float64(get(c, "max_group_delay_ms", 6.0)),
        Float64(get(c, "max_preringing_db", -24.0)),
        Float64(get(c, "max_erb_rms_error_db", 2.5)),
        Float64(get(c, "min_stopband_atten_db", 35.0)),
        Float64(get(c, "max_true_peak_dbtp", -1.0)),
        Float64(get(c, "band_low_hz", 20.0)),
        Float64(get(c, "band_high_hz", default_band_high_hz(fs_hz))),
        parse_quantization_mode(String(get(block(d, "quantization"), "coeff_format", "Q1.23"))),
    )

    eq = block(des, "eq_policy")
    eq_policy = EQPolicy(
        parse_smoothing_mode(String(get(eq, "smoothing_mode", "ERB"))),
        Float64(get(eq, "smoothing_fraction", 3.0)),
        Float64(get(eq, "fdw_cycles", 15.0)),
        Float64(get(eq, "max_boost_db", 6.0)),
        Float64(get(eq, "max_cut_db", -12.0)),
        Float64(get(eq, "kirkeby_beta_inband", 1e-3)),
        Float64(get(eq, "kirkeby_beta_outband", 5e-2)),
        Float64(get(eq, "ref_level_dbfs", -18.0)),
        Float64(get(eq, "headroom_db", 1.5)),
    )

    pc_raw = get(des, "phase_classes", ["LINEAR", "MINIMUM_KOLMOGOROV", "MINIMUM_DHCT", "MIXED_KIRKEBY", "APODIZING"])
    phase_classes = PhaseClass[parse_phase_class(String(p)) for p in pc_raw]

    spec = FIRDesignSpec(name, measured, target, constraints, eq_policy, phase_classes, seed)
    validate_spec(spec)
    return spec
end

load_spec_toml(path::AbstractString)::FIRDesignSpec =
    _build_spec_from_dict(TOML.parsefile(path), dirname(abspath(path)))

function load_spec_json(path::AbstractString)::FIRDesignSpec
    raw = JSON3.read(read(path, String), Dict{String, Any})
    return _build_spec_from_dict(raw, dirname(abspath(path)))
end

"""Hard ceiling on FIR length: long enough for 192-768 kHz contracts, small enough to stay RAM-safe."""
const MAX_N_TAPS = 131_071

"""
    default_band_high_hz(fs_hz) -> Float64

Default upper validation band edge when a contract does not set `band_high_hz`: `min(20 kHz, 0.45 fs)`,
so rates at or below 40 kHz (e.g. 32 kHz, 12 kHz SDR) remain valid instead of failing `band_high < fs/2`.
"""
default_band_high_hz(fs_hz::Real)::Float64 = min(20_000.0, 0.45 * Float64(fs_hz))

"""
    validate_spec(spec::FIRDesignSpec) -> Nothing

Feasibility and structural audit: validates sample rate, Nyquist limits, tap bounds,
headroom/true-peak ceilings, and gain limits before invoking synthesis or MOO solvers.
"""
function validate_spec(spec::FIRDesignSpec)::Nothing
    c = spec.constraints
    eq = spec.eq_policy
    c.fs_hz > 0.0 || throw(ArgumentError("fs_hz must be positive"))
    nyq = 0.5 * c.fs_hz
    0.0 < c.band_low_hz < c.band_high_hz < nyq ||
        throw(ArgumentError("Invalid band edges: require 0 < band_low_hz < band_high_hz < fs/2"))
    15 <= c.n_min <= c.n_max <= MAX_N_TAPS ||
        throw(ArgumentError("Tap range [n_min, n_max] must satisfy 15 <= n_min <= n_max <= $MAX_N_TAPS"))
    c.max_group_delay_ms > 0.0 || throw(ArgumentError("max_group_delay_ms must be positive"))
    c.max_preringing_db <= 0.0 || throw(ArgumentError("max_preringing_db must be <= 0 dB"))
    c.max_band_error_db > 0.0 || throw(ArgumentError("max_band_error_db must be positive"))
    c.min_stopband_atten_db >= 0.0 || throw(ArgumentError("min_stopband_atten_db must be >= 0 dB"))
    c.max_true_peak_dbtp <= 0.0 || throw(ArgumentError("max_true_peak_dbtp must be <= 0 dBTP"))
    eq.max_boost_db >= 0.0 || throw(ArgumentError("max_boost_db must be >= 0 dB"))
    eq.max_cut_db <= 0.0 || throw(ArgumentError("max_cut_db must be <= 0 dB"))
    eq.kirkeby_beta_inband > 0.0 && eq.kirkeby_beta_outband > 0.0 ||
        throw(ArgumentError("Kirkeby regularization parameters must be strictly positive"))
    !isempty(spec.phase_classes) || throw(ArgumentError("At least one PhaseClass must be specified"))
    return nothing
end

end # module Spec
