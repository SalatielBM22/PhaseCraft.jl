# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module FixedPoint

using ..Spec: QuantizationMode, QUANT_FLOAT64, QUANT_FLOAT32, QUANT_Q1_23, QUANT_Q1_31

export QFormatSpec,
    quantize_taps,
    quantize_q1_17,
    quantize_qmn,
    compute_preringing_db,
    compute_preringing_energy_db,
    compute_l1_acc_bits,
    estimate_dsp_slices

"""
    QFormatSpec(int_bits, frac_bits)

Signed two's-complement fixed-point format `Q_{int_bits}.{frac_bits}` with
`total_bits = int_bits + frac_bits` (matching `spec/dsp-coeff-manifest.schema.json`).
"""
struct QFormatSpec
    signed::Bool
    int_bits::Int
    frac_bits::Int
    total_bits::Int

    function QFormatSpec(int_bits::Int, frac_bits::Int)
        1 <= int_bits <= 32 || throw(ArgumentError("int_bits must lie in 1..32"))
        0 <= frac_bits <= 47 || throw(ArgumentError("frac_bits must lie in 0..47"))
        total = int_bits + frac_bits
        2 <= total <= 54 || throw(ArgumentError("total_bits must lie in 2..54"))
        return new(true, int_bits, frac_bits, total)
    end
end

"""
    quantize_qmn(h, fmt::QFormatSpec) -> (h_q::Vector{Float64}, q_ints::Vector{Int64})

Quantize real FIR coefficients to signed two's-complement `Q_{int_bits}.{frac_bits}` using
ABNT NBR 5891:2014 convergent round-half-to-even (`RoundNearest`) and explicit saturation
(zero two's-complement wrap-around).
"""
function quantize_qmn(
    h::AbstractVector{<:Real},
    fmt::QFormatSpec,
)::Tuple{Vector{Float64}, Vector{Int64}}
    fmt.total_bits <= 48 || throw(ArgumentError("JSON-safe integer quantization requires total_bits <= 48"))
    scale = ldexp(1.0, fmt.frac_bits)
    lo = -(Int64(1) << (fmt.total_bits - 1))
    hi = (Int64(1) << (fmt.total_bits - 1)) - Int64(1)
    q_ints = Vector{Int64}(undef, length(h))
    h_q = Vector{Float64}(undef, length(h))
    @inbounds for i in eachindex(h)
        vc = round(Int64, clamp(Float64(h[i]) * scale, Float64(lo), Float64(hi)), RoundNearest)
        q_ints[i] = vc
        h_q[i] = Float64(vc) / scale
    end
    return h_q, q_ints
end

"""
    quantize_q1_17(h::AbstractVector{Float64}) -> (h_q::Vector{Float64}, q_ints::Vector{Int32})

Quantize real FIR taps to signed 18-bit `Q1.17` fixed-point (native width for 18x18 FPGA DSP slices)
using convergent round-half-to-even (`RoundNearest`) and explicit saturation.
"""
function quantize_q1_17(h::AbstractVector{Float64})::Tuple{Vector{Float64}, Vector{Int32}}
    scale = Float64(1 << 17)
    lo = -Int32(1 << 17)
    hi = Int32((1 << 17) - 1)
    q_ints = Vector{Int32}(undef, length(h))
    h_q = Vector{Float64}(undef, length(h))
    @inbounds for i in eachindex(h)
        vc = Int32(round(Int64, clamp(h[i] * scale, Float64(lo), Float64(hi)), RoundNearest))
        q_ints[i] = vc
        h_q[i] = Float64(vc) / scale
    end
    return h_q, q_ints
end

"""
    quantize_taps(h::AbstractVector{Float64}, mode::QuantizationMode) -> Vector{Float64}

Quantize FIR coefficients to `Float64`, `Float32`, `Q1.23`, or `Q1.31` with explicit saturation
(zero two's-complement wrap-around) and round-half-to-even (`RoundNearest`).
"""
function quantize_taps(h::AbstractVector{Float64}, mode::QuantizationMode)::Vector{Float64}
    if mode == QUANT_FLOAT64
        return collect(h)
    elseif mode == QUANT_FLOAT32
        return Float64[Float64(Float32(x)) for x in h]
    elseif mode == QUANT_Q1_23
        scale = Float64(1 << 23)
        lo = -Float64(1 << 23)
        hi = Float64((1 << 23) - 1)
        return Float64[clamp(round(x * scale, RoundNearest), lo, hi) / scale for x in h]
    else # QUANT_Q1_31
        scale = Float64(Int64(1) << 31)
        lo = -Float64(Int64(1) << 31)
        hi = Float64((Int64(1) << 31) - 1)
        return Float64[clamp(round(x * scale, RoundNearest), lo, hi) / scale for x in h]
    end
end

"""
    compute_preringing_db(h::AbstractVector{Float64}) -> Float64

Compute **peak-ratio** pre-ringing level in dB relative to the main impulse peak:
`20 log10(max_{n < n_peak} |h[n]| / |h[n_peak]|)`. Returns `-140.0` dB when peak is at sample 1.
(Distinct from energy-ratio pre-ringing `compute_preringing_energy_db` /
`PlantValidation.TimeDomainAudit.pre_ringing_db`.)
"""
function compute_preringing_db(h::AbstractVector{Float64})::Float64
    peak_val = 0.0
    peak_idx = 1
    @inbounds for i in eachindex(h)
        a = abs(h[i])
        if a > peak_val
            peak_val = a
            peak_idx = i
        end
    end
    (peak_val <= 0.0 || peak_idx <= 1) && return -140.0
    pre_max = 0.0
    @inbounds for i in 1:(peak_idx - 1)
        a = abs(h[i])
        if a > pre_max
            pre_max = a
        end
    end
    pre_max <= 0.0 && return -140.0
    return 20.0 * log10(max(pre_max / peak_val, 1e-7))
end

"""
    compute_preringing_energy_db(h::AbstractVector{<:Real}) -> Float64

Compute **energy-ratio** pre-ringing level in dB relative to total impulse energy:
`10 log10(sum_{n < n_peak} h[n]^2 / sum_n h[n]^2)`. Returns `-140.0` dB when pre-peak energy is zero.
"""
function compute_preringing_energy_db(h::AbstractVector{<:Real})::Float64
    e_total = 0.0
    peak_val = 0.0
    peak_idx = 1
    @inbounds for i in eachindex(h)
        a = abs(Float64(h[i]))
        e_total += a * a
        if a > peak_val
            peak_val = a
            peak_idx = i
        end
    end
    (e_total <= 0.0 || peak_idx <= 1) && return -140.0
    e_pre = sum(i -> Float64(h[i])^2, 1:(peak_idx - 1); init=0.0)
    return e_pre > 0.0 ? 10.0 * log10(e_pre / e_total) : -140.0
end

"""
    compute_l1_acc_bits(input_total_bits::Int, l1_norm_int::BigInt) -> Int

Exact overflow-free accumulator bit-width bound matching `dsp-coeff-manifest.schema.json`:
`ceil(log2(2^(W_x - 1) * l1NormInt + 1)) + 1`.
"""
function compute_l1_acc_bits(input_total_bits::Int, l1_norm_int::BigInt)::Int
    input_total_bits >= 2 || throw(ArgumentError("input_total_bits must be >= 2"))
    l1_norm_int >= 0 || throw(ArgumentError("l1_norm_int must be non-negative"))
    max_abs_sum = (BigInt(1) << (input_total_bits - 1)) * l1_norm_int
    return max_abs_sum > 0 ? (ndigits(max_abs_sum; base=2) + 1) : 2
end

"""
    estimate_dsp_slices(family, w_in_eff, w_coeff, n_mult) -> Int

Hard multiplier slices for `n_mult` signed `w_in_eff x w_coeff` products on the family's native
multiplier: `XC7A50T` DSP48E1 is 25x18 (best of both port orientations); `LFE5U_25F`/`LFE5U_45F`
(MULT18X18D), `GW5A_25` (MULT18X18) and `CYCLONE_V` (18x18 mode) are 18x18.
"""
function estimate_dsp_slices(family::AbstractString, w_in_eff::Int, w_coeff::Int, n_mult::Int)::Int
    (w_in_eff >= 1 && w_coeff >= 1 && n_mult >= 0) || throw(ArgumentError("Invalid multiplier widths or count"))
    per_tap = if family == "XC7A50T"
        min(cld(w_in_eff, 25) * cld(w_coeff, 18), cld(w_in_eff, 18) * cld(w_coeff, 25))
    elseif family in ("LFE5U_25F", "LFE5U_45F", "GW5A_25", "CYCLONE_V")
        cld(w_in_eff, 18) * cld(w_coeff, 18)
    else
        throw(ArgumentError("No native multiplier model for silicon family '$family'"))
    end
    return per_tap * n_mult
end

end # module FixedPoint
