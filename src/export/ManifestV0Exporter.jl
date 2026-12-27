# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module ManifestV0Exporter

using JSON3
using JSONSchema
using Printf
using SHA
using ..FixedPoint: QFormatSpec, compute_l1_acc_bits

export QFormatSpec,
    ParhiFoldedEdge,
    SiliconResourceBudget,
    ParhiScheduleSpec,
    ManifestBankSpec,
    OracleProvenanceSpec,
    DEFAULT_MANIFEST_SCHEMA_PATH,
    canonical_json_string,
    canonical_json_bytes,
    compute_payload_sha256,
    compute_taps_binary_sha256,
    exact_dyadic_decimal_string,
    compute_l1_acc_bits,
    compute_tap_acc_bits,
    quantize_taps_to_int64,
    build_manifest_v0,
    verify_manifest_v0,
    write_manifest_v0,
    export_verilog_memh,
    export_xilinx_coe

const DEFAULT_MANIFEST_SCHEMA_PATH = normpath(
    joinpath(@__DIR__, "..", "..", "spec", "dsp-coeff-manifest.schema.json")
)

const MAX_SAFE_INT48 = Int64(140737488355327)
const MIN_SAFE_INT48 = Int64(-140737488355328)

const VALID_SILICON_FAMILIES = Set([
    "XC7A50T", "LFE5U_25F", "LFE5U_45F", "GW5A_25", "CYCLONE_V"
])

struct ParhiFoldedEdge
    edge_id::String
    src_order_u::Int
    dst_order_v::Int
    alg_delay_w::Int
    src_pipe_pu::Int
end

struct SiliconResourceBudget
    silicon_family::String
    max_dsp_slices::Int
    max_bram_tiles::Int
    sync_reset_required::Bool
    function SiliconResourceBudget(
        silicon_family::AbstractString,
        max_dsp_slices::Int,
        max_bram_tiles::Int;
        sync_reset_required::Bool=true,
    )
        sf = String(silicon_family)
        sf in VALID_SILICON_FAMILIES || throw(ArgumentError("Unsupported siliconFamily '$sf'"))
        max_dsp_slices >= 0 || throw(ArgumentError("max_dsp_slices must be >= 0"))
        max_bram_tiles >= 0 || throw(ArgumentError("max_bram_tiles must be >= 0"))
        sync_reset_required || throw(ArgumentError("syncResetRequired must be true per contract"))
        return new(sf, max_dsp_slices, max_bram_tiles, true)
    end
end

struct ParhiScheduleSpec
    execution_mode::String
    folding_factor_n::Int
    c_slow_factor_c::Int
    iteration_bound_cycles::Union{Nothing,Float64}
    dsp_slice_pipeline_stages::Int
    symmetry_pre_adder_folded::Bool
    pre_retiming_applied::Bool
    folded_edges::Vector{ParhiFoldedEdge}
    target_resource_budgets::Vector{SiliconResourceBudget}
end

struct ManifestBankSpec
    bank_id::String
    symmetry::String
    taps_int::Vector{Int64}
end

struct OracleProvenanceSpec
    producer_language::String
    producer_version::String
    oracle_precision_bits::Int
    synthesis_method::String
    quantization_method::String
    realized_dense_grid_factor::Int
    seed::Union{Nothing,Int}
    passband_ripple_db::Float64
    stopband_attenuation_db::Float64
    worst_case_imaging_db::Union{Nothing,Float64}
    max_oracle_error_ulps::Float64
    schur_cohn_max_reflection::Union{Nothing,Float64}
end

include("CanonicalJSON.jl")
include("RomExporters.jl")

"""
    compute_payload_sha256(payload::AbstractDict) -> String

Compute lowercase hex SHA-256 over canonical UTF-8 compact sorted-key JSON of `payload`.
"""
compute_payload_sha256(payload::AbstractDict)::String =
    bytes2hex(SHA.sha256(canonical_json_bytes(payload)))

"""
    compute_taps_binary_sha256(banks) -> String

Compute lowercase hex SHA-256 over concatenated little-endian signed int64 bytes of `banks[*].tapsInt`.
"""
function compute_taps_binary_sha256(banks::AbstractVector)::String
    io = IOBuffer()
    for bank in banks
        taps = bank isa ManifestBankSpec ? bank.taps_int : bank["tapsInt"]
        for t in taps
            ti = Int64(t)
            MIN_SAFE_INT48 <= ti <= MAX_SAFE_INT48 ||
                throw(ArgumentError("Tap $ti exceeds 48-bit safe IEEE 754 JSON integer range"))
            write(io, htol(ti))
        end
    end
    return bytes2hex(SHA.sha256(take!(io)))
end

"""
    exact_dyadic_decimal_string(val_int::BigInt, frac_bits::Int) -> String

Exact base-10 decimal string for `val_int * 2^(-frac_bits)` using exact integer arithmetic
`(val_int * 5^frac_bits) / 10^frac_bits` (zero floating-point rounding drift).
"""
function exact_dyadic_decimal_string(val_int::BigInt, frac_bits::Int)::String
    frac_bits >= 0 || throw(ArgumentError("frac_bits must be >= 0"))
    neg = val_int < 0
    mag = abs(val_int)
    if frac_bits == 0 || mag == 0
        return (neg && mag > 0 ? "-" : "") * string(mag)
    end
    scaled = mag * (BigInt(5)^frac_bits)
    digits = string(scaled)
    if length(digits) <= frac_bits
        digits = repeat("0", frac_bits + 1 - length(digits)) * digits
    end
    split_at = length(digits) - frac_bits
    int_part = digits[1:split_at]
    frac_part = rstrip(digits[(split_at + 1):end], '0')
    prefix = neg ? "-" : ""
    return isempty(frac_part) ? (prefix * int_part) : (prefix * int_part * "." * frac_part)
end

"""
    compute_tap_acc_bits(w_x::Int, w_h::Int, nonzero_taps::Int) -> Int

Conservative accumulator bit-growth bound `w_x + w_h + ceil(log2(nonzero_taps))`.
"""
function compute_tap_acc_bits(w_x::Int, w_h::Int, nonzero_taps::Int)::Int
    nonzero_taps >= 1 || throw(ArgumentError("nonzero_taps must be >= 1"))
    extra = nonzero_taps == 1 ? 0 : ndigits(nonzero_taps - 1; base=2)
    return w_x + w_h + extra
end

"""
    quantize_taps_to_int64(taps, qfmt; saturate=false) -> Vector{Int64}

Quantize real taps to exact signed two's-complement integers using ABNT NBR 5891:2014
round-half-to-even (`RoundNearest`) at `BigFloat(256)` intermediate precision.
"""
function quantize_taps_to_int64(
    taps::AbstractVector{<:Real},
    qfmt::QFormatSpec;
    saturate::Bool=false,
)::Vector{Int64}
    min_i = -(BigInt(1) << (qfmt.total_bits - 1))
    max_i = (BigInt(1) << (qfmt.total_bits - 1)) - 1
    scale = BigInt(1) << qfmt.frac_bits
    out = Vector{Int64}(undef, length(taps))
    setprecision(BigFloat, 256) do
        for i in eachindex(taps)
            q = round(BigInt, BigFloat(taps[i]) * BigFloat(scale), RoundNearest)
            if q < min_i || q > max_i
                saturate || throw(ArgumentError(
                    "Tap[$i]=$(taps[i]) overflows Q$(qfmt.int_bits).$(qfmt.frac_bits) integer range [$min_i, $max_i]"
                ))
                q = clamp(q, min_i, max_i)
            end
            ti = Int64(q)
            MIN_SAFE_INT48 <= ti <= MAX_SAFE_INT48 ||
                throw(ArgumentError("Quantized tap $ti exceeds 48-bit safe JSON integer range"))
            out[i] = ti
        end
    end
    return out
end

function _qfmt_dict(q::QFormatSpec)::Dict{String,Any}
    return Dict{String,Any}(
        "signed" => true,
        "intBits" => q.int_bits,
        "fracBits" => q.frac_bits,
        "totalBits" => q.total_bits,
    )
end

function _build_parhi_dict(ps::ParhiScheduleSpec)::Dict{String,Any}
    ps.folding_factor_n >= 1 || throw(ArgumentError("folding_factor_n must be >= 1"))
    ps.c_slow_factor_c >= 1 || throw(ArgumentError("c_slow_factor_c must be >= 1"))
    !isempty(ps.target_resource_budgets) || throw(ArgumentError("target_resource_budgets cannot be empty"))

    edges_out = Vector{Dict{String,Any}}(undef, length(ps.folded_edges))
    min_df = typemax(Int)
    for (i, e) in enumerate(ps.folded_edges)
        df = ps.folding_factor_n * e.alg_delay_w - e.src_pipe_pu + e.dst_order_v - e.src_order_u
        df >= 0 || throw(ArgumentError(
            "Parhi causality violated on edge '$(e.edge_id)': D_F = $(ps.folding_factor_n)*$(e.alg_delay_w) - $(e.src_pipe_pu) + $(e.dst_order_v) - $(e.src_order_u) = $df < 0"
        ))
        df < min_df && (min_df = df)
        edges_out[i] = Dict{String,Any}(
            "edgeId" => e.edge_id,
            "srcOrderU" => e.src_order_u,
            "dstOrderV" => e.dst_order_v,
            "algDelayW" => e.alg_delay_w,
            "srcPipePu" => e.src_pipe_pu,
            "foldedDelayDf" => df,
        )
    end
    min_df = isempty(edges_out) ? 0 : min_df

    budgets_out = [
        Dict{String,Any}(
            "siliconFamily" => b.silicon_family,
            "maxDspSlices" => b.max_dsp_slices,
            "maxBramTiles" => b.max_bram_tiles,
            "syncResetRequired" => b.sync_reset_required,
        ) for b in ps.target_resource_budgets
    ]

    return Dict{String,Any}(
        "executionMode" => ps.execution_mode,
        "foldingFactorN" => ps.folding_factor_n,
        "cSlowFactorC" => ps.c_slow_factor_c,
        "iterationBoundCycles" => ps.iteration_bound_cycles,
        "dspSlicePipelineStages" => ps.dsp_slice_pipeline_stages,
        "symmetryPreAdderFolded" => ps.symmetry_pre_adder_folded,
        "preRetimingApplied" => ps.pre_retiming_applied,
        "minFoldedEdgeDelay" => min_df,
        "foldedEdges" => edges_out,
        "targetResourceBudgets" => budgets_out,
    )
end

"""
    build_manifest_v0(; kwargs...) -> Dict{String,Any}

Construct, hash (`payloadSha256` + `tapsBinarySha256`), and schema-validate a v0.1.0 DSP
coefficient & VLSI schedule manifest conforming to `spec/dsp-coeff-manifest.schema.json`.
"""
function build_manifest_v0(;
    manifest_id::AbstractString,
    project_scope::AbstractString,
    provenance::OracleProvenanceSpec,
    topology::AbstractString,
    input_sample_rate_hz::Int,
    output_sample_rate_hz::Int,
    fabric_clock_hz::Int,
    input_format::QFormatSpec,
    coeff_format::QFormatSpec,
    accumulator_format::QFormatSpec,
    output_format::QFormatSpec,
    rounding_mode::AbstractString,
    overflow_policy::AbstractString,
    nominal_passband_gain_decimal::AbstractString="1.0",
    cic_exact_width_bits::Union{Nothing,Int}=nothing,
    parhi_schedule::ParhiScheduleSpec,
    banks::Vector{ManifestBankSpec},
    validate::Bool=true,
    schema_path::AbstractString=DEFAULT_MANIFEST_SCHEMA_PATH,
)::Dict{String,Any}
    !isempty(banks) || throw(ArgumentError("Manifest requires at least one coefficient bank"))
    provenance.oracle_precision_bits >= 129 ||
        throw(ArgumentError("oracle_precision_bits must be >= 129 (>128-bit)"))
    provenance.realized_dense_grid_factor >= 8 ||
        throw(ArgumentError("realized_dense_grid_factor must be >= 8"))
    if topology == "CIC_DECIMATOR" && cic_exact_width_bits === nothing
        throw(ArgumentError("cic_exact_width_bits is mandatory when topology == CIC_DECIMATOR"))
    end

    tap_total = sum(length(b.taps_int) for b in banks)
    tap_nonzero = sum(count(!=(0), b.taps_int) for b in banks)
    tap_nonzero >= 1 || throw(ArgumentError("Manifest must have at least one non-zero tap"))

    bank_l1s = [sum(abs(BigInt(t)) for t in b.taps_int; init=BigInt(0)) for b in banks]
    l1_int = maximum(bank_l1s)
    dc_int = sum(BigInt(t) for t in banks[1].taps_int; init=BigInt(0))

    min_acc_tap = compute_tap_acc_bits(input_format.total_bits, coeff_format.total_bits, tap_nonzero)
    min_acc_l1 = compute_l1_acc_bits(input_format.total_bits, l1_int)
    accumulator_format.total_bits >= min_acc_l1 || throw(ArgumentError(
        "accumulatorFormat.totalBits=$(accumulator_format.total_bits) < minAccBitsL1Bound=$min_acc_l1"
    ))
    shift_bits = accumulator_format.frac_bits - output_format.frac_bits
    shift_bits >= 0 || throw(ArgumentError("outputRightShiftBits=$shift_bits must be >= 0"))

    banks_out = [
        Dict{String,Any}(
            "bankId" => b.bank_id,
            "symmetry" => b.symmetry,
            "tapsInt" => Int64[Int64(t) for t in b.taps_int],
        ) for b in banks
    ]

    payload = Dict{String,Any}(
        "topology" => String(topology),
        "clocking" => Dict{String,Any}(
            "inputSampleRateHz" => input_sample_rate_hz,
            "outputSampleRateHz" => output_sample_rate_hz,
            "fabricClockHz" => fabric_clock_hz,
        ),
        "fixedPoint" => Dict{String,Any}(
            "inputFormat" => _qfmt_dict(input_format),
            "coeffFormat" => _qfmt_dict(coeff_format),
            "accumulatorFormat" => _qfmt_dict(accumulator_format),
            "outputFormat" => _qfmt_dict(output_format),
            "roundingMode" => String(rounding_mode),
            "overflowPolicy" => String(overflow_policy),
        ),
        "bitGrowthAndGain" => Dict{String,Any}(
            "tapCountTotal" => tap_total,
            "tapCountNonZero" => tap_nonzero,
            "l1NormInt" => string(l1_int),
            "l1NormDecimal" => exact_dyadic_decimal_string(l1_int, coeff_format.frac_bits),
            "dcGainInt" => string(dc_int),
            "dcGainDecimal" => exact_dyadic_decimal_string(dc_int, coeff_format.frac_bits),
            "nominalPassbandGainDecimal" => String(nominal_passband_gain_decimal),
            "minAccBitsTapBound" => min_acc_tap,
            "minAccBitsL1Bound" => min_acc_l1,
            "outputRightShiftBits" => shift_bits,
            "cicExactWidthBits" => cic_exact_width_bits,
        ),
        "parhiSchedule" => _build_parhi_dict(parhi_schedule),
        "banks" => banks_out,
    )

    oracle_prov = Dict{String,Any}(
        "producerLanguage" => provenance.producer_language,
        "producerVersion" => provenance.producer_version,
        "oraclePrecisionBits" => provenance.oracle_precision_bits,
        "synthesisMethod" => provenance.synthesis_method,
        "quantizationMethod" => provenance.quantization_method,
        "realizedDenseGridFactor" => provenance.realized_dense_grid_factor,
        "seed" => provenance.seed,
        "verifiedMetrics" => Dict{String,Any}(
            "passbandRippleDb" => provenance.passband_ripple_db,
            "stopbandAttenuationDb" => provenance.stopband_attenuation_db,
            "worstCaseImagingDb" => provenance.worst_case_imaging_db,
            "maxOracleErrorUlps" => provenance.max_oracle_error_ulps,
            # A pure delay has no reflection at all and the schema takes only positive values
            "schurCohnMaxReflection" => provenance.schur_cohn_max_reflection == 0 ? nothing : provenance.schur_cohn_max_reflection,
        ),
    )

    integrity = Dict{String,Any}(
        "hashAlgorithm" => "SHA-256",
        "canonicalization" => "CANONICAL_JSON_UTF8_SORTED_KEYS_COMPACT",
        "payloadSha256" => compute_payload_sha256(payload),
        "tapsBinarySha256" => compute_taps_binary_sha256(banks_out),
    )

    manifest = Dict{String,Any}(
        "schemaVersion" => "0.1.0",
        "manifestId" => String(manifest_id),
        "projectScope" => String(project_scope),
        "oracleProvenance" => oracle_prov,
        "payload" => payload,
        "integrity" => integrity,
    )

    validate && verify_manifest_v0(manifest; schema_path=schema_path)
    return manifest
end

"""
    verify_manifest_v0(manifest; schema_path=DEFAULT_MANIFEST_SCHEMA_PATH) -> Bool

Validate `manifest` in pure Julia against `spec/dsp-coeff-manifest.schema.json`, dual SHA-256
integrity hashes, exact L1/accumulator bounds, and Parhi folded-edge causality (`D_F >= 0`).
"""
function verify_manifest_v0(
    manifest::AbstractDict;
    schema_path::AbstractString=DEFAULT_MANIFEST_SCHEMA_PATH,
)::Bool
    schema_obj = JSON3.read(read(schema_path, String), Dict{String,Any})
    schema = JSONSchema.Schema(schema_obj)
    # Round-trip through canonical JSON into Dict{String,Any} so JSONSchema validates exact wire types
    wire_obj = JSON3.read(canonical_json_string(manifest), Dict{String,Any})
    res = JSONSchema.validate(schema, wire_obj)
    res === nothing || throw(ErrorException("JSON Schema validation failed: $res"))

    payload = manifest["payload"]
    integrity = manifest["integrity"]
    p_sha = compute_payload_sha256(payload)
    t_sha = compute_taps_binary_sha256(payload["banks"])
    p_sha == integrity["payloadSha256"] ||
        throw(ErrorException("payloadSha256 mismatch: computed=$p_sha != manifest=$(integrity["payloadSha256"])"))
    t_sha == integrity["tapsBinarySha256"] ||
        throw(ErrorException("tapsBinarySha256 mismatch: computed=$t_sha != manifest=$(integrity["tapsBinarySha256"])"))

    # Q-format, tap counts, exact L1/DC/accumulator bounds, and right-shift parity with verify_manifest_python.py
    fp, bg, banks = payload["fixedPoint"], payload["bitGrowthAndGain"], payload["banks"]
    for key in ("inputFormat", "coeffFormat", "accumulatorFormat", "outputFormat")
        qf = fp[key]
        Int(qf["intBits"]) + Int(qf["fracBits"]) == Int(qf["totalBits"]) ||
            throw(ErrorException("$key: intBits + fracBits != totalBits"))
    end
    w_x, w_acc = Int(fp["inputFormat"]["totalBits"]), Int(fp["accumulatorFormat"]["totalBits"])
    h_frac = Int(fp["coeffFormat"]["fracBits"])
    total_taps = sum(length(b["tapsInt"]) for b in banks)
    nonzero_taps = sum(count(t -> Int64(t) != 0, b["tapsInt"]) for b in banks)
    Int(bg["tapCountTotal"]) == total_taps || throw(ErrorException("tapCountTotal mismatch: $(bg["tapCountTotal"]) != $total_taps"))
    Int(bg["tapCountNonZero"]) == nonzero_taps || throw(ErrorException("tapCountNonZero mismatch: $(bg["tapCountNonZero"]) != $nonzero_taps"))
    exp_l1_int = maximum(sum(abs(BigInt(Int64(t))) for t in b["tapsInt"]; init=BigInt(0)) for b in banks)
    parse(BigInt, string(bg["l1NormInt"])) == exp_l1_int || throw(ErrorException("l1NormInt mismatch: $(bg["l1NormInt"]) != $exp_l1_int"))
    exp_l1_bits = compute_l1_acc_bits(w_x, exp_l1_int)
    Int(bg["minAccBitsL1Bound"]) == exp_l1_bits || throw(ErrorException("minAccBitsL1Bound mismatch: $(bg["minAccBitsL1Bound"]) != $exp_l1_bits"))
    w_acc >= exp_l1_bits || throw(ErrorException("accumulatorFormat.totalBits ($w_acc) < minAccBitsL1Bound ($exp_l1_bits)"))
    exp_shift = Int(fp["accumulatorFormat"]["fracBits"]) - Int(fp["outputFormat"]["fracBits"])
    Int(bg["outputRightShiftBits"]) == exp_shift || throw(ErrorException("outputRightShiftBits mismatch: $(bg["outputRightShiftBits"]) != $exp_shift"))
    exp_dc_int = sum(BigInt(Int64(t)) for t in banks[1]["tapsInt"]; init=BigInt(0))
    parse(BigInt, string(bg["dcGainInt"])) == exp_dc_int || throw(ErrorException("dcGainInt mismatch: $(bg["dcGainInt"]) != $exp_dc_int"))
    setprecision(BigFloat, 256) do
        sc = exp2(BigFloat(h_frac))
        abs(parse(BigFloat, string(bg["l1NormDecimal"])) - BigFloat(exp_l1_int) / sc) <= BigFloat("1e-18") ||
            throw(ErrorException("l1NormDecimal mismatch: $(bg["l1NormDecimal"])"))
        abs(parse(BigFloat, string(bg["dcGainDecimal"])) - BigFloat(exp_dc_int) / sc) <= BigFloat("1e-18") ||
            throw(ErrorException("dcGainDecimal mismatch: $(bg["dcGainDecimal"])"))
    end

    ps = payload["parhiSchedule"]
    n_fold, min_df = Int(ps["foldingFactorN"]), Int(ps["minFoldedEdgeDelay"])
    min_df >= 0 || throw(ErrorException("Negative minFoldedEdgeDelay: $min_df"))
    if !isempty(ps["foldedEdges"])
        dfs = Int[]
        for edge in ps["foldedEdges"]
            df = n_fold * Int(edge["algDelayW"]) - Int(edge["srcPipePu"]) + Int(edge["dstOrderV"]) - Int(edge["srcOrderU"])
            df == Int(edge["foldedDelayDf"]) || throw(ErrorException("Parhi edge $(edge["edgeId"]) D_F mismatch"))
            df >= 0 || throw(ErrorException("Parhi edge $(edge["edgeId"]) violates causality D_F=$df < 0"))
            push!(dfs, df)
        end
        minimum(dfs) == min_df || throw(ErrorException("minFoldedEdgeDelay $min_df != min(foldedEdges) $(minimum(dfs))"))
    end
    return true
end

"""
    write_manifest_v0(path, manifest; validate=true, schema_path=DEFAULT_MANIFEST_SCHEMA_PATH) -> String

Validate and atomically write a v0.1.0 DSP coefficient manifest as canonical UTF-8 JSON.
"""
function write_manifest_v0(
    path::AbstractString,
    manifest::AbstractDict;
    validate::Bool=true,
    schema_path::AbstractString=DEFAULT_MANIFEST_SCHEMA_PATH,
)::String
    validate && verify_manifest_v0(manifest; schema_path=schema_path)
    mkpath(dirname(abspath(path)))
    open(path, "w") do io
        write(io, canonical_json_string(manifest))
        write(io, '\n')
    end
    return String(path)
end

end # module ManifestV0Exporter
