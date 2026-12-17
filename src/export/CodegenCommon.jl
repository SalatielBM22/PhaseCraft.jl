# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module CodegenCommon

using ..ManifestV0Exporter: DEFAULT_MANIFEST_SCHEMA_PATH, verify_manifest_v0

export VALID_CODEGEN_SPDX,
    CodegenBankIR,
    CodegenManifestIR,
    validate_spdx_license,
    sanitize_snake_ident,
    sanitize_pascal_ident,
    extract_codegen_ir,
    round_convergent_shift,
    saturate_output,
    eval_fixed_point_fir_reference

const VALID_CODEGEN_SPDX = (
    "MPL-2.0",
    "CERN-OHL-W-2.0",
    "GPL-3.0-or-later",
    "Apache-2.0",
)

const RESERVED_IDENTIFIERS = Set{String}([
    # Rust keywords (2024 edition)
    "as", "async", "await", "break", "const", "continue", "crate", "dyn", "else", "enum",
    "extern", "false", "fn", "for", "gen", "if", "impl", "in", "let", "loop", "match",
    "mod", "move", "mut", "pub", "ref", "return", "self", "Self", "static", "struct",
    "super", "trait", "true", "type", "unsafe", "use", "where", "while", "abstract",
    "become", "box", "do", "final", "macro", "override", "priv", "try", "typeof",
    "unsized", "virtual", "yield",
    # SystemVerilog keywords
    "always", "always_comb", "always_ff", "always_latch", "and", "assign", "begin",
    "bit", "byte", "case", "casex", "casez", "chandle", "class", "clocking", "const",
    "default", "disable", "edge", "end", "endcase", "endclass", "endfunction",
    "endmodule", "endpackage", "endtask", "event", "export", "extends", "function",
    "generate", "genvar", "import", "initial", "inout", "input", "int", "integer",
    "interface", "local", "localparam", "logic", "longint", "module", "negedge",
    "nettype", "new", "null", "or", "output", "package", "packed", "parameter",
    "posedge", "priority", "program", "property", "pure", "rand", "real", "reg",
    "repeat", "sequence", "shortint", "signed", "string", "task", "this", "time",
    "typedef", "union", "unique", "unsigned", "var", "void", "wire", "xor",
    # Python keywords
    "False", "None", "True", "and", "assert", "class", "def", "del", "elif", "except",
    "finally", "from", "global", "is", "lambda", "nonlocal", "not", "pass", "raise",
    "with",
])

struct CodegenBankIR
    index::Int
    bank_id::String
    symmetry::String
    taps_int::Vector{Int64}
end

struct CodegenManifestIR
    manifest_id::String
    project_scope::String
    topology::String
    fs_in::Int
    fs_out::Int
    f_clk::Int
    w_in::Int
    in_int_bits::Int
    in_frac_bits::Int
    w_coeff::Int
    coeff_int_bits::Int
    coeff_frac_bits::Int
    w_acc::Int
    acc_int_bits::Int
    acc_frac_bits::Int
    min_acc_bits_l1::Int
    w_out::Int
    out_int_bits::Int
    out_frac_bits::Int
    right_shift::Int
    rounding_mode::String
    overflow_policy::String
    out_max_pos::Int64
    out_min_neg::Int64
    l1_norm_int::String
    dc_gain_int::String
    payload_sha256::String
    taps_binary_sha256::String
    parhi_schedule::Dict{String,Any}
    banks::Vector{CodegenBankIR}
end

"""
    validate_spdx_license(spdx::AbstractString) -> String

Validate that `spdx` belongs to the explicitly sanctioned license allowlist:
`("MPL-2.0", "CERN-OHL-W-2.0", "GPL-3.0-or-later", "Apache-2.0")`.
"""
function validate_spdx_license(spdx::AbstractString)::String
    s = String(spdx)
    s in VALID_CODEGEN_SPDX || throw(ArgumentError(
        "Unsupported spdx_license '$s'; allowed: $(join(VALID_CODEGEN_SPDX, ", "))"
    ))
    return s
end

"""
    sanitize_snake_ident(raw; prefix="fir_") -> String

Deterministically map `raw` to a safe snake_case identifier across Rust, SystemVerilog, and Python,
avoiding leading digits and reserved language keywords.
"""
function sanitize_snake_ident(raw::AbstractString; prefix::String="fir_")::String
    s = lowercase(String(raw))
    s = replace(s, r"[^a-z0-9]+" => "_")
    s = strip(s, '_')
    if isempty(s) || isdigit(first(s))
        s = prefix * s
    end
    if s in RESERVED_IDENTIFIERS
        s = s * "_id"
    end
    return String(s)
end

"""
    sanitize_pascal_ident(raw; prefix="Fir") -> String

Deterministically map `raw` to a safe PascalCase identifier across Rust and Python/Amaranth,
avoiding leading digits and reserved keywords.
"""
function sanitize_pascal_ident(raw::AbstractString; prefix::String="Fir")::String
    parts = split(String(raw), r"[^A-Za-z0-9]+"; keepempty=false)
    chunks = String[]
    for p in parts
        # Preserve existing CamelCase (e.g. "CicCompFir"); normalize ALL_CAPS / snake_case
        if any(islowercase, p) && any(isuppercase, p)
            push!(chunks, uppercase(p[1:1]) * p[2:end])
        else
            push!(chunks, uppercase(p[1:1]) * lowercase(p[2:end]))
        end
    end
    joined = join(chunks)
    if isempty(joined) || isdigit(first(joined))
        joined = prefix * joined
    end
    if joined in RESERVED_IDENTIFIERS || lowercase(joined) in RESERVED_IDENTIFIERS
        joined = joined * "Filter"
    end
    return String(joined)
end

function _compute_output_bounds(w_out::Int, overflow_policy::String)::Tuple{Int64,Int64}
    2 <= w_out <= 54 || throw(ArgumentError("Unsupported output totalBits=$w_out"))
    max_pos = (Int64(1) << (w_out - 1)) - Int64(1)
    if overflow_policy == "SYMMETRIC_SATURATE"
        return max_pos, -max_pos
    elseif overflow_policy == "TWOS_COMPLEMENT_SATURATE" || overflow_policy == "EXACT_CIC_MODULO_WRAP"
        return max_pos, -(Int64(1) << (w_out - 1))
    else
        throw(ArgumentError("Unsupported overflowPolicy '$overflow_policy'"))
    end
end

"""
    extract_codegen_ir(manifest; schema_path=DEFAULT_MANIFEST_SCHEMA_PATH, require_fir_policy=false) -> CodegenManifestIR

Fail-closed extractor: executes `verify_manifest_v0(manifest; schema_path=schema_path)` before
extracting typed arithmetic widths, rounding/saturation bounds, and verified integer banks.
When `require_fir_policy=true`, rejects `EXACT_CIC_MODULO_WRAP`, `TPDF_DITHER_2LSB`, and
`NONE_EXACT_WIDTH` with `right_shift > 0`.
"""
function extract_codegen_ir(
    manifest::AbstractDict;
    schema_path::AbstractString=DEFAULT_MANIFEST_SCHEMA_PATH,
    require_fir_policy::Bool=false,
)::CodegenManifestIR
    verify_manifest_v0(manifest; schema_path=schema_path)

    payload = manifest["payload"]
    clk = payload["clocking"]
    fp = payload["fixedPoint"]
    bg = payload["bitGrowthAndGain"]
    in_f = fp["inputFormat"]
    cf = fp["coeffFormat"]
    af = fp["accumulatorFormat"]
    of = fp["outputFormat"]

    rounding_mode = String(fp["roundingMode"])
    overflow_policy = String(fp["overflowPolicy"])
    right_shift = Int(bg["outputRightShiftBits"])
    w_out = Int(of["totalBits"])

    if require_fir_policy
        overflow_policy == "EXACT_CIC_MODULO_WRAP" && throw(ArgumentError(
            "EXACT_CIC_MODULO_WRAP is forbidden in FIR code generators (only permitted in exact-width CIC_DECIMATOR stages)"
        ))
        if rounding_mode == "NONE_EXACT_WIDTH" && right_shift != 0
            throw(ArgumentError("roundingMode=NONE_EXACT_WIDTH requires outputRightShiftBits == 0, got $right_shift"))
        elseif rounding_mode == "TPDF_DITHER_2LSB"
            throw(ArgumentError(
                "roundingMode=TPDF_DITHER_2LSB requires an embedded PRNG; use export_*_coeffs or CONVERGENT_HALF_TO_EVEN for deterministic FIR codegen"
            ))
        elseif rounding_mode != "CONVERGENT_HALF_TO_EVEN" && rounding_mode != "NONE_EXACT_WIDTH"
            throw(ArgumentError("Unsupported roundingMode '$rounding_mode'"))
        end
    end

    out_max_pos, out_min_neg = _compute_output_bounds(w_out, overflow_policy)
    banks = CodegenBankIR[
        CodegenBankIR(
            idx,
            String(b["bankId"]),
            String(b["symmetry"]),
            Int64[Int64(t) for t in b["tapsInt"]],
        ) for (idx, b) in enumerate(payload["banks"])
    ]
    # Generators fold x[k] +/- x[N-1-k] pre-adders on declared symmetry, so the claim must hold exactly
    for b in banks
        sgn = b.symmetry == "ODD_ANTISYMMETRIC" ? -1 : 1
        if b.symmetry != "NONE" && b.taps_int != sgn .* reverse(b.taps_int)
            throw(ArgumentError("Bank '$(b.bank_id)' declares $(b.symmetry) but its tapsInt are not $(b.symmetry)"))
        end
    end

    ps_dict = Dict{String,Any}(String(k) => v for (k, v) in payload["parhiSchedule"])

    return CodegenManifestIR(
        String(manifest["manifestId"]),
        String(manifest["projectScope"]),
        String(payload["topology"]),
        Int(clk["inputSampleRateHz"]),
        Int(clk["outputSampleRateHz"]),
        Int(clk["fabricClockHz"]),
        Int(in_f["totalBits"]),
        Int(in_f["intBits"]),
        Int(in_f["fracBits"]),
        Int(cf["totalBits"]),
        Int(cf["intBits"]),
        Int(cf["fracBits"]),
        Int(af["totalBits"]),
        Int(af["intBits"]),
        Int(af["fracBits"]),
        Int(bg["minAccBitsL1Bound"]),
        w_out,
        Int(of["intBits"]),
        Int(of["fracBits"]),
        right_shift,
        rounding_mode,
        overflow_policy,
        out_max_pos,
        out_min_neg,
        String(bg["l1NormInt"]),
        String(bg["dcGainInt"]),
        String(manifest["integrity"]["payloadSha256"]),
        String(manifest["integrity"]["tapsBinarySha256"]),
        ps_dict,
        banks,
    )
end

"""
    round_convergent_shift(acc::Int128, shift_k::Int) -> Int128

Exact two's-complement convergent rounding (round-half-to-even) for right shift `K >= 0`,
matching Rust (`>>`), SystemVerilog (`>>>`), and Amaranth (`>>`) to 0 LSB across `K == 0`,
`K == 1`, and `K >= 2` for both positive and negative accumulators.
"""
function round_convergent_shift(acc::Int128, shift_k::Int)::Int128
    shift_k >= 0 || throw(ArgumentError("shift_k must be >= 0"))
    shift_k == 0 && return acc
    shifted = acc >> shift_k
    guard = shifted & Int128(1)
    round_bit = (acc >> (shift_k - 1)) & Int128(1)
    sticky = if shift_k == 1
        Int128(0)
    else
        mask = (Int128(1) << (shift_k - 1)) - Int128(1)
        (acc & mask) != Int128(0) ? Int128(1) : Int128(0)
    end
    round_up = round_bit & (sticky | guard)
    return shifted + round_up
end

"""
    saturate_output(val::Int128, ir::CodegenManifestIR) -> Int64

Apply explicit `SYMMETRIC_SATURATE` (`[-(2^(W-1)-1), +(2^(W-1)-1)]`) or
`TWOS_COMPLEMENT_SATURATE` (`[-2^(W-1), +(2^(W-1)-1)]`) saturation.
"""
function saturate_output(val::Int128, ir::CodegenManifestIR)::Int64
    hi = Int128(ir.out_max_pos)
    lo = Int128(ir.out_min_neg)
    val > hi && return ir.out_max_pos
    val < lo && return ir.out_min_neg
    return Int64(val)
end

"""
    eval_fixed_point_fir_reference(x_ints, taps_int, ir) -> Vector{Int64}

Exact `Int128` golden reference for direct-form fixed-point FIR filtering with convergent
round-half-to-even (`K = ir.right_shift`) and explicit saturation (`ir.overflow_policy`).
Used as the `0 LSB` oracle across Rust, SystemVerilog, and Amaranth verification suites.
"""
function eval_fixed_point_fir_reference(
    x_ints::AbstractVector{<:Integer},
    taps_int::AbstractVector{<:Integer},
    ir::CodegenManifestIR,
)::Vector{Int64}
    ir.overflow_policy == "EXACT_CIC_MODULO_WRAP" &&
        throw(ArgumentError("EXACT_CIC_MODULO_WRAP is forbidden in FIR reference evaluator"))
    n_x = length(x_ints)
    n_h = length(taps_int)
    delay = zeros(Int128, n_h)
    y = Vector{Int64}(undef, n_x)
    @inbounds for n in 1:n_x
        for k in n_h:-1:2
            delay[k] = delay[k - 1]
        end
        delay[1] = Int128(x_ints[n])
        acc = Int128(0)
        for k in 1:n_h
            acc += delay[k] * Int128(taps_int[k])
        end
        rounded = round_convergent_shift(acc, ir.right_shift)
        y[n] = saturate_output(rounded, ir)
    end
    return y
end

end # module CodegenCommon
