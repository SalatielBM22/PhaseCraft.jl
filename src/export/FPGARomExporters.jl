# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Auxiliary FPGA ROM Exporters (.mem for Verilog $readmemh and .coe for Xilinx Vivado)
# Strictly derived from verified integer taps in spec/dsp-coeff-manifest.schema.json (zero re-quantization).

function _collect_manifest_rom_words(
    manifest::AbstractDict;
    bank_index::Union{Nothing,Int}=nothing,
    validate::Bool=true,
    schema_path::AbstractString=DEFAULT_MANIFEST_SCHEMA_PATH,
)::Tuple{Vector{String}, Int, Int, String}
    validate && verify_manifest_v0(manifest; schema_path=schema_path)
    payload = manifest["payload"]
    cf = payload["fixedPoint"]["coeffFormat"]
    total_bits = Int(cf["totalBits"])
    hex_digits = cld(total_bits, 4)
    min_signed = -(BigInt(1) << (total_bits - 1))
    max_signed = (BigInt(1) << (total_bits - 1)) - BigInt(1)
    modulus = BigInt(1) << total_bits

    banks = payload["banks"]
    selected_banks = if bank_index === nothing
        banks
    else
        1 <= bank_index <= length(banks) || throw(BoundsError(banks, bank_index))
        [banks[bank_index]]
    end

    words = String[]
    for b in selected_banks
        for raw_t in b["tapsInt"]
            v = BigInt(Int64(raw_t))
            min_signed <= v <= max_signed || throw(ArgumentError(
                "Tap $v outside signed $(total_bits)-bit two's-complement range [$min_signed, $max_signed]"
            ))
            u = v < 0 ? (modulus + v) : v
            push!(words, uppercase(string(u; base=16, pad=hex_digits)))
        end
    end
    scope_desc = bank_index === nothing ? "all $(length(banks)) bank(s)" : "bank $(selected_banks[1]["bankId"])"
    return words, total_bits, hex_digits, scope_desc
end

"""
    export_verilog_memh(manifest, path; bank_index=nothing, validate=true, schema_path=DEFAULT_MANIFEST_SCHEMA_PATH) -> String

Export a verified DSP coefficient manifest (`spec/dsp-coeff-manifest.schema.json`) to a
Verilog/SystemVerilog `\$readmemh` `.mem` file containing exact two's-complement hexadecimal
words of width `coeffFormat.totalBits` (derived strictly from `banks[*].tapsInt`, zero re-quantization).
"""
function export_verilog_memh(
    manifest::AbstractDict,
    path::AbstractString;
    bank_index::Union{Nothing,Int}=nothing,
    validate::Bool=true,
    schema_path::AbstractString=DEFAULT_MANIFEST_SCHEMA_PATH,
)::String
    words, total_bits, _, scope_desc = _collect_manifest_rom_words(
        manifest; bank_index=bank_index, validate=validate, schema_path=schema_path
    )
    cf = manifest["payload"]["fixedPoint"]["coeffFormat"]
    mkpath(dirname(abspath(path)))
    open(path, "w") do io
        println(io, "// PhaseCraft Verilog \$readmemh ROM (derived strictly from verified manifest)")
        println(io, "// manifestId: ", manifest["manifestId"], " | scope: ", manifest["projectScope"], " | ", scope_desc)
        println(io, "// coeffFormat: Q", cf["intBits"], ".", cf["fracBits"], " (", total_bits, "-bit signed two's complement)")
        println(io, "// tapsBinarySha256: ", manifest["integrity"]["tapsBinarySha256"])
        for w in words
            println(io, w)
        end
    end
    return String(path)
end

"""
    export_xilinx_coe(manifest, path; bank_index=nothing, validate=true, schema_path=DEFAULT_MANIFEST_SCHEMA_PATH) -> String

Export a verified DSP coefficient manifest (`spec/dsp-coeff-manifest.schema.json`) to an
AMD/Xilinx Vivado `.coe` file (`memory_initialization_radix=16`) for `RAMB36E1` Block Memory
Generator or FIR Compiler IP, strictly preserving exact `coeffFormat.totalBits` two's-complement hex words.
"""
function export_xilinx_coe(
    manifest::AbstractDict,
    path::AbstractString;
    bank_index::Union{Nothing,Int}=nothing,
    validate::Bool=true,
    schema_path::AbstractString=DEFAULT_MANIFEST_SCHEMA_PATH,
)::String
    words, total_bits, _, scope_desc = _collect_manifest_rom_words(
        manifest; bank_index=bank_index, validate=validate, schema_path=schema_path
    )
    cf = manifest["payload"]["fixedPoint"]["coeffFormat"]
    mkpath(dirname(abspath(path)))
    open(path, "w") do io
        println(io, "; PhaseCraft Xilinx Vivado COE ROM (derived strictly from verified manifest)")
        println(io, "; manifestId: ", manifest["manifestId"], " | scope: ", manifest["projectScope"], " | ", scope_desc)
        println(io, "; coeffFormat: Q", cf["intBits"], ".", cf["fracBits"], " (", total_bits, "-bit signed two's complement)")
        println(io, "; tapsBinarySha256: ", manifest["integrity"]["tapsBinarySha256"])
        println(io, "memory_initialization_radix=16;")
        println(io, "memory_initialization_vector=")
        for (i, w) in enumerate(words)
            sep = i == length(words) ? ";" : ","
            println(io, w, sep)
        end
    end
    return String(path)
end
