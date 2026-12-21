# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Included by CodegenRust: layout selection (:auto, :dense, :sparse_unrolled, :sparse_indexed)
# emitting overflow-free 0-LSB bit-identical Rust Edition 2024 MAC bodies.

const _VALID_RUST_LAYOUTS = (:auto, :dense, :sparse_unrolled, :sparse_indexed)
const _SPARSE_ZERO_FRAC_THRESHOLD = 0.35
const _SPARSE_UNROLLED_NNZ_MAX = 64

function _resolve_rust_layout(taps_int::Vector{Int64}, requested::Symbol)::Symbol
    requested in _VALID_RUST_LAYOUTS || throw(ArgumentError(
        "Unsupported rust_layout ':$requested' (expected one of $(_VALID_RUST_LAYOUTS))"
    ))
    requested !== :auto && return requested
    n = length(taps_int)
    n == 0 && return :dense
    n_zero = count(==(Int64(0)), taps_int)
    zero_frac = Float64(n_zero) / Float64(n)
    nnz = n - n_zero
    if zero_frac < _SPARSE_ZERO_FRAC_THRESHOLD
        return :dense
    elseif nnz <= _SPARSE_UNROLLED_NNZ_MAX
        return :sparse_unrolled
    else
        return :sparse_indexed
    end
end

function _emit_rust_sparse_consts(io::IO, taps_int::Vector{Int64}, coeff_ty::String, layout::Symbol, ind::String)
    n = length(taps_int)
    nnz = count(!=(Int64(0)), taps_int)
    println(io, ind, "pub const RUST_LAYOUT: &str = \"", String(layout), "\";")
    println(io, ind, "pub const N_TAPS_TOTAL: usize = ", n, ";")
    println(io, ind, "pub const N_NONZERO_TAPS: usize = ", nnz, ";")
    if layout === :sparse_indexed
        idx_ty = n <= 65_535 ? "u16" : (n <= 4_294_967_295 ? "u32" : "usize")
        println(io, ind, "pub const NONZERO_TAPS: &[(", idx_ty, ", ", coeff_ty, ")] = &[")
        k = 0
        for (i, t) in enumerate(taps_int)
            t == Int64(0) && continue
            k % 6 == 0 && print(io, ind, "    ")
            print(io, "(", i - 1, ", ", t, "), ")
            k += 1
            (k % 6 == 0 || k == nnz) && println(io)
        end
        println(io, ind, "];")
    end
    println(io)
end

function _emit_rust_mac_body(
    io::IO,
    taps_int::Vector{Int64},
    b0_const::String,
    acc_ty::String,
    layout::Symbol,
    ind::String,
)
    println(io, ind, "        let mut acc: ", acc_ty, " = 0;")
    if layout === :dense
        println(io, ind, "        for (&d, &c) in self.delay.iter().zip(", b0_const, ".iter()) {")
        println(io, ind, "            acc += (d as ", acc_ty, ") * (c as ", acc_ty, ");")
        println(io, ind, "        }")
    elseif layout === :sparse_unrolled
        for (i, t) in enumerate(taps_int)
            t == Int64(0) && continue
            println(io, ind, "        acc += (self.delay[", i - 1, "] as ", acc_ty, ") * (", t, "_", acc_ty, ");")
        end
    elseif layout === :sparse_indexed
        println(io, ind, "        for &(idx, c) in NONZERO_TAPS.iter() {")
        println(io, ind, "            acc += (self.delay[idx as usize] as ", acc_ty, ") * (c as ", acc_ty, ");")
        println(io, ind, "        }")
    end
end
