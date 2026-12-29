# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module CodegenRustDoubleSingle

using Printf
using ..ManifestV0Exporter: DEFAULT_MANIFEST_SCHEMA_PATH
using ..CodegenCommon
using ..CodegenRust: _SPARSE_ZERO_FRAC_THRESHOLD

export split_f64_to_ds_f32,
    export_rust_fir_double_single,
    export_rust_fir_double_single_taps

"""
    split_f64_to_ds_f32(x::Float64) -> (hi::Float32, lo::Float32)

Split an IEEE 754 `binary64` value into a non-overlapping Double-Single (`f32 + f32`) pair
satisfying `hi = RN_f32(hi + lo)` and `|lo| <= 0.5 * ulp_f32(hi)` (~48-bit significand,
unit roundoff `u^2 = 2^-48`, Dekker 1971; Joldes, Muller & Popescu 2017).
"""
@inline function split_f64_to_ds_f32(x::Float64)::Tuple{Float32,Float32}
    isfinite(x) || throw(DomainError(x, "Double-Single tap must be finite"))
    hi = Float32(x)
    isfinite(hi) || throw(DomainError(x, "Double-Single tap overflows IEEE 754 binary32 range"))
    lo = Float32(x - Float64(hi))
    # Re-normalize via Fast2Sum so hi == RN_f32(hi + lo) holds unconditionally (including midpoint ties).
    s = Float32(hi + lo)
    isfinite(s) || throw(DomainError(x, "Double-Single normalized high word overflows IEEE 754 binary32"))
    e = Float32(lo - Float32(s - hi))
    return (s, e)
end

function _emit_ds_preamble(io::IO, ind::String)
    println(io, ind, "/// IEEE 754 binary32 Double-Single (`hi + lo`, ~48-bit significand).")
    println(io, ind, "/// Invariant: `hi == hi + lo` in roundTiesToEven (`|lo| <= 0.5 * ulp(hi)`).")
    println(io, ind, "/// Grounded in Dekker (1971) and Joldes-Muller-Popescu (2017).")
    println(io, ind, "#[derive(Copy, Clone, Debug, Default, PartialEq)]")
    println(io, ind, "pub struct DsF32 {")
    println(io, ind, "    pub hi: f32,")
    println(io, ind, "    pub lo: f32,")
    println(io, ind, "}")
    println(io)
    println(io, ind, "impl DsF32 {")
    println(io, ind, "    pub const ZERO: Self = Self { hi: 0.0_f32, lo: 0.0_f32 };")
    println(io)
    println(io, ind, "    #[inline]")
    println(io, ind, "    pub const fn new(hi: f32, lo: f32) -> Self {")
    println(io, ind, "        Self { hi, lo }")
    println(io, ind, "    }")
    println(io)
    println(io, ind, "    #[inline]")
    println(io, ind, "    pub const fn from_f32(x: f32) -> Self {")
    println(io, ind, "        Self { hi: x, lo: 0.0_f32 }")
    println(io, ind, "    }")
    println(io)
    println(io, ind, "    #[inline]")
    println(io, ind, "    pub const fn to_f32(self) -> f32 {")
    println(io, ind, "        self.hi")
    println(io, ind, "    }")
    println(io)
    println(io, ind, "    #[inline]")
    println(io, ind, "    pub const fn to_f64(self) -> f64 {")
    println(io, ind, "        (self.hi as f64) + (self.lo as f64)")
    println(io, ind, "    }")
    println(io, ind, "}")
    println(io)
    println(io, ind, "/// Dekker (1971) Fast2Sum: exact when `|a| >= |b|` or either operand is zero.")
    println(io, ind, "#[inline]")
    println(io, ind, "fn fast_two_sum(a: f32, b: f32) -> (f32, f32) {")
    println(io, ind, "    let s = a + b;")
    println(io, ind, "    let z = s - a;")
    println(io, ind, "    let t = b - z;")
    println(io, ind, "    (s, t)")
    println(io, ind, "}")
    println(io)
    println(io, ind, "/// Knuth TwoSum: branchless, exact unless the sum overflows.")
    println(io, ind, "#[inline]")
    println(io, ind, "fn two_sum(a: f32, b: f32) -> (f32, f32) {")
    println(io, ind, "    let s = a + b;")
    println(io, ind, "    let ap = s - b;")
    println(io, ind, "    let bp = s - ap;")
    println(io, ind, "    let da = a - ap;")
    println(io, ind, "    let db = b - bp;")
    println(io, ind, "    (s, da + db)")
    println(io, ind, "}")
    println(io)
    println(io, ind, "/// Veltkamp-Dekker (1971) exact 12-bit split for IEEE binary32 (`C = 2^12 + 1 = 4097`).")
    println(io, ind, "#[inline]")
    println(io, ind, "fn veltkamp_split(a: f32) -> (f32, f32) {")
    println(io, ind, "    const SPLIT_F32: f32 = 4097.0_f32;")
    println(io, ind, "    let c = SPLIT_F32 * a;")
    println(io, ind, "    let big = c - a;")
    println(io, ind, "    let hi = c - big;")
    println(io, ind, "    let lo = a - hi;")
    println(io, ind, "    (hi, lo)")
    println(io, ind, "}")
    println(io)
    println(io, ind, "/// Dekker (1971) TwoProduct without hardware FMA (pure `core` `f32`, `#![no_std]`).")
    println(io, ind, "#[inline]")
    println(io, ind, "fn two_prod(a: f32, b: f32) -> (f32, f32) {")
    println(io, ind, "    let p = a * b;")
    println(io, ind, "    let (ah, al) = veltkamp_split(a);")
    println(io, ind, "    let (bh, bl) = veltkamp_split(b);")
    println(io, ind, "    let err = (((ah * bh - p) + ah * bl) + al * bh) + al * bl;")
    println(io, ind, "    (p, err)")
    println(io, ind, "}")
    println(io)
    println(io, ind, "/// AccurateDWPlusDW (Alg. 6, Joldes, Muller & Popescu, ACM TOMS 2017): bound `3u^2 + 13u^3`.")
    println(io, ind, "/// Safe under opposite-sign catastrophic cancellation (unlike sloppy Dekker addition).")
    println(io, ind, "#[inline]")
    println(io, ind, "pub fn ds_add(x: DsF32, y: DsF32) -> DsF32 {")
    println(io, ind, "    let (sh, sl) = two_sum(x.hi, y.hi);")
    println(io, ind, "    let (th, tl) = two_sum(x.lo, y.lo);")
    println(io, ind, "    let c = sl + th;")
    println(io, ind, "    let (vh, vl) = fast_two_sum(sh, c);")
    println(io, ind, "    let w = tl + vl;")
    println(io, ind, "    let (zh, zl) = fast_two_sum(vh, w);")
    println(io, ind, "    DsF32 { hi: zh, lo: zl }")
    println(io, ind, "}")
    println(io)
    println(io, ind, "/// DWTimesFP1 (Alg. 7, no-FMA, Joldes, Muller & Popescu 2017, Thm. 4.1): bound `1.5u^2 + 4u^3`.")
    println(io, ind, "#[inline]")
    println(io, ind, "pub fn ds_mul_f32(x: DsF32, y: f32) -> DsF32 {")
    println(io, ind, "    let (ch, cl1) = two_prod(x.hi, y);")
    println(io, ind, "    let cl2 = x.lo * y;")
    println(io, ind, "    let (th, tl1) = fast_two_sum(ch, cl2);")
    println(io, ind, "    let tl2 = tl1 + cl1;")
    println(io, ind, "    let (zh, zl) = fast_two_sum(th, tl2);")
    println(io, ind, "    DsF32 { hi: zh, lo: zl }")
    println(io, ind, "}")
    println(io)
    println(io, ind, "/// DWTimesDW (Alg. 10, no-FMA, Joldes et al. 2017): bound `7u^2`.")
    println(io, ind, "#[inline]")
    println(io, ind, "pub fn ds_mul(x: DsF32, y: DsF32) -> DsF32 {")
    println(io, ind, "    let (ch, cl1) = two_prod(x.hi, y.hi);")
    println(io, ind, "    let cl2 = (x.hi * y.lo) + (x.lo * y.hi);")
    println(io, ind, "    let cl3 = cl1 + cl2;")
    println(io, ind, "    let (zh, zl) = fast_two_sum(ch, cl3);")
    println(io, ind, "    DsF32 { hi: zh, lo: zl }")
    println(io, ind, "}")
    println(io)
end

function _emit_ds_bank_const(io::IO, const_name::String, taps_f64::AbstractVector{Float64}, ind::String)
    n = length(taps_f64)
    println(io, ind, "pub const ", const_name, ": [DsF32; ", n, "] = [")
    for (i, v) in enumerate(taps_f64)
        hi, lo = split_f64_to_ds_f32(v)
        print(io, ind, "    ")
        @printf(io, "DsF32::new(%.9e_f32, %.9e_f32)", hi, lo)
        println(io, i < n ? "," : "")
    end
    println(io, ind, "];")
    println(io)
end

_skips_zeros(taps) = count(iszero, taps) >= _SPARSE_ZERO_FRAC_THRESHOLD * length(taps)

# Positions of the non-zero taps, for a bank with enough zeros
function _emit_ds_active_const(io::IO, const_name::String, taps::Vector{Float64}, ind::String)
    active = findall(!iszero, taps) .- 1
    println(io, ind, "pub const ", const_name, "_ACTIVE: [", length(taps) <= 65_536 ? "u16" : "u32", "; ", length(active), "] = [", join(active, ", "), "];")
    println(io)
end

# A zero tap adds +-0 to a normalized sum, so leaving it out keeps every bit of the result for |x| < 2^128 / 4097, where
# the products do not overflow. Beyond that the full loop gives NaN at a zero tap and this one does not.
function _emit_ds_mac(io::IO, const_name::String, taps::Vector{Float64}, skip::Bool, ind::String)
    if skip && _skips_zeros(taps)
        println(io, ind, "for &k in ", const_name, "_ACTIVE.iter() {")
        println(io, ind, "    acc = ds_add(acc, ds_mul(self.delay[k as usize], ", const_name, "[k as usize]));")
    else
        println(io, ind, "for (&d, &c) in self.delay.iter().zip(", const_name, ".iter()) {")
        println(io, ind, "    acc = ds_add(acc, ds_mul(d, c));")
    end
    println(io, ind, "}")
end

function _emit_ds_fir_struct(
    io::IO,
    sname::String,
    bank_consts::Vector{String},
    bank_taps::Vector{Vector{Float64}},
    farrow_mode::Symbol,
    ind::String,
)
    n_banks, n_taps = length(bank_consts), length(bank_taps[1])
    is_trans = farrow_mode === :transposed
    for (bc, taps) in Iterators.take(zip(bank_consts, bank_taps), farrow_mode === :modified ? n_banks : 1) # the banks that a loop reads
        !is_trans && _skips_zeros(taps) && _emit_ds_active_const(io, bc, taps, ind)
    end

    println(io, ind, "#[derive(Clone, Debug)]")
    println(io, ind, "pub struct ", sname, " {")
    println(io, ind, "    delay: [DsF32; ", n_taps, "],")
    is_trans && println(io, ind, "    t_state: [DsF32; ", n_taps, "],")
    println(io, ind, "}")
    println(io)
    println(io, ind, "impl Default for ", sname, " {")
    println(io, ind, "    fn default() -> Self {")
    println(io, ind, "        Self::new()")
    println(io, ind, "    }")
    println(io, ind, "}")
    println(io)
    println(io, ind, "impl ", sname, " {")
    println(io, ind, "    pub const fn new() -> Self {")
    println(io, ind, "        Self {")
    println(io, ind, "            delay: [DsF32::ZERO; ", n_taps, "],")
    is_trans && println(io, ind, "            t_state: [DsF32::ZERO; ", n_taps, "],")
    println(io, ind, "        }")
    println(io, ind, "    }")
    println(io)
    println(io, ind, "    pub fn reset(&mut self) {")
    println(io, ind, "        self.delay.fill(DsF32::ZERO);")
    is_trans && println(io, ind, "        self.t_state.fill(DsF32::ZERO);")
    println(io, ind, "    }")
    println(io)
    println(io, ind, "    #[inline]")
    println(io, ind, "    fn push_delay(&mut self, x: DsF32) {")
    println(io, ind, "        let mut i = self.delay.len() - 1;")
    println(io, ind, "        while i > 0 {")
    println(io, ind, "            self.delay[i] = self.delay[i - 1];")
    println(io, ind, "            i -= 1;")
    println(io, ind, "        }")
    println(io, ind, "        self.delay[0] = x;")
    println(io, ind, "    }")
    println(io)
    println(io, ind, "    /// Process one Double-Single sample with full ~48-bit internal accumulation.")
    println(io, ind, "    pub fn process_sample_ds(&mut self, x: DsF32) -> DsF32 {")
    println(io, ind, "        self.push_delay(x);")
    println(io, ind, "        let mut acc = DsF32::ZERO;")
    _emit_ds_mac(io, bank_consts[1], bank_taps[1], !is_trans, ind * "        ")
    println(io, ind, "        acc")
    println(io, ind, "    }")
    println(io)
    println(io, ind, "    /// Process one `f32` sample with ~48-bit Double-Single internal accumulation.")
    println(io, ind, "    pub fn process_sample_f32(&mut self, x: f32) -> f32 {")
    println(io, ind, "        self.process_sample_ds(DsF32::from_f32(x)).to_f32()")
    println(io, ind, "    }")
    println(io)
    println(io, ind, "    pub fn process_block_ds(&mut self, input: &[DsF32], output: &mut [DsF32]) {")
    println(io, ind, "        for (&x, y) in input.iter().zip(output.iter_mut()) {")
    println(io, ind, "            *y = self.process_sample_ds(x);")
    println(io, ind, "        }")
    println(io, ind, "    }")
    println(io)
    println(io, ind, "    pub fn process_block_f32(&mut self, input: &[f32], output: &mut [f32]) {")
    println(io, ind, "        for (&x, y) in input.iter().zip(output.iter_mut()) {")
    println(io, ind, "            *y = self.process_sample_f32(x);")
    println(io, ind, "        }")
    println(io, ind, "    }")

    if farrow_mode === :modified
        println(io)
        println(io, ind, "    /// Evaluate Modified Farrow subfilters + Horner polynomial (Vesma & Saramäki 2007) in Double-Single.")
        println(io, ind, "    pub fn eval_horner_ds(&mut self, x: DsF32, mu_tilde: DsF32) -> DsF32 {")
        println(io, ind, "        self.push_delay(x);")
        println(io, ind, "        let mut sub = [DsF32::ZERO; ", n_banks, "];")
        for (bidx0, bc) in enumerate(bank_consts)
            bidx = bidx0 - 1
            println(io, ind, "        {")
            println(io, ind, "            let mut acc = DsF32::ZERO;")
            _emit_ds_mac(io, bc, bank_taps[bidx0], true, ind * "            ")
            println(io, ind, "            sub[", bidx, "] = acc;")
            println(io, ind, "        }")
        end
        println(io, ind, "        let mut y = sub[", n_banks - 1, "];")
        println(io, ind, "        let mut p = ", n_banks - 1, ";")
        println(io, ind, "        while p > 0 {")
        println(io, ind, "            p -= 1;")
        println(io, ind, "            y = ds_add(ds_mul(y, mu_tilde), sub[p]);")
        println(io, ind, "        }")
        println(io, ind, "        y")
        println(io, ind, "    }")
    elseif farrow_mode === :transposed
        println(io)
        println(io, ind, "    /// Evaluate Transposed Farrow structure in Double-Single: scale input by `mu_tilde^p` before subfilters.")
        println(io, ind, "    pub fn eval_transposed_ds(&mut self, x: DsF32, mu_tilde: DsF32) -> DsF32 {")
        println(io, ind, "        let mut x_mu = [DsF32::ZERO; ", n_banks, "];")
        println(io, ind, "        let mut x_pow = x;")
        println(io, ind, "        for slot in x_mu.iter_mut() {")
        println(io, ind, "            *slot = x_pow;")
        println(io, ind, "            x_pow = ds_mul(x_pow, mu_tilde);")
        println(io, ind, "        }")
        println(io, ind, "        let mut tap_sum = [DsF32::ZERO; ", n_taps, "];")
        for (bidx0, bc) in enumerate(bank_consts)
            bidx = bidx0 - 1
            println(io, ind, "        for (s, &c) in tap_sum.iter_mut().zip(", bc, ".iter()) {")
            println(io, ind, "            *s = ds_add(*s, ds_mul(x_mu[", bidx, "], c));")
            println(io, ind, "        }")
        end
        println(io, ind, "        let y = ds_add(self.t_state[0], tap_sum[0]);")
        if n_taps > 1
            println(io, ind, "        let mut k = 0;")
            println(io, ind, "        while k + 1 < ", n_taps, " {")
            println(io, ind, "            self.t_state[k] = ds_add(self.t_state[k + 1], tap_sum[k + 1]);")
            println(io, ind, "            k += 1;")
            println(io, ind, "        }")
        end
        println(io, ind, "        self.t_state[", n_taps - 1, "] = DsF32::ZERO;")
        println(io, ind, "        y")
        println(io, ind, "    }")
    end
    println(io, ind, "}")
end

"""
    export_rust_fir_double_single(manifest, out_path; module_name=nothing, struct_name=nothing,
                                  spdx_license="MPL-2.0", schema_path=DEFAULT_MANIFEST_SCHEMA_PATH) -> String

Emit a standalone `#![no_std]`, `#![forbid(unsafe_code)]`, zero-allocation Rust Edition 2024
Double-Single (`f32 + f32`, ~48-bit significand) FIR / Farrow processor from a verified v0.1.0
manifest. Uses Dekker (1971) Veltkamp `TwoProduct`, Knuth `TwoSum`, and Joldes-Muller-Popescu
(2017) `AccurateDWPlusDW` / `DWTimesDW` with pure `core` `f32` arithmetic (suitable for targets
without fast `f64` FPU such as Cortex-M4F or shader-like pipelines).
"""
function export_rust_fir_double_single(
    manifest::AbstractDict,
    out_path::AbstractString;
    module_name::Union{Nothing,AbstractString}=nothing,
    struct_name::Union{Nothing,AbstractString}=nothing,
    spdx_license::AbstractString="MPL-2.0",
    schema_path::AbstractString=DEFAULT_MANIFEST_SCHEMA_PATH,
)::String
    spdx = validate_spdx_license(spdx_license)
    ir = extract_codegen_ir(manifest; schema_path=schema_path, require_fir_policy=true)
    sname = struct_name === nothing ? sanitize_pascal_ident(ir.manifest_id * "_ds") : sanitize_pascal_ident(struct_name)
    farrow_mode = if length(ir.banks) > 1 && ir.topology == "FARROW_MODIFIED"
        :modified
    elseif length(ir.banks) > 1 && ir.topology == "FARROW_TRANSPOSED"
        :transposed
    else
        :none
    end
    n_taps = length(ir.banks[1].taps_int)
    if farrow_mode !== :none
        all(length(b.taps_int) == n_taps for b in ir.banks) ||
            throw(ArgumentError("Farrow banks must all have equal tap length"))
    end

    scale = ldexp(1.0, ir.coeff_frac_bits)
    bank_consts = String[]
    bank_taps = Vector{Vector{Float64}}()
    for b in ir.banks
        bidx = b.index - 1
        bid_up = uppercase(sanitize_snake_ident(b.bank_id; prefix="b_"))
        push!(bank_consts, "BANK_$(bidx)_$(bid_up)_DS")
        push!(bank_taps, Float64[Float64(t) / scale for t in b.taps_int])
    end

    mkpath(dirname(abspath(out_path)))
    open(out_path, "w") do io
        # REUSE-IgnoreStart
        println(io, "// SPDX-License-Identifier: ", spdx)
        # REUSE-IgnoreEnd
        println(io, "// Auto-generated by PhaseCraft (CodegenRustDoubleSingle, Edition 2024, f32+f32 ~48-bit)")
        println(io, "// manifestId:       ", ir.manifest_id)
        println(io, "// topology:         ", ir.topology)
        println(io, "// payloadSha256:    ", ir.payload_sha256)
        println(io, "// tapsBinarySha256: ", ir.taps_binary_sha256)
        println(io, "#![no_std]")
        println(io, "#![forbid(unsafe_code)]")
        println(io)
        ind = module_name === nothing ? "" : "    "
        if module_name !== nothing
            mname = sanitize_snake_ident(module_name)
            println(io, "pub mod ", mname, " {")
        end
        println(io, ind, "pub const MANIFEST_ID: &str = \"", ir.manifest_id, "\";")
        println(io, ind, "pub const PAYLOAD_SHA256: &str = \"", ir.payload_sha256, "\";")
        println(io, ind, "pub const TAPS_BINARY_SHA256: &str = \"", ir.taps_binary_sha256, "\";")
        println(io, ind, "pub const INPUT_SAMPLE_RATE_HZ: u64 = ", ir.fs_in, ";")
        println(io, ind, "pub const OUTPUT_SAMPLE_RATE_HZ: u64 = ", ir.fs_out, ";")
        println(io, ind, "pub const N_TAPS: usize = ", n_taps, ";")
        println(io, ind, "pub const N_BANKS: usize = ", length(ir.banks), ";")
        println(io)
        _emit_ds_preamble(io, ind)
        for (bc, tf) in zip(bank_consts, bank_taps)
            _emit_ds_bank_const(io, bc, tf, ind)
        end
        _emit_ds_fir_struct(io, sname, bank_consts, bank_taps, farrow_mode, ind)
        if module_name !== nothing
            mname = sanitize_snake_ident(module_name)
            println(io, "}")
            println(io, "pub use ", mname, "::*;")
        end
    end
    return String(out_path)
end

"""
    export_rust_fir_double_single_taps(taps_f64, out_path; struct_name="DoubleSingleFir",
                                       fs_hz=48_000, module_name=nothing,
                                       spdx_license="MPL-2.0", label="direct_f64") -> String

Emit a standalone `#![no_std]`, `#![forbid(unsafe_code)]` Rust Edition 2024 Double-Single
(`f32 + f32`, ~48-bit significand) FIR processor directly from `Float64` coefficients — useful
for deep-stopband (`< -180 dB`) filters such as TFS, apodizing, or multistage kernels that exceed
`f32` and `Q1.31` precision floors.
"""
function export_rust_fir_double_single_taps(
    taps_f64::AbstractVector{<:Real},
    out_path::AbstractString;
    struct_name::AbstractString="DoubleSingleFir",
    fs_hz::Real=48_000,
    module_name::Union{Nothing,AbstractString}=nothing,
    spdx_license::AbstractString="MPL-2.0",
    label::AbstractString="direct_f64",
)::String
    isempty(taps_f64) && throw(ArgumentError("taps_f64 must be non-empty"))
    spdx = validate_spdx_license(spdx_license)
    h64 = Float64.(taps_f64)
    all(isfinite, h64) || throw(ArgumentError("taps_f64 must contain only finite values"))
    sname = sanitize_pascal_ident(struct_name)
    fs_u64 = round(Int, Float64(fs_hz))
    fs_u64 > 0 || throw(ArgumentError("fs_hz must be positive"))

    mkpath(dirname(abspath(out_path)))
    open(out_path, "w") do io
        # REUSE-IgnoreStart
        println(io, "// SPDX-License-Identifier: ", spdx)
        # REUSE-IgnoreEnd
        println(io, "// Auto-generated by PhaseCraft (CodegenRustDoubleSingle, Edition 2024, f32+f32 ~48-bit)")
        println(io, "// source: ", label)
        println(io, "#![no_std]")
        println(io, "#![forbid(unsafe_code)]")
        println(io)
        ind = module_name === nothing ? "" : "    "
        if module_name !== nothing
            mname = sanitize_snake_ident(module_name)
            println(io, "pub mod ", mname, " {")
        end
        println(io, ind, "pub const SAMPLE_RATE_HZ: u64 = ", fs_u64, ";")
        println(io, ind, "pub const N_TAPS: usize = ", length(h64), ";")
        println(io)
        _emit_ds_preamble(io, ind)
        _emit_ds_bank_const(io, "BANK_0_MAIN_DS", h64, ind)
        _emit_ds_fir_struct(io, sname, ["BANK_0_MAIN_DS"], [h64], :none, ind)
        if module_name !== nothing
            mname = sanitize_snake_ident(module_name)
            println(io, "}")
            println(io, "pub use ", mname, "::*;")
        end
    end
    return String(out_path)
end

end # module CodegenRustDoubleSingle
