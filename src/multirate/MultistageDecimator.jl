# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module MultistageDecimator

using Printf
using ..FixedPoint: QFormatSpec, compute_l1_acc_bits, estimate_dsp_slices
using ..ContinuousBounds: bound_fir_band_continuous_hz
using ..MultistageCascade: CascadeStageResult, _as_delivered, _kaiser_beta_from_db, _design_kaiser_lpf_bf,
    design_kaiser_halfband_high_precision, _eval_real_fir_bf
using ..ManifestV0Exporter: DEFAULT_MANIFEST_SCHEMA_PATH, ParhiScheduleSpec, ParhiFoldedEdge,
    SiliconResourceBudget, ManifestBankSpec, OracleProvenanceSpec, quantize_taps_to_int64, build_manifest_v0
using ..CodegenCommon: validate_spdx_license, sanitize_pascal_ident
using ..CodegenRustDoubleSingle: split_f64_to_ds_f32, _emit_ds_preamble

export MultistageDecimatorSpec,
    MultistageDecimatorResult,
    design_multistage_decimator,
    eval_decimator_bigfloat_response,
    apply_multistage_decimator_bigfloat,
    cascade_decimator_to_manifest_v0,
    export_rust_multistage_decimator_ds

"""
    MultistageDecimatorSpec

Specification for a multistage power-of-two (`÷2..÷32`) high-rejection 1D FIR decimating cascade
(reversed noble-identity dual of `MultistageUpsamplerSpec`, Vaidyanathan 1993):
* **Stages 1..K (`÷2` half-band chain):** execute from `fs_in` down to `2 * fs_out` with progressively
  sharper half-band filters (shortest/widest stage first at the highest rate to minimize MACs/s).
  Every stage has exact DC gain `1.0` and exact structural zeros at non-center even 1-based taps.
* **Final stage (optional base rate `fs_out`):** narrow-transition shaping filter at `1× fs_out`.
"""
struct MultistageDecimatorSpec
    fs_in_hz::Float64
    decim_factor::Int
    f_pass_hz::Float64
    f_stop_final_hz::Float64
    target_stopband_db::Float64
    include_final_shaping::Bool
    final_taps::Int

    function MultistageDecimatorSpec(
        fs_in_hz::Real,
        decim_factor::Int;
        f_pass_hz::Union{Nothing, Real}=nothing,
        f_stop_final_hz::Union{Nothing, Real}=nothing,
        target_stopband_db::Real=215.0,
        include_final_shaping::Bool=true,
        final_taps::Int=0,
    )
        fs = Float64(fs_in_hz)
        (isfinite(fs) && fs > 0.0) || throw(ArgumentError("fs_in_hz must be finite and > 0"))
        decim_factor in (2, 4, 8, 16, 32) ||
            throw(ArgumentError("decim_factor must be a power of two in {2, 4, 8, 16, 32}"))
        fs_out = fs / Float64(decim_factor)
        fp = f_pass_hz === nothing ? 0.4535 * fs_out : Float64(f_pass_hz)
        fsf = f_stop_final_hz === nothing ? 0.4995 * fs_out : Float64(f_stop_final_hz)
        (isfinite(fp) && isfinite(fsf) && 0.0 < fp < fsf < 0.5 * fs_out) ||
            throw(ArgumentError("Require 0 < f_pass_hz < f_stop_final_hz < fs_out/2"))
        adb = Float64(target_stopband_db)
        (isfinite(adb) && 40.0 <= adb <= 260.0) ||
            throw(ArgumentError("target_stopband_db must lie in [40, 260] dB"))
        final_taps >= 0 || throw(ArgumentError("final_taps must be >= 0"))
        return new(fs, decim_factor, fp, fsf, adb, include_final_shaping, final_taps)
    end
end

struct MultistageDecimatorResult
    spec::MultistageDecimatorSpec
    fs_out_hz::Float64
    stages::Vector{CascadeStageResult}
    total_dc_gain::Float64
    total_group_delay_in_samples::Float64
    composite_passband_ripple_db::Float64
    composite_base_stopband_atten_db::Float64
    composite_worst_alias_atten_db::Float64
    per_alias_atten_db::Vector{Float64}
    oracle_bits::Int
end

"""
    eval_decimator_bigfloat_response(stages, freqs_hz; bits=256) -> Vector{Float64}

Evaluate exact composite decimator magnitude `|prod_s H_s(e^{j 2π f / rate_in_s})|` in `BigFloat(bits)`
(accurate below `-280 dB`, no `Float64` FFT floor).
"""
function eval_decimator_bigfloat_response(
    stages::AbstractVector{CascadeStageResult},
    freqs_hz::AbstractVector{<:Real};
    bits::Int=256,
)::Vector{Float64}
    return setprecision(BigFloat, bits) do
        two_pi = BigFloat(2) * BigFloat(π)
        h_bfs = [BigFloat.(st.taps_f64) for st in stages]
        rates_in = [BigFloat(st.rate_in_hz) for st in stages]
        mags = Vector{Float64}(undef, length(freqs_hz))
        for (idx, f_raw) in enumerate(freqs_hz)
            f, prod_mag = BigFloat(f_raw), one(BigFloat)
            for s in eachindex(stages)
                re, im = _eval_real_fir_bf(h_bfs[s], two_pi * f / rates_in[s])
                prod_mag *= hypot(re, im)
            end
            mags[idx] = Float64(prod_mag)
        end
        mags
    end
end

"""
    design_multistage_decimator(spec::MultistageDecimatorSpec; oracle_bits=256) -> MultistageDecimatorResult

Synthesize and certify a `÷2..÷32` multistage decimator in reversed noble-identity order:
relaxed half-band `÷2` stages first at high rate, sharpest half-band at `2× fs_out -> fs_out`,
and optional narrow-transition shaping filter at `1× fs_out`. Verifies DC gain `1.0`, passband
ripple, and worst-case aliasing rejection across every folded band `[m*fs_out - f_pass, m*fs_out + f_pass]`
in `BigFloat(oracle_bits)`. With `coeff_format`, the taps are quantized first and the checks measure the quantized cascade.
"""
function design_multistage_decimator(
    spec::MultistageDecimatorSpec;
    oracle_bits::Int=256, coeff_format::Union{Nothing, QFormatSpec}=nothing,
)::MultistageDecimatorResult
    fs_in, M = spec.fs_in_hz, spec.decim_factor
    n_hb = trailing_zeros(M)
    fs_out = fs_in / Float64(M)

    stages = CascadeStageResult[]
    for s in 1:n_hb
        r_in = fs_in / Float64(1 << (s - 1))
        r_out = r_in * 0.5
        wp_rad = 2π * spec.f_pass_hz / r_in
        f_sb_lo = 0.5 * r_in - spec.f_pass_hz
        h_hb = _as_delivered(design_kaiser_halfband_high_precision(wp_rad, spec.target_stopband_db; bits=oracle_bits), coeff_format)
        sb_s = bound_fir_band_continuous_hz(h_hb, f_sb_lo, 0.5 * r_in, r_in)
        push!(stages, CascadeStageResult(s, :halfband_div2, r_in, r_out, h_hb, length(h_hb), count(!=(0.0), h_hb), sb_s))
    end

    if spec.include_final_shaping
        dw_f = 2π * (spec.f_stop_final_hz - spec.f_pass_hz) / fs_out
        a_des = spec.target_stopband_db + 12.0
        n_f = spec.final_taps > 0 ? spec.final_taps : begin
            raw = ceil(Int, 1.12 * (a_des - 8.0) / (2.285 * dw_f)) + 1
            isodd(raw) ? raw : raw + 1
        end
        # Guarantee monotonic non-decreasing length when auto-sized.
        if spec.final_taps == 0 && !isempty(stages) && n_f < stages[end].n_taps
            n_f = stages[end].n_taps + 2
        end
        h_f = _design_kaiser_lpf_bf(n_f, 0.5 * (spec.f_pass_hz + spec.f_stop_final_hz) / fs_out, _kaiser_beta_from_db(a_des); bits=oracle_bits)
        h_f = _as_delivered(h_f, coeff_format)
        sb_f = bound_fir_band_continuous_hz(h_f, spec.f_stop_final_hz, 0.5 * fs_out, fs_out)
        push!(stages, CascadeStageResult(n_hb + 1, :final_base, fs_out, fs_out, h_f, length(h_f), count(!=(0.0), h_f), sb_f))
    end

    gd_in = 0.0
    for st in stages
        gd_in += 0.5 * Float64(st.n_taps - 1) * (fs_in / st.rate_in_hz)
    end
    dc_gain = prod(sum(st.taps_f64) for st in stages)

    pb_mags = eval_decimator_bigfloat_response(stages, collect(range(0.0, spec.f_pass_hz; length=33)); bits=oracle_bits)
    pb_ripple_db = 20.0 * log10(max(maximum(pb_mags), 1e-30) / max(minimum(pb_mags), 1e-30))
    sb_base_mags = eval_decimator_bigfloat_response(stages, collect(range(spec.f_stop_final_hz, 0.5 * fs_out; length=17)); bits=oracle_bits)
    sb_base_db = -20.0 * log10(max(maximum(sb_base_mags), 1e-30))

    n_aliases = M >> 1
    per_alias_db = Vector{Float64}(undef, n_aliases)
    for m in 1:n_aliases
        f_lo = max(0.5 * fs_out, m * fs_out - spec.f_pass_hz)
        f_hi = min(0.5 * fs_in, m * fs_out + spec.f_pass_hz)
        al_mags = eval_decimator_bigfloat_response(stages, collect(range(f_lo, f_hi; length=17)); bits=oracle_bits)
        per_alias_db[m] = -20.0 * log10(max(maximum(al_mags), 1e-30))
    end

    return MultistageDecimatorResult(
        spec, fs_out, stages, dc_gain, gd_in,
        pb_ripple_db, sb_base_db, minimum(per_alias_db), per_alias_db, oracle_bits,
    )
end

"""
    apply_multistage_decimator_bigfloat(res::MultistageDecimatorResult, x; bits=256) -> Vector{BigFloat}

Exact `BigFloat(bits)` time-domain reference execution: cascades each `÷2` half-band stage
(filter then keep odd 1-based samples `1:2:end`, exact zero-multiply center tap `0.5 * x_even[m - K]`)
followed by the optional base-rate final shaping FIR.
"""
function apply_multistage_decimator_bigfloat(
    res::MultistageDecimatorResult,
    x::AbstractVector{<:Real};
    bits::Int=256,
)::Vector{BigFloat}
    return setprecision(BigFloat, bits) do
        cur = BigFloat.(x)
        half = BigFloat(1) / BigFloat(2)
        for st in res.stages
            if st.kind == :halfband_div2
                hb = BigFloat.(st.taps_f64)
                K = (length(hb) + 1) >> 2
                n_out = length(cur) ÷ 2
                nxt = zeros(BigFloat, n_out)
                for m in 1:n_out
                    acc = zero(BigFloat)
                    for r in 1:(2 * K)
                        idx_o = 2 * (m - r + 1) - 1
                        idx_o >= 1 && (acc += cur[idx_o] * hb[2 * r - 1])
                    end
                    idx_e = 2 * (m - K)
                    idx_e >= 1 && (acc += half * cur[idx_e])
                    nxt[m] = acc
                end
                cur = nxt
            else
                hf = BigFloat.(st.taps_f64)
                nxt = zeros(BigFloat, length(cur))
                for n in eachindex(cur)
                    acc = zero(BigFloat)
                    for k in 1:min(n, length(hf))
                        acc += cur[n - k + 1] * hf[k]
                    end
                    nxt[n] = acc
                end
                cur = nxt
            end
        end
        cur
    end
end

"""
    cascade_decimator_to_manifest_v0(res::MultistageDecimatorResult; ...) -> Dict{String,Any}

Emit a schema-verified multi-bank `v0.1.0` coefficient manifest storing every decimation stage
in execution order (`stage1_hb_div2 .. stageK_hb_div2`, plus optional `final_base`).
"""
function cascade_decimator_to_manifest_v0(
    res::MultistageDecimatorResult;
    manifest_id::AbstractString="multistage_decimator_v0",
    coeff_format::QFormatSpec=QFormatSpec(1, 31),
    input_format::QFormatSpec=QFormatSpec(1, 15),
    output_format::QFormatSpec=QFormatSpec(1, 23),
    schema_path::AbstractString=DEFAULT_MANIFEST_SCHEMA_PATH,
)::Dict{String, Any}
    banks = ManifestBankSpec[]
    max_l1, total_mult = BigInt(0), 0
    for st in res.stages
        t_int = quantize_taps_to_int64(st.taps_f64, coeff_format)
        l1 = sum(abs(BigInt(t)) for t in t_int)
        l1 > max_l1 && (max_l1 = l1)
        total_mult += cld(st.nonzero_taps, 2)
        bid = st.kind == :final_base ? "stage$(st.stage_index)_final_base" : "stage$(st.stage_index)_hb_div2"
        push!(banks, ManifestBankSpec(bid, "EVEN_SYMMETRIC", t_int))
    end
    acc_frac = input_format.frac_bits + coeff_format.frac_bits
    acc_frac <= 47 || throw(ArgumentError("input_format.frac_bits + coeff_format.frac_bits must be <= 47 for QFormatSpec"))
    min_acc = compute_l1_acc_bits(input_format.total_bits, max_l1)
    q_acc = QFormatSpec(max(2, min_acc - acc_frac), acc_frac)
    # Frozen v0.1.0 enum (see spec/README.md): stages use BigFloat Kaiser-windowed half-band/base synthesis.
    prov = OracleProvenanceSpec(
        "JULIA_BIGFLOAT", "0.1.0", res.oracle_bits, "VAIDYANATHAN_NGUYEN_HALF_BAND",
        "ROUND_HALF_TO_EVEN", 16, 20261220,
        res.composite_passband_ripple_db, min(res.composite_base_stopband_atten_db, res.composite_worst_alias_atten_db),
        nothing, 0.5, nothing,
    )
    parhi = ParhiScheduleSpec(
        "UNFOLDED_PARALLEL", 1, 1, nothing, 2, true, false,
        ParhiFoldedEdge[], [SiliconResourceBudget("XC7A50T", estimate_dsp_slices("XC7A50T", input_format.total_bits, coeff_format.total_bits, total_mult), 0)],
    )
    return build_manifest_v0(
        manifest_id=manifest_id, project_scope="SHARED", provenance=prov,
        topology="FIR_POLYPHASE", input_sample_rate_hz=round(Int, res.spec.fs_in_hz),
        output_sample_rate_hz=round(Int, res.fs_out_hz), fabric_clock_hz=max(round(Int, res.spec.fs_in_hz), 12_288_000),
        input_format=input_format, coeff_format=coeff_format, accumulator_format=q_acc, output_format=output_format,
        rounding_mode="CONVERGENT_HALF_TO_EVEN", overflow_policy="SYMMETRIC_SATURATE",
        parhi_schedule=parhi, banks=banks, schema_path=schema_path,
    )
end

"""
    export_rust_multistage_decimator_ds(res::MultistageDecimatorResult, out_path;
                                        struct_name="MultistageDecimatorDs", spdx_license="MPL-2.0") -> String

Emit a standalone `#![no_std]`, `#![forbid(unsafe_code)]` Rust Edition 2024 chained multistage
decimator (`÷2..÷32`) using ~48-bit Double-Single (`f32+f32`) Dekker/Joldes arithmetic with exact
zero-multiply half-band center branches (`0.5_f32 * de[K]`).
"""
function export_rust_multistage_decimator_ds(
    res::MultistageDecimatorResult,
    out_path::AbstractString;
    struct_name::AbstractString="MultistageDecimatorDs",
    spdx_license::AbstractString="MPL-2.0",
)::String
    spdx = validate_spdx_license(spdx_license)
    sname = sanitize_pascal_ident(struct_name)
    M = res.spec.decim_factor
    n_hb = trailing_zeros(M)
    has_final = res.stages[end].kind == :final_base

    mkpath(dirname(abspath(out_path)))
    open(out_path, "w") do io
        # REUSE-IgnoreStart
        println(io, "// SPDX-License-Identifier: ", spdx)
        # REUSE-IgnoreEnd
        println(io, "// Auto-generated by PhaseCraft (MultistageDecimator, Rust 2024, Double-Single f32+f32)")
        println(io, "#![no_std]\n#![forbid(unsafe_code)]\n")
        println(io, "pub const DECIM_FACTOR: usize = ", M, ";")
        println(io, "pub const INPUT_SAMPLE_RATE_HZ: u64 = ", round(Int, res.spec.fs_in_hz), ";")
        println(io, "pub const OUTPUT_SAMPLE_RATE_HZ: u64 = ", round(Int, res.fs_out_hz), ";\n")
        _emit_ds_preamble(io, "")

        ks = Int[]
        for s in 1:n_hb
            hb = res.stages[s].taps_f64
            K = (length(hb) + 1) >> 2
            push!(ks, K)
            g = Float64[hb[2 * r - 1] for r in 1:(2 * K)]
            println(io, "pub const HB", s, "_ODD_DS: [DsF32; ", 2 * K, "] = [")
            for (i, v) in enumerate(g)
                hi, lo = split_f64_to_ds_f32(v)
                @printf(io, "    DsF32::new(%.9e_f32, %.9e_f32)%s\n", hi, lo, i < length(g) ? "," : "")
            end
            println(io, "];\n")
        end

        n_fin = has_final ? res.stages[end].n_taps : 0
        if has_final
            hf = res.stages[end].taps_f64
            println(io, "pub const FINAL_TAPS_DS: [DsF32; ", n_fin, "] = [")
            for (i, v) in enumerate(hf)
                hi, lo = split_f64_to_ds_f32(v)
                @printf(io, "    DsF32::new(%.9e_f32, %.9e_f32)%s\n", hi, lo, i < n_fin ? "," : "")
            end
            println(io, "];\n")
        end

        println(io, "#[inline]\nfn push_and_dot<const N: usize>(delay: &mut [DsF32; N], coeffs: &[DsF32; N], x: DsF32) -> DsF32 {")
        println(io, "    let mut i = N - 1;\n    while i > 0 { delay[i] = delay[i - 1]; i -= 1; }\n    delay[0] = x;")
        println(io, "    let mut acc = DsF32::ZERO;\n    for (&d, &c) in delay.iter().zip(coeffs.iter()) { acc = ds_add(acc, ds_mul(d, c)); }\n    acc\n}\n")
        println(io, "#[inline]\nfn push_delay<const N: usize>(delay: &mut [DsF32; N], x: DsF32) -> DsF32 {")
        println(io, "    let mut i = N - 1;\n    while i > 0 { delay[i] = delay[i - 1]; i -= 1; }\n    delay[0] = x;\n    delay[N - 1]\n}\n")

        println(io, "#[derive(Clone, Debug)]\npub struct ", sname, " {")
        for s in 1:n_hb
            println(io, "    do", s, ": [DsF32; ", 2 * ks[s], "],\n    de", s, ": [DsF32; ", ks[s] + 1, "],")
        end
        has_final && println(io, "    df: [DsF32; ", n_fin, "],")
        println(io, "}\nimpl Default for ", sname, " { fn default() -> Self { Self::new() } }")
        println(io, "impl ", sname, " {\n    pub const fn new() -> Self {\n        Self {")
        for s in 1:n_hb
            println(io, "            do", s, ": [DsF32::ZERO; ", 2 * ks[s], "], de", s, ": [DsF32::ZERO; ", ks[s] + 1, "],")
        end
        has_final && println(io, "            df: [DsF32::ZERO; ", n_fin, "],")
        println(io, "        }\n    }")
        println(io, "    pub fn process_block_ds(&mut self, input: &[DsF32; ", M, "]) -> DsF32 {")
        println(io, "        let b0 = *input;")
        for s in 1:n_hb
            out_len = M >> s
            println(io, "        let mut b", s, " = [DsF32::ZERO; ", out_len, "];")
            println(io, "        for i in 0..", out_len, " {")
            println(io, "            let o = push_and_dot(&mut self.do", s, ", &HB", s, "_ODD_DS, b", s - 1, "[2 * i]);")
            println(io, "            let e = push_delay(&mut self.de", s, ", b", s - 1, "[2 * i + 1]);")
            println(io, "            b", s, "[i] = ds_add(o, DsF32::new(e.hi * 0.5_f32, e.lo * 0.5_f32));")
            println(io, "        }")
        end
        if has_final
            println(io, "        push_and_dot(&mut self.df, &FINAL_TAPS_DS, b", n_hb, "[0])")
        else
            println(io, "        b", n_hb, "[0]")
        end
        println(io, "    }")
        println(io, "    pub fn process_block_f32(&mut self, input: &[f32; ", M, "]) -> f32 {")
        println(io, "        let mut ds_in = [DsF32::ZERO; ", M, "];")
        println(io, "        for i in 0..", M, " { ds_in[i] = DsF32::from_f32(input[i]); }")
        println(io, "        self.process_block_ds(&ds_in).hi\n    }\n}")
    end
    return String(out_path)
end

end # module MultistageDecimator
