# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module MultistageCascade

using Printf
using ..FixedPoint: QFormatSpec, compute_l1_acc_bits, estimate_dsp_slices
using ..FilipRemez: RemezBand, design_filip_remez
using ..HalfBandAndCIC: design_halfband_vaidyanathan_nguyen
using ..ContinuousBounds: ContinuousBandBound, bound_fir_band_continuous_hz
using ..ManifestV0Exporter: DEFAULT_MANIFEST_SCHEMA_PATH, ParhiScheduleSpec, ParhiFoldedEdge,
    SiliconResourceBudget, ManifestBankSpec, OracleProvenanceSpec, quantize_taps_to_int64, build_manifest_v0
using ..CodegenCommon: validate_spdx_license, sanitize_pascal_ident
using ..CodegenRustDoubleSingle: split_f64_to_ds_f32, _emit_ds_preamble

export MultistageUpsamplerSpec,
    CascadeStageResult,
    MultistageCascadeResult,
    design_kaiser_halfband_high_precision,
    design_multistage_upsampler,
    eval_cascade_bigfloat_response, apply_multistage_upsampler_bigfloat,
    cascade_to_manifest_v0,
    export_rust_multistage_cascade_ds

"""
    MultistageUpsamplerSpec

Specification for a multistage power-of-two (`×2..×32`) high-rejection 1D FIR upsampling cascade
(Vaidyanathan, 1993):
* **Stage 0 (base rate `1× fs_in`):** narrow-transition shaping filter (`:kaiser` using
  `BigFloat(256)` Bessel `I_0` for `> 200 dB`, `:remez`, or `:custom` taps).
* **Stages 1..K (`×2` half-band chain):** progressively shorter exact structural-zero half-band
  interpolators (`N_s = 4K_s - 1`, ~50% exact zeros) rejecting all higher-order spectral images.
"""
struct MultistageUpsamplerSpec
    fs_in_hz::Float64
    upsample_factor::Int
    f_pass_hz::Float64
    f_stop_stage0_hz::Float64
    target_stopband_db::Float64
    stage0_method::Symbol
    stage0_taps::Int
    halfband_method::Symbol
    custom_stage0_taps::Union{Nothing,Vector{Float64}}

    function MultistageUpsamplerSpec(
        fs_in_hz::Real,
        upsample_factor::Int;
        f_pass_hz::Union{Nothing,Real}=nothing,
        f_stop_stage0_hz::Union{Nothing,Real}=nothing,
        target_stopband_db::Real=215.0,
        stage0_method::Symbol=:kaiser,
        stage0_taps::Int=0,
        halfband_method::Symbol=:kaiser,
        custom_stage0_taps::Union{Nothing,AbstractVector{<:Real}}=nothing,
    )
        fs = Float64(fs_in_hz)
        (isfinite(fs) && fs > 0.0) || throw(ArgumentError("fs_in_hz must be finite and > 0"))
        upsample_factor in (2, 4, 8, 16, 32) ||
            throw(ArgumentError("upsample_factor must be a power of two in {2, 4, 8, 16, 32}"))
        fp = f_pass_hz === nothing ? 0.4535 * fs : Float64(f_pass_hz)
        fs0 = f_stop_stage0_hz === nothing ? 0.4995 * fs : Float64(f_stop_stage0_hz)
        (isfinite(fp) && isfinite(fs0) && 0.0 < fp < fs0 < 0.5 * fs) ||
            throw(ArgumentError("Require 0 < f_pass_hz < f_stop_stage0_hz < fs_in_hz/2"))
        adb = Float64(target_stopband_db)
        (isfinite(adb) && 40.0 <= adb <= 260.0) ||
            throw(ArgumentError("target_stopband_db must lie in [40, 260] dB"))
        stage0_method in (:kaiser, :remez, :custom) ||
            throw(ArgumentError("stage0_method must be :kaiser, :remez, or :custom"))
        halfband_method in (:kaiser, :remez) ||
            throw(ArgumentError("halfband_method must be :kaiser or :remez"))
        stage0_taps >= 0 || throw(ArgumentError("stage0_taps must be >= 0"))
        c0 = nothing
        if stage0_method == :custom
            custom_stage0_taps !== nothing && !isempty(custom_stage0_taps) ||
                throw(ArgumentError("stage0_method=:custom requires non-empty custom_stage0_taps"))
            c0 = Float64.(custom_stage0_taps)
            all(isfinite, c0) || throw(ArgumentError("custom_stage0_taps must be finite"))
        end
        return new(fs, upsample_factor, fp, fs0, adb, stage0_method, stage0_taps, halfband_method, c0)
    end
end

struct CascadeStageResult
    stage_index::Int
    kind::Symbol
    rate_in_hz::Float64
    rate_out_hz::Float64
    taps_f64::Vector{Float64}
    n_taps::Int
    nonzero_taps::Int
    stopband_continuous_bound::ContinuousBandBound
end

struct MultistageCascadeResult
    spec::MultistageUpsamplerSpec
    fs_out_hz::Float64
    stages::Vector{CascadeStageResult}
    total_group_delay_out_samples::Float64
    composite_passband_ripple_db::Float64
    composite_base_stopband_atten_db::Float64
    composite_worst_image_atten_db::Float64
    per_image_atten_db::Vector{Float64}
    oracle_bits::Int
end

# Taps as delivered: every metric of a cascade is measured on them
_as_delivered(h, q) = q === nothing ? h : quantize_taps_to_int64(h, q) ./ exp2(q.frac_bits)

function _bessel_i0_bigfloat(x::BigFloat)::BigFloat
    half_x2 = (x * x) / BigFloat(4)
    term, acc, k = one(BigFloat), one(BigFloat), 1
    while k <= 200
        term = term * half_x2 / BigFloat(k * k)
        acc += term
        abs(term) <= eps(BigFloat) * abs(acc) && break
        k += 1
    end
    return acc
end

function _kaiser_window_bf(n_taps::Int, beta::Float64; bits::Int=256)::Vector{Float64}
    return setprecision(BigFloat, bits) do
        b = BigFloat(beta)
        inv_i0 = one(BigFloat) / _bessel_i0_bigfloat(b)
        M = BigFloat(n_taps - 1) / BigFloat(2)
        w = Vector{Float64}(undef, n_taps)
        for i in 1:n_taps
            r = M == 0 ? zero(BigFloat) : (BigFloat(i - 1) - M) / M
            arg = one(BigFloat) - r * r
            w[i] = Float64(_bessel_i0_bigfloat(arg <= 0 ? zero(BigFloat) : b * sqrt(arg)) * inv_i0)
        end
        w
    end
end

@inline function _kaiser_beta_from_db(a::Float64)::Float64
    return a > 50.0 ? 0.1102 * (a - 8.7) : (a >= 21.0 ? 0.5842 * (a - 21.0)^0.4 + 0.07886 * (a - 21.0) : 0.0)
end

function _design_kaiser_lpf_bf(n_taps::Int, fc_norm::Float64, beta::Float64; bits::Int=256)::Vector{Float64}
    win = _kaiser_window_bf(n_taps, beta; bits=bits)
    return setprecision(BigFloat, bits) do
        M, fc = BigFloat(n_taps - 1) / BigFloat(2), BigFloat(fc_norm)
        two_pi_fc = BigFloat(2) * BigFloat(π) * fc
        h_bf = Vector{BigFloat}(undef, n_taps)
        for i in 1:n_taps
            x = BigFloat(i - 1) - M
            s = x == 0 ? one(BigFloat) : sin(two_pi_fc * x) / (two_pi_fc * x)
            h_bf[i] = BigFloat(2) * fc * s * BigFloat(win[i])
        end
        dc = sum(h_bf)
        Float64[Float64(v / dc) for v in h_bf]
    end
end

"""
    design_kaiser_halfband_high_precision(wp_rad, target_atten_db; n_taps=0, bits=256) -> Vector{Float64}

Synthesize an exact structural-zero Type-I half-band FIR (`N = 4K - 1`, `h[2K] = 0.5`, exact `0.0`
at all other even 1-based indices) using `BigFloat(bits)` Kaiser–`I_0` windowing so ultra-deep
stopbands (`> 210 dB`) preserve exact half-band symmetry (`H(0) = 1`, `H(π) = 0`).
"""
function design_kaiser_halfband_high_precision(
    wp_rad::Float64,
    target_atten_db::Float64;
    n_taps::Int=0,
    bits::Int=256,
)::Vector{Float64}
    0.0 < wp_rad < 0.5 * Float64(π) || throw(ArgumentError("wp_rad must lie in (0, π/2)"))
    dw = Float64(π) - 2.0 * wp_rad
    a_design = target_atten_db + 12.0
    beta = _kaiser_beta_from_db(a_design)
    N = if n_taps > 0
        (n_taps >= 3 && mod(n_taps + 1, 4) == 0) ||
            throw(ArgumentError("Half-band n_taps must satisfy N = 4K - 1 (got $n_taps)"))
        n_taps
    else
        raw = ceil(Int, 1.12 * (a_design - 8.0) / (2.285 * dw)) + 1
        4 * max(2, cld(raw + 1, 4)) - 1
    end
    D = ((N + 1) >> 1) - 1 # 0-based center; 1-based center is 2K = D + 1
    win = _kaiser_window_bf(N, beta; bits=bits)
    return setprecision(BigFloat, bits) do
        h_bf = zeros(BigFloat, N)
        odd_sum = zero(BigFloat)
        for i in 1:2:N
            d = BigFloat(i - 1 - D)
            val = (sin(BigFloat(π) * d / BigFloat(2)) / (BigFloat(π) * d)) * BigFloat(win[i])
            h_bf[i] = val
            odd_sum += val
        end
        scale_odd = (BigFloat(1) / BigFloat(2)) / odd_sum
        h = zeros(Float64, N)
        h[D + 1] = 0.5
        for i in 1:2:N
            h[i] = Float64(h_bf[i] * scale_odd)
        end
        h
    end
end

function _eval_real_fir_bf(h_bf::Vector{BigFloat}, w_bf::BigFloat)::Tuple{BigFloat,BigFloat}
    re, im = zero(BigFloat), zero(BigFloat)
    @inbounds for i in eachindex(h_bf)
        hi = h_bf[i]
        hi == 0 && continue
        ang = -w_bf * BigFloat(i - 1)
        re += hi * cos(ang)
        im += hi * sin(ang)
    end
    return re, im
end

function _composite_mag(taps, rates_hz, f_hz::Real, bits::Int)::Float64
    return setprecision(BigFloat, bits) do
        w = BigFloat(2) * BigFloat(π) * BigFloat(f_hz)
        Float64(prod(hypot(_eval_real_fir_bf(BigFloat.(h), w / BigFloat(r))...) for (h, r) in zip(taps, rates_hz)))
    end
end

# Ripple and stopband (dB) of a cascade between the rates `fs_low` and `fs_high`, for the given taps of each stage.
# A Float64 grid, 8 points per lobe of the longest stage, finds the extremes of each band; BigFloat measures them there.
function _composite_audit(stages, taps, fs_low::Float64, fs_high::Float64, f_pass::Float64, f_stop::Float64, bits::Int)
    rates = [max(st.rate_in_hz, st.rate_out_hz) for st in stages]
    n_grid = max(257, 8 * maximum(length, taps) + 1)
    fast(f) = prod(abs(evalpoly(cispi(-2.0 * f / r), h)) for (h, r) in zip(taps, rates))
    function extreme_db(pick, lo, hi)
        grid = range(lo, hi; length=n_grid)
        return 20.0 * log10(max(_composite_mag(taps, rates, grid[pick(fast.(grid))], bits), 1e-30))
    end
    ripple = extreme_db(argmax, 0.0, f_pass) - extreme_db(argmin, 0.0, f_pass)
    base = -extreme_db(argmax, f_stop, 0.5 * fs_low)
    folds = [-extreme_db(argmax, max(0.5 * fs_low, m * fs_low - f_pass), min(0.5 * fs_high, m * fs_low + f_pass))
        for m in 1:(round(Int, fs_high / fs_low) >> 1)]
    return (ripple_db=ripple, base_db=base, folds_db=folds)
end

# (ripple, worst stopband) in dB of the integer taps of a manifest: with DS32 they are coarser than the design taps
function _manifest_metrics(res, fold_db::Float64, fs_low::Float64, fs_high::Float64, f_stop::Float64, q::QFormatSpec)
    taps = [_as_delivered(st.taps_f64, q) for st in res.stages]
    all(taps .== getfield.(res.stages, :taps_f64)) &&
        return res.composite_passband_ripple_db, min(res.composite_base_stopband_atten_db, fold_db)
    a = _composite_audit(res.stages, taps, fs_low, fs_high, res.spec.f_pass_hz, f_stop, res.oracle_bits)
    return a.ripple_db, min(a.base_db, minimum(a.folds_db))
end

"""
    eval_cascade_bigfloat_response(stages, fs_in_hz, freqs_hz; bits=256) -> Vector{Float64}

Evaluate the exact composite magnitude response `|H_0(e^{jω_0}) * prod_s H_s(e^{jω_s})|` of a
multistage upsampler in `BigFloat(bits)` with zero `Float64` FFT floor ceiling (accurate below `-280 dB`).
"""
function eval_cascade_bigfloat_response(stages::AbstractVector{CascadeStageResult}, fs_in_hz::Real,
    freqs_hz::AbstractVector{<:Real}; bits::Int=256)::Vector{Float64}
    rates = [Float64(st.rate_out_hz) for st in stages]
    return [_composite_mag([st.taps_f64 for st in stages], rates, f, bits) for f in freqs_hz]
end

"""
    design_multistage_upsampler(spec::MultistageUpsamplerSpec; oracle_bits=256) -> MultistageCascadeResult

Compile and independently certify a multistage upsampling cascade (`×2..×32`):
1. Synthesizes Stage 0 at `1× fs_in` and `log2(L)` exact half-band `×2` stages.
2. Certifies each individual stage's stopband via `ContinuousBounds`.
3. Evaluates the composite response across the passband, base stopband, and every spectral image
   band `[m*fs_in - f_pass, m*fs_in + f_pass]` (`m = 1..L/2`) in `BigFloat(oracle_bits)`.
With `coeff_format`, the taps are quantized first and steps 2 and 3 measure the quantized cascade.
"""
function design_multistage_upsampler(
    spec::MultistageUpsamplerSpec;
    oracle_bits::Int=256, coeff_format::Union{Nothing, QFormatSpec}=nothing,
)::MultistageCascadeResult
    fs_in, L = spec.fs_in_hz, spec.upsample_factor
    n_hb = trailing_zeros(L)
    fs_out = fs_in * L

    h0 = if spec.stage0_method == :custom
        copy(spec.custom_stage0_taps::Vector{Float64})
    elseif spec.stage0_method == :kaiser
        dw0 = 2π * (spec.f_stop_stage0_hz - spec.f_pass_hz) / fs_in
        a_des = spec.target_stopband_db + 12.0
        n0 = spec.stage0_taps > 0 ? spec.stage0_taps :
            begin
                raw = ceil(Int, 1.12 * (a_des - 8.0) / (2.285 * dw0)) + 1
                isodd(raw) ? raw : raw + 1
            end
        _design_kaiser_lpf_bf(n0, 0.5 * (spec.f_pass_hz + spec.f_stop_stage0_hz) / fs_in, _kaiser_beta_from_db(a_des); bits=oracle_bits)
    else
        wp0, ws0 = 2π * spec.f_pass_hz / fs_in, 2π * spec.f_stop_stage0_hz / fs_in
        n0 = spec.stage0_taps > 0 ? spec.stage0_taps :
            begin
                raw = ceil(Int, (spec.target_stopband_db - 8.0) / (2.285 * (ws0 - wp0))) + 1
                isodd(raw) ? raw : raw + 1
            end
        prec = spec.target_stopband_db > 130.0 ? oracle_bits : 0
        design_filip_remez(n0, [RemezBand(0.0, wp0, 1.0, 1.0), RemezBand(ws0, Float64(π), 0.0, 10.0)]; precision_bits=prec).taps_f64
    end
    h0 = _as_delivered(h0, coeff_format)
    sb0 = bound_fir_band_continuous_hz(h0, spec.f_stop_stage0_hz, 0.5 * fs_in, fs_in)
    stages = CascadeStageResult[
        CascadeStageResult(0, :stage0_base, fs_in, fs_in, h0, length(h0), count(!=(0.0), h0), sb0),
    ]

    for s in 1:n_hb
        r_in, r_out = fs_in * (1 << (s - 1)), fs_in * (1 << s)
        wp_rad = 2π * spec.f_pass_hz / r_out
        f_sb_lo = 0.5 * r_out - spec.f_pass_hz
        h_hb = if spec.halfband_method == :kaiser || spec.target_stopband_db > 150.0
            design_kaiser_halfband_high_precision(wp_rad, spec.target_stopband_db; bits=oracle_bits)
        else
            raw = ceil(Int, (spec.target_stopband_db - 8.0) / (2.285 * (Float64(π) - 2.0 * wp_rad))) + 1
            design_halfband_vaidyanathan_nguyen(4 * max(2, cld(raw + 1, 4)) - 1, wp_rad).taps
        end
        h_hb = _as_delivered(h_hb, coeff_format)
        sb_s = bound_fir_band_continuous_hz(h_hb, f_sb_lo, 0.5 * r_out, r_out)
        push!(stages, CascadeStageResult(s, :halfband_x2, r_in, r_out, h_hb, length(h_hb), count(!=(0.0), h_hb), sb_s))
    end

    gd_out = 0.5 * Float64(stages[1].n_taps - 1) * Float64(L)
    for s in 1:n_hb
        gd_out += 0.5 * Float64(stages[s + 1].n_taps - 1) * Float64(L >> s)
    end

    a = _composite_audit(stages, getfield.(stages, :taps_f64), fs_in, fs_out, spec.f_pass_hz, spec.f_stop_stage0_hz, oracle_bits)
    return MultistageCascadeResult(
        spec, fs_out, stages, gd_out,
        a.ripple_db, a.base_db, minimum(a.folds_db), a.folds_db, oracle_bits,
    )
end

"""
    apply_multistage_upsampler_bigfloat(res::MultistageCascadeResult, x; bits=256) -> Vector{BigFloat}

Exact `BigFloat(bits)` time-domain reference execution of the multistage upsampling cascade
(Stage 0 at `1×` followed by polyphase `×2` half-band stages).
"""
function apply_multistage_upsampler_bigfloat(
    res::MultistageCascadeResult,
    x::AbstractVector{<:Real};
    bits::Int=256,
)::Vector{BigFloat}
    return setprecision(BigFloat, bits) do
        sig = BigFloat.(x)
        h0 = BigFloat.(res.stages[1].taps_f64)
        cur = zeros(BigFloat, length(sig))
        for n in eachindex(sig)
            acc = zero(BigFloat)
            for k in 1:min(n, length(h0)); acc += sig[n - k + 1] * h0[k]; end
            cur[n] = acc
        end
        for s in 2:length(res.stages)
            hb = BigFloat.(res.stages[s].taps_f64)
            K = (length(hb) + 1) >> 2
            g = BigFloat[BigFloat(2) * hb[2 * r - 1] for r in 1:(2 * K)]
            nxt = zeros(BigFloat, 2 * length(cur))
            for m in eachindex(cur)
                acc_even = zero(BigFloat)
                for r in 1:min(m, 2 * K); acc_even += cur[m - r + 1] * g[r]; end
                nxt[2 * m - 1] = acc_even
                nxt[2 * m] = m >= K ? cur[m - K + 1] : zero(BigFloat)
            end
            cur = nxt
        end
        cur
    end
end

"""
    cascade_to_manifest_v0(res::MultistageCascadeResult; manifest_id="multistage_cascade_v0",
                           coeff_format=QFormatSpec(1, 31), input_format=QFormatSpec(1, 15),
                           output_format=QFormatSpec(1, 23)) -> Dict{String,Any}

Emit a schema-verified multi-bank `v0.1.0` coefficient manifest storing Stage 0 and every half-band
stage. For ultra-deep (`< -180 dB`) execution exceeding `Q1.31`, pair with `export_rust_multistage_cascade_ds`.
"""
function cascade_to_manifest_v0(
    res::MultistageCascadeResult;
    manifest_id::AbstractString="multistage_cascade_v0", project_scope::AbstractString="SHARED",
    coeff_format::QFormatSpec=QFormatSpec(1, 31),
    input_format::QFormatSpec=QFormatSpec(1, 15),
    output_format::QFormatSpec=QFormatSpec(1, 23),
    schema_path::AbstractString=DEFAULT_MANIFEST_SCHEMA_PATH,
)::Dict{String,Any}
    banks = ManifestBankSpec[]
    max_l1, total_mult = BigInt(0), 0
    for st in res.stages
        t_int = quantize_taps_to_int64(st.taps_f64, coeff_format)
        l1 = sum(abs(BigInt(t)) for t in t_int)
        l1 > max_l1 && (max_l1 = l1)
        total_mult += cld(st.nonzero_taps, 2)
        bid = st.stage_index == 0 ? "stage0_base" : "stage$(st.stage_index)_hb_x2"
        push!(banks, ManifestBankSpec(bid, "EVEN_SYMMETRIC", t_int))
    end
    acc_frac = input_format.frac_bits + coeff_format.frac_bits
    acc_frac <= 47 || throw(ArgumentError("input_format.frac_bits + coeff_format.frac_bits must be <= 47 for QFormatSpec"))
    min_acc = compute_l1_acc_bits(input_format.total_bits, max_l1)
    q_acc = QFormatSpec(max(2, min_acc - acc_frac), acc_frac)
    # Frozen v0.1.0 enum (see spec/README.md): stages may use Kaiser-windowed or Remez half-band synthesis.
    prov = OracleProvenanceSpec(
        "JULIA_BIGFLOAT", "0.1.0", res.oracle_bits, "VAIDYANATHAN_NGUYEN_HALF_BAND",
        "ROUND_HALF_TO_EVEN", 16, 20261217,
        _manifest_metrics(res, res.composite_worst_image_atten_db, res.spec.fs_in_hz, res.fs_out_hz, res.spec.f_stop_stage0_hz, coeff_format)...,
        nothing, 0.5, nothing,
    )
    parhi = ParhiScheduleSpec(
        "UNFOLDED_PARALLEL", 1, 1, nothing, 2, true, false,
        ParhiFoldedEdge[], [SiliconResourceBudget("XC7A50T", estimate_dsp_slices("XC7A50T", input_format.total_bits, coeff_format.total_bits, total_mult), 0)],
    )
    return build_manifest_v0(
        manifest_id=manifest_id, project_scope=project_scope, provenance=prov,
        topology="FIR_POLYPHASE", input_sample_rate_hz=round(Int, res.spec.fs_in_hz),
        output_sample_rate_hz=round(Int, res.fs_out_hz), fabric_clock_hz=max(round(Int, res.fs_out_hz), 12_288_000),
        input_format=input_format, coeff_format=coeff_format, accumulator_format=q_acc, output_format=output_format,
        rounding_mode="CONVERGENT_HALF_TO_EVEN", overflow_policy="SYMMETRIC_SATURATE",
        parhi_schedule=parhi, banks=banks, schema_path=schema_path,
    )
end

"""
    export_rust_multistage_cascade_ds(res::MultistageCascadeResult, out_path; struct_name="MultistageUpsamplerDs",
                                      spdx_license="MPL-2.0") -> String

Emit a standalone `#![no_std]`, `#![forbid(unsafe_code)]` Rust Edition 2024 chained multistage
upsampler (`×2..×32`) using ~48-bit Double-Single (`f32+f32`) Dekker/Joldes arithmetic and exact
zero-multiply half-band odd branches (`y_odd = delay[K - 1]`).
"""
function export_rust_multistage_cascade_ds(
    res::MultistageCascadeResult,
    out_path::AbstractString;
    struct_name::AbstractString="MultistageUpsamplerDs",
    spdx_license::AbstractString="MPL-2.0",
)::String
    spdx = validate_spdx_license(spdx_license)
    sname = sanitize_pascal_ident(struct_name)
    L = res.spec.upsample_factor
    n_hb = trailing_zeros(L)
    st0 = res.stages[1]

    mkpath(dirname(abspath(out_path)))
    open(out_path, "w") do io
        # REUSE-IgnoreStart
        println(io, "// SPDX-License-Identifier: ", spdx)
        # REUSE-IgnoreEnd
        println(io, "// Auto-generated by PhaseCraft (MultistageCascade, Rust 2024, Double-Single f32+f32)")
        println(io, "#![no_std]\n#![forbid(unsafe_code)]\n")
        println(io, "pub const UPSAMPLE_FACTOR: usize = ", L, ";")
        println(io, "pub const INPUT_SAMPLE_RATE_HZ: u64 = ", round(Int, res.spec.fs_in_hz), ";")
        println(io, "pub const OUTPUT_SAMPLE_RATE_HZ: u64 = ", round(Int, res.fs_out_hz), ";\n")
        _emit_ds_preamble(io, "")

        println(io, "pub const STAGE0_TAPS_DS: [DsF32; ", st0.n_taps, "] = [")
        for (i, v) in enumerate(st0.taps_f64)
            hi, lo = split_f64_to_ds_f32(v)
            @printf(io, "    DsF32::new(%.9e_f32, %.9e_f32)%s\n", hi, lo, i < st0.n_taps ? "," : "")
        end
        println(io, "];\n")

        ks = Int[]
        for s in 1:n_hb
            hb = res.stages[s + 1].taps_f64
            K = (length(hb) + 1) >> 2
            push!(ks, K)
            g = Float64[2.0 * hb[2 * r - 1] for r in 1:(2 * K)]
            println(io, "pub const HB", s, "_EVEN_DS: [DsF32; ", 2 * K, "] = [")
            for (i, v) in enumerate(g)
                hi, lo = split_f64_to_ds_f32(v)
                @printf(io, "    DsF32::new(%.9e_f32, %.9e_f32)%s\n", hi, lo, i < length(g) ? "," : "")
            end
            println(io, "];\n")
        end

        println(io, "#[inline]\nfn push_and_dot<const N: usize>(delay: &mut [DsF32; N], coeffs: &[DsF32; N], x: DsF32) -> DsF32 {")
        println(io, "    let mut i = N - 1;\n    while i > 0 { delay[i] = delay[i - 1]; i -= 1; }\n    delay[0] = x;")
        println(io, "    let mut acc = DsF32::ZERO;\n    for (&d, &c) in delay.iter().zip(coeffs.iter()) { acc = ds_add(acc, ds_mul(d, c)); }\n    acc\n}\n")
        println(io, "#[derive(Clone, Debug)]\npub struct ", sname, " {\n    d0: [DsF32; ", st0.n_taps, "],")
        for s in 1:n_hb; println(io, "    dhb", s, ": [DsF32; ", 2 * ks[s], "],"); end
        println(io, "}\nimpl Default for ", sname, " { fn default() -> Self { Self::new() } }")
        println(io, "impl ", sname, " {\n    pub const fn new() -> Self {\n        Self { d0: [DsF32::ZERO; ", st0.n_taps, "],")
        for s in 1:n_hb; println(io, "            dhb", s, ": [DsF32::ZERO; ", 2 * ks[s], "],"); end
        println(io, "        }\n    }")
        println(io, "    pub fn process_sample_ds(&mut self, x: DsF32) -> [DsF32; ", L, "] {")
        println(io, "        let b0 = [push_and_dot(&mut self.d0, &STAGE0_TAPS_DS, x)];")
        for s in 1:n_hb
            in_len, out_len, K = 1 << (s - 1), 1 << s, ks[s]
            println(io, "        let mut b", s, " = [DsF32::ZERO; ", out_len, "];")
            println(io, "        for i in 0..", in_len, " {")
            println(io, "            b", s, "[2 * i] = push_and_dot(&mut self.dhb", s, ", &HB", s, "_EVEN_DS, b", s - 1, "[i]);")
            println(io, "            b", s, "[2 * i + 1] = self.dhb", s, "[", K - 1, "];")
            println(io, "        }")
        end
        println(io, "        b", n_hb, "\n    }")
        println(io, "    pub fn process_sample_f32(&mut self, x: f32) -> [f32; ", L, "] {")
        println(io, "        let ys = self.process_sample_ds(DsF32::from_f32(x));")
        println(io, "        let mut out = [0.0_f32; ", L, "];")
        println(io, "        for i in 0..", L, " { out[i] = ys[i].hi; }\n        out\n    }\n}")
    end
    return String(out_path)
end

end # module MultistageCascade
