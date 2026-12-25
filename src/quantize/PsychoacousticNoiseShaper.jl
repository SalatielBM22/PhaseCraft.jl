# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module PsychoacousticNoiseShaper

using Clarabel
using JuMP
using LinearAlgebra
using Printf
using ..SpectralFFTL: SpectralWorkspace, next_pow2, eval_freq_response!
using ..FixedPoint: QFormatSpec, quantize_qmn
using ..PhaseEngine: SchurCohnCertification, certify_minphase_auto
using ..ContinuousBounds: ContinuousBandBound, bound_fir_band_continuous
using ..CodegenCommon: validate_spdx_license, sanitize_pascal_ident

export NoiseShaperSpec,
    NoiseShaperResult,
    psychoacoustic_weight_curve,
    design_pcm_noise_shaper,
    requantize_pcm_shaped,
    export_rust_pcm_noise_shaper

"""
    NoiseShaperSpec

Specification for convex synthesis of a monic FIR error-feedback Noise Transfer Function (NTF)
`H_NTF(z) = 1 + sum_{k=1}^K c_k z^{-k}` for PCM requantization with 2-LSB TPDF dither
(Lipshitz, Wannamaker & Vanderkooy, 1992; Laakso & Hartimo, 1992; Goulart & Chen, 2026).

Scope note: Strictly targets linear error-feedback PCM requantization (`16..24`-bit); nonlinear
1-bit Sigma-Delta (DSD) modulators are intentionally outside this convex formulation.
"""
struct NoiseShaperSpec
    fs_hz::Float64
    order::Int
    max_ntf_gain_db::Float64
    max_unweighted_noise_db::Float64
    weight_profile::Symbol
    audible_band_hz::Tuple{Float64,Float64}
    coeff_format::Union{Nothing,QFormatSpec}
    custom_weight_fn::Union{Nothing,Function}

    function NoiseShaperSpec(
        fs_hz::Real,
        order::Int;
        max_ntf_gain_db::Real=14.0,
        max_unweighted_noise_db::Real=12.0,
        weight_profile::Symbol=:terhardt_quiet,
        audible_band_hz::Tuple{Real,Real}=(20.0, 20_000.0),
        coeff_format::Union{Nothing,QFormatSpec}=nothing,
        custom_weight_fn::Union{Nothing,Function}=nothing,
    )
        fs = Float64(fs_hz)
        (isfinite(fs) && fs >= 8_000.0) || throw(ArgumentError("fs_hz must be finite and >= 8000 Hz"))
        1 <= order <= 16 || throw(ArgumentError("Noise shaper FIR order must lie in 1..16 (got $order)"))
        gmax = Float64(max_ntf_gain_db)
        (isfinite(gmax) && 1.0 <= gmax <= 30.0) ||
            throw(ArgumentError("max_ntf_gain_db must lie in [1.0, 30.0] dB"))
        pmax = Float64(max_unweighted_noise_db)
        (pmax == Inf || (isfinite(pmax) && pmax > 0.1)) ||
            throw(ArgumentError("max_unweighted_noise_db must be > 0.1 dB or Inf"))
        weight_profile in (:terhardt_quiet, :psychoacoustic_f, :audible_band, :custom) ||
            throw(ArgumentError("weight_profile must be :terhardt_quiet, :psychoacoustic_f, :audible_band, or :custom"))
        weight_profile == :custom && custom_weight_fn === nothing &&
            throw(ArgumentError("weight_profile=:custom requires custom_weight_fn"))
        f_lo, f_hi = Float64(audible_band_hz[1]), Float64(audible_band_hz[2])
        (0.0 < f_lo < f_hi) || throw(ArgumentError("audible_band_hz must satisfy 0 < f_lo < f_hi"))
        return new(fs, order, gmax, pmax, weight_profile, (f_lo, f_hi), coeff_format, custom_weight_fn)
    end
end

struct NoiseShaperResult
    spec::NoiseShaperSpec
    ntf_taps_f64::Vector{Float64}
    feedback_coeffs_f64::Vector{Float64}
    ntf_taps_quantized::Union{Nothing,Vector{Float64}}
    ntf_continuous_bound::ContinuousBandBound
    peak_ntf_gain_continuous_db::Float64
    unweighted_noise_power_db::Float64
    weighted_noise_gain_db::Float64
    sensitive_band_gain_db::Float64
    audible_band_gain_db::Float64
    jensen_log_integral::Float64
    schur_cohn::SchurCohnCertification
    quantized_schur_cohn::Union{Nothing,SchurCohnCertification}
end

"""
    psychoacoustic_weight_curve(freqs_hz; profile=:terhardt_quiet, audible_band_hz=(20.0, 20_000.0),
                                custom_weight_fn=nothing) -> Vector{Float64}

Evaluate a strictly positive perceptual noise-weighting curve `W(f)` (mean-normalized to `1.0`):
* `:terhardt_quiet` (and compatibility alias `:psychoacoustic_f`): Terhardt (1979, *Hearing Res.*
  1(2):155–182, Eq. 1) inverse threshold-in-quiet approximation clamped to a `-60 dB` (`1e-6`)
  floor — NOT an ISO 226:2023 table lookup or Wannamaker (1992) F-weighting.
* `:audible_band`: flat high weight over `audible_band_hz` with smooth roll-off above it.
* `:custom`: evaluates `custom_weight_fn(f)` clamped to `>= 1e-6`.
"""
function psychoacoustic_weight_curve(
    freqs_hz::AbstractVector{<:Real};
    profile::Symbol=:terhardt_quiet,
    audible_band_hz::Tuple{Float64,Float64}=(20.0, 20_000.0),
    custom_weight_fn::Union{Nothing,Function}=nothing,
)::Vector{Float64}
    n = length(freqs_hz)
    n >= 2 || throw(ArgumentError("freqs_hz must have at least 2 points"))
    w = Vector{Float64}(undef, n)
    if profile == :custom
        custom_weight_fn !== nothing || throw(ArgumentError("custom_weight_fn required"))
        @inbounds for i in 1:n
            val = Float64(custom_weight_fn(Float64(freqs_hz[i])))
            (isfinite(val) && val >= 0.0) || throw(ArgumentError("custom_weight_fn returned invalid weight $val"))
            w[i] = max(val, 1e-6)
        end
    elseif profile == :audible_band
        f_lo, f_hi = audible_band_hz
        @inbounds for i in 1:n
            f = Float64(freqs_hz[i])
            if f_lo <= f <= f_hi
                w[i] = 1.0
            elseif f < f_lo
                w[i] = max(1e-3, (f / f_lo)^2)
            else
                u = clamp((f - f_hi) / max(0.15 * f_hi, 1_500.0), 0.0, 1.0)
                taper = 0.5 * (1.0 + cos(π * u))
                w[i] = 1e-6 + (1.0 - 1e-6) * taper * taper
            end
        end
    elseif profile in (:terhardt_quiet, :psychoacoustic_f)
        # Terhardt (1979, Eq. 1) threshold-in-quiet minimum (~ -4.98 dB near 3.32 kHz);
        # fk clamped to [0.02, 20.0] smoothly saturates at the -60 dB (1e-6) floor above ~15.3 kHz.
        terhardt_db(fk) = 3.64 * fk^(-0.8) - 6.5 * exp(-0.6 * (fk - 3.3)^2) + 1e-3 * fk^4
        t_min = minimum(terhardt_db, range(2.5, 4.5; length=401))
        @inbounds for i in 1:n
            fk = clamp(Float64(freqs_hz[i]) / 1_000.0, 0.02, 20.0)
            rel_db = clamp(terhardt_db(fk) - t_min, 0.0, 60.0)
            w[i] = max(10.0^(-rel_db / 10.0), 1e-6)
        end
    else
        throw(ArgumentError("Unsupported weight_profile :$profile"))
    end
    mean_w = sum(w) / Float64(n)
    w ./= max(mean_w, 1e-30)
    return w
end

"""
    design_pcm_noise_shaper(spec::NoiseShaperSpec; n_grid=0) -> NoiseShaperResult

Synthesize a globally optimal monic FIR error-feedback PCM noise shaper via convex SOCP
(`JuMP + Clarabel`) minimizing perceptually weighted quantization noise power subject to:
* Hard out-of-band NTF magnitude ceiling `|H_NTF(e^{jω})| <= G_max` across `[0, π]`;
* Optional total unweighted noise power ceiling `1 + ||c||_2^2 <= P_max`.

Independently certifies the realized `H_NTF(z)` (and quantized realization if `coeff_format` is
set) via `ContinuousBounds.bound_fir_band_continuous` (strict continuous peak bound across all
`ω ∈ [0, π]`), `BigFloat(256)` Schur–Cohn minimum-phase optimality (zero excess Jensen integral),
and band-averaged noise reduction metrics.
"""
function design_pcm_noise_shaper(
    spec::NoiseShaperSpec;
    n_grid::Int=0,
)::NoiseShaperResult
    K = spec.order
    M = n_grid > 0 ? max(n_grid, 256) : max(512, 64 * K)
    omegas = Float64[Float64(π) * Float64(i - 1) / Float64(M - 1) for i in 1:M]
    freqs = Float64[w * spec.fs_hz / (2.0 * Float64(π)) for w in omegas]
    W = psychoacoustic_weight_curve(
        freqs;
        profile=spec.weight_profile,
        audible_band_hz=spec.audible_band_hz,
        custom_weight_fn=spec.custom_weight_fn,
    )
    # Trapezoidal quadrature weights on [0, pi]
    trap = fill(1.0, M)
    trap[1] = 0.5
    trap[M] = 0.5
    wt = W .* trap
    wt ./= sum(wt)

    g_max_lin = 10.0^(spec.max_ntf_gain_db / 20.0)
    g_solver = 0.99 * g_max_lin # slight backoff so continuous envelope stays <= max_ntf_gain_db

    model = Model(Clarabel.Optimizer)
    set_silent(model)
    @variable(model, c[1:K])
    @variable(model, t >= 0.0)

    re_expr = Vector{AffExpr}(undef, M)
    im_expr = Vector{AffExpr}(undef, M)
    for i in 1:M
        w = omegas[i]
        re_expr[i] = 1.0 + sum(cos(Float64(k) * w) * c[k] for k in 1:K)
        im_expr[i] = -sum(sin(Float64(k) * w) * c[k] for k in 1:K)
        @constraint(model, AffExpr[AffExpr(g_solver), re_expr[i], im_expr[i]] in SecondOrderCone())
    end
    soc_obj = AffExpr[AffExpr(0.0, t => 1.0)]
    for i in 1:M
        sw = sqrt(wt[i])
        push!(soc_obj, sw * re_expr[i])
        push!(soc_obj, sw * im_expr[i])
    end
    @constraint(model, soc_obj in SecondOrderCone())

    if isfinite(spec.max_unweighted_noise_db)
        p_max = 10.0^(spec.max_unweighted_noise_db / 10.0)
        soc_pow = AffExpr[AffExpr(sqrt(max(p_max - 1.0, 1e-12)))]
        for k in 1:K
            push!(soc_pow, AffExpr(0.0, c[k] => 1.0))
        end
        @constraint(model, soc_pow in SecondOrderCone())
    end
    @objective(model, Min, t)
    optimize!(model)

    st = termination_status(model)
    st in (MOI.OPTIMAL, MOI.ALMOST_OPTIMAL) ||
        throw(ErrorException("Clarabel failed to solve PCM noise-shaper SOCP (status=$st)"))

    c_opt = Float64[value(c[k]) for k in 1:K]
    h_ntf = vcat(1.0, c_opt)

    # Independent Gate 3 verification on dense grid + continuous peak bound + BigFloat(256) Schur-Cohn
    n_eval = next_pow2(max(8192, 256 * (K + 1)))
    ws = SpectralWorkspace(n_eval)
    H_ntf = eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, h_ntf)
    f_eval = Float64[(k - 1) * spec.fs_hz / n_eval for k in 1:(ws.n_rfft)]
    W_eval = psychoacoustic_weight_curve(
        f_eval;
        profile=spec.weight_profile,
        audible_band_hz=spec.audible_band_hz,
        custom_weight_fn=spec.custom_weight_fn,
    )
    tr_e = fill(1.0, ws.n_rfft)
    tr_e[1] = 0.5
    tr_e[ws.n_rfft] = 0.5
    p_weighted = sum(W_eval[k] * tr_e[k] * abs2(H_ntf[k]) for k in 1:(ws.n_rfft)) /
                 sum(W_eval[k] * tr_e[k] for k in 1:(ws.n_rfft))
    weighted_gain_db = 10.0 * log10(max(p_weighted, 1e-30))

    sens_idx = findall(f -> 1_000.0 <= f <= min(6_000.0, 0.45 * spec.fs_hz), f_eval)
    sens_pow = isempty(sens_idx) ? 1.0 : sum(abs2(H_ntf[k]) for k in sens_idx) / length(sens_idx)
    sens_gain_db = 10.0 * log10(max(sens_pow, 1e-30))

    aud_hi = min(spec.audible_band_hz[2], 0.45 * spec.fs_hz)
    aud_idx = findall(f -> spec.audible_band_hz[1] <= f <= aud_hi, f_eval)
    aud_pow = isempty(aud_idx) ? 1.0 : sum(abs2(H_ntf[k]) for k in aud_idx) / length(aud_idx)
    aud_gain_db = 10.0 * log10(max(aud_pow, 1e-30))

    # Jensen / Szego / Gerzon & Craven (1989) conservation integral: (1/pi) * int_0^pi ln|H_NTF(w)| dw (== 0 iff min-phase)
    jensen = sum(tr_e[k] * log(max(abs(H_ntf[k]), 1e-30)) for k in 1:(ws.n_rfft)) / Float64(ws.n_rfft - 1)

    cbound = bound_fir_band_continuous(h_ntf, 0.0, Float64(π); n_fft=n_eval)
    unweighted_db = 10.0 * log10(sum(abs2, h_ntf))
    sc = certify_minphase_auto(h_ntf)

    h_q = nothing
    sc_q = nothing
    if spec.coeff_format !== nothing
        c_q, _ = quantize_qmn(c_opt, spec.coeff_format)
        h_q = vcat(1.0, c_q)
        sc_q = certify_minphase_auto(h_q)
    end

    return NoiseShaperResult(
        spec, h_ntf, c_opt, h_q, cbound,
        cbound.continuous_upper_db, unweighted_db,
        weighted_gain_db, sens_gain_db, aud_gain_db, jensen, sc, sc_q,
    )
end

# SplitMix64 PRNG (Steele, Lea & Flood, 2014, OOPSLA, DOI:10.1145/2660193.2660195)
@inline function _splitmix64_next(state::UInt64)::Tuple{UInt64,UInt64}
    s = state + 0x9e3779b97f4a7c15
    z = s
    z = (z ⊻ (z >> 30)) * 0xbf58476d1ce4e5b9
    z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb
    z = z ⊻ (z >> 31)
    return s, z
end

@inline _u64_to_unit_f64(z::UInt64)::Float64 = Float64(z >> 11) * ldexp(1.0, -53)

"""
    requantize_pcm_shaped(x, feedback_coeffs, target_bits; seed=UInt64(20261217), dither=true) -> (y_int, y_norm)

Time-domain PCM requantizer with 2-LSB peak-to-peak TPDF dither (`SplitMix64`, Steele, Lea & Flood 2014,
bit-exact with `export_rust_pcm_noise_shaper`), monic error feedback `H_NTF(z) = 1 + sum c_k z^{-k}`
(`v[n] = x[n] + sum c_k e[n - k]`, `e[n] = y[n] - v[n]`), and explicit two's-complement saturation
`[-2^(B-1), 2^(B-1)-1]`.
"""
function requantize_pcm_shaped(
    x::AbstractVector{<:Real},
    feedback_coeffs::AbstractVector{<:Real},
    target_bits::Int;
    seed::UInt64=UInt64(20261217),
    dither::Bool=true,
)::Tuple{Vector{Int32},Vector{Float64}}
    8 <= target_bits <= 24 || throw(ArgumentError("target_bits must lie in 8..24"))
    c = Float64.(feedback_coeffs)
    K = length(c)
    scale = ldexp(1.0, target_bits - 1)
    inv_scale = ldexp(1.0, -(target_bits - 1))
    q_min = -Float64(Int64(1) << (target_bits - 1))
    q_max = Float64((Int64(1) << (target_bits - 1)) - 1)

    n = length(x)
    y_int = Vector{Int32}(undef, n)
    y_norm = Vector{Float64}(undef, n)
    err_hist = zeros(Float64, K)
    rng_state = seed

    @inbounds for i in 1:n
        v_lsb = Float64(x[i]) * scale
        for k in 1:K
            v_lsb += c[k] * err_hist[k]
        end
        d_lsb = 0.0
        if dither
            rng_state, z1 = _splitmix64_next(rng_state)
            rng_state, z2 = _splitmix64_next(rng_state)
            d_lsb = _u64_to_unit_f64(z1) - _u64_to_unit_f64(z2)
        end
        q_lsb = clamp(round(v_lsb + d_lsb, RoundNearest), q_min, q_max)
        e_lsb = q_lsb - v_lsb
        for k in K:-1:2
            err_hist[k] = err_hist[k - 1]
        end
        K >= 1 && (err_hist[1] = e_lsb)
        y_int[i] = Int32(q_lsb)
        y_norm[i] = q_lsb * inv_scale
    end
    return y_int, y_norm
end

"""
    export_rust_pcm_noise_shaper(res::NoiseShaperResult, out_path; target_bits=16,
                                 struct_name="PcmNoiseShaper", spdx_license="MPL-2.0") -> String

Emit a standalone `#![no_std]`, `#![forbid(unsafe_code)]`, zero-allocation Rust Edition 2024
PCM error-feedback noise shaper with deterministic `SplitMix64` 2-LSB TPDF dither and explicit
saturation, bit-exact (`0 LSB`) against `requantize_pcm_shaped` for identical seeds.
"""
function export_rust_pcm_noise_shaper(
    res::NoiseShaperResult,
    out_path::AbstractString;
    target_bits::Int=16,
    struct_name::AbstractString="PcmNoiseShaper",
    spdx_license::AbstractString="MPL-2.0",
)::String
    8 <= target_bits <= 24 || throw(ArgumentError("target_bits must lie in 8..24"))
    spdx = validate_spdx_license(spdx_license)
    sname = sanitize_pascal_ident(struct_name)
    c = res.feedback_coeffs_f64
    K = length(c)
    q_min = -(Int64(1) << (target_bits - 1))
    q_max = (Int64(1) << (target_bits - 1)) - 1

    mkpath(dirname(abspath(out_path)))
    open(out_path, "w") do io
        # REUSE-IgnoreStart
        println(io, "// SPDX-License-Identifier: ", spdx)
        # REUSE-IgnoreEnd
        println(io, "// Auto-generated by PhaseCraft (PsychoacousticNoiseShaper, Rust 2024, PCM + 2-LSB TPDF)")
        println(io, "#![no_std]")
        println(io, "#![forbid(unsafe_code)]")
        println(io)
        println(io, "pub const SAMPLE_RATE_HZ: u64 = ", round(Int, res.spec.fs_hz), ";")
        println(io, "pub const TARGET_PCM_BITS: u32 = ", target_bits, ";")
        println(io, "pub const SHAPER_ORDER: usize = ", K, ";")
        println(io, "pub const PCM_SCALE: f64 = ", Float64(Int64(1) << (target_bits - 1)), "_f64;")
        println(io, "pub const PCM_MIN_LSB: f64 = ", Float64(q_min), "_f64;")
        println(io, "pub const PCM_MAX_LSB: f64 = ", Float64(q_max), "_f64;")
        println(io, "pub const FEEDBACK_COEFFS_F64: [f64; ", K, "] = [")
        for (i, v) in enumerate(c)
            @printf(io, "    %.17e_f64%s\n", v, i < K ? "," : "")
        end
        println(io, "];")
        println(io)
        println(io, "#[inline]")
        println(io, "fn splitmix64_next(state: &mut u64) -> u64 {")
        println(io, "    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);")
        println(io, "    let mut z = *state;")
        println(io, "    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);")
        println(io, "    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);")
        println(io, "    z ^ (z >> 31)")
        println(io, "}")
        println(io)
        println(io, "#[inline]")
        println(io, "fn u64_to_unit_f64(z: u64) -> f64 {")
        println(io, "    ((z >> 11) as f64) * (1.0_f64 / 9007199254740992.0_f64)")
        println(io, "}")
        println(io)
        println(io, "/// Pure-`core` (`#![no_std]`) IEEE 754 roundTiesToEven matching ABNT NBR 5891:2014.")
        println(io, "#[inline]")
        println(io, "fn round_ties_even_core(x: f64) -> f64 {")
        println(io, "    const TWO52: f64 = 4503599627370496.0_f64;")
        println(io, "    if x >= TWO52 || x <= -TWO52 {")
        println(io, "        x")
        println(io, "    } else if x >= 0.0_f64 {")
        println(io, "        (x + TWO52) - TWO52")
        println(io, "    } else {")
        println(io, "        (x - TWO52) + TWO52")
        println(io, "    }")
        println(io, "}")
        println(io)
        println(io, "#[derive(Clone, Debug)]")
        println(io, "pub struct ", sname, " {")
        println(io, "    err_hist: [f64; ", K, "],")
        println(io, "    rng_state: u64,")
        println(io, "}")
        println(io)
        println(io, "impl ", sname, " {")
        println(io, "    pub const fn new(seed: u64) -> Self {")
        println(io, "        Self { err_hist: [0.0_f64; ", K, "], rng_state: seed }")
        println(io, "    }")
        println(io, "    pub fn reset(&mut self, seed: u64) {")
        println(io, "        self.err_hist.fill(0.0_f64);")
        println(io, "        self.rng_state = seed;")
        println(io, "    }")
        println(io, "    pub fn process_sample(&mut self, x: f64, dither: bool) -> i32 {")
        println(io, "        let x_clean = if x.is_finite() { x } else { 0.0_f64 };")
        println(io, "        let mut v_lsb = x_clean * PCM_SCALE;")
        println(io, "        for k in 0..SHAPER_ORDER { v_lsb += FEEDBACK_COEFFS_F64[k] * self.err_hist[k]; }")
        println(io, "        let d_lsb = if dither {")
        println(io, "            let z1 = splitmix64_next(&mut self.rng_state);")
        println(io, "            let z2 = splitmix64_next(&mut self.rng_state);")
        println(io, "            u64_to_unit_f64(z1) - u64_to_unit_f64(z2)")
        println(io, "        } else { 0.0_f64 };")
        println(io, "        let q_lsb = round_ties_even_core(v_lsb + d_lsb).clamp(PCM_MIN_LSB, PCM_MAX_LSB);")
        println(io, "        let e_lsb = q_lsb - v_lsb;")
        println(io, "        let mut k = SHAPER_ORDER;")
        println(io, "        while k > 1 { k -= 1; self.err_hist[k] = self.err_hist[k - 1]; }")
        println(io, "        self.err_hist[0] = e_lsb;")
        println(io, "        q_lsb as i32")
        println(io, "    }")
        println(io, "    pub fn process_block(&mut self, input: &[f64], output: &mut [i32], dither: bool) {")
        println(io, "        for (&x, y) in input.iter().zip(output.iter_mut()) { *y = self.process_sample(x, dither); }")
        println(io, "    }")
        println(io, "}")
    end
    return String(out_path)
end

end # module PsychoacousticNoiseShaper
