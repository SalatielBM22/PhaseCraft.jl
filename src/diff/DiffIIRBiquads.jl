# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module DiffIIRBiquads

using ForwardDiff
using LinearAlgebra
using Optim
using Printf
using Random
using ..SpectralFFTL: SpectralWorkspace, eval_freq_response!, next_pow2
using ..FixedPoint: QFormatSpec, quantize_qmn
using ..Synthesis: compute_erb_weights, makima_interp
using ..CodegenCommon: validate_spdx_license, sanitize_snake_ident

export BiquadSection,
    CytomicSVFSection,
    SOSFitResult,
    SOSCertification,
    sos_response,
    max_pole_radius,
    fit_sos_ddsp,
    fit_sos_ddsp_expanded,
    eval_sos_time_domain,
    eval_svf_time_domain,
    eval_sos_bigfloat_oracle,
    quantize_sos_fixed,
    certify_sos,
    export_sos_rust_const

"""DF-I biquad `(b0 + b1 z⁻¹ + b2 z⁻²) / (1 + a1 z⁻¹ + a2 z⁻²)`."""
struct BiquadSection
    b0::Float64
    b1::Float64
    b2::Float64
    a1::Float64
    a2::Float64
end

"""Cytomic (Simper) TPT SVF section: `g = tan(π fc/fs)`, `k = 1/Q`, output `m0 v0 + m1 v1 + m2 v2`."""
struct CytomicSVFSection
    fc_hz::Float64
    g::Float64
    k::Float64
    m0::Float64
    m1::Float64
    m2::Float64
end

"""
Fitted cascade. `sections` are realization-ready: numerators share one L∞ norm and `gain == 1`
(the raw parametrization stays in `params`); `svf` holds the Cytomic sections with the gain folded in.
"""
struct SOSFitResult
    parametrization::Symbol
    sections::Vector{BiquadSection}
    svf::Vector{CytomicSVFSection} # empty unless :cytomic_svf
    gain::Float64
    params::Vector{Float64}
    loss::Float64
    fit_err_db::Float64 # ERB-weighted RMS dB error on the fit contour (|z| = gamma)
    max_pole_radius::Float64
    fs_hz::Float64
    r_max::Float64
    gamma::Float64
    iterations::Int
end

struct SOSCertification
    max_pole_radius::Float64
    pole_margin_ok::Bool
    erb_err_db::Float64 # Float64 coefficients, dense unit-circle grid
    qformat::QFormatSpec
    sections_q::Vector{BiquadSection}
    gain_q::Float64
    max_pole_radius_q::Float64
    erb_err_q_db::Float64 # quantized coefficients, same dense grid
    oracle_bits::Int
    rel_l2_f64::Float64 # DF-I Float64 vs BigFloat oracle (quantized coefficients, quantized Q1.23 input)
    rel_l2_f32::Float64 # DF-I Float32 with anti-denormal guard vs the same oracle
    denormal_free_f32::Bool
end

σ(x) = inv(one(x) + exp(-x))
_logit(y) = (yc = clamp(y, 1e-6, 1.0 - 1e-6); log(yc / (1.0 - yc)))

# Bilinear (TPT, prewarped) image of m0 + (m1 s + m2) / (s² + k s + 1), s normalized to ωc
function _svf_to_sos(g, k, m0, m1, m2)
    g2 = g * g
    d0 = 1 + k * g + g2
    return ((m0 * d0 + m1 * g + m2 * g2) / d0, (2 * m0 * (g2 - 1) + 2 * m2 * g2) / d0,
        (m0 * (1 - k * g + g2) - m1 * g + m2 * g2) / d0, 2 * (g2 - 1) / d0, (1 - k * g + g2) / d0)
end

_svf_gk(p, i, c) = (fc = c.fmin * (c.fmax / c.fmin)^σ(p[i + 1]);
    (fc, tan(π * fc / c.fs), c.kmin + (c.kmax - c.kmin) * σ(p[i + 2])))

# Section s as (b0, b1, b2, a1, a2): every parameter value maps to poles strictly inside |z| < 1.
# Note: :cytomic_svf enforces stability by construction via g > 0, k > 0 and ignores r_max/minimum_phase.
function _section(p, s::Int, c)
    if c.param === :cytomic_svf
        i = 1 + 5 * (s - 1)
        _, g, k = _svf_gk(p, i, c)
        return _svf_to_sos(g, k, p[i + 3], p[i + 4], p[i + 5])
    end
    i = 1 + 4 * (s - 1)
    rp = c.r_max * σ(p[i + 1])
    θp = π * σ(p[i + 2])
    a1, a2 = -2 * rp * cos(θp), rp^2
    c.minphase || return (one(a1), p[i + 3], p[i + 4], a1, a2)
    rz = c.r_max * σ(p[i + 3])
    θz = π * σ(p[i + 4])
    return (one(a1), -2 * rz * cos(θz), rz^2, a1, a2)
end

_cascade(secs, gain, w) = gain * prod(((b0, b1, b2, a1, a2),) -> (b0 + w * (b1 + w * b2)) / (1 + w * (a1 + w * a2)), secs)

function _loss(p, c, grid)
    secs = [_section(p, s, c) for s in 1:(c.K)]
    gain = exp(p[1])
    J = zero(eltype(p))
    for k in eachindex(grid.w)
        H = _cascade(secs, gain, grid.w[k])
        e = 10 * log10(abs2(H) + 1e-30) - grid.T[k]
        J += grid.wt[k] * e^2
        c.use_phase && (J += c.phase_weight * grid.wt[k] * angle(H * conj(grid.Href[k]))^2)
    end
    return J
end

"""
    sos_response(sections, gain, freqs_hz, fs_hz; gamma=1.0) -> Vector{ComplexF64}

Exact `H(γ e^{jω})` of the cascade on an arbitrary grid (no FFT, no wrap-around).
"""
sos_response(sections, gain, freqs_hz, fs_hz; gamma::Float64=1.0) =
    ComplexF64[_cascade([(s.b0, s.b1, s.b2, s.a1, s.a2) for s in sections], gain, cis(-2π * f / fs_hz) / gamma) for f in freqs_hz]

function _pole_radius(a1, a2)
    disc = a1 * a1 - 4 * a2
    disc < 0 && return sqrt(a2)
    return max(abs(-a1 + sqrt(disc)), abs(-a1 - sqrt(disc))) / 2
end
max_pole_radius(sections) = maximum(s -> _pole_radius(s.a1, s.a2), sections)

function _init_params(c, mean_db, f_lo, f_hi, rng)
    p = [mean_db * log(10) / 20]
    for s in 1:(c.K)
        f = f_lo * (f_hi / f_lo)^((s - 0.5) / c.K)
        if c.param === :cytomic_svf # m1 != 0 so fc and k start with a non-zero gradient
            append!(p, (_logit(log(f / c.fmin) / log(c.fmax / c.fmin)), _logit((1.0 - c.kmin) / (c.kmax - c.kmin)), 1.0, 0.1, 0.0))
        else
            θ = 2π * f / c.fs
            zp = c.minphase ? (_logit(0.85 / c.r_max), _logit(min(1.05 * θ, 0.99π) / π)) : (-1.7 * cos(1.05θ), 0.7225)
            append!(p, (_logit(0.9 / c.r_max), _logit(θ / π), zp...))
        end
    end
    rng === nothing || (p[2:end] .+= 0.5 .* randn(rng, length(p) - 1))
    return p
end

function _fit(grid, fs_hz, f_lo, f_hi; parametrization::Symbol=:pole_zero_polar, n_sections::Int=4,
        minimum_phase::Bool=true, r_max::Float64=0.998, fmin_hz::Float64=20.0, fmax_hz::Float64=0.45 * fs_hz,
        kmin::Float64=0.1, kmax::Float64=10.0, phase_weight::Float64=0.0, iterations::Int=800,
        n_starts::Int=3, seed::UInt64=UInt64(20260401), gamma::Float64=1.0)
    parametrization in (:pole_zero_polar, :cytomic_svf) || throw(ArgumentError("unknown parametrization $parametrization"))
    all(isfinite, (fs_hz, f_lo, f_hi, r_max, fmin_hz, fmax_hz, kmin, kmax, phase_weight, gamma)) ||
        throw(ArgumentError("fit_sos_ddsp parameters must be finite"))
    0.0 < r_max < 1.0 && n_sections >= 1 && fs_hz > 0.0 && 0.0 < fmin_hz < fmax_hz < 0.5 * fs_hz ||
        throw(ArgumentError("need fs_hz > 0, 0 < fmin_hz < fmax_hz < fs/2, 0 < r_max < 1 and n_sections >= 1"))
    c = (param=parametrization, K=n_sections, minphase=minimum_phase, r_max=r_max, fs=fs_hz, fmin=fmin_hz,
        fmax=fmax_hz, kmin=kmin, kmax=kmax, phase_weight=phase_weight, use_phase=phase_weight > 0 && grid.Href !== nothing)
    f = p -> _loss(p, c, grid)
    rng = MersenneTwister(seed)
    best = nothing
    for st in 1:n_starts
        p0 = _init_params(c, sum(grid.wt .* grid.T), f_lo, f_hi, st == 1 ? nothing : rng)
        cfg = ForwardDiff.GradientConfig(f, p0)
        fg! = (F, G, x) -> (G === nothing || ForwardDiff.gradient!(G, f, x, cfg); F === nothing ? nothing : f(x))
        r = Optim.optimize(Optim.NLSolversBase.only_fg!(fg!), p0, LBFGS(m=15), Optim.Options(iterations=iterations, g_abstol=1e-12))
        (best === nothing || Optim.minimum(r) < Optim.minimum(best)) && (best = r)
    end
    p = Optim.minimizer(best)
    # Fixed-point friendly realization: every numerator scaled to the same L∞ norm, unit global gain
    raw = [_section(p, s, c) for s in 1:n_sections]
    nb = [max(abs(r[1]), abs(r[2]), abs(r[3]), 1e-300) for r in raw]
    cn = (exp(p[1]) * prod(nb))^(1 / n_sections)
    secs = [BiquadSection((cn / nb[s]) .* raw[s][1:3]..., raw[s][4], raw[s][5]) for s in 1:n_sections]
    gs = exp(p[1] / n_sections) # SVF mix gains absorb the global gain (output is linear in m0, m1, m2)
    svf = parametrization === :cytomic_svf ?
        [CytomicSVFSection(_svf_gk(p, 1 + 5 * (s - 1), c)..., gs * p[5s - 1], gs * p[5s], gs * p[5s + 1]) for s in 1:n_sections] :
        CytomicSVFSection[]
    c0 = (; c..., phase_weight=0.0, use_phase=false)
    return SOSFitResult(parametrization, secs, svf, 1.0, p, Optim.minimum(best), sqrt(_loss(p, c0, grid)),
        max_pole_radius(secs), fs_hz, r_max, gamma, Optim.iterations(best))
end

_band(freqs, lo, hi) = findall(f -> lo <= f <= hi, freqs)

"""
    fit_sos_ddsp(freqs_hz, target_mag_db, fs_hz; target_phase_rad=nothing, coherence=nothing,
                 band_low_hz=20.0, band_high_hz=0.45fs, parametrization=:pole_zero_polar, n_sections=4,
                 minimum_phase=true, r_max=0.998, phase_weight=0.0, iterations=800, n_starts=3, seed) -> SOSFitResult

Exact frequency mode: L-BFGS (`Optim.jl`) on the ERB- and coherence-weighted log-magnitude error
(+ optional wrapped phase error) of `H_SOS(e^{jω_k})` evaluated directly on the given grid, with
exact gradients from `ForwardDiff.jl`. `:pole_zero_polar` enforces `|p|, |z| < r_max` (`minimum_phase`
constrains zeros inside `r_max`); `:cytomic_svf` enforces stability by construction via `g > 0, k > 0`
(ignoring `r_max` and `minimum_phase`).
"""
function fit_sos_ddsp(freqs_hz::AbstractVector{Float64}, target_mag_db::AbstractVector{Float64}, fs_hz::Float64;
        target_phase_rad=nothing, coherence=nothing, band_low_hz::Float64=20.0,
        band_high_hz::Float64=0.45 * fs_hz, kwargs...)
    (isfinite(fs_hz) && fs_hz > 0.0 && isfinite(band_low_hz) && isfinite(band_high_hz)) ||
        throw(ArgumentError("fs_hz, band_low_hz and band_high_hz must be finite (fs_hz > 0)"))
    length(freqs_hz) == length(target_mag_db) && all(isfinite, freqs_hz) && all(isfinite, target_mag_db) ||
        throw(ArgumentError("freqs_hz and target_mag_db must have equal length and finite values"))
    (target_phase_rad === nothing || (length(target_phase_rad) == length(freqs_hz) && all(isfinite, target_phase_rad))) ||
        throw(ArgumentError("target_phase_rad length mismatch or non-finite values"))
    (coherence === nothing || (length(coherence) == length(freqs_hz) && all(isfinite, coherence))) ||
        throw(ArgumentError("coherence length mismatch or non-finite values"))
    idx = _band(freqs_hz, band_low_hz, band_high_hz)
    length(idx) >= 2 || throw(ArgumentError("fewer than 2 grid points inside the band"))
    wt = compute_erb_weights(freqs_hz[idx], band_low_hz, band_high_hz)
    coherence === nothing || (wt .*= clamp.(coherence[idx], 0.0, 1.0))
    wt ./= sum(wt)
    href = target_phase_rad === nothing ? nothing : cis.(target_phase_rad[idx])
    grid = (w=cis.(-2π .* freqs_hz[idx] ./ fs_hz), T=target_mag_db[idx], wt=wt, Href=href)
    return _fit(grid, fs_hz, freqs_hz[idx[1]], freqs_hz[idx[end]]; kwargs...)
end

"""
    fit_sos_ddsp_expanded(h_target, fs_hz; gamma=1.003, n_fft=next_pow2(length(h_target)), band_low_hz=20.0,
                          band_high_hz=0.45fs, kwargs...) -> SOSFitResult

Expanded-circle mode (`gamma > 1`): fits `H_SOS(γ e^{jω_k})` to `FFT(h_target[n] γ^{-n})`, so the
time-domain wrap-around / truncation of the target impulse response is damped by `γ^{-n_fft}`.
"""
function fit_sos_ddsp_expanded(h_target::AbstractVector{Float64}, fs_hz::Float64; gamma::Float64=1.003,
        n_fft::Int=max(16, next_pow2(length(h_target))), band_low_hz::Float64=20.0,
        band_high_hz::Float64=0.45 * fs_hz, kwargs...)
    (isfinite(fs_hz) && fs_hz > 0.0 && isfinite(gamma) && gamma > 1.0 && !isempty(h_target) && all(isfinite, h_target)) ||
        throw(ArgumentError("expanded-circle mode needs finite h_target, fs_hz > 0 and finite gamma > 1"))
    ws = SpectralWorkspace(n_fft)
    Hd = eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, h_target .* gamma .^ -(0:(length(h_target) - 1)))
    freqs = [(k - 1) * fs_hz / n_fft for k in 1:(ws.n_rfft)]
    idx = _band(freqs, band_low_hz, band_high_hz)
    wt = compute_erb_weights(freqs[idx], band_low_hz, band_high_hz)
    grid = (w=cis.(-2π .* freqs[idx] ./ fs_hz) ./ gamma, T=20 .* log10.(max.(abs.(Hd[idx]), 1e-300)), wt=wt ./ sum(wt), Href=Hd[idx])
    return _fit(grid, fs_hz, freqs[idx[1]], freqs[idx[end]]; gamma=gamma, kwargs...)
end

"""
    eval_sos_time_domain(sections, gain, x; T=Float64) -> Vector{T}

Direct Form I cascade in arithmetic `T`. For IEEE `T` an anti-denormal guard flushes any
subnormal section output to zero (no subnormal state ever reaches the recursion).
"""
function eval_sos_time_domain(sections, gain, x::AbstractVector; T::Type=Float64)
    y = T[T(gain) * T(v) for v in x]
    for s in sections
        b0, b1, b2, a1, a2 = T(s.b0), T(s.b1), T(s.b2), T(s.a1), T(s.a2)
        x1 = x2 = y1 = y2 = zero(T)
        @inbounds for n in eachindex(y)
            xn = y[n]
            yn = b0 * xn + b1 * x1 + b2 * x2 - a1 * y1 - a2 * y2
            T <: Base.IEEEFloat && abs(yn) < floatmin(T) && (yn = zero(T))
            x2, x1, y2, y1 = x1, xn, y1, yn
            y[n] = yn
        end
    end
    return y
end

"""
    eval_svf_time_domain(svf_sections, x; T=Float64) -> Vector{T}

Andrew Simper (2013) linear trapezoidal TPT state-variable filter cascade in arithmetic `T`
with anti-denormal guard for IEEE floating-point types. Preserves low-frequency conditioning
near `|z| = 1` where Direct Form I `Float32` suffers catastrophic cancellation in `1 + a1 + a2`.
"""
function eval_svf_time_domain(svf_sections::AbstractVector{CytomicSVFSection}, x::AbstractVector; T::Type=Float64)
    y = T[T(v) for v in x]
    two = T(2)
    for s in svf_sections
        g, k, m0, m1, m2 = T(s.g), T(s.k), T(s.m0), T(s.m1), T(s.m2)
        a1 = inv(one(T) + g * (g + k))
        a2 = g * a1
        a3 = g * a2
        ic1 = ic2 = zero(T)
        @inbounds for n in eachindex(y)
            v0 = y[n]
            v3 = v0 - ic2
            v1 = a1 * ic1 + a2 * v3
            v2 = ic2 + a2 * ic1 + a3 * v3
            ic1 = two * v1 - ic1
            ic2 = two * v2 - ic2
            if T <: Base.IEEEFloat
                abs(ic1) < floatmin(T) && (ic1 = zero(T))
                abs(ic2) < floatmin(T) && (ic2 = zero(T))
            end
            y[n] = m0 * v0 + m1 * v1 + m2 * v2
        end
    end
    return y
end

"""`eval_sos_time_domain` in `BigFloat(bits)` on the quantized input `x_q` (>128-bit oracle)."""
eval_sos_bigfloat_oracle(sections, gain, x_q; bits::Int=256) =
    (bits > 128 || throw(ArgumentError("oracle precision must exceed 128 bits"));
    setprecision(() -> eval_sos_time_domain(sections, gain, x_q; T=BigFloat), BigFloat, bits))

"""
    quantize_sos_fixed(sections, gain, qfmt=QFormatSpec(2, 30)) -> (sections, gain, ints, gain_int)

Round-half-to-even DF-I coefficient quantization. Fail-closed: a coefficient outside the format range
throws instead of saturating (`|a1| < 2` needs `Q2.30`; `Q1.31` would require scaling `a1` by 1/2).
"""
function quantize_sos_fixed(sections, gain::Real, qfmt::QFormatSpec=QFormatSpec(2, 30))
    flat = Float64[getfield(s, f) for s in sections for f in fieldnames(BiquadSection)]
    lim = ldexp(1.0, qfmt.int_bits - 1)
    limits = "Q$(qfmt.int_bits).$(qfmt.frac_bits) range [-$lim, $lim)"
    all(s -> abs(s.a1) < lim && abs(s.a2) < lim, sections) ||
        throw(ArgumentError("SOS denominator outside $limits: use a format with more integer bits, such as Q2.30"))
    # The sections share the gain of the target, so x dB less of it takes x / n dB off each numerator
    over(v) = max(0.0, 20log10(maximum(abs, v) / lim))
    all(v -> abs(v) < lim, flat) && abs(gain) < lim ||
        throw(ArgumentError("SOS numerator or gain outside $limits. Lower the gain of the target (preamp_db in a recipe) " *
            "by more than $(round(over(gain) + length(sections) * over(flat); digits=1)) dB"))
    vq, ints = quantize_qmn(flat, qfmt)
    gq, gi = quantize_qmn([Float64(gain)], qfmt)
    secs = [BiquadSection(vq[5s - 4:5s]...) for s in eachindex(sections)]
    return (sections=secs, gain=gq[1], ints=permutedims(reshape(ints, 5, :)), gain_int=gi[1])
end

function _erb_err_db(sections, gain, freqs, target_db, fs_hz, lo, hi)
    w = compute_erb_weights(freqs, lo, hi)
    e = 20 .* log10.(abs.(sos_response(sections, gain, freqs, fs_hz))) .- target_db
    return sqrt(sum(w .* e .^ 2) / sum(w))
end

"""
    certify_sos(res, freqs_hz, target_mag_db; qfmt=QFormatSpec(2, 30), band_low_hz=20.0,
                band_high_hz=0.45fs, n_dense=2048, n_samples=4096, bits=256, seed) -> SOSCertification

Deterministic certification: pole radius margin, dense unit-circle ERB error before/after DF-I
quantization, Float64/Float32 DF-I time-domain error against the `BigFloat(bits)` oracle on a
quantized `Q1.23` stimulus, and a subnormal-free Float32 impulse tail.
"""
function certify_sos(res::SOSFitResult, freqs_hz::AbstractVector{Float64}, target_mag_db::AbstractVector{Float64};
        qfmt::QFormatSpec=QFormatSpec(2, 30), band_low_hz::Float64=20.0, band_high_hz::Float64=0.45 * res.fs_hz,
        n_dense::Int=2048, n_samples::Int=4096, bits::Int=256, seed::UInt64=UInt64(20260401))
    lo, hi = max(band_low_hz, freqs_hz[1]), min(band_high_hz, freqs_hz[end])
    dense = exp.(range(log(lo), log(hi); length=n_dense))
    targ = makima_interp(freqs_hz, target_mag_db, dense)
    q = quantize_sos_fixed(res.sections, res.gain, qfmt)
    x_q = round.(2.0^23 .* 0.5 .* (2 .* rand(MersenneTwister(seed), n_samples) .- 1)) ./ 2.0^23
    y_ref = eval_sos_bigfloat_oracle(q.sections, q.gain, x_q; bits=bits)
    rel(y) = setprecision(BigFloat, bits) do
        Float64(norm(big.(y) .- y_ref) / norm(y_ref))
    end
    tail = eval_sos_time_domain(q.sections, q.gain, [1.0; zeros(8 * n_samples)]; T=Float32)
    r = max_pole_radius(res.sections)
    return SOSCertification(r, r <= res.r_max, _erb_err_db(res.sections, res.gain, dense, targ, res.fs_hz, lo, hi),
        qfmt, q.sections, q.gain, max_pole_radius(q.sections), _erb_err_db(q.sections, q.gain, dense, targ, res.fs_hz, lo, hi),
        bits, rel(eval_sos_time_domain(q.sections, q.gain, x_q; T=Float64)),
        rel(eval_sos_time_domain(q.sections, q.gain, x_q; T=Float32)), !any(issubnormal, tail))
end

_rs(x::Float64) = @sprintf("%.17e", x)
_rs(x::Float32) = @sprintf("%.9e", x)
_rs_rows(rows) = join(("    [" * join(r, ", ") * "],\n" for r in rows))

"""
    export_sos_rust_const(res, path; module_name="sos_coeffs", qfmt=QFormatSpec(2, 30), spdx_license="MPL-2.0") -> path

Emit a `#![no_std]` `#![forbid(unsafe_code)]` Rust module (Edition 2024, MSRV >= 1.93) with the
DF-I sections as `f64`, `f32` and quantized integer constants, plus the `CytomicSvf` coefficients
when the cascade came from `:cytomic_svf`. `spdx_license` must be on the `CodegenCommon` allowlist and
`module_name` is sanitized to a snake_case identifier (same rules as `CodegenRust`).
"""
function export_sos_rust_const(res::SOSFitResult, path::AbstractString; module_name::AbstractString="sos_coeffs",
        qfmt::QFormatSpec=QFormatSpec(2, 30), spdx_license::AbstractString="MPL-2.0")
    spdx_license = validate_spdx_license(spdx_license)
    module_name = sanitize_snake_ident(module_name; prefix="sos_")
    q = quantize_sos_fixed(res.sections, res.gain, qfmt)
    K = length(res.sections)
    it = qfmt.total_bits <= 32 ? "i32" : "i64"
    qn = "Q$(qfmt.int_bits)_$(qfmt.frac_bits)"
    coeffs(s) = (s.b0, s.b1, s.b2, s.a1, s.a2)
    io = IOBuffer()
    # REUSE-IgnoreStart
    print(io, """
    // SPDX-License-Identifier: $spdx_license
    //! `$module_name`: Direct DDSP SOS cascade (`$(res.parametrization)`, $K sections) from PhaseCraft.
    //! Per-section order `[b0, b1, b2, a1, a2]`, Direct Form I, `a0 = 1`, output = GAIN * cascade(x).
    //! Edition 2024, MSRV 1.93.
    #![no_std]
    #![forbid(unsafe_code)]

    pub const N_SECTIONS: usize = $K;
    pub const SAMPLE_RATE_HZ: f64 = $(_rs(res.fs_hz));
    pub const MAX_POLE_RADIUS: f64 = $(_rs(res.max_pole_radius));
    pub const GAIN_F64: f64 = $(_rs(res.gain));
    pub const GAIN_F32: f32 = $(_rs(Float32(res.gain)));
    pub const SOS_F64: [[f64; 5]; N_SECTIONS] = [
    $(_rs_rows([_rs.(coeffs(s)) for s in res.sections]))];
    pub const SOS_F32: [[f32; 5]; N_SECTIONS] = [
    $(_rs_rows([_rs.(Float32.(coeffs(s))) for s in res.sections]))];
    pub const $(qn)_FRAC_BITS: u32 = $(qfmt.frac_bits);
    pub const GAIN_$qn: $it = $(q.gain_int);
    pub const SOS_$qn: [[$it; 5]; N_SECTIONS] = [
    $(_rs_rows([string.(q.ints[s, :]) for s in 1:K]))];
    """)
    # REUSE-IgnoreEnd
    if !isempty(res.svf)
        print(io, "\n/// Cytomic (Simper) TPT SVF: `g = tan(pi fc / fs)`, `k = 1/Q`, `y = m0 v0 + m1 v1 + m2 v2`.\n",
            "#[derive(Clone, Copy, Debug)]\npub struct CytomicSvf {\n    pub g: f64,\n    pub k: f64,\n",
            "    pub m0: f64,\n    pub m1: f64,\n    pub m2: f64,\n}\n\npub const SVF: [CytomicSvf; N_SECTIONS] = [\n")
        for s in res.svf
            println(io, "    CytomicSvf { g: $(_rs(s.g)), k: $(_rs(s.k)), m0: $(_rs(s.m0)), m1: $(_rs(s.m1)), m2: $(_rs(s.m2)) },")
        end
        print(io, "];\n")
    end
    mkpath(dirname(abspath(path)))
    write(path, take!(io))
    return path
end

end # module DiffIIRBiquads
