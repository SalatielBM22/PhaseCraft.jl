# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module TfsAndApodizing

using LinearAlgebra
using ..SpectralFFTL: SpectralWorkspace, next_pow2, eval_freq_response!, rfft!, irfft!, group_delay_samples!
using ..WindowCatalog: kaiser_window
using ..FilipRemez: RemezBand, design_filip_remez
using ..PhaseEngine: SchurCohnCertification, ArbitraryPhaseBlend, certify_minphase_auto
using ..ContinuousBounds: ContinuousBandBound, bound_fir_band_continuous_hz

export TfsSpec,
    TfsFilterResult,
    ApodizingSpec,
    ApodizingFilterResult,
    compute_oscillatory_preringing_db,
    build_tfs_phase_blend,
    design_tfs_fir,
    apodizing_default_cutoff_hz,
    design_apodizing_minphase_fir

"""
    TfsSpec

Specification for an original PhaseCraft Time-Frequency Selective (TFS, Linear-to-Minimum Split) 1D FIR lowpass filter:
* Strictly linear phase (constant group delay) below `f_linear_end_hz` (`f_1`);
* Smooth transition across `[f_linear_end_hz, f_minphase_start_hz]` (`C^2` for `:smootherstep` [Perlin],
  `C^1` for `:raised_cosine`);
* Minimum phase anchored with zero constant phase offset above `f_minphase_start_hz` (`f_2`),
  pushing high-frequency cutoff ringing to post-ringing without Hilbert-transform pre-ringing.
"""
struct TfsSpec
    fs_hz::Float64
    fc_hz::Float64
    f_linear_end_hz::Float64
    f_minphase_start_hz::Float64
    n_taps::Int
    kaiser_beta::Float64
    hf_delay_samples::Float64
    transition_shape::Symbol
    taper_fraction::Float64

    function TfsSpec(
        fs_hz::Real,
        fc_hz::Real;
        f_linear_end_hz::Real=1_500.0,
        f_minphase_start_hz::Real=4_000.0,
        n_taps::Int=511,
        kaiser_beta::Real=12.0,
        hf_delay_samples::Union{Nothing,Real}=nothing,
        transition_shape::Symbol=:smootherstep,
        taper_fraction::Real=0.04,
    )
        fs, fc, f1, f2 = Float64(fs_hz), Float64(fc_hz), Float64(f_linear_end_hz), Float64(f_minphase_start_hz)
        beta, tf = Float64(kaiser_beta), Float64(taper_fraction)
        all(isfinite, (fs, fc, f1, f2, beta, tf)) || throw(ArgumentError("TfsSpec parameters must be finite"))
        fs > 0.0 || throw(ArgumentError("fs_hz must be > 0"))
        0.0 < f1 < f2 < fc < 0.5 * fs ||
            throw(ArgumentError("Require 0 < f_linear_end_hz < f_minphase_start_hz < fc_hz < fs_hz/2"))
        n_taps >= 31 || throw(ArgumentError("n_taps must be >= 31"))
        beta >= 0.0 || throw(ArgumentError("kaiser_beta must be >= 0"))
        transition_shape in (:raised_cosine, :smootherstep) ||
            throw(ArgumentError("transition_shape must be :raised_cosine or :smootherstep"))
        0.0 <= tf <= 0.25 || throw(ArgumentError("taper_fraction must lie in [0, 0.25]"))
        d_hf = hf_delay_samples === nothing ?
            Float64(clamp(round(Int, 0.25 * (n_taps - 1)), 12, (n_taps - 1) ÷ 2)) :
            Float64(hf_delay_samples)
        (isfinite(d_hf) && 0.0 <= d_hf <= 0.48 * (n_taps - 1)) ||
            throw(ArgumentError("hf_delay_samples must lie in [0, 0.48*(n_taps - 1)]"))
        return new(fs, fc, f1, f2, n_taps, beta, d_hf, transition_shape, tf)
    end
end

struct TfsFilterResult
    spec::TfsSpec
    taps_f64::Vector{Float64}
    linear_prototype_f64::Vector{Float64}
    linear_delay_samples::Float64
    hf_delay_samples::Float64
    passband_ripple_db::Float64
    stopband_atten_db::Float64
    stopband_continuous_bound::ContinuousBandBound
    linear_band_gd_mean_samples::Float64
    linear_band_gd_std_samples::Float64
    preringing_db::Float64
    linear_prototype_preringing_db::Float64
    true_peak_4x_dbtp::Float64
end

"""
    ApodizingSpec

Specification for an original PhaseCraft strictly minimum-phase anti-pre-ringing apodizing FIR formulation
(with the PD lifting of Olivier & Barnard 2022).
Places a steep minimum-phase cutoff just below `effective_nyquist_hz` (default `fs_hz / 2`;
set to e.g. `22_050.0` Hz for 44.1 kHz masters inside 88.2/96 kHz containers) to attenuate
upstream brick-wall pre-ringing while keeping playback oscillatory pre-ringing at zero.
"""
struct ApodizingSpec
    fs_hz::Float64
    fc_hz::Float64
    effective_nyquist_hz::Float64
    n_taps::Int
    kaiser_beta::Float64
    method::Symbol
    passband_edge_hz::Float64
    stopband_edge_hz::Float64
    pd_lift_db::Float64

    function ApodizingSpec(
        fs_hz::Real;
        fc_hz::Union{Nothing,Real}=nothing,
        effective_nyquist_hz::Union{Nothing,Real}=nothing,
        n_taps::Int=255,
        kaiser_beta::Real=14.0,
        method::Symbol=:kaiser_minphase,
        passband_edge_hz::Union{Nothing,Real}=nothing,
        stopband_edge_hz::Union{Nothing,Real}=nothing,
        pd_lift_db::Real=-130.0,
    )
        fs = Float64(fs_hz)
        (isfinite(fs) && fs > 0.0) || throw(ArgumentError("fs_hz must be finite and > 0"))
        ny_eff = effective_nyquist_hz === nothing ? 0.5 * fs : Float64(effective_nyquist_hz)
        (isfinite(ny_eff) && 0.0 < ny_eff <= 0.5 * fs + 1e-9) ||
            throw(ArgumentError("effective_nyquist_hz must lie in (0, fs_hz/2]"))
        fc = fc_hz === nothing ? apodizing_default_cutoff_hz(ny_eff) : Float64(fc_hz)
        (isfinite(fc) && 0.0 < fc < ny_eff) ||
            throw(ArgumentError("fc_hz must lie strictly inside (0, effective_nyquist_hz)"))
        n_taps >= 31 || throw(ArgumentError("n_taps must be >= 31"))
        beta = Float64(kaiser_beta)
        (isfinite(beta) && beta >= 4.0) || throw(ArgumentError("kaiser_beta must be finite and >= 4.0"))
        method in (:kaiser_minphase, :remez_minphase) ||
            throw(ArgumentError("method must be :kaiser_minphase or :remez_minphase"))
        fp = passband_edge_hz === nothing ? 0.85 * fc : Float64(passband_edge_hz)
        fstop = stopband_edge_hz === nothing ? min(0.995 * 0.5 * fs, ny_eff) : Float64(stopband_edge_hz)
        (0.0 < fp < fc < fstop <= 0.5 * fs) ||
            throw(ArgumentError("Require 0 < passband_edge_hz < fc_hz < stopband_edge_hz <= fs_hz/2"))
        lift = Float64(pd_lift_db)
        (isfinite(lift) && -220.0 <= lift <= -40.0) ||
            throw(ArgumentError("pd_lift_db must lie in [-220.0, -40.0]"))
        return new(fs, fc, ny_eff, n_taps, beta, method, fp, fstop, lift)
    end
end

struct ApodizingFilterResult
    spec::ApodizingSpec
    taps_f64::Vector{Float64}
    passband_ripple_db::Float64
    nyquist_atten_db::Float64
    stopband_atten_db::Float64
    stopband_continuous_bound::ContinuousBandBound
    preringing_db::Float64
    true_peak_4x_dbtp::Float64
    schur_cohn::SchurCohnCertification
end

"""
    compute_oscillatory_preringing_db(h::AbstractVector{<:Real}) -> Float64

Measure peak oscillatory pre-ringing in dB relative to the main impulse peak, excluding the
monotonic same-sign causal onset of the main lobe itself (so a band-limited strictly minimum-phase
lowpass filter whose main lobe rises monotonically over samples `1..k_peak` reports `-140.0` dB
rather than misclassifying its own causal rise time as pre-ringing). The main lobe is the first one within 1 dB of the
largest sample: where the delay varies with frequency, the pulse has several lobes of nearly the same height.
"""
function compute_oscillatory_preringing_db(h::AbstractVector{<:Real})::Float64
    isempty(h) && return -140.0
    pk_val, pk_idx = 0.0, 1
    @inbounds for i in eachindex(h)
        a = abs(Float64(h[i]))
        if a > pk_val
            pk_val, pk_idx = a, i
        end
    end
    pk_val <= 0.0 && return -140.0
    pk_idx = findfirst(i -> abs(h[i]) >= 0.8912509381337456 * pk_val, eachindex(h))
    while pk_idx < length(h) && sign(h[pk_idx + 1]) == sign(h[pk_idx]) && abs(h[pk_idx + 1]) > abs(h[pk_idx])
        pk_idx += 1
    end
    pk_idx <= 1 && return -140.0
    sgn = sign(Float64(h[pk_idx]))
    onset = pk_idx
    @inbounds while onset > 1
        prev, cur = Float64(h[onset - 1]), Float64(h[onset])
        (sign(prev) == sgn && abs(prev) <= abs(cur) + 1e-15) ? (onset -= 1) : break
    end
    onset <= 1 && return -140.0
    pre_max = 0.0
    @inbounds for i in 1:(onset - 1)
        a = abs(Float64(h[i]))
        a > pre_max && (pre_max = a)
    end
    return pre_max <= 0.0 ? -140.0 : 20.0 * log10(max(pre_max / pk_val, 1e-7))
end

@inline function _smooth_step(t::Float64, shape::Symbol)::Float64
    u = clamp(t, 0.0, 1.0)
    return shape == :raised_cosine ? 0.5 * (1.0 - cos(π * u)) : u * u * u * (u * (6.0 * u - 15.0) + 10.0)
end

"""
    apodizing_default_cutoff_hz(effective_nyquist_hz; margin=0.88) -> Float64

Compute a conservative anti-pre-ringing apodizing cutoff below `effective_nyquist_hz`
(clamped to `[0.816, 0.93] * effective_nyquist_hz`, corresponding to `18.0–20.5 kHz` at `44.1 kHz`).
"""
function apodizing_default_cutoff_hz(effective_nyquist_hz::Real; margin::Real=0.88)::Float64
    ny = Float64(effective_nyquist_hz)
    (isfinite(ny) && ny > 0.0) || throw(ArgumentError("effective_nyquist_hz must be finite and > 0"))
    return clamp(Float64(margin), 0.816, 0.93) * ny
end

"""
    build_tfs_phase_blend(freqs_hz, f_linear_end_hz, f_minphase_start_hz;
                          transition_shape=:smootherstep, log_freq=true, anchor_phase_rad=0.0) -> ArbitraryPhaseBlend

Construct an `ArbitraryPhaseBlend` transitioning smoothly from strictly linear phase (`w_linear = 1`)
below `f_linear_end_hz` to minimum phase (`w_minimum = 1`) above `f_minphase_start_hz` (`w_natural = 0`).
Note: `design_tfs_fir` applies these weights directly to **phase** (not group delay as in `ArbitraryPhase.jl`).
"""
function build_tfs_phase_blend(
    freqs_hz::AbstractVector{<:Real},
    f_linear_end_hz::Real,
    f_minphase_start_hz::Real;
    transition_shape::Symbol=:smootherstep,
    log_freq::Bool=true,
    anchor_phase_rad::Real=0.0,
)::ArbitraryPhaseBlend
    f1, f2 = Float64(f_linear_end_hz), Float64(f_minphase_start_hz)
    (isfinite(f1) && isfinite(f2) && 0.0 < f1 < f2) ||
        throw(ArgumentError("Require 0 < f_linear_end_hz < f_minphase_start_hz"))
    transition_shape in (:raised_cosine, :smootherstep) ||
        throw(ArgumentError("transition_shape must be :raised_cosine or :smootherstep"))
    n = length(freqs_hz)
    wl, wm, wn = Vector{Float64}(undef, n), Vector{Float64}(undef, n), zeros(Float64, n)
    lf1, lf2 = log(f1), log(f2)
    @inbounds for i in 1:n
        f = Float64(freqs_hz[i])
        if f <= f1
            wm[i], wl[i] = 0.0, 1.0
        elseif f >= f2
            wm[i], wl[i] = 1.0, 0.0
        else
            t = log_freq ? (log(f) - lf1) / (lf2 - lf1) : (f - f1) / (f2 - f1)
            w = _smooth_step(t, transition_shape)
            wm[i], wl[i] = w, 1.0 - w
        end
    end
    return ArbitraryPhaseBlend(wl, wm, wn; anchor_phase_rad=anchor_phase_rad)
end

function _kaiser_sinc_lowpass(n_taps::Int, fc_norm::Float64, beta::Float64)::Vector{Float64}
    win = kaiser_window(n_taps, beta)
    M = 0.5 * Float64(n_taps - 1)
    h = Float64[2.0 * fc_norm * sinc(2.0 * fc_norm * (Float64(i - 1) - M)) * win[i] for i in 1:n_taps]
    s = sum(h)
    s != 0.0 && (h ./= s)
    return h
end

function _folded_cepstrum_log_spec!(ws::SpectralWorkspace, log_mag::AbstractVector{Float64})
    @inbounds for k in 1:(ws.n_rfft)
        ws.spec_buf[k] = ComplexF64(log_mag[k], 0.0)
    end
    c_r = irfft!(ws.real_buf2, ws, ws.spec_buf)
    fill!(ws.real_buf, 0.0)
    ws.real_buf[1] = c_r[1]
    half = ws.n_fft >> 1
    @inbounds for n in 2:half
        ws.real_buf[n] = 2.0 * c_r[n]
    end
    ws.real_buf[half + 1] = c_r[half + 1]
    return rfft!(ws.spec_buf2, ws, ws.real_buf)
end

function _factor_pd_minphase_kolmogorov(
    h_proto::Vector{Float64},
    n_taps::Int;
    pd_lift_db::Float64=-130.0,
    n_fft::Int=0,
)::Vector{Float64}
    # Strictly positive-definite power spectrum P(ω) = |H_proto(ω)|^2 + ε_pd > 0 everywhere
    # (strict, as Olivier & Barnard, 2022 require; the level is our choice, not their waterfall point).
    # Zero unit-circle singularities -> exact length-N Fejér–Riesz factor with all zeros strictly inside |z| < 1 (no DC normalization).
    M_cep = n_fft > 0 ? next_pow2(max(n_fft, 32 * n_taps)) : next_pow2(max(16_384, 32 * n_taps))
    ws = SpectralWorkspace(M_cep)
    H_p = eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, h_proto)
    eps_pd = 10.0^(pd_lift_db / 10.0)
    log_mag = Float64[0.5 * log(abs2(H_p[k]) + eps_pd) for k in 1:(ws.n_rfft)]
    H_log = _folded_cepstrum_log_spec!(ws, log_mag)
    @inbounds for k in 1:(ws.n_rfft)
        ws.spec_buf2[k] = exp(H_log[k])
    end
    return irfft!(ws.real_buf2, ws, ws.spec_buf2)[1:n_taps]
end

function _true_peak_4x_dbtp(taps::Vector{Float64})::Float64
    n_fft = next_pow2(max(length(taps), 128))
    ws1, ws4 = SpectralWorkspace(n_fft), SpectralWorkspace(4 * n_fft)
    H1 = eval_freq_response!(Vector{ComplexF64}(undef, ws1.n_rfft), ws1, taps)
    H4 = zeros(ComplexF64, ws4.n_rfft)
    H4[1:(ws1.n_rfft)] .= H1 .* 4.0
    H4[ws1.n_rfft] *= 0.5
    y4 = irfft!(Vector{Float64}(undef, ws4.n_fft), ws4, H4)
    return 20.0 * log10(max(maximum(abs, y4), 1e-12))
end

"""
    design_tfs_fir(spec::TfsSpec; n_fft=0) -> TfsFilterResult

Synthesize an original PhaseCraft certified 1D Time-Frequency Selective (TFS, Linear-to-Minimum Split) lowpass FIR:
1. Designs the reference Type-I/II Kaiser-windowed sinc magnitude prototype `|H_proto(ω)|`.
2. Reconstructs smooth intrinsic minimum phase `φ_min(ω)` from `sqrt(|H_proto(ω)|^2 + 10^-20)`
   via Kolmogorov folded real cepstrum.
3. Blends the implemented **phase** directly (`C^2` for `:smootherstep` [Perlin], `C^1` for `:raised_cosine`):
   `φ_TFS(ω) = (1 - w(ω)) * (-ω * D_lin) + w(ω) * (φ_min(ω) - ω * D_hf)`,
   choosing `D_lin = D_hf - φ_min(ω_mid) / ω_mid` so the high-frequency cutoff band `[f_2, fs/2]`
   retains exact minimum phase with zero constant offset.
4. Re-verifies passband ripple, linear-band group-delay flatness, oscillatory pre-ringing reduction
   vs. the linear prototype, 4× true peak, and continuous-frequency stopband (`ContinuousBounds`).
"""
function design_tfs_fir(spec::TfsSpec; n_fft::Int=0)::TfsFilterResult
    N = spec.n_taps
    h_lin = _kaiser_sinc_lowpass(N, spec.fc_hz / spec.fs_hz, spec.kaiser_beta)
    M = n_fft > 0 ? next_pow2(max(n_fft, 32 * N)) : next_pow2(max(16_384, 32 * N))
    ws = SpectralWorkspace(M)
    n_rfft = ws.n_rfft
    freqs = Float64[(k - 1) * spec.fs_hz / M for k in 1:n_rfft]

    H_lin = eval_freq_response!(Vector{ComplexF64}(undef, n_rfft), ws, h_lin)
    mag = Float64[sqrt(abs2(H_lin[k]) + 1e-20) for k in 1:n_rfft]
    H_log = _folded_cepstrum_log_spec!(ws, log.(mag))
    phi_min = Float64[imag(H_log[k]) for k in 1:n_rfft]

    k_mid = clamp(round(Int, sqrt(spec.f_linear_end_hz * spec.f_minphase_start_hz) * M / spec.fs_hz) + 1, 2, n_rfft - 1)
    d_hf = spec.hf_delay_samples
    d_lin = clamp(d_hf - phi_min[k_mid] / (2π * freqs[k_mid] / spec.fs_hz), 0.0, 0.48 * Float64(N - 1))

    blend = build_tfs_phase_blend(
        freqs, spec.f_linear_end_hz, spec.f_minphase_start_hz;
        transition_shape=spec.transition_shape, log_freq=true,
    )
    H_des = ws.spec_buf
    @inbounds for k in 1:n_rfft
        w = 2π * freqs[k] / spec.fs_hz
        wm = blend.w_minimum[k]
        phi_tfs = (1.0 - wm) * (-w * d_lin) + wm * (phi_min[k] - w * d_hf)
        H_des[k] = (k == 1 || k == n_rfft) ? ComplexF64(mag[k] * cos(phi_tfs), 0.0) : mag[k] * cis(phi_tfs)
    end
    h = irfft!(ws.real_buf2, ws, H_des)[1:N]

    n_taper = clamp(round(Int, spec.taper_fraction * N), 0, N >> 3)
    if n_taper > 0
        @inbounds for i in 0:(n_taper - 1)
            wt = 0.5 * (1.0 - cos(π * (i + 1) / (n_taper + 1)))
            d_hf > 0.0 && (h[i + 1] *= wt)
            h[N - i] *= wt
        end
    end
    s_dc = sum(h)
    s_dc != 0.0 && (h ./= s_dc)

    H_real = eval_freq_response!(Vector{ComplexF64}(undef, n_rfft), ws, h)
    gd_real = group_delay_samples!(Vector{Float64}(undef, n_rfft), ws, h)
    # Kaiser transition half-width: Δω ≈ (A - 7.95) / (2.285 * (N - 1)), A ≈ β / 0.1102 + 8.7 (for β > 4.55)
    a_kaiser = spec.kaiser_beta > 4.5512 ? (spec.kaiser_beta / 0.1102 + 8.7) : (21.0 + 6.37 * spec.kaiser_beta)
    df_half = max(0.5 * (a_kaiser - 7.95) / (2.285 * max(N - 1, 1)) * spec.fs_hz / (2π), 0.04 * spec.fc_hz)
    f_pb_hi = max(0.5 * spec.fc_hz, spec.fc_hz - 1.2 * df_half)
    f_sb_lo = min(0.495 * spec.fs_hz, spec.fc_hz + 1.2 * df_half)

    pb_lo, pb_hi = Inf, 0.0
    lin_gds = Float64[]
    @inbounds for k in 1:n_rfft
        f = freqs[k]
        if f <= f_pb_hi
            m = abs(H_real[k])
            m < pb_lo && (pb_lo = m)
            m > pb_hi && (pb_hi = m)
        end
        (0.05 * spec.f_linear_end_hz <= f <= 0.90 * spec.f_linear_end_hz) && push!(lin_gds, gd_real[k])
    end
    pb_ripple_db = 20.0 * log10(max(pb_hi, 1e-12) / max(pb_lo, 1e-12))
    gd_mean = isempty(lin_gds) ? d_lin : sum(lin_gds) / length(lin_gds)
    gd_std = isempty(lin_gds) ? 0.0 : sqrt(sum((g - gd_mean)^2 for g in lin_gds) / length(lin_gds))

    m_bound = min(131_072, next_pow2(max(65_536, 128 * N)))
    sb_bound = bound_fir_band_continuous_hz(h, f_sb_lo, 0.5 * spec.fs_hz, spec.fs_hz; n_fft=m_bound)
    return TfsFilterResult(
        spec, h, h_lin, d_lin, d_hf,
        pb_ripple_db, sb_bound.continuous_stopband_atten_db, sb_bound,
        gd_mean, gd_std, compute_oscillatory_preringing_db(h),
        compute_oscillatory_preringing_db(h_lin), _true_peak_4x_dbtp(h),
    )
end

"""
    design_apodizing_minphase_fir(spec::ApodizingSpec; n_fft=0) -> ApodizingFilterResult

Synthesize and certify an original PhaseCraft strictly minimum-phase anti-pre-ringing apodizing FIR
(PD lifting of Olivier & Barnard 2022).
* `:kaiser_minphase`: designs an `N`-tap Kaiser-windowed sinc prototype at `spec.fc_hz` and
  factors its strictly positive-definite lifted power spectrum `|H(ω)|^2 + 10^(pd_lift_db/10)`
  into an `N`-tap minimum-phase FIR (no root-finding, no DC-gain normalization).
* `:remez_minphase`: designs a Filip (2016) Improved Remez linear-phase prototype and applies the
  same strictly positive-definite spectral factorization.
Certifies strict minimum-phase confinement (`certify_minphase_auto`, `BigFloat(256)` Schur–Cohn
up to `1024` taps), continuous stopband (`ContinuousBounds`), oscillatory pre-ringing, and 4× true peak.
"""
function design_apodizing_minphase_fir(spec::ApodizingSpec; n_fft::Int=0)::ApodizingFilterResult
    N = spec.n_taps
    h_proto = if spec.method == :kaiser_minphase
        _kaiser_sinc_lowpass(N, spec.fc_hz / spec.fs_hz, spec.kaiser_beta)
    else
        wp, ws_rad = 2π * spec.passband_edge_hz / spec.fs_hz, 2π * spec.stopband_edge_hz / spec.fs_hz
        design_filip_remez(N, [RemezBand(0.0, wp, 1.0, 1.0), RemezBand(ws_rad, Float64(π), 0.0, 10.0)]).taps_f64
    end

    h_mp = _factor_pd_minphase_kolmogorov(h_proto, N; pd_lift_db=spec.pd_lift_db, n_fft=n_fft)
    M = n_fft > 0 ? next_pow2(max(n_fft, 16 * N)) : next_pow2(max(8192, 16 * N))
    ws = SpectralWorkspace(M)
    freqs = Float64[(k - 1) * spec.fs_hz / M for k in 1:(ws.n_rfft)]
    H_real = eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, h_mp)

    pb_lo, pb_hi = Inf, 0.0
    @inbounds for k in 1:(ws.n_rfft)
        if freqs[k] <= spec.passband_edge_hz
            m = abs(H_real[k])
            m < pb_lo && (pb_lo = m)
            m > pb_hi && (pb_hi = m)
        end
    end
    pb_ripple_db = 20.0 * log10(max(pb_hi, 1e-12) / max(pb_lo, 1e-12))

    w_ny = 2π * spec.effective_nyquist_hz / spec.fs_hz
    re_ny, im_ny = 0.0, 0.0
    @inbounds for i in eachindex(h_mp)
        s, c = sincos(-w_ny * Float64(i - 1))
        re_ny += h_mp[i] * c
        im_ny += h_mp[i] * s
    end
    ny_atten_db = -20.0 * log10(max(hypot(re_ny, im_ny), 1e-15))

    m_bound = min(131_072, next_pow2(max(65_536, 128 * N)))
    sb_bound = bound_fir_band_continuous_hz(h_mp, spec.stopband_edge_hz, 0.5 * spec.fs_hz, spec.fs_hz; n_fft=m_bound)
    return ApodizingFilterResult(
        spec, h_mp, pb_ripple_db, ny_atten_db,
        sb_bound.continuous_stopband_atten_db, sb_bound,
        compute_oscillatory_preringing_db(h_mp), _true_peak_4x_dbtp(h_mp),
        certify_minphase_auto(h_mp),
    )
end

end # module TfsAndApodizing
