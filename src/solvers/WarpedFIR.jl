# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module WarpedFIR

using LinearAlgebra
using Printf
using Random
using ..SpectralFFTL: SpectralWorkspace, next_pow2
using ..FixedPoint: QFormatSpec, quantize_qmn
using ..Synthesis: compute_erb_weights, makima_interp, synthesize_linear_wls_qr, synthesize_minphase_kolmogorov
using ..CodegenCommon: validate_spdx_license, sanitize_snake_ident

export WFIRDesignResult, WFIRCertification, bark_warping_lambda, warped_turning_point_hz,
    warp_omega, unwarp_omega, design_wfir, eval_wfir_freq_response, eval_wfir_time_domain,
    certify_wfir, export_wfir_rust_const

"""Synthesized frequency-warped FIR (WFIR) filter with first-order all-pass delay element A(z)."""
struct WFIRDesignResult
    weights::Vector{Float64}
    lambda::Float64
    fs_hz::Float64
    turning_point_hz::Float64
    phase_mode::Symbol
    band_low_hz::Float64
    band_high_hz::Float64
    erb_err_f64_db::Float64
end

"""Post-quantization certification of a WFIR realization (quantizing both `weights` and `lambda`)."""
struct WFIRCertification
    coeff_format::QFormatSpec
    lambda_format::QFormatSpec
    weights_q::Vector{Float64}
    weights_int::Vector{Int64}
    lambda_q::Float64
    lambda_int::Int64
    erb_err_f64_db::Float64
    erb_err_q_db::Float64
    oracle_bits::Int
    rel_l2_f64::Float64
    rel_l2_f32::Float64
    denormal_free_f32::Bool
end

"""Smith & Abel (1999) Bark-scale bilinear all-pass warping parameter `λ_Bark(fs)`."""
function bark_warping_lambda(fs_hz::Real)::Float64
    fs = Float64(fs_hz)
    (isfinite(fs) && fs > 0.0) || throw(ArgumentError("fs_hz must be finite and positive"))
    return clamp(1.0674 * sqrt((2.0 / π) * atan(0.06583 * (fs / 1000.0))) - 0.1916, -0.999, 0.999)
end

"""Turning-point frequency `f_tp = (fs / 2π) * acos(λ)` where warped and linear resolutions match."""
function warped_turning_point_hz(lambda::Real, fs_hz::Real)::Float64
    lam, fs = Float64(lambda), Float64(fs_hz)
    (isfinite(lam) && abs(lam) < 1.0 && isfinite(fs) && fs > 0.0) ||
        throw(ArgumentError("need |lambda| < 1 and finite fs_hz > 0"))
    return (fs / (2.0 * π)) * acos(lam)
end

"""Map physical normalized frequency `ω ∈ [0, π]` to warped frequency `ω̃(ω, λ)`."""
@inline function warp_omega(omega::Real, lambda::Real)::Float64
    w, lam = Float64(omega), Float64(lambda)
    (isfinite(w) && isfinite(lam) && abs(lam) < 1.0) ||
        throw(ArgumentError("warp_omega requires finite omega and |lambda| < 1"))
    return w + 2.0 * atan(lam * sin(w), 1.0 - lam * cos(w))
end

"""Exact inverse of `warp_omega`: `unwarp_omega(ω̃, λ) = warp_omega(ω̃, -λ)`."""
@inline unwarp_omega(omega_tilde::Real, lambda::Real)::Float64 = warp_omega(omega_tilde, -Float64(lambda))

"""Evaluate `H(e^{jω}) = ∑_{k=0}^{N_w - 1} w[k+1] * A(e^{jω})^k` with `A(z) = (z⁻¹ - λ) / (1 - λ z⁻¹)`."""
function eval_wfir_freq_response(
    w::AbstractVector{<:Real}, lambda::Real, freqs_hz::AbstractVector{<:Real}, fs_hz::Real,
)::Vector{ComplexF64}
    lam, fs = Float64(lambda), Float64(fs_hz)
    (!isempty(w) && all(isfinite, w) && isfinite(lam) && abs(lam) < 1.0 && isfinite(fs) && fs > 0.0) ||
        throw(ArgumentError("eval_wfir_freq_response requires finite weights, |lambda| < 1, fs_hz > 0"))
    Nw = length(w)
    H = Vector{ComplexF64}(undef, length(freqs_hz))
    @inbounds for i in eachindex(freqs_hz)
        zm1 = cis(-2.0 * π * Float64(freqs_hz[i]) / fs)
        A = (zm1 - lam) / (1.0 - lam * zm1)
        acc = ComplexF64(Float64(w[Nw]), 0.0)
        for k in (Nw - 1):-1:1
            acc = acc * A + Float64(w[k])
        end
        H[i] = acc
    end
    return H
end

"""
    eval_wfir_time_domain(w, lambda, x; T=Float64) -> Vector{T}

Time-domain WFIR all-pass delay line realizing `A(z) = (z⁻¹ - λ)/(1 - λ z⁻¹)`:
`s_k[n] = s_{k-1}[n-1] + λ * (s_k[n-1] - s_{k-1}[n])`, `y[n] = ∑ w_k s_k[n]`.
Flushes subnormals for `IEEEFloat` types and supports `T = BigFloat` for `>128-bit` oracles.
"""
function eval_wfir_time_domain(
    w::AbstractVector{<:Real}, lambda::Real, x::AbstractVector{<:Real}; T::Type{<:AbstractFloat}=Float64,
)::Vector{T}
    !isempty(w) || throw(ArgumentError("WFIR weight vector cannot be empty"))
    Nw = length(w)
    wt, lam = T[T(v) for v in w], T(lambda)
    prev, curr = zeros(T, Nw), zeros(T, Nw)
    y = Vector{T}(undef, length(x))
    flush_dn = T <: Base.IEEEFloat
    dn_lim = flush_dn ? floatmin(T) : zero(T)
    @inbounds for n in eachindex(x)
        xn = T(x[n])
        flush_dn && abs(xn) < dn_lim && (xn = zero(T))
        curr[1] = xn
        acc = wt[1] * xn
        for k in 2:Nw
            sk = prev[k - 1] + lam * (prev[k] - curr[k - 1])
            flush_dn && abs(sk) < dn_lim && (sk = zero(T))
            curr[k] = sk
            acc += wt[k] * sk
        end
        flush_dn && abs(acc) < dn_lim && (acc = zero(T))
        y[n] = acc
        prev .= curr
    end
    return y
end

function _wfir_erb_err_db(w, lam, freqs_hz, target_mag_db, fs_hz, band_low_hz, band_high_hz)::Float64
    H = eval_wfir_freq_response(w, lam, freqs_hz, fs_hz)
    wt = compute_erb_weights(freqs_hz, band_low_hz, band_high_hz)
    num, den = 0.0, 0.0
    @inbounds for i in eachindex(freqs_hz)
        (band_low_hz <= freqs_hz[i] <= band_high_hz) || continue
        e = 20.0 * log10(max(abs(H[i]), 1e-12)) - target_mag_db[i]
        num += wt[i] * e * e; den += wt[i]
    end
    return den > 0.0 ? sqrt(num / den) : 0.0
end

"""
    design_wfir(freqs_hz, target_mag_db, fs_hz; n_taps=64, lambda=bark_warping_lambda(fs_hz),
                phase_mode=:minimum, band_low_hz=20.0, band_high_hz=nothing, use_wls_qr=true) -> WFIRDesignResult

Synthesize a Bark-warped (Smith & Abel, 1999) or custom-`lambda` frequency-warped FIR filter on the
uniform warped grid `ω̃ ∈ [0, π]`, certified with Glasberg & Moore (1990) ERB-weighted RMS error.
"""
function design_wfir(
    freqs_hz::AbstractVector{<:Real}, target_mag_db::AbstractVector{<:Real}, fs_hz::Real;
    n_taps::Int=64, lambda::Real=bark_warping_lambda(fs_hz), phase_mode::Symbol=:minimum,
    band_low_hz::Real=20.0, band_high_hz::Union{Nothing, Real}=nothing, use_wls_qr::Bool=true,
)::WFIRDesignResult
    fs, lam = Float64(fs_hz), Float64(lambda)
    (isfinite(fs) && fs > 0.0 && isfinite(lam) && abs(lam) < 1.0 && n_taps >= 3) ||
        throw(ArgumentError("design_wfir requires finite fs_hz > 0, |lambda| < 1 and n_taps >= 3"))
    phase_mode in (:minimum, :linear) || throw(ArgumentError("phase_mode must be :minimum or :linear"))
    length(freqs_hz) == length(target_mag_db) && length(freqs_hz) >= 2 &&
        all(isfinite, freqs_hz) && all(isfinite, target_mag_db) ||
        throw(ArgumentError("freqs_hz and target_mag_db must have equal length >= 2 and finite values"))

    fx, td = Float64.(freqs_hz), Float64.(target_mag_db)
    f_lo = Float64(band_low_hz)
    f_hi = band_high_hz === nothing ? min(0.49 * fs, fx[end]) : min(Float64(band_high_hz), 0.5 * fs)
    (isfinite(f_lo) && isfinite(f_hi) && 0.0 < f_lo < f_hi) || throw(ArgumentError("invalid band [$f_lo, $f_hi]"))

    n_fft = next_pow2(max(16 * n_taps, 2048))
    ws = SpectralWorkspace(n_fft)
    w_tilde = Float64[2.0 * π * (k - 1) / n_fft for k in 1:(ws.n_rfft)]
    f_phys = Float64[clamp((fs / (2.0 * π)) * unwarp_omega(wt, lam), fx[1], fx[end]) for wt in w_tilde]
    mag_lin = Float64[10.0^(v / 20.0) for v in makima_interp(fx, td, f_phys)]

    w_taps = if phase_mode == :minimum
        synthesize_minphase_kolmogorov(mag_lin, ws, n_taps)
    elseif use_wls_qr
        stride = max(1, ws.n_rfft ÷ max(8 * n_taps, 256))
        idx = unique!(vcat(collect(1:stride:(ws.n_rfft)), [ws.n_rfft]))
        f_w = Float64[w_tilde[k] * fs / (2.0 * π) for k in idx]
        wt_band = Float64[(f_lo <= f_phys[k] <= f_hi) ? 1.0 : 0.1 for k in idx]
        synthesize_linear_wls_qr(f_w, mag_lin[idx], wt_band, fs, n_taps; irls_iters=2)
    else
        H_sym = ComplexF64[ComplexF64(mag_lin[k], 0.0) * cis(-w_tilde[k] * 0.5 * (n_taps - 1)) for k in 1:(ws.n_rfft)]
        H_sym[1] = ComplexF64(real(H_sym[1]), 0.0); H_sym[end] = ComplexF64(real(H_sym[end]), 0.0)
        Float64[(ws.p_irfft * H_sym)[i] for i in 1:n_taps]
    end
    return WFIRDesignResult(w_taps, lam, fs, warped_turning_point_hz(lam, fs), phase_mode, f_lo, f_hi,
        _wfir_erb_err_db(w_taps, lam, fx, td, fs, f_lo, f_hi))
end

"""Quantize both `weights` and `lambda`, re-measure dense ERB error, and verify against `BigFloat(bits)`."""
function certify_wfir(
    res::WFIRDesignResult, freqs_hz::AbstractVector{<:Real}, target_mag_db::AbstractVector{<:Real};
    coeff_format::QFormatSpec=QFormatSpec(1, 23), lambda_format::QFormatSpec=QFormatSpec(1, 23),
    bits::Int=256, n_samples::Int=2048, seed::UInt64=UInt64(20260401),
)::WFIRCertification
    bits > 128 || throw(ArgumentError("Oracle precision must be strictly > 128 bits"))
    wq, wi = quantize_qmn(res.weights, coeff_format)
    lam_qv, lam_iv = quantize_qmn(Float64[res.lambda], lambda_format)
    lam_q, lam_i = lam_qv[1], lam_iv[1]

    fx, td = Float64.(freqs_hz), Float64.(target_mag_db)
    lo, hi = max(res.band_low_hz, fx[1]), min(res.band_high_hz, fx[end])
    dense = exp.(range(log(lo), log(hi); length=2048))
    t_dense = makima_interp(fx, td, dense)
    erb_f64 = _wfir_erb_err_db(res.weights, res.lambda, dense, t_dense, res.fs_hz, lo, hi)
    erb_q = _wfir_erb_err_db(wq, lam_q, dense, t_dense, res.fs_hz, lo, hi)

    x_q = round.(2.0^23 .* 0.5 .* (2.0 .* rand(MersenneTwister(seed), n_samples) .- 1.0)) ./ 2.0^23
    y_bf = setprecision(() -> eval_wfir_time_domain(wq, lam_q, x_q; T=BigFloat), BigFloat, bits)
    rel_f64 = Float64(norm(big.(eval_wfir_time_domain(wq, lam_q, x_q; T=Float64)) .- y_bf) / max(norm(y_bf), BigFloat(1e-30)))
    rel_f32 = Float64(norm(big.(eval_wfir_time_domain(wq, lam_q, x_q; T=Float32)) .- y_bf) / max(norm(y_bf), BigFloat(1e-30)))
    tail_in = zeros(Float64, 4 * n_samples); tail_in[1] = 1.0
    tail_f32 = eval_wfir_time_domain(wq, lam_q, tail_in; T=Float32)
    return WFIRCertification(coeff_format, lambda_format, wq, wi, lam_q, lam_i,
        erb_f64, erb_q, bits, rel_f64, rel_f32, !any(issubnormal, tail_f32))
end

"""Emit a `#![no_std]` `#![forbid(unsafe_code)]` Rust Edition 2024 WFIR module with `WfirFilter::process_sample`."""
function export_wfir_rust_const(
    res::WFIRDesignResult, path::AbstractString; module_name::AbstractString="wfir_coeffs",
    coeff_format::QFormatSpec=QFormatSpec(1, 23), lambda_format::QFormatSpec=QFormatSpec(1, 23),
    spdx_license::AbstractString="MPL-2.0",
)::String
    spdx = validate_spdx_license(spdx_license)
    mod = sanitize_snake_ident(module_name; prefix="wfir_")
    wq, wi = quantize_qmn(res.weights, coeff_format)
    lam_qv, lam_iv = quantize_qmn(Float64[res.lambda], lambda_format)
    lam_q, lam_i = lam_qv[1], lam_iv[1]
    Nw = length(wq)
    it = coeff_format.total_bits <= 32 ? "i32" : "i64"
    qn = "Q$(coeff_format.int_bits)_$(coeff_format.frac_bits)"

    io = IOBuffer()
    # REUSE-IgnoreStart
    print(io, """
    // SPDX-License-Identifier: $spdx
    //! `$mod`: Bark/custom-lambda Warped FIR ($Nw taps, lambda = $(@sprintf("%.6f", lam_q))) from PhaseCraft.
    //! First-order all-pass delay line: A(z) = (z^-1 - lambda) / (1 - lambda * z^-1).
    //! Edition 2024, MSRV 1.93.
    #![no_std]
    #![forbid(unsafe_code)]

    pub const N_TAPS: usize = $Nw;
    pub const SAMPLE_RATE_HZ: f64 = $(@sprintf("%.17e", res.fs_hz));
    pub const TURNING_POINT_HZ: f64 = $(@sprintf("%.17e", res.turning_point_hz));
    pub const LAMBDA_F64: f64 = $(@sprintf("%.17e", lam_q));
    pub const LAMBDA_F32: f32 = $(@sprintf("%.9e", Float32(lam_q)));
    pub const LAMBDA_FRAC_BITS: u32 = $(lambda_format.frac_bits);
    pub const LAMBDA_INT: i64 = $lam_i;
    pub const $(qn)_FRAC_BITS: u32 = $(coeff_format.frac_bits);

    pub const WEIGHTS_F64: [f64; N_TAPS] = [
    $(join(("    " * @sprintf("%.17e", v) * ",\n" for v in wq)))];
    pub const WEIGHTS_F32: [f32; N_TAPS] = [
    $(join(("    " * @sprintf("%.9e", Float32(v)) * ",\n" for v in wq)))];
    pub const WEIGHTS_$qn: [$it; N_TAPS] = [
    $(join(("    $v,\n" for v in wi)))];

    #[derive(Clone, Debug)]
    pub struct WfirFilter {
        prev: [f64; N_TAPS],
    }

    impl WfirFilter {
        pub const fn new() -> Self { Self { prev: [0.0; N_TAPS] } }
        pub fn reset(&mut self) { self.prev = [0.0; N_TAPS]; }
        pub fn process_sample(&mut self, x: f64) -> f64 {
            let mut curr = [0.0_f64; N_TAPS];
            curr[0] = x;
            let mut acc = WEIGHTS_F64[0] * x;
            let mut k = 1;
            while k < N_TAPS {
                let sk = self.prev[k - 1] + LAMBDA_F64 * (self.prev[k] - curr[k - 1]);
                curr[k] = if sk.abs() < f64::MIN_POSITIVE { 0.0 } else { sk };
                acc += WEIGHTS_F64[k] * curr[k];
                k += 1;
            }
            self.prev = curr;
            if acc.abs() < f64::MIN_POSITIVE { 0.0 } else { acc }
        }
    }

    impl Default for WfirFilter { fn default() -> Self { Self::new() } }
    """)
    # REUSE-IgnoreEnd
    mkpath(dirname(abspath(path)))
    write(path, take!(io))
    return String(path)
end

end # module WarpedFIR
