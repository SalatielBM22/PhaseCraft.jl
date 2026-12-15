module Synthesis

using LinearAlgebra
using Statistics
using ..Spec
using ..SpectralFFTL

export SynthesisResult,
    makima_interp,
    hz_to_erb,
    erb_bandwidth_hz,
    smooth_fractional_octave,
    smooth_erb,
    smooth_fdw,
    kaiser_window,
    dolph_chebyshev_window,
    kirkeby_eq_response,
    synthesize_linear_wls_qr,
    synthesize_linear_windowed,
    synthesize_minphase_kolmogorov,
    synthesize_minphase_dhct,
    synthesize_mixed_kirkeby,
    synthesize_apodizing,
    synthesize_fir,
    certify_minphase_schur_cohn,
    quantize_taps,
    compute_preringing_db,
    compute_erb_weights

"""
    SynthesisResult

Realized FIR tap vector with phase class and diagnostic metadata.
"""
struct SynthesisResult
    taps::Vector{Float64}
    phase_class::PhaseClass
    n_taps::Int
    fs_hz::Float64
    method_name::String
end

"""
    makima_interp(x, y, xq) -> Vector{Float64}

Modified Akima piecewise cubic Hermite interpolation (Akima 1970; Moler & Ionita 2019).
Eliminates cubic-spline overshoot near flat plateaus and sharp spectral transitions.
"""
function makima_interp(
    x::AbstractVector{Float64},
    y::AbstractVector{Float64},
    xq::AbstractVector{Float64},
)::Vector{Float64}
    n = length(x)
    n >= 2 || throw(ArgumentError("makima_interp requires at least 2 points"))
    if n == 2
        slope = (y[2] - y[1]) / (x[2] - x[1])
        return Float64[y[1] + slope * (clamp(q, x[1], x[2]) - x[1]) for q in xq]
    end

    # Secant slopes m[1..n-1], padded by 2 on each end -> length n+3
    m = Vector{Float64}(undef, n + 3)
    @inbounds for i in 1:(n - 1)
        m[i + 2] = (y[i + 1] - y[i]) / (x[i + 1] - x[i])
    end
    # Extrapolated boundary slopes (Akima rule)
    m[2] = 2.0 * m[3] - m[4]
    m[1] = 2.0 * m[2] - m[3]
    m[n + 2] = 2.0 * m[n + 1] - m[n]
    m[n + 3] = 2.0 * m[n + 2] - m[n + 1]

    # Modified Akima weights and node derivatives d[1..n]
    d = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        m0 = m[i]
        m1 = m[i + 1]
        m2 = m[i + 2]
        m3 = m[i + 3]
        w1 = abs(m3 - m2) + 0.5 * abs(m3 + m2)
        w2 = abs(m1 - m0) + 0.5 * abs(m1 + m0)
        denom = w1 + w2
        d[i] = denom == 0.0 ? 0.5 * (m1 + m2) : (w1 * m1 + w2 * m2) / denom
    end

    out = Vector{Float64}(undef, length(xq))
    @inbounds for j in eachindex(xq)
        q = xq[j]
        if q <= x[1]
            out[j] = y[1]
        elseif q >= x[n]
            out[j] = y[n]
        else
            k = clamp(searchsortedlast(x, q), 1, n - 1)
            h = x[k + 1] - x[k]
            t = (q - x[k]) / h
            t2 = t * t
            t3 = t2 * t
            h00 = 2.0 * t3 - 3.0 * t2 + 1.0
            h10 = t3 - 2.0 * t2 + t
            h01 = -2.0 * t3 + 3.0 * t2
            h11 = t3 - t2
            out[j] = h00 * y[k] + h10 * h * d[k] + h01 * y[k + 1] + h11 * h * d[k + 1]
        end
    end
    return out
end

"""
    hz_to_erb(f_hz) -> Float64

Glasberg & Moore (1990) ERB-rate scale in Cam.
"""
@inline hz_to_erb(f_hz::Float64)::Float64 = 21.4 * log10(1.0 + 0.00437 * max(f_hz, 0.0))

"""
    erb_bandwidth_hz(f_hz) -> Float64

Equivalent Rectangular Bandwidth (Hz) at center frequency `f_hz` (Glasberg & Moore 1990).
"""
@inline erb_bandwidth_hz(f_hz::Float64)::Float64 = 24.7 * (0.00437 * max(f_hz, 0.0) + 1.0)

"""
    compute_erb_weights(freqs_hz, band_low_hz, band_high_hz) -> Vector{Float64}

Compute perceptual ERB-density integration weights on an arbitrary frequency grid.
Each bin inside `[band_low_hz, band_high_hz]` is weighted by `d(ERB)/df * df`, normalized to sum to 1.
"""
function compute_erb_weights(
    freqs_hz::AbstractVector{Float64},
    band_low_hz::Float64,
    band_high_hz::Float64,
)::Vector{Float64}
    n = length(freqs_hz)
    w = zeros(Float64, n)
    wsum = 0.0
    @inbounds for i in 1:n
        f = freqs_hz[i]
        if band_low_hz <= f <= band_high_hz
            df = if i == 1
                freqs_hz[2] - freqs_hz[1]
            elseif i == n
                freqs_hz[n] - freqs_hz[n - 1]
            else
                0.5 * (freqs_hz[i + 1] - freqs_hz[i - 1])
            end
            wi = max(df, 1e-12) / erb_bandwidth_hz(f)
            w[i] = wi
            wsum += wi
        end
    end
    if wsum > 0.0
        inv_s = 1.0 / wsum
        @inbounds for i in 1:n
            w[i] *= inv_s
        end
    end
    return w
end

"""
    smooth_fractional_octave(freqs_hz, mag_db, fraction=3.0) -> Vector{Float64}

IEC 61260-1 fractional-octave (1/`fraction` octave) power-domain smoothing with raised-cosine kernel.
"""
function smooth_fractional_octave(
    freqs_hz::AbstractVector{Float64},
    mag_db::AbstractVector{Float64},
    fraction::Float64=3.0,
)::Vector{Float64}
    fraction > 0.0 || return collect(mag_db)
    n = length(freqs_hz)
    lin_pow = Float64[10.0^(0.1 * m) for m in mag_db]
    out_db = Vector{Float64}(undef, n)
    half_oct = 0.5 / fraction
    @inbounds for i in 1:n
        fc = freqs_hz[i]
        if fc <= 0.0
            out_db[i] = mag_db[i]
            continue
        end
        f_lo = fc * 2.0^(-half_oct)
        f_hi = fc * 2.0^(half_oct)
        j_lo = max(1, searchsortedfirst(freqs_hz, f_lo))
        j_hi = min(n, searchsortedlast(freqs_hz, f_hi))
        acc = 0.0
        wsum = 0.0
        for j in j_lo:j_hi
            fj = max(freqs_hz[j], 1e-6)
            u = abs(log2(fj / fc)) / half_oct
            if u <= 1.0
                wj = 0.5 * (1.0 + cos(π * u))
                acc += wj * lin_pow[j]
                wsum += wj
            end
        end
        out_db[i] = wsum > 0.0 ? 10.0 * log10(max(acc / wsum, 1e-24)) : mag_db[i]
    end
    return out_db
end

"""
    smooth_erb(freqs_hz, mag_db; width_erb=1.0) -> Vector{Float64}

Perceptual ERB-scale power-domain smoothing (Glasberg & Moore 1990).
"""
function smooth_erb(
    freqs_hz::AbstractVector{Float64},
    mag_db::AbstractVector{Float64};
    width_erb::Float64=1.0,
)::Vector{Float64}
    n = length(freqs_hz)
    lin_pow = Float64[10.0^(0.1 * m) for m in mag_db]
    out_db = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        fc = freqs_hz[i]
        bw = 0.5 * width_erb * erb_bandwidth_hz(fc)
        j_lo = max(1, searchsortedfirst(freqs_hz, fc - bw))
        j_hi = min(n, searchsortedlast(freqs_hz, fc + bw))
        acc = 0.0
        wsum = 0.0
        for j in j_lo:j_hi
            u = abs(freqs_hz[j] - fc) / max(bw, 1e-9)
            if u <= 1.0
                wj = 0.5 * (1.0 + cos(π * u))
                acc += wj * lin_pow[j]
                wsum += wj
            end
        end
        out_db[i] = wsum > 0.0 ? 10.0 * log10(max(acc / wsum, 1e-24)) : mag_db[i]
    end
    return out_db
end

"""
    smooth_fdw(freqs_hz, mag_db; cycles=15.0) -> Vector{Float64}

Frequency-Dependent Windowing (FDW; Hatziantoniou & Mourjopoulos 2000; Karjalainen & Paatero 2001)
implemented in the frequency domain with effective smoothing bandwidth `df(f) = f / cycles`.
"""
function smooth_fdw(
    freqs_hz::AbstractVector{Float64},
    mag_db::AbstractVector{Float64};
    cycles::Float64=15.0,
)::Vector{Float64}
    # Effective fractional-octave equivalent of `cycles` Hann-windowed periods
    equiv_frac = max(0.5, 0.5 * cycles * log(2.0))
    return smooth_fractional_octave(freqs_hz, mag_db, equiv_frac)
end

function apply_smoothing(
    freqs_hz::AbstractVector{Float64},
    mag_db::AbstractVector{Float64},
    policy::EQPolicy;
    override_fraction::Union{Nothing, Float64}=nothing,
)::Vector{Float64}
    frac = override_fraction === nothing ? policy.smoothing_fraction : override_fraction
    if policy.smoothing_mode == SMOOTH_NONE
        return collect(mag_db)
    elseif policy.smoothing_mode == SMOOTH_FRAC_OCTAVE
        return smooth_fractional_octave(freqs_hz, mag_db, frac)
    elseif policy.smoothing_mode == SMOOTH_ERB
        return smooth_erb(freqs_hz, mag_db; width_erb=max(0.25, 3.0 / max(frac, 0.5)))
    else
        return smooth_fdw(freqs_hz, mag_db; cycles=policy.fdw_cycles * (frac / max(policy.smoothing_fraction, 1e-3)))
    end
end

"""
    bessel_i0(x) -> Float64

Zero-order modified Bessel function of the first kind `I_0(x)` evaluated via convergent power series.
"""
function bessel_i0(x::Float64)::Float64
    ax = abs(x)
    half_x = 0.5 * ax
    term = 1.0
    acc = 1.0
    for k in 1:40
        term *= (half_x / k)^2
        acc += term
        if term < 1e-16 * acc
            break
        end
    end
    return acc
end

"""
    kaiser_window(N::Int, beta::Float64) -> Vector{Float64}

Symmetric Kaiser window of length `N` with shape parameter `beta`.
"""
function kaiser_window(N::Int, beta::Float64)::Vector{Float64}
    N == 1 && return [1.0]
    w = Vector{Float64}(undef, N)
    inv_i0 = 1.0 / bessel_i0(beta)
    M = 0.5 * (N - 1)
    @inbounds for n in 0:(N - 1)
        r = (n - M) / M
        arg = max(0.0, 1.0 - r * r)
        w[n + 1] = bessel_i0(beta * sqrt(arg)) * inv_i0
    end
    return w
end

"""
    dolph_chebyshev_window(N::Int, atten_db::Float64) -> Vector{Float64}

Dolph-Chebyshev window of length `N` with equiripple sidelobes at `-atten_db`,
synthesized via Chebyshev polynomial evaluation and `FFTL.plan_rfft` / `plan_irfft`.
"""
function dolph_chebyshev_window(N::Int, atten_db::Float64)::Vector{Float64}
    N <= 2 && return ones(Float64, N)
    att = max(atten_db, 20.0)
    gamma = 10.0^(att / 20.0)
    M = N - 1
    beta = cosh(acosh(gamma) / M)
    W = Vector{ComplexF64}(undef, N)
    @inbounds for k in 0:(N - 1)
        x = beta * cos(π * k / N)
        val = abs(x) <= 1.0 ? cos(M * acos(x)) : cosh(M * acosh(abs(x))) * (x < 0 && isodd(M) ? -1.0 : 1.0)
        # Shift to zero-phase centered at (N-1)/2
        phase = -π * k * (N - 1) / N
        W[k + 1] = val * cis(phase)
    end
    # Use FFTL.ifft (single-threaded) to recover time-domain symmetric window
    p = FFTL.plan_ifft(W; threads=1)
    w_c = p * W
    w = Float64[real(z) for z in w_c]
    # Enforce exact symmetry and unit peak
    peak = maximum(abs, w)
    if peak > 0.0
        w ./= peak
    end
    @inbounds for i in 1:(N ÷ 2)
        avg = 0.5 * (w[i] + w[N - i + 1])
        w[i] = avg
        w[N - i + 1] = avg
    end
    return w
end

"""
    kirkeby_eq_response(freqs_hz, meas_db, target_db, constraints, policy; beta_scale=1.0, hf_rolloff_db=0.0) -> (mag_lin, mag_db)

Compute frequency-dependent Kirkeby-regularized inverse EQ magnitude response:
    H_inv(w) = (T(w) * H_m*(w)) / (|H_m(w)|^2 + beta(w))
with explicit gain ceilings (`[max_cut_db, max_boost_db]`) and smooth out-of-band roll-off.
"""
function kirkeby_eq_response(
    freqs_hz::AbstractVector{Float64},
    meas_db::AbstractVector{Float64},
    target_db::AbstractVector{Float64},
    constraints::HardConstraints,
    policy::EQPolicy;
    beta_scale::Float64=1.0,
    hf_rolloff_db::Float64=0.0,
)::Tuple{Vector{Float64}, Vector{Float64}}
    n = length(freqs_hz)
    mag_lin = Vector{Float64}(undef, n)
    mag_db = Vector{Float64}(undef, n)
    b_in = max(policy.kirkeby_beta_inband * beta_scale, 1e-8)
    b_out = max(policy.kirkeby_beta_outband * beta_scale, 1e-6)
    f_lo = constraints.band_low_hz
    f_hi = constraints.band_high_hz
    nyq = 0.5 * constraints.fs_hz

    @inbounds for i in 1:n
        f = freqs_hz[i]
        hm = 10.0^(meas_db[i] / 20.0)
        ht = 10.0^(target_db[i] / 20.0)
        # Smooth transition of Kirkeby beta(f) between in-band and out-of-band
        t_lo = f < f_lo ? clamp((f_lo - f) / max(f_lo, 1.0), 0.0, 1.0) : 0.0
        t_hi = f > f_hi ? clamp((f - f_hi) / max(nyq - f_hi, 1.0), 0.0, 1.0) : 0.0
        out_mix = max(t_lo, t_hi)
        beta = b_in * (1.0 - out_mix) + b_out * out_mix

        # Kirkeby regularized magnitude inversion
        h_eq = (ht * hm) / (hm * hm + beta)
        db = 20.0 * log10(max(h_eq, 1e-12))

        # Apply gain ceilings
        db = clamp(db, policy.max_cut_db, policy.max_boost_db)

        # Smooth stopband / ultrasonic attenuation outside [band_low_hz, band_high_hz]
        if f > f_hi
            u = clamp((f - f_hi) / max(nyq - f_hi, 1.0), 0.0, 1.0)
            atten = (constraints.min_stopband_atten_db + 6.0 + hf_rolloff_db) * (0.5 * (1.0 - cos(π * u)))^1.5
            db -= atten
        elseif f < 0.5 * f_lo
            u = clamp((0.5 * f_lo - f) / max(0.5 * f_lo, 1.0), 0.0, 1.0)
            db -= 18.0 * u * u
        end

        mag_db[i] = db
        mag_lin[i] = 10.0^(db / 20.0)
    end
    return mag_lin, mag_db
end

"""
    build_target_grid(spec, ws; smoothing_fraction=nothing, beta_scale=1.0, hf_rolloff_db=0.0)

Resample measured and target FR onto the one-sided FFTL frequency grid using `makima_interp`,
apply perceptual smoothing, and compute the Kirkeby-regularized desired EQ magnitude response.
"""
function build_target_grid(
    spec::FIRDesignSpec,
    ws::SpectralWorkspace;
    smoothing_fraction::Union{Nothing, Float64}=nothing,
    beta_scale::Float64=1.0,
    hf_rolloff_db::Float64=0.0,
)
    fs = spec.constraints.fs_hz
    n_rfft = ws.n_rfft
    freqs = Float64[(k - 1) * (fs / ws.n_fft) for k in 1:n_rfft]

    meas_raw = makima_interp(spec.measured.freqs_hz, spec.measured.mag_db, freqs)
    targ_raw = makima_interp(spec.target.freqs_hz, spec.target.mag_db, freqs)
    meas_smooth = apply_smoothing(freqs, meas_raw, spec.eq_policy; override_fraction=smoothing_fraction)

    mag_lin, mag_db = kirkeby_eq_response(
        freqs,
        meas_smooth,
        targ_raw,
        spec.constraints,
        spec.eq_policy;
        beta_scale=beta_scale,
        hf_rolloff_db=hf_rolloff_db,
    )
    return (
        freqs=freqs,
        meas_raw_db=meas_raw,
        meas_smooth_db=meas_smooth,
        target_db=targ_raw,
        eq_mag_lin=mag_lin,
        eq_mag_db=mag_db,
    )
end

"""
    synthesize_linear_wls_qr(freqs_hz, desired_mag, weights, fs_hz, N; irls_iters=0, lp=4.0) -> Vector{Float64}

Type-I linear-phase FIR synthesis via Weighted Least Squares solved strictly with
**Householder QR** (`qr(W .* A) \\ (W .* d)` — never forming normal equations `A'A`).
Optional Iteratively Reweighted Least Squares (`irls_iters > 0`) approximates `L_p` / minimax error.
"""
function synthesize_linear_wls_qr(
    freqs_hz::AbstractVector{Float64},
    desired_mag::AbstractVector{Float64},
    weights::AbstractVector{Float64},
    fs_hz::Float64,
    N::Int;
    irls_iters::Int=0,
    lp::Float64=4.0,
)::Vector{Float64}
    N_odd = isodd(N) ? N : N + 1
    M = (N_odd - 1) >> 1
    K = length(freqs_hz)
    # Cosine design matrix A[k, m+1] = cos(m * omega_k), m = 0..M
    A = Matrix{Float64}(undef, K, M + 1)
    @inbounds for k in 1:K
        w = 2π * freqs_hz[k] / fs_hz
        A[k, 1] = 1.0
        for m in 1:M
            A[k, m + 1] = cos(m * w)
        end
    end

    w_cur = Float64[max(wi, 1e-12) for wi in weights]
    a = zeros(Float64, M + 1)
    n_passes = max(1, 1 + irls_iters)
    for iter in 1:n_passes
        sw = sqrt.(w_cur)
        Aw = A .* sw
        bw = desired_mag .* sw
        # Householder QR factorization (never A'A)
        F = qr(Aw)
        a = F \ bw
        if iter < n_passes
            res = A * a .- desired_mag
            eps_r = 1e-6
            @inbounds for k in 1:K
                w_cur[k] = weights[k] * (abs(res[k]) + eps_r)^(lp - 2.0)
            end
        end
    end

    # Reconstruct symmetric Type-I impulse response h[1..N_odd]
    h = Vector{Float64}(undef, N_odd)
    h[M + 1] = a[1]
    @inbounds for m in 1:M
        val = 0.5 * a[m + 1]
        h[M + 1 - m] = val
        h[M + 1 + m] = val
    end
    return h
end

"""
    synthesize_linear_windowed(mag_rfft, ws, N; window_type=:kaiser, kaiser_beta=6.5, cheb_atten_db=70.0) -> Vector{Float64}

Linear-phase Type-I FIR via regularized frequency sampling (`FFTL.plan_irfft`) + Kaiser or Dolph-Chebyshev windowing.
"""
function synthesize_linear_windowed(
    mag_rfft::AbstractVector{Float64},
    ws::SpectralWorkspace,
    N::Int;
    window_type::Symbol=:kaiser,
    kaiser_beta::Float64=6.5,
    cheb_atten_db::Float64=70.0,
)::Vector{Float64}
    N_odd = isodd(N) ? N : N + 1
    M = (N_odd - 1) >> 1
    n_fft = ws.n_fft
    @inbounds for k in 1:(ws.n_rfft)
        ws.spec_buf[k] = ComplexF64(mag_rfft[k], 0.0)
    end
    irfft!(ws.real_buf, ws, ws.spec_buf)

    win = window_type == :dolph_chebyshev ?
        dolph_chebyshev_window(N_odd, cheb_atten_db) :
        kaiser_window(N_odd, kaiser_beta)

    h = Vector{Float64}(undef, N_odd)
    # Zero-phase circular shift by M samples into causal linear-phase [1..N_odd]
    @inbounds for i in 1:N_odd
        src = mod(i - 1 - M, n_fft) + 1
        h[i] = ws.real_buf[src] * win[i]
    end
    return h
end

"""
    synthesize_minphase_kolmogorov(mag_rfft, ws, N; mag_floor=1e-12) -> Vector{Float64}

Real minimum-phase FIR synthesis via **Kolmogorov spectral factorization** (complex cepstrum)
executed on `FFTL.jl` (`plan_rfft` / `plan_irfft` / `plan_fft` / `plan_ifft`, `threads=1`)
with strict positive floor `mag_floor > 0` and zero-padding anti-aliasing (`ws.n_fft >> N`).
"""
function synthesize_minphase_kolmogorov(
    mag_rfft::AbstractVector{Float64},
    ws::SpectralWorkspace,
    N::Int;
    mag_floor::Float64=1e-12,
)::Vector{Float64}
    M = ws.n_fft
    half = M >> 1
    @inbounds for k in 1:(ws.n_rfft)
        ws.spec_buf[k] = ComplexF64(log(max(mag_rfft[k], mag_floor)), 0.0)
    end
    # Real cepstrum via irfft! (purely real since log|H| is real & even)
    irfft!(ws.real_buf, ws, ws.spec_buf)
    # Causal Kolmogorov lifter
    @inbounds begin
        ws.real_buf2[1] = ws.real_buf[1]
        for k in 2:half
            ws.real_buf2[k] = 2.0 * ws.real_buf[k]
        end
        ws.real_buf2[half + 1] = ws.real_buf[half + 1]
        for k in (half + 2):M
            ws.real_buf2[k] = 0.0
        end
    end
    # Forward rfft of causal cepstrum yields log|H_mp| + j * phi_min
    rfft!(ws.spec_buf, ws, ws.real_buf2)
    @inbounds for k in 1:(ws.n_rfft)
        ws.spec_buf2[k] = exp(ws.spec_buf[k])
    end
    irfft!(ws.real_buf, ws, ws.spec_buf2)
    h = Vector{Float64}(undef, N)
    @inbounds for i in 1:N
        h[i] = ws.real_buf[i]
    end
    return h
end

"""
    synthesize_minphase_dhct(mag_rfft, ws, N; mag_floor=1e-12) -> Vector{Float64}

Purely real minimum-phase FIR synthesis via **Discrete Hartley / Cosine Transform (DHT/DHCT)**
(Bracewell 1983; Pei & Jaw 1989) using `FFTL.plan_r2r(..., FFTL.DHT; threads=1)`.
Zero complex arithmetic is performed in the cepstral and Hilbert stages.
"""
function synthesize_minphase_dhct(
    mag_rfft::AbstractVector{Float64},
    ws::SpectralWorkspace,
    N::Int;
    mag_floor::Float64=1e-12,
)::Vector{Float64}
    M = ws.n_fft
    half = M >> 1
    inv_M = 1.0 / Float64(M)

    # 1. Populate full real even log-magnitude spectrum L[0..M-1]
    @inbounds begin
        ws.real_buf[1] = log(max(mag_rfft[1], mag_floor))
        ws.real_buf[half + 1] = log(max(mag_rfft[half + 1], mag_floor))
        for k in 2:half
            v = log(max(mag_rfft[k], mag_floor))
            ws.real_buf[k] = v
            ws.real_buf[M - k + 2] = v
        end
    end

    # 2. Purely real DHT -> real cepstrum c[n] = (1/M) DHT(L) (sine part cancels for even L)
    dht!(ws.dht_buf, ws, ws.real_buf)

    # 3. Causal lifter in real quefrency domain
    @inbounds begin
        ws.real_buf2[1] = ws.dht_buf[1] * inv_M
        for k in 2:half
            ws.real_buf2[k] = 2.0 * ws.dht_buf[k] * inv_M
        end
        ws.real_buf2[half + 1] = ws.dht_buf[half + 1] * inv_M
        for k in (half + 2):M
            ws.real_buf2[k] = 0.0
        end
    end

    # 4. Forward real DHT of causal cepstrum -> X_H[k] = Re(log H) - Im(log H)
    dht!(ws.dht_buf, ws, ws.real_buf2)

    # 5. Reconstruct purely real Hartley spectrum of H_mp = exp(log|H| + j*phi_min)
    #    Re(log H) = 0.5*(X_H[k] + X_H[M-k]),  phi_min = -0.5*(X_H[k] - X_H[M-k])
    #    H_H[k] = exp(Re) * (cos(phi) - sin(phi))
    @inbounds begin
        ws.real_buf[1] = exp(ws.dht_buf[1])
        ws.real_buf[half + 1] = exp(ws.dht_buf[half + 1])
        for k in 2:half
            km = M - k + 2
            xh_p = ws.dht_buf[k]
            xh_m = ws.dht_buf[km]
            re_log = 0.5 * (xh_p + xh_m)
            phi = -0.5 * (xh_p - xh_m)
            amp = exp(re_log)
            s, c = sincos(phi)
            # For +k: Re - Im = amp*(c - s); for -k (conjugate): Re + Im = amp*(c + s)
            ws.real_buf[k] = amp * (c - s)
            ws.real_buf[km] = amp * (c + s)
        end
    end

    # 6. Inverse purely real DHT -> h_min[n] = (1/M) DHT(H_H)
    dht!(ws.dht_buf, ws, ws.real_buf)
    h = Vector{Float64}(undef, N)
    @inbounds for i in 1:N
        h[i] = ws.dht_buf[i] * inv_M
    end
    return h
end

"""
    synthesize_mixed_kirkeby(mag_rfft, excess_phase_rfft, ws, N; excess_weight=0.5, kaiser_beta=5.5) -> Vector{Float64}

Mixed-phase perceptual FIR (Kirkeby regularized excess-phase inversion + asymmetric temporal envelope)
combining minimum-phase Kolmogorov response with controlled excess-phase compensation.
"""
function synthesize_mixed_kirkeby(
    mag_rfft::AbstractVector{Float64},
    excess_phase_rfft::AbstractVector{Float64},
    ws::SpectralWorkspace,
    N::Int;
    excess_weight::Float64=0.5,
    kaiser_beta::Float64=5.5,
    mag_floor::Float64=1e-12,
)::Vector{Float64}
    M = ws.n_fft
    half = M >> 1
    # Step 1: Minimum phase via Kolmogorov
    @inbounds for k in 1:(ws.n_rfft)
        ws.spec_buf[k] = ComplexF64(log(max(mag_rfft[k], mag_floor)), 0.0)
    end
    irfft!(ws.real_buf, ws, ws.spec_buf)
    @inbounds begin
        ws.real_buf2[1] = ws.real_buf[1]
        for k in 2:half
            ws.real_buf2[k] = 2.0 * ws.real_buf[k]
        end
        ws.real_buf2[half + 1] = ws.real_buf[half + 1]
        for k in (half + 2):M
            ws.real_buf2[k] = 0.0
        end
    end
    rfft!(ws.spec_buf, ws, ws.real_buf2)

    # Step 2: Combine minimum phase with weighted excess-phase inverse and small causal pre-delay
    pre_delay = max(1, round(Int, 0.15 * (N - 1) * clamp(excess_weight, 0.0, 1.0)))
    @inbounds for k in 1:(ws.n_rfft)
        w = 2π * (k - 1) / M
        phi_min = imag(ws.spec_buf[k])
        phi_ex = -excess_weight * excess_phase_rfft[k]
        phi_tot = phi_min + phi_ex - w * pre_delay
        ws.spec_buf2[k] = exp(real(ws.spec_buf[k])) * cis(phi_tot)
    end
    irfft!(ws.real_buf, ws, ws.spec_buf2)

    # Step 3: Asymmetric temporal envelope tapering pre-echo and post-tail smoothly
    win = kaiser_window(N, kaiser_beta)
    h = Vector{Float64}(undef, N)
    @inbounds for i in 1:N
        # Keep right-half window gentle while tapering pre-delay leading edge
        w_env = i <= pre_delay ? (0.5 * (1.0 - cos(π * (i - 1) / max(pre_delay, 1)))) :
                                 win[min(N, (N >> 1) + 1 + round(Int, (i - pre_delay) * ((N >> 1) / max(N - pre_delay, 1))))]
        h[i] = ws.real_buf[i] * w_env
    end
    return h
end

"""
    synthesize_apodizing(mag_rfft, ws, N; alpha=0.2, kaiser_beta=6.0, mag_floor=1e-12) -> Vector{Float64}

Intermediate-phase / Apodizing FIR (Craven 2004): continuous phase interpolation `alpha in [0, 1]`
between minimum phase (`alpha = 0`) and linear phase (`alpha = 1`), trading pre-ringing against group delay.
"""
function synthesize_apodizing(
    mag_rfft::AbstractVector{Float64},
    ws::SpectralWorkspace,
    N::Int;
    alpha::Float64=0.2,
    kaiser_beta::Float64=6.0,
    mag_floor::Float64=1e-12,
)::Vector{Float64}
    a = clamp(alpha, 0.0, 1.0)
    M = ws.n_fft
    half = M >> 1
    # Minimum-phase log-spectrum
    @inbounds for k in 1:(ws.n_rfft)
        ws.spec_buf[k] = ComplexF64(log(max(mag_rfft[k], mag_floor)), 0.0)
    end
    irfft!(ws.real_buf, ws, ws.spec_buf)
    @inbounds begin
        ws.real_buf2[1] = ws.real_buf[1]
        for k in 2:half
            ws.real_buf2[k] = 2.0 * ws.real_buf[k]
        end
        ws.real_buf2[half + 1] = ws.real_buf[half + 1]
        for k in (half + 2):M
            ws.real_buf2[k] = 0.0
        end
    end
    rfft!(ws.spec_buf, ws, ws.real_buf2)

    # Target group delay scales smoothly with alpha: 0 -> min-phase, 1 -> (N-1)/2 linear phase
    delay_lin = 0.5 * (N - 1)
    @inbounds for k in 1:(ws.n_rfft)
        w = 2π * (k - 1) / M
        phi_min = imag(ws.spec_buf[k])
        phi_lin = -w * delay_lin
        phi = (1.0 - a) * phi_min + a * phi_lin
        ws.spec_buf2[k] = exp(real(ws.spec_buf[k])) * cis(phi)
    end
    irfft!(ws.real_buf, ws, ws.spec_buf2)

    # Asymmetric apodizing window centered at `peak_idx`
    peak_idx = clamp(round(Int, 1 + a * delay_lin), 1, N)
    win = kaiser_window(2 * N - 1, kaiser_beta)
    h = Vector{Float64}(undef, N)
    @inbounds for i in 1:N
        # Align symmetric Kaiser peak (index N) to peak_idx
        w_idx = clamp(N + (i - peak_idx), 1, 2 * N - 1)
        h[i] = ws.real_buf[i] * win[w_idx]
    end
    return h
end

"""
    synthesize_fir(spec, ws, phase_class, N; ...) -> SynthesisResult

Unified dispatcher across all 5 phase classes using `FFTL.jl` and `FIRDesignSpec`.
"""
function synthesize_fir(
    spec::FIRDesignSpec,
    ws::SpectralWorkspace,
    phase_class::PhaseClass,
    N::Int;
    smoothing_fraction::Union{Nothing, Float64}=nothing,
    beta_scale::Float64=1.0,
    phase_alpha::Float64=0.2,
    kaiser_beta::Float64=6.0,
    hf_rolloff_db::Float64=0.0,
    use_wls_qr::Bool=false,
    irls_iters::Int=0,
)::SynthesisResult
    grid = build_target_grid(
        spec,
        ws;
        smoothing_fraction=smoothing_fraction,
        beta_scale=beta_scale,
        hf_rolloff_db=hf_rolloff_db,
    )

    h = if phase_class == PHASE_LINEAR
        if use_wls_qr && N <= 255
            # Subsample dense grid to ~4N points for fast Householder QR
            stride = max(1, length(grid.freqs) ÷ (4 * N))
            idx = 1:stride:length(grid.freqs)
            w_erb = compute_erb_weights(
                grid.freqs[idx],
                spec.constraints.band_low_hz,
                spec.constraints.band_high_hz,
            )
            # Keep non-zero weight in stopband to enforce attenuation
            w_tot = Float64[
                (grid.freqs[i] > spec.constraints.band_high_hz ? 0.05 : max(w_erb[j], 1e-4))
                for (j, i) in enumerate(idx)
            ]
            synthesize_linear_wls_qr(
                grid.freqs[idx],
                grid.eq_mag_lin[idx],
                w_tot,
                spec.constraints.fs_hz,
                N;
                irls_iters=irls_iters,
            )
        else
            synthesize_linear_windowed(grid.eq_mag_lin, ws, N; window_type=:kaiser, kaiser_beta=kaiser_beta)
        end
    elseif phase_class == PHASE_MINIMUM_KOLMOGOROV
        synthesize_minphase_kolmogorov(grid.eq_mag_lin, ws, N)
    elseif phase_class == PHASE_MINIMUM_DHCT
        synthesize_minphase_dhct(grid.eq_mag_lin, ws, N)
    elseif phase_class == PHASE_MIXED_KIRKEBY
        ex_phase = if spec.measured.phase_rad !== nothing
            makima_interp(spec.measured.freqs_hz, spec.measured.phase_rad, grid.freqs)
        else
            zeros(Float64, length(grid.freqs))
        end
        synthesize_mixed_kirkeby(
            grid.eq_mag_lin,
            ex_phase,
            ws,
            N;
            excess_weight=clamp(phase_alpha, 0.0, 0.6),
            kaiser_beta=kaiser_beta,
        )
    else # PHASE_APODIZING
        synthesize_apodizing(grid.eq_mag_lin, ws, N; alpha=phase_alpha, kaiser_beta=kaiser_beta)
    end

    # Apply headroom scaling based on max in-band gain so peak EQ gain + headroom stays safe
    headroom_lin = 10.0^(-spec.eq_policy.headroom_db / 20.0)
    # Normalize peak spectral gain of realized FIR to <= -headroom_db (re 0 dB full-scale input)
    eval_freq_response!(ws.spec_buf, ws, h)
    max_mag = 0.0
    @inbounds for k in 1:(ws.n_rfft)
        m = abs(ws.spec_buf[k])
        if m > max_mag
            max_mag = m
        end
    end
    if max_mag > headroom_lin && max_mag > 0.0
        scale = headroom_lin / max_mag
        h .*= scale
    end

    method_name = string(phase_class) * (phase_class == PHASE_LINEAR && use_wls_qr ? "_WLS_QR" : "")
    return SynthesisResult(h, phase_class, length(h), spec.constraints.fs_hz, method_name)
end

"""
    certify_minphase_schur_cohn(h; bits=256) -> (status::Symbol, max_reflection::Float64)

Root-free Schur-Cohn step-down reflection-coefficient certification in `BigFloat` precision
(avoids ill-conditioned companion-matrix eigenvalue root-finding for `N > 128`).
Returns `(:strictly_minimum_phase | :unit_circle_boundary | :non_minimum_phase, max_abs_k)`.
"""
function certify_minphase_schur_cohn(h::AbstractVector{Float64}; bits::Int=256)::Tuple{Symbol, Float64}
    # Trim trailing near-zero taps
    last_nz = findlast(x -> abs(x) > 1e-15, h)
    last_nz === nothing && return (:non_minimum_phase, Inf)
    abs(h[1]) > 1e-15 || return (:non_minimum_phase, Inf)
    last_nz == 1 && return (:strictly_minimum_phase, 0.0)

    return setprecision(BigFloat, bits) do
        a = BigFloat[BigFloat(h[i]) / BigFloat(h[1]) for i in 1:last_nz]
        max_k = BigFloat(0)
        tol = BigFloat(max(1e-12, 256.0 * eps(Float64) * last_nz))
        status = :strictly_minimum_phase
        for m in (last_nz - 1):-1:1
            km = a[m + 1]
            ak = abs(km)
            if ak > max_k
                max_k = ak
            end
            if ak > BigFloat(1) + tol
                return (:non_minimum_phase, Float64(max_k))
            elseif abs(ak - BigFloat(1)) <= tol
                status = :unit_circle_boundary
                return (status, Float64(max_k))
            end
            denom = BigFloat(1) - km * km
            a_next = Vector{BigFloat}(undef, m)
            @inbounds for j in 1:m
                a_next[j] = (a[j] - km * a[m + 2 - j]) / denom
            end
            a0 = a_next[1]
            for j in 1:m
                a_next[j] /= a0
            end
            a = a_next
        end
        return (status, Float64(max_k))
    end
end

"""
    quantize_taps(h::AbstractVector{Float64}, mode::QuantizationMode) -> Vector{Float64}

Quantize FIR coefficients to `Float64`, `Float32`, `Q1.23`, or `Q1.31` with explicit saturation
(zero two's-complement wrap-around) and round-half-to-even (`RoundNearest`).
"""
function quantize_taps(h::AbstractVector{Float64}, mode::QuantizationMode)::Vector{Float64}
    if mode == QUANT_FLOAT64
        return collect(h)
    elseif mode == QUANT_FLOAT32
        return Float64[Float64(Float32(x)) for x in h]
    elseif mode == QUANT_Q1_23
        scale = Float64(1 << 23) # 2^23 = 8388608
        lo = -Float64(1 << 23)
        hi = Float64((1 << 23) - 1)
        return Float64[clamp(round(x * scale, RoundNearest), lo, hi) / scale for x in h]
    else # QUANT_Q1_31
        scale = Float64(Int64(1) << 31) # 2^31
        lo = -Float64(Int64(1) << 31)
        hi = Float64((Int64(1) << 31) - 1)
        return Float64[clamp(round(x * scale, RoundNearest), lo, hi) / scale for x in h]
    end
end

"""
    compute_preringing_db(h::AbstractVector{Float64}) -> Float64

Compute peak pre-ringing level in dB relative to the main impulse peak (`20 log10(max_{n < n_peak} |h[n]| / |h[n_peak]|)`).
Returns `-140.0` dB if the main peak occurs at sample 1 (zero pre-ringing, e.g., minimum phase).
"""
function compute_preringing_db(h::AbstractVector{Float64})::Float64
    peak_val = 0.0
    peak_idx = 1
    @inbounds for i in eachindex(h)
        a = abs(h[i])
        if a > peak_val
            peak_val = a
            peak_idx = i
        end
    end
    (peak_val <= 0.0 || peak_idx <= 1) && return -140.0
    pre_max = 0.0
    @inbounds for i in 1:(peak_idx - 1)
        a = abs(h[i])
        if a > pre_max
            pre_max = a
        end
    end
    pre_max <= 0.0 && return -140.0
    return 20.0 * log10(max(pre_max / peak_val, 1e-7))
end

end # module Synthesis
