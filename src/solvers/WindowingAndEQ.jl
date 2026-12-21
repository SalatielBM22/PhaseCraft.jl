# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Perceptual interpolation (makima), ERB/IEC smoothing, classical windows & Kirkeby target grid

"""
    makima_interp(x, y, xq) -> Vector{Float64}

Modified Akima piecewise cubic Hermite interpolation (Akima 1970; Moler & Ionita 2019).
Eliminates cubic-spline overshoot near flat plateaus and sharp spectral transitions with 0/0 guard.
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

    m = Vector{Float64}(undef, n + 3)
    @inbounds for i in 1:(n - 1)
        m[i + 2] = (y[i + 1] - y[i]) / (x[i + 1] - x[i])
    end
    m[2] = 2.0 * m[3] - m[4]
    m[1] = 2.0 * m[2] - m[3]
    m[n + 2] = 2.0 * m[n + 1] - m[n]
    m[n + 3] = 2.0 * m[n + 2] - m[n + 1]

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

Fractional-octave (1/`fraction` octave) power-domain spectral smoothing with raised-cosine kernel
and log-frequency quadrature weight `df / f_j` (inspired by IEC 61260-1 band ratios; not an
IEC 61260-1 time-domain filter bank).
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
                df = n == 1 ? 1.0 : (j == 1 ? freqs_hz[2] - freqs_hz[1] :
                     j == n ? freqs_hz[n] - freqs_hz[n - 1] :
                     0.5 * (freqs_hz[j + 1] - freqs_hz[j - 1]))
                wj = 0.5 * (1.0 + cos(π * u)) * (max(df, 1e-12) / fj)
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

Frequency-domain approximation (narrow fractional-octave power-domain magnitude proxy, NOT
time-domain FDW of Karjalainen & Paatero 2001 or Hatziantoniou & Mourjopoulos 2000).
"""
function smooth_fdw(
    freqs_hz::AbstractVector{Float64},
    mag_db::AbstractVector{Float64};
    cycles::Float64=15.0,
)::Vector{Float64}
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

# Classical window constructors (`bessel_i0`, `kaiser_window`, `dolph_chebyshev_window`)
# are provided as single source of truth by `WindowCatalog.jl`.

"""
    kirkeby_eq_response(freqs_hz, meas_db, target_db, constraints, policy; beta_scale=1.0, hf_rolloff_db=0.0) -> (mag_lin, mag_db)

Compute frequency-dependent Kirkeby-regularized inverse EQ magnitude response with explicit gain ceilings.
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
        t_lo = f < f_lo ? clamp((f_lo - f) / max(f_lo, 1.0), 0.0, 1.0) : 0.0
        t_hi = f > f_hi ? clamp((f - f_hi) / max(nyq - f_hi, 1.0), 0.0, 1.0) : 0.0
        out_mix = max(t_lo, t_hi)
        beta = b_in * (1.0 - out_mix) + b_out * out_mix

        h_eq = (ht * hm) / (hm * hm + beta)
        db = 20.0 * log10(max(h_eq, 1e-12))
        db = clamp(db, policy.max_cut_db, policy.max_boost_db)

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
