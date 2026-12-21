# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Measured response (OpenSoundMeter / REW) -> PhaseEvidenceItem for coherence-guided partial equalization of
# excess phase. Included by PhaseEngine.

# Linear interpolation in log frequency, held constant outside [x[1], x[end]] (support / validity decide there).
# Falls back to linear interpolation on segments touching DC (x[k] <= 0) to avoid log(0) / NaN.
function _interp_logf(x::AbstractVector{Float64}, y::AbstractVector, xq::AbstractVector{Float64})
    lx = Float64[v > 0.0 ? log(v) : -Inf for v in x]
    return map(xq) do q
        q <= x[1] && return y[1]
        q >= x[end] && return y[end]
        k = searchsortedlast(x, q)
        t = (x[k] > 0.0 && q > 0.0 && isfinite(lx[k]) && isfinite(lx[k + 1])) ?
            (log(q) - lx[k]) / max(lx[k + 1] - lx[k], 1e-30) :
            (q - x[k]) / max(x[k + 1] - x[k], 1e-30)
        (1 - t) * y[k] + t * y[k + 1]
    end
end

# Magnitude beyond the measured band continues the dB/octave slope of the outermost octave (a held-flat edge would
# fake a shelf, biasing the minimum phase near the band edges), floored 120 dB below the measured peak
function _extend_mag_db(fm, mag_db, fb)
    lo = searchsortedlast(fm, 2.0 * fm[1])
    hi = searchsortedfirst(fm, fm[end] / 2.0)
    s_lo = lo > 1 ? (mag_db[lo] - mag_db[1]) / log2(fm[lo] / fm[1]) : 0.0
    s_hi = hi < length(fm) ? (mag_db[end] - mag_db[hi]) / log2(fm[end] / fm[hi]) : 0.0
    floor_db = maximum(mag_db) - 120.0
    inner = _interp_logf(fm, mag_db, fb)
    return map(eachindex(fb)) do k
        f = fb[k]
        m = f < fm[1] ? (f > 0.0 ? mag_db[1] + s_lo * log2(f / fm[1]) : -Inf) :
            f > fm[end] ? mag_db[end] + s_hi * log2(f / fm[end]) : inner[k]
        max(m, floor_db)
    end
end

# Minimum phase of the measured magnitude: folded real cepstrum on FFTL (Kolmogorov); 2^15 bins keep cepstral
# aliasing negligible for smooth loudspeaker responses
function _kolmogorov_phase(fm, mag_db, freqs_hz, fs_hz; n_fft::Int=1 << 15)
    ws = SpectralWorkspace(n_fft)
    fb = [(k - 1) * fs_hz / n_fft for k in 1:(ws.n_rfft)]
    logmag = ComplexF64.((log(10.0) / 20.0) .* _extend_mag_db(fm, mag_db, fb))
    c = irfft!(zeros(n_fft), ws, logmag)
    h = n_fft >> 1
    c[2:h] .*= 2.0
    c[(h + 2):end] .= 0.0
    phi = imag.(rfft!(zeros(ComplexF64, ws.n_rfft), ws, c))
    df = fs_hz / n_fft
    return map(freqs_hz) do f # uniform FFT grid: linear interpolation between bins
        k = clamp(floor(Int, f / df) + 1, 1, ws.n_rfft - 1)
        t = clamp(f / df - (k - 1), 0.0, 1.0)
        (1 - t) * phi[k] + t * phi[k + 1]
    end
end

# Frequency-domain approximation (NOT time-domain FDW of Karjalainen & Paatero 2001): bandwidth f / n_cycles
# smoothing of the unit excess-phase phasor with trapezoidal quadrature weight df for non-uniform/log grids.
# Coherence-derived weights keep incoherent bins (room reflections) from steering the result; zero total weight keeps raw.
function _fdw_smooth(e::Vector{ComplexF64}, f::AbstractVector{Float64}, w::Vector{Float64}, n_cycles::Float64)
    n = length(f)
    out = similar(e)
    for i in eachindex(f)
        half = f[i] / (2.0 * n_cycles)
        acc = zero(ComplexF64)
        for j in searchsortedfirst(f, f[i] - half):searchsortedlast(f, f[i] + half)
            df = n == 1 ? 1.0 : (j == 1 ? f[2] - f[1] : j == n ? f[n] - f[n - 1] : 0.5 * (f[j + 1] - f[j - 1]))
            acc += w[j] * max(df, 1e-12) * e[j]
        end
        out[i] = abs(acc) > 0.0 ? acc / abs(acc) : e[i]
    end
    return out
end

function _alpha_profile(f::AbstractVector{Float64}, a0::Float64, f1, f2)
    (f1 === nothing) == (f2 === nothing) ||
        throw(ArgumentError("give both hf_taper_start_hz and hf_taper_end_hz, or neither"))
    f1 === nothing && return fill(a0, length(f))
    0.0 < f1 < f2 || throw(ArgumentError("require 0 < hf_taper_start_hz < hf_taper_end_hz"))
    return [x <= f1 ? a0 : x >= f2 ? 0.0 : a0 * 0.5 * (1.0 + cos(π * (x - f1) / (f2 - f1))) for x in f]
end

"""
    osm_measurement_to_phase_evidence(meas, freqs_hz, fs_hz; bulk_delay_ms, reference_phase_rad=nothing,
        fdw_cycles=6.0, min_coherence=0.80, transition_width=0.10, alpha_policy=0.75,
        hf_taper_start_hz=nothing, hf_taper_end_hz=nothing, coherence_model=:raised_cosine,
        n_averages=16, max_phase_std_deg=10.0, label="osm_excess_phase") -> PhaseEvidenceItem

Turn a measured response with coherence (OpenSoundMeter, or REW without coherence) into an Operator C
evidence item that removes a fraction `alpha` of its excess phase where the measurement is trustworthy:

1. `bulk_delay_ms` (required, never estimated) becomes `bulk_delay_samples` in `REF_FRAME_OBSERVED`.
2. The delay is removed on the measurement grid, then magnitude and the unit phasor `e^{jφ}` are interpolated
   to `freqs_hz` (log frequency), so the phase is never interpolated across `±π` jumps.
3. Without `reference_phase_rad`, the reference is the minimum phase of the measured magnitude (Kolmogorov on
   FFTL), so the item's phase difference is exactly the measurement's excess phase.
4. With `fdw_cycles`, the excess-phase phasor is smoothed with bandwidth `f / fdw_cycles`, weighted by support,
   separating the driver / crossover excess phase from early room reflections.
5. `alpha` is `alpha_policy`, optionally tapered to 0 by a raised cosine between `hf_taper_start_hz` and
   `hf_taper_end_hz` (limits off-axis pre-ringing); `support` / `validity` come from
   `coherence_to_operator_c_support` (zero outside the measured band).
"""
function osm_measurement_to_phase_evidence(
    meas::MeasurementRecord,
    freqs_hz::AbstractVector{Float64},
    fs_hz::Real;
    bulk_delay_ms::Real,
    reference_phase_rad::Union{Nothing, AbstractVector{<:Real}}=nothing,
    fdw_cycles::Union{Nothing, Real}=6.0,
    min_coherence::Real=0.80,
    transition_width::Real=0.10,
    alpha_policy::Real=0.75,
    hf_taper_start_hz::Union{Nothing, Real}=nothing,
    hf_taper_end_hz::Union{Nothing, Real}=nothing,
    coherence_model::Symbol=:raised_cosine,
    n_averages::Int=16,
    max_phase_std_deg::Real=10.0,
    label::AbstractString="osm_excess_phase",
)::PhaseEvidenceItem
    r = meas.response
    r.phase_rad === nothing && throw(ArgumentError("measurement has no phase; excess phase is undefined"))
    fs = Float64(fs_hz)
    fs > 0.0 && isfinite(Float64(bulk_delay_ms)) || throw(ArgumentError("need fs_hz > 0 and a finite bulk_delay_ms"))
    issorted(freqs_hz) || throw(ArgumentError("freqs_hz must be ascending"))
    fdw_cycles === nothing || fdw_cycles > 0 || throw(ArgumentError("fdw_cycles must be positive"))
    d_bulk = Float64(bulk_delay_ms) * fs / 1000.0
    z = _interp_logf(r.freqs_hz, cis.(r.phase_rad .+ (2π * d_bulk / fs) .* r.freqs_hz), freqs_hz)
    phi_ref = reference_phase_rad === nothing ? _kolmogorov_phase(r.freqs_hz, r.mag_db, freqs_hz, fs) :
        Float64.(reference_phase_rad)
    length(phi_ref) == length(freqs_hz) || throw(ArgumentError("reference_phase_rad length mismatch"))
    supp, val = coherence_to_operator_c_support(meas, freqs_hz; min_coherence=Float64(min_coherence),
        transition_width=Float64(transition_width), coherence_model=coherence_model, n_averages=n_averages,
        max_phase_std_deg=Float64(max_phase_std_deg))
    e = ComplexF64[cis(phi_ref[i]) * conj(z[i]) / max(abs(z[i]), 1e-300) for i in eachindex(z)] # e^{j(φ_ref - φ_meas)}
    fdw_cycles === nothing || (e = _fdw_smooth(e, freqs_hz, supp, Float64(fdw_cycles)))
    # Observed frame: Operator C adds ω·D_bulk back, so the item reproduces exactly the (smoothed) excess phase
    phi_ana = [phi_ref[i] - angle(e[i]) - 2π * freqs_hz[i] / fs * d_bulk for i in eachindex(freqs_hz)]
    alpha = _alpha_profile(freqs_hz, Float64(alpha_policy), hf_taper_start_hz, hf_taper_end_hz)
    return PhaseEvidenceItem(label, EVIDENCE_MEASURED, phi_ref, phi_ana; alpha=alpha, support=supp,
        confidence=sum(supp) / length(supp), reference_frame=REF_FRAME_OBSERVED, bulk_delay_samples=d_bulk,
        validity=val)
end
