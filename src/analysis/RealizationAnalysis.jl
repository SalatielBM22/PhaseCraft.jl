# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module RealizationAnalysis

using ..PolynomialRoots: fir_zeros
using ..SpectralFFTL: SpectralWorkspace, next_pow2, eval_freq_response!, rfft!, irfft!,
    unwrap_phase!, group_delay_samples!, hilbert_analytic!
using ..Contracts: NumericalValidity, NUM_VALID, NUM_FLOOR, NUM_UNDEFINED
using ..FixedPoint: compute_preringing_db
using ..PhaseEngine: certify_minphase_auto
using ..DiffIIRBiquads: BiquadSection, CytomicSVFSection, sos_response,
    eval_sos_time_domain, eval_svf_time_domain

export FrequencyAnalysis, ImpulseAnalysis, PoleZeroAnalysis, RealizationDataset,
    SparsityAnalysis, MinimumExcessPhaseDecomposition, analyze_realization, analyze_sos_realization,
    analyze_sparsity, allpass_pole_zero, warped_pole_zero, group_multiplicity,
    etc_envelope, decompose_minimum_excess_phase, decimate_log_minmax

"""One-sided frequency-domain analysis of a realized FIR or IIR filter."""
struct FrequencyAnalysis
    freqs_hz::Vector{Float64}
    H::Vector{ComplexF64}
    mag_db::Vector{Float64}
    phase_wrapped_rad::Vector{Float64}
    phase_unwrapped_rad::Vector{Float64}
    group_delay_ms::Vector{Float64}
    target_mag_db::Union{Nothing, Vector{Float64}}
    mag_error_db::Union{Nothing, Vector{Float64}}
end

"""Time-domain analysis of a realized filter (impulse, step, Hilbert ETC, 4x True Peak)."""
struct ImpulseAnalysis
    time_ms::Vector{Float64}
    impulse::Vector{Float64}
    step_response::Vector{Float64}
    etc_db::Vector{Float64}
    peak_index::Int
    preringing_db::Float64
    true_peak_4x_dbtp::Float64
    l1_norm::Float64
    l2_energy::Float64
end

"""Pole-zero analysis with order-guarded root computation."""
struct PoleZeroAnalysis
    zeros::Vector{ComplexF64}
    poles::Vector{ComplexF64}
    max_zero_radius::Float64
    max_pole_radius::Float64
    roots_policy::Symbol
    minphase_status::Symbol
end

"""Coefficient-domain sparsity of a realized FIR, independent of solver, number format and target."""
struct SparsityAnalysis
    coeffs::Vector{Float64}
    active::BitVector
    n_active::Int
    zero_ratio::Float64
    longest_zero_run::Int
    symmetry::Symbol             # :even, :odd or :none
    multiplies_per_sample::Int   # after folding symmetric pairs
end

"""Canonical analysis dataset consumed by CLI, LaTeX/PGFPlots export, plots, and GUI."""
struct RealizationDataset
    name::String
    topology::String
    fs_hz::Float64
    n_taps_or_sections::Int
    freq::FrequencyAnalysis
    time::ImpulseAnalysis
    pz::PoleZeroAnalysis
    band_low_hz::Float64
    band_high_hz::Float64
    sparsity::Union{Nothing, SparsityAnalysis} # `nothing` when there is no FIR coefficient vector (IIR, sampled IR)
end

"""Explicit factorization H_obs(w) = H_min(w) * H_ex(w) with |H_ex(w)| == 1."""
struct MinimumExcessPhaseDecomposition
    freqs_hz::Vector{Float64}
    observed_response::Vector{ComplexF64}
    minimum_response::Vector{ComplexF64}
    excess_response::Vector{ComplexF64}
    minimum_phase_rad::Vector{Float64}
    excess_phase_rad::Vector{Float64}
    reconstructed_response::Vector{ComplexF64}
    max_wrapped_recon_err_rad::Float64
    validity::Vector{NumericalValidity}
end

# Exact 4x sinc-interpolated True Peak matching HotMetrics.compute_true_peak_4x_dbtp! (< 1e-12 dB)
function _true_peak_4x_from_H(H::Vector{ComplexF64}, ws::SpectralWorkspace)::Float64
    ws4 = SpectralWorkspace(4 * ws.n_fft)
    H4 = zeros(ComplexF64, ws4.n_rfft)
    H4[1:(ws.n_rfft)] .= H
    H4[ws.n_rfft] *= 0.5
    y4 = irfft!(Vector{Float64}(undef, ws4.n_fft), ws4, H4)
    scale = Float64(ws4.n_fft) / Float64(ws.n_fft)
    pk = 1e-12
    @inbounds for v in y4
        a = abs(v) * scale
        a > pk && (pk = a)
    end
    return 20.0 * log10(pk)
end

function _compute_etc_db(h::Vector{Float64}, ws::SpectralWorkspace)::Vector{Float64}
    N = length(h)
    an = hilbert_analytic!(Vector{ComplexF64}(undef, ws.n_fft), ws, h)
    pk = maximum(i -> abs(an[i]), 1:N; init=0.0)
    pk <= 0.0 && return fill(-180.0, N)
    return Float64[max(20.0 * log10(max(abs(an[i]) / pk, 1e-9)), -180.0) for i in 1:N]
end

function _fir_pole_zero(h::Vector{Float64}, minphase_status::Symbol)::PoleZeroAnalysis
    r = fir_zeros(h)
    policy = r.max_radius <= 1e-6 ? :aberth_certified : :aberth_uncertified
    return PoleZeroAnalysis(r.zeros, zeros(ComplexF64, r.n_poles_origin), maximum(abs, r.zeros; init=0.0), 0.0, policy, minphase_status)
end

"""Poles and zeros of the all-pass `z^-N A(z^-1)/A(z)`: roots of `A` and their conjugate reciprocals."""
function allpass_pole_zero(a::AbstractVector{<:Real}, minphase_status::Symbol)::PoleZeroAnalysis
    p = fir_zeros(a).zeros
    z = ComplexF64[inv(conj(v)) for v in p]
    return PoleZeroAnalysis(z, p, maximum(abs, z; init=0.0), maximum(abs, p; init=0.0), :exact_allpass, minphase_status)
end

"""
Poles and zeros of a warped FIR `Σ w[k] A(z)^k` with `A(z) = (z^-1 - λ)/(1 - λ z^-1)`: every pole sits at
`z = λ`, and each zero `ζ` of the unwarped polynomial maps to `z = (ζ + λ)/(1 + λ ζ)`.
"""
function warped_pole_zero(w::AbstractVector{<:Real}, lambda::Real, minphase_status::Symbol)::PoleZeroAnalysis
    r, lam = fir_zeros(w), Float64(lambda)
    z = ComplexF64[(v + lam) / (1.0 + lam * v) for v in r.zeros]
    append!(z, fill(ComplexF64(inv(lam)), lam == 0.0 ? 0 : r.n_poles_origin - length(r.zeros)))
    return PoleZeroAnalysis(z, fill(ComplexF64(lam), r.n_poles_origin), maximum(abs, z; init=0.0), abs(lam), :exact_warped, minphase_status)
end

"""Collapse exactly repeated points into `(point, multiplicity)` pairs, in order of first appearance."""
function group_multiplicity(z::AbstractVector{ComplexF64})::Vector{Tuple{ComplexF64, Int}}
    return Tuple{ComplexF64, Int}[(v, count(==(v), z)) for v in unique(z)]
end

"""
Upper envelope of an ETC curve for display. The discrete Hilbert kernel is zero at every other sample, so the raw
curve alternates between two levels and a line through it would print as a solid band.
"""
etc_envelope(etc_db::AbstractVector{Float64}) = Float64[maximum(@view etc_db[max(1, i - 1):min(end, i + 1)]) for i in eachindex(etc_db)]

"""
    analyze_sparsity(coeffs) -> SparsityAnalysis

Sparsity pattern of any FIR coefficient vector. A coefficient counts as zero when it is at or below the
`Float64` resolution of the largest one (`4 eps * max|h|`), so quantized and floating-point designs
(structural half-band zeros included) are measured by the same rule.
"""
function analyze_sparsity(coeffs::AbstractVector{<:Real})::SparsityAnalysis
    !isempty(coeffs) && all(isfinite, coeffs) || throw(ArgumentError("coeffs must be non-empty and finite"))
    h = Float64.(coeffs)
    N = length(h)
    tol = 4.0 * eps(Float64) * maximum(abs, h)
    active = abs.(h) .> tol
    run = longest = 0
    for a in active
        run = a ? 0 : run + 1
        longest = max(longest, run)
    end
    sym = all(i -> abs(h[i] - h[N + 1 - i]) <= tol, 1:N) ? :even :
        all(i -> abs(h[i] + h[N + 1 - i]) <= tol, 1:N) ? :odd : :none
    K = count(active)
    mults = sym === :none ? K : count(@view(active[1:cld(N, 2)]))
    return SparsityAnalysis(h, active, K, 1.0 - K / N, longest, sym, mults)
end

function _quadratic_roots(c2::Float64, c1::Float64, c0::Float64)::Vector{ComplexF64}
    if abs(c2) > 1e-15
        disc = sqrt(ComplexF64(c1 * c1 - 4.0 * c2 * c0, 0.0))
        return ComplexF64[(-c1 + disc) / (2.0 * c2), (-c1 - disc) / (2.0 * c2)]
    end
    return abs(c1) > 1e-15 ? ComplexF64[ComplexF64(-c0 / c1, 0.0)] : ComplexF64[]
end

# Exact closed-form group delay (ms) of a DF-I biquad cascade: sum_s (tau_B - tau_A)
function _sos_group_delay_ms(sections::AbstractVector{BiquadSection}, freqs_hz::Vector{Float64}, fs_hz::Float64)::Vector{Float64}
    gd = zeros(Float64, length(freqs_hz))
    scale = 1000.0 / fs_hz
    @inbounds for k in eachindex(freqs_hz)
        w = cis(-2π * freqs_hz[k] / fs_hz)
        w2 = w * w
        tau = 0.0
        for s in sections
            B = s.b0 + s.b1 * w + s.b2 * w2
            A = 1.0 + s.a1 * w + s.a2 * w2
            abs2(B) > 1e-24 && (tau += real((s.b1 * w + 2.0 * s.b2 * w2) * conj(B)) / abs2(B))
            abs2(A) > 1e-24 && (tau -= real((s.a1 * w + 2.0 * s.a2 * w2) * conj(A)) / abs2(A))
        end
        gd[k] = tau * scale
    end
    return gd
end

"""
    analyze_realization(taps, fs_hz; name="fir", topology="FIR", n_fft=0, target_H=nothing,
                        band_low_hz=20.0, band_high_hz=nothing, max_root_order=1025,
                        pz=nothing, coeffs=taps) -> RealizationDataset

Compute canonical frequency, time (impulse, step, Hilbert ETC, 4x True Peak), order-guarded pole-zero
and sparsity analysis of a realized FIR tap vector on `FFTL.jl`.

When `taps` is only the sampled impulse response of another structure (all-pass, warped FIR, spline kernel),
pass its real pole-zero set as `pz` and its coefficient vector as `coeffs` (`nothing` if it has none): the
zeros and the zero pattern of a truncated response do not describe that filter.
"""
function analyze_realization(
    taps::AbstractVector{<:Real}, fs_hz::Real;
    name::AbstractString="fir", topology::AbstractString="FIR", n_fft::Int=0, target_H=nothing,
    band_low_hz::Real=20.0, band_high_hz::Union{Nothing, Real}=nothing, max_root_order::Int=1025,
    pz::Union{Nothing, PoleZeroAnalysis}=nothing, coeffs::Union{Nothing, AbstractVector{<:Real}}=taps,
)::RealizationDataset
    !isempty(taps) && all(isfinite, taps) || throw(ArgumentError("taps must be non-empty and finite"))
    fs = Float64(fs_hz)
    isfinite(fs) && fs > 0.0 && max_root_order >= 1 || throw(ArgumentError("need finite fs_hz > 0 and max_root_order >= 1"))
    f_lo = Float64(band_low_hz)
    f_hi = band_high_hz === nothing ? 0.49 * fs : min(Float64(band_high_hz), 0.5 * fs)
    isfinite(f_lo) && isfinite(f_hi) && 0.0 < f_lo < f_hi || throw(ArgumentError("invalid band limits [$f_lo, $f_hi]"))

    h = Float64[Float64(v) for v in taps]
    N = length(h)
    n_fft_eff = if n_fft > 0
        next_pow2(max(n_fft, N, 16))
    elseif target_H !== nothing && length(target_H) >= 9 && ispow2(2 * (length(target_H) - 1)) && 2 * (length(target_H) - 1) >= N
        2 * (length(target_H) - 1)
    else
        next_pow2(max(8 * N, 1024))
    end
    ws = SpectralWorkspace(n_fft_eff)
    freqs_hz = Float64[(k - 1) * fs / n_fft_eff for k in 1:(ws.n_rfft)]
    H = eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, h)
    mag_db = Float64[20.0 * log10(max(abs(v), 1e-12)) for v in H]
    ph_w = angle.(H)
    ph_u = unwrap_phase!(Vector{Float64}(undef, ws.n_rfft), H)
    gd_ms = group_delay_samples!(Vector{Float64}(undef, ws.n_rfft), ws, h) .* (1000.0 / fs)

    t_db, err_db = if target_H === nothing
        (nothing, nothing)
    else
        length(target_H) == ws.n_rfft || throw(ArgumentError("target_H length $(length(target_H)) != n_rfft $(ws.n_rfft)"))
        td = Float64[20.0 * log10(max(abs(v), 1e-12)) for v in target_H]
        (td, mag_db .- td)
    end
    freq = FrequencyAnalysis(freqs_hz, H, mag_db, ph_w, ph_u, gd_ms, t_db, err_db)
    time = ImpulseAnalysis(
        Float64[(i - 1) * 1000.0 / fs for i in 1:N], h, cumsum(h), _compute_etc_db(h, ws),
        argmax(abs.(h)), compute_preringing_db(h), _true_peak_4x_from_H(H, ws), sum(abs, h), sum(abs2, h),
    )
    pz_ds = if pz !== nothing
        pz
    else
        st = certify_minphase_auto(h).status
        N <= max_root_order ? _fir_pole_zero(h, st) :
            PoleZeroAnalysis(ComplexF64[], ComplexF64[], NaN, 0.0, :skipped_high_order, st)
    end
    sparsity = coeffs === nothing ? nothing : analyze_sparsity(coeffs)
    return RealizationDataset(String(name), String(topology), fs, N, freq, time, pz_ds, f_lo, f_hi, sparsity)
end

"""
    analyze_sos_realization(sections, gain, fs_hz; svf=CytomicSVFSection[], name="iir_sos",
                            n_freq=2048, n_impulse=4096, band_low_hz=20.0, band_high_hz=nothing) -> RealizationDataset

Analyze a realized IIR biquad / Cytomic TPT SVF cascade with closed-form `H`, exact analytical group delay,
exact quadratic roots (`:exact_sos`), and `eval_svf_time_domain` (when `svf` is non-empty) or `eval_sos_time_domain`.
"""
function analyze_sos_realization(
    sections::AbstractVector{BiquadSection}, gain::Real, fs_hz::Real;
    svf::AbstractVector{CytomicSVFSection}=CytomicSVFSection[], name::AbstractString="iir_sos",
    n_freq::Int=2048, n_impulse::Int=4096, band_low_hz::Real=20.0, band_high_hz::Union{Nothing, Real}=nothing,
)::RealizationDataset
    !isempty(sections) || throw(ArgumentError("sections must be non-empty"))
    g, fs = Float64(gain), Float64(fs_hz)
    isfinite(g) && isfinite(fs) && fs > 0.0 && n_freq >= 16 && n_impulse >= 16 ||
        throw(ArgumentError("need finite gain, fs_hz > 0, n_freq >= 16 and n_impulse >= 16"))
    f_lo = Float64(band_low_hz)
    f_hi = band_high_hz === nothing ? 0.49 * fs : min(Float64(band_high_hz), 0.5 * fs)
    isfinite(f_lo) && isfinite(f_hi) && 0.0 < f_lo < f_hi || throw(ArgumentError("invalid band limits [$f_lo, $f_hi]"))

    # Hybrid log-frequency + linear grid: preserves sub-bass resolution at high fs (e.g. 20-100 Hz @ 192 kHz)
    f_start = min(max(1.0, 0.5 * f_lo), 0.25 * fs)
    n_log = n_freq ÷ 2
    n_lin = n_freq - n_log
    freqs_hz = sort!(unique!(vcat(
        0.0,
        exp.(range(log(f_start), log(0.5 * fs); length=n_log)),
        collect(range(0.0, 0.5 * fs; length=n_lin)),
    )))
    H = sos_response(sections, g, freqs_hz, fs)
    freq = FrequencyAnalysis(
        freqs_hz, H, Float64[20.0 * log10(max(abs(v), 1e-12)) for v in H], angle.(H),
        unwrap_phase!(Vector{Float64}(undef, length(freqs_hz)), H), _sos_group_delay_ms(sections, freqs_hz, fs), nothing, nothing,
    )

    imp_in = zeros(Float64, n_impulse); imp_in[1] = 1.0
    h_imp = !isempty(svf) ? eval_svf_time_domain(svf, imp_in; T=Float64) : eval_sos_time_domain(sections, g, imp_in; T=Float64)
    ws_t = SpectralWorkspace(next_pow2(n_impulse))
    H_t = eval_freq_response!(Vector{ComplexF64}(undef, ws_t.n_rfft), ws_t, h_imp)
    time = ImpulseAnalysis(
        Float64[(i - 1) * 1000.0 / fs for i in 1:n_impulse], h_imp, cumsum(h_imp), _compute_etc_db(h_imp, ws_t),
        argmax(abs.(h_imp)), compute_preringing_db(h_imp), _true_peak_4x_from_H(H_t, ws_t), sum(abs, h_imp), sum(abs2, h_imp),
    )

    z_all, p_all = ComplexF64[], ComplexF64[]
    for s in sections
        append!(z_all, _quadratic_roots(s.b0, s.b1, s.b2))
        append!(p_all, _quadratic_roots(1.0, s.a1, s.a2))
    end
    max_zr = isempty(z_all) ? 0.0 : maximum(abs, z_all)
    max_pr = isempty(p_all) ? 0.0 : maximum(abs, p_all)
    mp_st = max_pr >= 1.0 - 1e-12 ? :unstable :
        max_zr < 1.0 - 1e-9 ? :strictly_minimum_phase :
        max_zr <= 1.0 + 1e-9 ? :boundary_minimum_phase : :non_minimum_phase
    pz = PoleZeroAnalysis(z_all, p_all, max_zr, max_pr, :exact_sos, mp_st)
    return RealizationDataset(String(name), !isempty(svf) ? "IIR_CYTOMIC_SVF" : "IIR_SOS_CASCADE",
        fs, length(sections), freq, time, pz, f_lo, f_hi, nothing)
end

function _kolmogorov_minphase_rad(freqs_hz::Vector{Float64}, mag::Vector{Float64}, fs_hz::Float64, floor_lin::Float64)::Vector{Float64}
    K = length(freqs_hz)
    n_direct = 2 * (K - 1)
    if K >= 9 && ispow2(n_direct) && abs(freqs_hz[1]) <= 1e-9 && abs(freqs_hz[end] - 0.5 * fs_hz) <= 1e-6 * fs_hz
        ws = SpectralWorkspace(n_direct)
        c = irfft!(zeros(n_direct), ws, ComplexF64[ComplexF64(log(max(mag[k], floor_lin)), 0.0) for k in 1:K])
        h = n_direct >> 1; c[2:h] .*= 2.0; c[(h + 2):end] .= 0.0
        return imag.(rfft!(zeros(ComplexF64, K), ws, c))
    end
    n_fft = max(1 << 14, next_pow2(4 * K))
    ws = SpectralWorkspace(n_fft)
    df = fs_hz / n_fft
    logmag = Vector{ComplexF64}(undef, ws.n_rfft)
    @inbounds for k in 1:(ws.n_rfft)
        f = (k - 1) * df
        m = f <= freqs_hz[1] ? mag[1] : f >= freqs_hz[end] ? mag[end] : begin
            j = searchsortedlast(freqs_hz, f)
            t = (f - freqs_hz[j]) / max(freqs_hz[j + 1] - freqs_hz[j], 1e-30)
            (1.0 - t) * mag[j] + t * mag[j + 1]
        end
        logmag[k] = ComplexF64(log(max(m, floor_lin)), 0.0)
    end
    c = irfft!(zeros(n_fft), ws, logmag)
    h = n_fft >> 1; c[2:h] .*= 2.0; c[(h + 2):end] .= 0.0
    phi_grid = imag.(rfft!(zeros(ComplexF64, ws.n_rfft), ws, c))
    return Float64[(k = clamp(floor(Int, f / df) + 1, 1, ws.n_rfft - 1);
        t = clamp(f / df - (k - 1), 0.0, 1.0); (1.0 - t) * phi_grid[k] + t * phi_grid[k + 1]) for f in freqs_hz]
end

"""
    decompose_minimum_excess_phase(freqs_hz, H_obs, fs_hz; validity=nothing, floor_db=-120.0) -> MinimumExcessPhaseDecomposition

Factor `H_obs(ω) = H_min(ω) * H_ex(ω)` with Kolmogorov `H_min` (zero DC normalization) and `|H_ex(ω)| == 1`.
Unwraps `excess_phase_rad` strictly over `NUM_VALID` bins to prevent `2π` leakage from floor bins.
"""
function decompose_minimum_excess_phase(
    freqs_hz::AbstractVector{<:Real}, H_obs::AbstractVector{<:Complex}, fs_hz::Real;
    validity::Union{Nothing, AbstractVector{NumericalValidity}}=nothing, floor_db::Real=-120.0,
)::MinimumExcessPhaseDecomposition
    K = length(freqs_hz)
    K >= 2 && length(H_obs) == K || throw(ArgumentError("freqs_hz and H_obs must have equal length >= 2"))
    f, H, fs = Float64.(freqs_hz), ComplexF64.(H_obs), Float64(fs_hz)
    all(isfinite, f) && issorted(f) && all(z -> isfinite(real(z)) && isfinite(imag(z)), H) && isfinite(fs) && fs > 0.0 && isfinite(Float64(floor_db)) ||
        throw(ArgumentError("decompose_minimum_excess_phase requires finite sorted freqs_hz, finite H_obs, fs_hz > 0 and finite floor_db"))

    mag = abs.(H)
    pk = maximum(mag)
    floor_lin = pk > 0.0 ? pk * 10.0^(Float64(floor_db) / 20.0) : 1e-12
    val = validity === nothing ? NumericalValidity[mag[k] >= floor_lin ? NUM_VALID : NUM_FLOOR for k in 1:K] :
        (length(validity) == K || throw(ArgumentError("validity length mismatch")); collect(NumericalValidity, validity))

    phi_min = _kolmogorov_minphase_rad(f, mag, fs, floor_lin)
    H_min = ComplexF64[mag[k] * cis(phi_min[k]) for k in 1:K]
    H_ex = ComplexF64[(raw = H[k] * conj(H_min[k]); a = abs(raw); a > 0.0 ? raw / a : one(ComplexF64)) for k in 1:K]

    phi_ex = zeros(Float64, K)
    has_prev, prev, offset = false, 0.0, 0.0
    @inbounds for k in 1:K
        val[k] == NUM_VALID || continue
        curr = angle(H_ex[k])
        if has_prev
            d = curr - prev
            d > π && (offset -= 2π)
            d < -π && (offset += 2π)
        else
            has_prev = true
        end
        phi_ex[k] = curr + offset
        prev = curr
    end

    H_rec = H_min .* H_ex
    max_err = maximum((abs(angle(H_rec[k] * conj(H[k]))) for k in 1:K if val[k] == NUM_VALID); init=0.0)
    return MinimumExcessPhaseDecomposition(f, H, H_min, H_ex, phi_min, phi_ex, H_rec, max_err, val)
end

"""
    decimate_log_minmax(freqs_hz, values; n_bins=400, f_min=0.0, f_max=Inf, scale=log) -> (Vector{Float64}, Vector{Float64})

Log-frequency (or uniform, with `scale=identity`) min-max decimation retaining both the minimum and maximum sample inside each log bin
so narrow notches and sharp resonance peaks survive in compact PGFPlots / UI traces.
"""
function decimate_log_minmax(
    freqs_hz::AbstractVector{<:Real}, values::AbstractVector{<:Real};
    n_bins::Int=400, f_min::Float64=0.0, f_max::Float64=Inf, scale::Function=log,
)::Tuple{Vector{Float64}, Vector{Float64}}
    length(freqs_hz) == length(values) && n_bins >= 1 || throw(ArgumentError("length mismatch or n_bins < 1"))
    idxs = Int[i for i in eachindex(freqs_hz)
        if isfinite(Float64(freqs_hz[i])) && isfinite(Float64(values[i])) &&
           Float64(freqs_hz[i]) > 0.0 && f_min <= Float64(freqs_hz[i]) <= f_max]
    isempty(idxs) && return (Float64[], Float64[])
    length(idxs) <= 2 * n_bins && return (Float64[Float64(freqs_hz[i]) for i in idxs], Float64[Float64(values[i]) for i in idxs])

    lf_lo, lf_hi = scale(Float64(freqs_hz[idxs[1]])), scale(Float64(freqs_hz[idxs[end]]))
    span = max(lf_hi - lf_lo, 1e-30)
    bmin_i, bmax_i = zeros(Int, n_bins), zeros(Int, n_bins)
    bmin_v, bmax_v = fill(Inf, n_bins), fill(-Inf, n_bins)
    @inbounds for idx in idxs
        fi, vi = Float64(freqs_hz[idx]), Float64(values[idx])
        b = clamp(floor(Int, (scale(fi) - lf_lo) / span * n_bins) + 1, 1, n_bins)
        vi < bmin_v[b] && (bmin_v[b] = vi; bmin_i[b] = idx)
        vi > bmax_v[b] && (bmax_v[b] = vi; bmax_i[b] = idx)
    end
    keep = Int[idxs[1]]
    @inbounds for b in 1:n_bins
        i1, i2 = bmin_i[b], bmax_i[b]
        i1 == 0 && continue
        i1 == i2 ? push!(keep, i1) : i1 < i2 ? push!(keep, i1, i2) : push!(keep, i2, i1)
    end
    push!(keep, idxs[end])
    sort!(keep); unique!(keep)
    return (Float64[Float64(freqs_hz[i]) for i in keep], Float64[Float64(values[i]) for i in keep])
end

end # module RealizationAnalysis
