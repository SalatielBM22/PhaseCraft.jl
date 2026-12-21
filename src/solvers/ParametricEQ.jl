# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module ParametricEQ

using ..SpectralFFTL: SpectralWorkspace, rfft!, irfft!, next_pow2
using ..AcousticImporters: REWFilterBank, ImportedFilterBand, active_filters

export EQGainAlgorithm,
    EQ_CONSTANT_Q,
    EQ_PROPORTIONAL_Q,
    EQ_CONSTANT_SHAPE,
    EQ_RAISED_COSINE,
    EQBandKind,
    BAND_PEAKING,
    BAND_LOW_SHELF,
    BAND_HIGH_SHELF,
    BAND_NOTCH,
    BAND_TILT,
    ParametricEQBand,
    octave_bandwidth_from_q,
    from_rew_filter_bank,
    eval_eq_band_response,
    eval_eq_bank_response

@enum EQGainAlgorithm::UInt8 begin
    EQ_CONSTANT_Q = 1
    EQ_PROPORTIONAL_Q = 2
    EQ_CONSTANT_SHAPE = 3
    EQ_RAISED_COSINE = 4
end

@enum EQBandKind::UInt8 begin
    BAND_PEAKING = 1
    BAND_LOW_SHELF = 2
    BAND_HIGH_SHELF = 3
    BAND_NOTCH = 4
    BAND_TILT = 5
end

struct ParametricEQBand
    kind::EQBandKind
    fc_hz::Float64
    gain_db::Float64
    q::Float64
    algorithm::EQGainAlgorithm
    phase_mode::Symbol
    enabled::Bool

    function ParametricEQBand(
        kind::EQBandKind,
        fc_hz::Real,
        gain_db::Real,
        q::Real=1.0 / sqrt(2.0);
        algorithm::EQGainAlgorithm=EQ_CONSTANT_Q,
        phase_mode::Symbol=:minimum,
        enabled::Bool=true,
    )
        fc = Float64(fc_hz)
        g = Float64(gain_db)
        qf = Float64(q)
        fc > 0.0 && isfinite(fc) || throw(ArgumentError("fc_hz must be finite and > 0, got $fc"))
        isfinite(g) || throw(ArgumentError("gain_db must be finite"))
        qf > 0.0 && isfinite(qf) || throw(ArgumentError("q must be finite and > 0, got $qf"))
        phase_mode in (:linear, :minimum) ||
            throw(ArgumentError("phase_mode must be :linear or :minimum, got :$phase_mode"))
        return new(kind, fc, g, qf, algorithm, phase_mode, enabled)
    end
end

"""
    octave_bandwidth_from_q(q::Float64) -> Float64

Exact octave bandwidth `B_oct(Q) = (2 / ln(2)) * asinh(1 / (2Q))`.
"""
@inline octave_bandwidth_from_q(q::Float64)::Float64 = (2.0 / log(2.0)) * asinh(1.0 / (2.0 * q))

"""
    from_rew_filter_bank(bank::REWFilterBank; algorithm=EQ_CONSTANT_Q, phase_mode=:minimum) -> Vector{ParametricEQBand}

Convert active peaking, shelving, and notch bands of an imported `REWFilterBank` into `ParametricEQBand`s.
Note: REW 6 dB/oct filter `slope_db_oct` metadata is not yet represented by the 2nd-order RBJ biquad model
and is preserved only on the source `ImportedFilterBand` record.
"""
function from_rew_filter_bank(
    bank::REWFilterBank;
    algorithm::EQGainAlgorithm=EQ_CONSTANT_Q,
    phase_mode::Symbol=:minimum,
)::Vector{ParametricEQBand}
    out = ParametricEQBand[]
    for f in active_filters(bank)
        bkind = if f.kind == :peaking
            BAND_PEAKING
        elseif f.kind == :low_shelf
            BAND_LOW_SHELF
        elseif f.kind == :high_shelf
            BAND_HIGH_SHELF
        elseif f.kind == :notch
            BAND_NOTCH
        else
            continue # crossovers (:low_pass, :high_pass) and :allpass handled by CrossoversAndPhase
        end
        push!(out, ParametricEQBand(bkind, f.fc_hz, f.gain_db, f.q; algorithm=algorithm, phase_mode=phase_mode, enabled=true))
    end
    return out
end

function _kolmogorov_minphase_from_mag(
    mag_rfft::Vector{Float64},
    ws::SpectralWorkspace;
    mag_floor::Float64=1e-12,
)::Vector{ComplexF64}
    n_rfft = ws.n_rfft
    length(mag_rfft) == n_rfft ||
        throw(ArgumentError("Minimum-phase Kolmogorov reconstruction requires grid length $(n_rfft), got $(length(mag_rfft))"))
    M = ws.n_fft
    half = M >> 1
    @inbounds for k in 1:n_rfft
        ws.spec_buf[k] = ComplexF64(log(max(mag_rfft[k], mag_floor)), 0.0)
    end
    irfft!(ws.real_buf, ws, ws.spec_buf)
    @inbounds begin
        for k in 2:half
            ws.real_buf[k] *= 2.0
        end
        for k in (half + 2):M
            ws.real_buf[k] = 0.0
        end
    end
    rfft!(ws.spec_buf, ws, ws.real_buf)
    out = Vector{ComplexF64}(undef, n_rfft)
    @inbounds for k in 1:n_rfft
        out[k] = exp(ws.spec_buf[k])
    end
    return out
end

function _eval_minphase_from_mag_arbitrary(
    mag_fn::Function,
    freqs_hz::AbstractVector{Float64},
    ws::Union{Nothing, SpectralWorkspace},
)::Vector{ComplexF64}
    n = length(freqs_hz)
    if ws !== nothing && n == ws.n_rfft && freqs_hz[1] == 0.0
        mags = Float64[mag_fn(freqs_hz[k]) for k in 1:n]
        return _kolmogorov_minphase_from_mag(mags, ws)
    end
    # Build uniform Nyquist grid covering maximum requested frequency, reconstruct minimum phase, and interpolate
    f_nyq = max(maximum(freqs_hz), 1.0)
    M = next_pow2(max(4 * n, 2048))
    ws_tmp = SpectralWorkspace(M)
    f_uni = Float64[(k - 1) * (2.0 * f_nyq) / M for k in 1:(ws_tmp.n_rfft)]
    mags_uni = Float64[mag_fn(f) for f in f_uni]
    H_uni = _kolmogorov_minphase_from_mag(mags_uni, ws_tmp)
    out = Vector{ComplexF64}(undef, n)
    df = (2.0 * f_nyq) / M
    @inbounds for i in 1:n
        pos = clamp(freqs_hz[i] / df, 0.0, Float64(ws_tmp.n_rfft - 1))
        k0 = floor(Int, pos) + 1
        k1 = min(k0 + 1, ws_tmp.n_rfft)
        t = pos - (k0 - 1)
        out[i] = (1.0 - t) * H_uni[k0] + t * H_uni[k1]
    end
    return out
end

@inline function _peaking_s_plane(u::Float64, A::Float64, q::Float64)::ComplexF64
    re = 1.0 - u * u
    return ComplexF64(re, (A / q) * u) / ComplexF64(re, (1.0 / (A * q)) * u)
end

@inline function _low_shelf_s_plane(u::Float64, A::Float64, q::Float64)::ComplexF64
    sa = sqrt(A)
    num = ComplexF64(A - u * u, (sa / q) * u)
    den = ComplexF64(1.0 - A * u * u, (sa / q) * u)
    return A * (num / den)
end

@inline function _high_shelf_s_plane(u::Float64, A::Float64, q::Float64)::ComplexF64
    sa = sqrt(A)
    num = ComplexF64(1.0 - A * u * u, (sa / q) * u)
    den = ComplexF64(A - u * u, (sa / q) * u)
    return A * (num / den)
end

"""
    eval_eq_band_response(band::ParametricEQBand, freqs_hz, ws=nothing) -> Vector{ComplexF64}

Analytically evaluate a single `ParametricEQBand` across `freqs_hz` in either `:linear`
(zero-phase real magnitude) or `:minimum` (exact s-plane Hurwitz prototypes following
Bristow-Johnson 2005 RBJ Audio EQ Cookbook, or Kolmogorov minimum phase).
Note: `EQ_PROPORTIONAL_Q` uses a PhaseCraft heuristic (`q * max(|gain_db|/12.0, 0.15)`).
"""
function eval_eq_band_response(
    band::ParametricEQBand,
    freqs_hz::AbstractVector{Float64},
    ws::Union{Nothing, SpectralWorkspace}=nothing,
)::Vector{ComplexF64}
    n = length(freqs_hz)
    (!band.enabled || (band.kind != BAND_NOTCH && abs(band.gain_db) == 0.0)) &&
        return ones(ComplexF64, n)

    fc = band.fc_hz
    g0 = band.gain_db
    q = band.q
    A = 10.0^(g0 / 40.0)
    is_min = band.phase_mode == :minimum

    if band.kind == BAND_PEAKING
        if band.algorithm == EQ_CONSTANT_Q || band.algorithm == EQ_PROPORTIONAL_Q
            q_eff = band.algorithm == EQ_PROPORTIONAL_Q ? q * max(abs(g0) / 12.0, 0.15) : q
            H = Vector{ComplexF64}(undef, n)
            @inbounds for i in 1:n
                h = _peaking_s_plane(freqs_hz[i] / fc, A, q_eff)
                H[i] = is_min ? h : ComplexF64(abs(h), 0.0)
            end
            return H
        elseif band.algorithm == EQ_CONSTANT_SHAPE
            b_oct = octave_bandwidth_from_q(q)
            sigma = b_oct / (2.0 * sqrt(2.0 * log(2.0)))
            mag_fn = f -> f <= 0.0 ? 1.0 : 10.0^((g0 * exp(-0.5 * (log2(f / fc) / sigma)^2)) / 20.0)
            return is_min ?
                _eval_minphase_from_mag_arbitrary(mag_fn, freqs_hz, ws) :
                ComplexF64[ComplexF64(mag_fn(f), 0.0) for f in freqs_hz]
        else # EQ_RAISED_COSINE (strict compact support in octaves)
            b_oct = octave_bandwidth_from_q(q)
            mag_fn = function (f::Float64)
                f <= 0.0 && return 1.0
                x = log2(f / fc)
                abs(x) >= b_oct && return 1.0
                return 10.0^((0.5 * g0 * (1.0 + cos(π * x / b_oct))) / 20.0)
            end
            return is_min ?
                _eval_minphase_from_mag_arbitrary(mag_fn, freqs_hz, ws) :
                ComplexF64[ComplexF64(mag_fn(f), 0.0) for f in freqs_hz]
        end
    elseif band.kind == BAND_LOW_SHELF || band.kind == BAND_HIGH_SHELF
        is_low = band.kind == BAND_LOW_SHELF
        if band.algorithm == EQ_RAISED_COSINE
            b_oct = octave_bandwidth_from_q(q)
            half_b = 0.5 * b_oct
            mag_fn = function (f::Float64)
                if f <= 0.0
                    return is_low ? 10.0^(g0 / 20.0) : 1.0
                end
                x = log2(f / fc)
                gdb = if x <= -half_b
                    is_low ? g0 : 0.0
                elseif x >= half_b
                    is_low ? 0.0 : g0
                else
                    is_low ? 0.5 * g0 * (1.0 - sin(π * x / b_oct)) : 0.5 * g0 * (1.0 + sin(π * x / b_oct))
                end
                return 10.0^(gdb / 20.0)
            end
            return is_min ?
                _eval_minphase_from_mag_arbitrary(mag_fn, freqs_hz, ws) :
                ComplexF64[ComplexF64(mag_fn(f), 0.0) for f in freqs_hz]
        else
            H = Vector{ComplexF64}(undef, n)
            @inbounds for i in 1:n
                u = freqs_hz[i] / fc
                h = is_low ? _low_shelf_s_plane(u, A, q) : _high_shelf_s_plane(u, A, q)
                H[i] = is_min ? h : ComplexF64(abs(h), 0.0)
            end
            return H
        end
    elseif band.kind == BAND_NOTCH
        H = Vector{ComplexF64}(undef, n)
        @inbounds for i in 1:n
            u = freqs_hz[i] / fc
            re = 1.0 - u * u
            h = ComplexF64(re, 0.0) / ComplexF64(re, u / q)
            if abs(h) < 1e-6
                h = ComplexF64(1e-6, 0.0)
            end
            H[i] = is_min ? h : ComplexF64(abs(h), 0.0)
        end
        return H
    else # BAND_TILT: g0 dB/octave around pivot fc_hz
        f_floor = max(min(fc * 1e-3, 1.0), 1e-3)
        mag_fn = f -> 10.0^((g0 * log2(max(f, f_floor) / fc)) / 20.0)
        return is_min ?
            _eval_minphase_from_mag_arbitrary(mag_fn, freqs_hz, ws) :
            ComplexF64[ComplexF64(mag_fn(f), 0.0) for f in freqs_hz]
    end
end

"""
    eval_eq_bank_response(bands, freqs_hz, ws=nothing; preamp_db=0.0) -> Vector{ComplexF64}

Cascade all enabled `ParametricEQBand`s and apply global `preamp_db`.
"""
function eval_eq_bank_response(
    bands::AbstractVector{ParametricEQBand},
    freqs_hz::AbstractVector{Float64},
    ws::Union{Nothing, SpectralWorkspace}=nothing;
    preamp_db::Float64=0.0,
)::Vector{ComplexF64}
    H = fill(ComplexF64(10.0^(preamp_db / 20.0), 0.0), length(freqs_hz))
    for b in bands
        b.enabled || continue
        Hb = eval_eq_band_response(b, freqs_hz, ws)
        @inbounds for i in eachindex(H)
            H[i] *= Hb[i]
        end
    end
    return H
end

end # module ParametricEQ
