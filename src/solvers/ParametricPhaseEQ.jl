# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module ParametricPhaseEQ

using ..Contracts: EVIDENCE_USER_PRESCRIBED, REF_FRAME_INTRINSIC, NumericalValidity
using ..PhaseEngine: PhaseEvidenceItem
using ..ParametricEQ: octave_bandwidth_from_q

export PhaseBandKind,
    PHASE_BELL,
    PHASE_SHELF,
    GROUP_DELAY_BELL,
    ParametricPhaseBand,
    eval_phase_band_rad,
    eval_phase_bank_rad,
    eval_phase_bank_response,
    phase_bands_to_evidence_item

"""
    PhaseBandKind

Pure-phase parametric equalization band families (`|H(w)| == 1` everywhere):

* `PHASE_BELL`: localized phase shift peaking at `phase_deg` at `fc_hz`, width `B_oct(Q)`,
  shape `:raised_cosine` (compact support on `|log2(f/fc)| <= B_oct`) or `:gaussian`.
* `PHASE_SHELF`: smooth raised-cosine phase transition in `log2(f/fc)` over
  `[fc * 2^(-B_oct/2), fc * 2^(+B_oct/2)]` from `0 deg` (preserving `phi(0) = 0`) to `phase_deg`.
* `GROUP_DELAY_BELL`: localized group-delay shift `delay_ms` (positive or negative) centered at `fc_hz`
  with width `Q`, integrated into continuous phase via the trapezoidal rule `phi(w) = -integral_0^w tau_g(v) dv`
  anchored at `phi(0) = 0`.
"""
@enum PhaseBandKind::UInt8 begin
    PHASE_BELL = 1
    PHASE_SHELF = 2
    GROUP_DELAY_BELL = 3
end

"""
    ParametricPhaseBand(kind, fc_hz; phase_deg=0.0, delay_ms=0.0, q=1/sqrt(2), shape=:raised_cosine, enabled=true)
    ParametricPhaseBand(kind, fc_hz, phase_deg, delay_ms, q, shape, enabled)

Standalone pure-phase equalizer band strictly decoupled from magnitude EQ (`|H(w)| == 1`).
All numeric parameters are validated fail-closed on construction (`fc_hz > 0`, `q > 0`, finite values,
`shape in (:raised_cosine, :gaussian)`).
"""
struct ParametricPhaseBand
    kind::PhaseBandKind
    fc_hz::Float64
    phase_deg::Float64
    delay_ms::Float64
    q::Float64
    shape::Symbol
    enabled::Bool

    function ParametricPhaseBand(
        kind::PhaseBandKind,
        fc_hz::Real,
        phase_deg::Real,
        delay_ms::Real,
        q::Real,
        shape::Symbol,
        enabled::Bool,
    )
        fc = Float64(fc_hz)
        pdeg = Float64(phase_deg)
        dms = Float64(delay_ms)
        qf = Float64(q)
        (isfinite(fc) && fc > 0.0) || throw(ArgumentError("fc_hz must be finite and > 0, got $fc"))
        isfinite(pdeg) || throw(ArgumentError("phase_deg must be finite, got $pdeg"))
        isfinite(dms) || throw(ArgumentError("delay_ms must be finite, got $dms"))
        (isfinite(qf) && qf > 0.0) || throw(ArgumentError("q must be finite and > 0, got $qf"))
        shape in (:raised_cosine, :gaussian) ||
            throw(ArgumentError("shape must be :raised_cosine or :gaussian, got :$shape"))
        return new(kind, fc, pdeg, dms, qf, shape, enabled)
    end
end

function ParametricPhaseBand(
    kind::PhaseBandKind,
    fc_hz::Real;
    phase_deg::Real=0.0,
    delay_ms::Real=0.0,
    q::Real=1.0 / sqrt(2.0),
    shape::Symbol=:raised_cosine,
    enabled::Bool=true,
)
    return ParametricPhaseBand(kind, fc_hz, phase_deg, delay_ms, q, shape, enabled)
end

@inline function _bell_profile(f::Float64, fc::Float64, b_oct::Float64, sigma::Float64, shape::Symbol)::Float64
    f <= 0.0 && return 0.0
    x = log2(f / fc)
    if shape === :raised_cosine
        abs(x) >= b_oct && return 0.0
        return 0.5 * (1.0 + cos(π * x / b_oct))
    else
        u = x / sigma
        return exp(-0.5 * u * u)
    end
end

function _validate_freqs(freqs_hz::AbstractVector{<:Real})::Vector{Float64}
    f = Float64.(freqs_hz)
    all(v -> isfinite(v) && v >= 0.0, f) ||
        throw(ArgumentError("freqs_hz must contain only finite non-negative frequencies"))
    return f
end

function _apply_nyquist_taper!(phi::Vector{Float64}, f::Vector{Float64}, nyquist_taper_hz::Real)
    ft = Float64(nyquist_taper_hz)
    (isfinite(ft) && ft > 0.0) || throw(ArgumentError("nyquist_taper_hz must be finite and > 0"))
    isempty(f) && return phi
    f_end = f[end]
    f_end > ft || return phi
    # Real-coefficient FIR filters satisfy phi(0), phi(pi) in pi * Z; taper smoothly to the nearest multiple of pi
    phi_target = round(phi[end] / π) * π
    span = f_end - ft
    @inbounds for i in eachindex(f)
        if f[i] > ft
            t = clamp((f[i] - ft) / span, 0.0, 1.0)
            w = 0.5 * (1.0 + cos(π * t))
            phi[i] = w * phi[i] + (1.0 - w) * phi_target
        end
    end
    return phi
end

"""
    eval_phase_band_rad(band::ParametricPhaseBand, freqs_hz; nyquist_taper_hz=nothing) -> Vector{Float64}

Evaluate the continuous unwrapped phase response (in radians, anchored at `phi(0) = 0`) of a single
`ParametricPhaseBand` across `freqs_hz`.

Physical real-filter boundary condition: any real-coefficient FIR/IIR filter obeys
`phi(0), phi(pi) in pi * Z`. For `PHASE_SHELF` (or `GROUP_DELAY_BELL`) whose asymptotic phase at
Nyquist is not an integer multiple of `180 deg`, real projection at the Nyquist bin during synthesis
introduces a localized deviation only in the immediate neighborhood of `fs / 2`. Passing
`nyquist_taper_hz` smoothly tapers the phase over `[nyquist_taper_hz, freqs_hz[end]]` to the nearest
integer multiple of `pi` before synthesis.
"""
function eval_phase_band_rad(
    band::ParametricPhaseBand,
    freqs_hz::AbstractVector{<:Real};
    nyquist_taper_hz::Union{Nothing, Real}=nothing,
)::Vector{Float64}
    f = _validate_freqs(freqs_hz)
    n = length(f)
    phi = zeros(Float64, n)
    (!band.enabled || n == 0) && return phi

    b_oct = octave_bandwidth_from_q(band.q)
    sigma = b_oct / (2.0 * sqrt(2.0 * log(2.0)))

    if band.kind == PHASE_BELL
        phi0 = deg2rad(band.phase_deg)
        phi0 == 0.0 && return phi
        @inbounds for i in 1:n
            phi[i] = phi0 * _bell_profile(f[i], band.fc_hz, b_oct, sigma, band.shape)
        end
    elseif band.kind == PHASE_SHELF
        phi0 = deg2rad(band.phase_deg)
        phi0 == 0.0 && return phi
        half_b = 0.5 * b_oct
        @inbounds for i in 1:n
            fi = f[i]
            if fi <= 0.0
                phi[i] = 0.0
            else
                x = log2(fi / band.fc_hz)
                if x <= -half_b
                    phi[i] = 0.0
                elseif x >= half_b
                    phi[i] = phi0
                else
                    phi[i] = 0.5 * phi0 * (1.0 + sin(π * x / b_oct))
                end
            end
        end
    else # GROUP_DELAY_BELL: phi(w) = -integral_0^w tau_g(v) dv, anchored at phi(0) = 0
        issorted(f) || throw(ArgumentError("GROUP_DELAY_BELL requires ascending freqs_hz"))
        tau0 = band.delay_ms * 1e-3
        tau0 == 0.0 && return phi
        gd_at(freq::Float64) = tau0 * _bell_profile(freq, band.fc_hz, b_oct, sigma, band.shape)
        if f[1] > 0.0
            # Anchor strictly at DC (f = 0) even when freqs_hz begins above 0 Hz
            n_pre = 64
            df_pre = f[1] / n_pre
            acc = 0.0
            g_prev = 0.0
            for j in 1:n_pre
                g_cur = gd_at(j * df_pre)
                acc -= 0.5 * (g_prev + g_cur) * (2π * df_pre)
                g_prev = g_cur
            end
            phi[1] = acc
        end
        gd_prev = gd_at(f[1])
        @inbounds for i in 2:n
            gd_cur = gd_at(f[i])
            dw = 2π * (f[i] - f[i - 1])
            phi[i] = phi[i - 1] - 0.5 * (gd_prev + gd_cur) * dw
            gd_prev = gd_cur
        end
    end

    nyquist_taper_hz === nothing || _apply_nyquist_taper!(phi, f, nyquist_taper_hz)
    return phi
end

"""
    eval_phase_bank_rad(bands, freqs_hz; nyquist_taper_hz=nothing) -> Vector{Float64}

Sum the continuous unwrapped phase contributions (radians) of all enabled `ParametricPhaseBand`s.
"""
function eval_phase_bank_rad(
    bands::AbstractVector{ParametricPhaseBand},
    freqs_hz::AbstractVector{<:Real};
    nyquist_taper_hz::Union{Nothing, Real}=nothing,
)::Vector{Float64}
    f = _validate_freqs(freqs_hz)
    phi = zeros(Float64, length(f))
    for b in bands
        b.enabled || continue
        phi .+= eval_phase_band_rad(b, f)
    end
    nyquist_taper_hz === nothing || _apply_nyquist_taper!(phi, f, nyquist_taper_hz)
    return phi
end

"""
    eval_phase_bank_response(bands, freqs_hz; nyquist_taper_hz=nothing) -> Vector{ComplexF64}

Evaluate the exact all-pass complex transfer function `H(w) = exp(j * phi(w))` of a bank of
`ParametricPhaseBand`s, guaranteeing `|H(w)| == 1` to `< 1e-14` at every frequency bin.
"""
function eval_phase_bank_response(
    bands::AbstractVector{ParametricPhaseBand},
    freqs_hz::AbstractVector{<:Real};
    nyquist_taper_hz::Union{Nothing, Real}=nothing,
)::Vector{ComplexF64}
    phi = eval_phase_bank_rad(bands, freqs_hz; nyquist_taper_hz=nyquist_taper_hz)
    return ComplexF64[cis(p) for p in phi]
end

"""
    phase_bands_to_evidence_item(bands, freqs_hz; label="parametric_phase_eq", alpha=1.0,
                                 support=nothing, validity=nothing, nyquist_taper_hz=nothing) -> PhaseEvidenceItem

Wrap a bank of `ParametricPhaseBand`s as an `OperatorC` `PhaseEvidenceItem`
(`EVIDENCE_USER_PRESCRIBED`, `REF_FRAME_INTRINSIC`, `reference_phase_rad = phi`,
`analyzed_phase_rad = zeros`), enabling coherence gating and `max_induced_gd_ms` slope limiting
through `PhaseEngine.compute_operator_c`.
"""
function phase_bands_to_evidence_item(
    bands::AbstractVector{ParametricPhaseBand},
    freqs_hz::AbstractVector{<:Real};
    label::AbstractString="parametric_phase_eq",
    alpha::Union{Real, AbstractVector{<:Real}}=1.0,
    support::Union{Nothing, AbstractVector{<:Real}}=nothing,
    validity::Union{Nothing, AbstractVector{NumericalValidity}}=nothing,
    nyquist_taper_hz::Union{Nothing, Real}=nothing,
)::PhaseEvidenceItem
    phi = eval_phase_bank_rad(bands, freqs_hz; nyquist_taper_hz=nyquist_taper_hz)
    return PhaseEvidenceItem(
        label,
        EVIDENCE_USER_PRESCRIBED,
        phi,
        zeros(Float64, length(phi));
        alpha=alpha,
        support=support,
        confidence=1.0,
        reference_frame=REF_FRAME_INTRINSIC,
        validity=validity,
    )
end

end # module ParametricPhaseEQ
