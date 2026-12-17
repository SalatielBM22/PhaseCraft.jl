# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Arbitrary Phase Curves, Group-Delay Blends, Unified Phase Targets (Problem A) & Prescribed-Phase FIR

"""
    ArbitraryPhaseCurve

Direct prescribed phase or group-delay curve with strict `extrapolation == :reject`.
Exactly one of `phase_rad`, `group_delay_seconds`, or `group_delay_samples` must be provided.
"""
struct ArbitraryPhaseCurve
    frequencies_hz::Vector{Float64}
    kind::Symbol
    values::Vector{Float64}
    anchor_phase_rad::Float64

    function ArbitraryPhaseCurve(
        frequencies_hz::AbstractVector{<:Real};
        phase_rad::Union{Nothing, AbstractVector{<:Real}}=nothing,
        group_delay_seconds::Union{Nothing, AbstractVector{<:Real}}=nothing,
        group_delay_samples::Union{Nothing, AbstractVector{<:Real}}=nothing,
        anchor_phase_rad::Union{Nothing, Real}=nothing,
    )
        n = length(frequencies_hz)
        n >= 2 || throw(ArgumentError("ArbitraryPhaseCurve requires at least 2 frequency points"))
        f = Float64.(frequencies_hz)
        all(isfinite, f) || throw(ArgumentError("ArbitraryPhaseCurve frequencies contain non-finite values"))
        for i in 2:n
            f[i] > f[i - 1] || throw(ArgumentError("ArbitraryPhaseCurve frequencies must be strictly increasing"))
        end
        n_set = (phase_rad !== nothing) + (group_delay_seconds !== nothing) + (group_delay_samples !== nothing)
        n_set == 1 || throw(ArgumentError("Provide exactly one of phase_rad, group_delay_seconds, or group_delay_samples"))

        if phase_rad !== nothing
            v = Float64.(phase_rad)
            length(v) == n || throw(ArgumentError("phase_rad length mismatch"))
            all(isfinite, v) || throw(ArgumentError("phase_rad contains non-finite values"))
            return new(f, :phase_rad, v, v[1])
        else
            anchor_phase_rad !== nothing ||
                throw(ArgumentError("Group-delay curves require explicit anchor_phase_rad"))
            a = Float64(anchor_phase_rad)
            isfinite(a) || throw(ArgumentError("anchor_phase_rad must be finite"))
            raw = group_delay_seconds !== nothing ? group_delay_seconds : group_delay_samples
            kind = group_delay_seconds !== nothing ? :group_delay_seconds : :group_delay_samples
            v = Float64.(raw)
            length(v) == n || throw(ArgumentError("group delay vector length mismatch"))
            all(isfinite, v) || throw(ArgumentError("group delay contains non-finite values"))
            return new(f, kind, v, a)
        end
    end
end

"""
    ArbitraryPhaseBlend

Prescribed group-delay domain blend among Linear (tau=0), Minimum, and Natural references.
"""
struct ArbitraryPhaseBlend
    w_linear::Vector{Float64}
    w_minimum::Vector{Float64}
    w_natural::Vector{Float64}
    anchor_phase_rad::Float64

    function ArbitraryPhaseBlend(
        w_linear::AbstractVector{<:Real},
        w_minimum::AbstractVector{<:Real},
        w_natural::AbstractVector{<:Real};
        anchor_phase_rad::Real=0.0,
    )
        n = length(w_linear)
        (length(w_minimum) == n && length(w_natural) == n) ||
            throw(ArgumentError("Blend weight vectors must have identical length"))
        wl = Float64.(w_linear)
        wm = Float64.(w_minimum)
        wn = Float64.(w_natural)
        a = Float64(anchor_phase_rad)
        (all(isfinite, wl) && all(isfinite, wm) && all(isfinite, wn) && isfinite(a)) ||
            throw(ArgumentError("ArbitraryPhaseBlend weights and anchor_phase_rad must be finite"))
        for i in 1:n
            s = wl[i] + wm[i] + wn[i]
            (wl[i] >= 0.0 && wm[i] >= 0.0 && wn[i] >= 0.0 && abs(s - 1.0) <= 1e-6) ||
                throw(ArgumentError("Blend weights at index $i must be non-negative and sum to 1 (got $s)"))
        end
        return new(wl, wm, wn, a)
    end
end

struct UnifiedPhaseTarget
    mode::PhasePolicyMode
    frequencies_hz::Vector{Float64}
    intrinsic_phase_rad::Vector{Float64}
    operator_c::Union{Nothing, OperatorCResult}
    provenance::PhaseEvidenceKind
end

function _lininterp_strict(
    x_src::AbstractVector{Float64},
    y_src::AbstractVector{Float64},
    x_dst::AbstractVector{Float64},
)::Vector{Float64}
    (x_dst[1] >= x_src[1] - 1e-12 && x_dst[end] <= x_src[end] + 1e-12) ||
        throw(ArgumentError(
            "Target frequency grid [$(x_dst[1]), $(x_dst[end])] Hz exceeds declared curve [$(x_src[1]), $(x_src[end])] Hz (extrapolation=reject)",
        ))
    n_src = length(x_src)
    out = Vector{Float64}(undef, length(x_dst))
    j = 1
    @inbounds for i in eachindex(x_dst)
        x = clamp(x_dst[i], x_src[1], x_src[end])
        while j < n_src - 1 && x_src[j + 1] < x
            j += 1
        end
        x0 = x_src[j]
        x1 = x_src[j + 1]
        t = (x1 > x0) ? (x - x0) / (x1 - x0) : 0.0
        out[i] = y_src[j] + t * (y_src[j + 1] - y_src[j])
    end
    return out
end

function _trapezoidal_phase_from_gd_seconds(
    freqs_hz::AbstractVector{Float64},
    gd_sec::AbstractVector{Float64},
    anchor_phase_rad::Float64,
)::Vector{Float64}
    n = length(freqs_hz)
    phi = Vector{Float64}(undef, n)
    phi[1] = anchor_phase_rad
    @inbounds for i in 2:n
        dw = 2π * (freqs_hz[i] - freqs_hz[i - 1])
        phi[i] = phi[i - 1] - 0.5 * (gd_sec[i - 1] + gd_sec[i]) * dw
    end
    return phi
end

function _numerical_gd_seconds(
    freqs_hz::AbstractVector{Float64},
    phi_rad::AbstractVector{Float64},
)::Vector{Float64}
    n = length(freqs_hz)
    gd = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        if i == 1
            dw = 2π * (freqs_hz[2] - freqs_hz[1])
            gd[1] = dw > 0.0 ? -(phi_rad[2] - phi_rad[1]) / dw : 0.0
        elseif i == n
            dw = 2π * (freqs_hz[n] - freqs_hz[n - 1])
            gd[n] = dw > 0.0 ? -(phi_rad[n] - phi_rad[n - 1]) / dw : 0.0
        else
            dw = 2π * (freqs_hz[i + 1] - freqs_hz[i - 1])
            gd[i] = dw > 0.0 ? -(phi_rad[i + 1] - phi_rad[i - 1]) / dw : 0.0
        end
    end
    return gd
end

function build_arbitrary_phase_target(
    freqs_hz::AbstractVector{Float64},
    fs_hz::Float64,
    curve::ArbitraryPhaseCurve,
)::UnifiedPhaseTarget
    interp_vals = _lininterp_strict(curve.frequencies_hz, curve.values, freqs_hz)
    phi = if curve.kind == :phase_rad
        interp_vals
    elseif curve.kind == :group_delay_seconds
        _trapezoidal_phase_from_gd_seconds(freqs_hz, interp_vals, curve.anchor_phase_rad)
    else
        _trapezoidal_phase_from_gd_seconds(freqs_hz, interp_vals ./ fs_hz, curve.anchor_phase_rad)
    end
    return UnifiedPhaseTarget(
        PHASE_POLICY_ARBITRARY,
        Float64.(freqs_hz),
        phi,
        nothing,
        EVIDENCE_USER_PRESCRIBED,
    )
end

function build_arbitrary_phase_target(
    freqs_hz::AbstractVector{Float64},
    fs_hz::Float64,
    blend::ArbitraryPhaseBlend;
    phi_minimum_rad::AbstractVector{Float64},
    phi_natural_rad::AbstractVector{Float64},
)::UnifiedPhaseTarget
    n = length(freqs_hz)
    (length(blend.w_linear) == n && length(phi_minimum_rad) == n && length(phi_natural_rad) == n) ||
        throw(ArgumentError("Blend weights and reference phase vectors must match freqs_hz length"))
    gd_min = _numerical_gd_seconds(freqs_hz, phi_minimum_rad)
    gd_nat = _numerical_gd_seconds(freqs_hz, phi_natural_rad)
    gd_blend = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        gd_blend[i] = blend.w_minimum[i] * gd_min[i] + blend.w_natural[i] * gd_nat[i]
    end
    phi = _trapezoidal_phase_from_gd_seconds(freqs_hz, gd_blend, blend.anchor_phase_rad)
    return UnifiedPhaseTarget(
        PHASE_POLICY_ARBITRARY,
        Float64.(freqs_hz),
        phi,
        nothing,
        EVIDENCE_USER_PRESCRIBED,
    )
end

function _kolmogorov_minphase_from_rfft_mag(
    mag_rfft::AbstractVector{Float64},
    ws::SpectralWorkspace;
    mag_floor::Float64=1e-12,
)::Vector{Float64}
    length(mag_rfft) == ws.n_rfft ||
        throw(ArgumentError("mag_rfft length must match ws.n_rfft ($(ws.n_rfft))"))
    @inbounds for k in 1:(ws.n_rfft)
        ws.spec_buf[k] = ComplexF64(log(max(mag_rfft[k], mag_floor)), 0.0)
    end
    c_r = irfft!(ws.real_buf2, ws, ws.spec_buf)
    fill!(ws.real_buf, 0.0)
    ws.real_buf[1] = c_r[1]
    half = ws.n_fft >> 1
    @inbounds for n in 2:half
        ws.real_buf[n] = 2.0 * c_r[n]
    end
    ws.real_buf[half + 1] = c_r[half + 1]
    rfft!(ws.spec_buf2, ws, ws.real_buf)
    phi_min = Vector{Float64}(undef, ws.n_rfft)
    @inbounds for k in 1:(ws.n_rfft)
        phi_min[k] = imag(ws.spec_buf2[k])
    end
    return phi_min
end

"""
    build_phase_target(mode, mag_rfft, fs_hz, ws; evidence_items=PhaseEvidenceItem[],
                       baseline_phase_rad=nothing, arbitrary_spec=nothing) -> UnifiedPhaseTarget

Problem A unified phase-target builder for LINEAR, MINIMUM, NATURAL (Operator C), and ARBITRARY policies.
"""
function build_phase_target(
    mode::PhasePolicyMode,
    mag_rfft::AbstractVector{Float64},
    fs_hz::Float64,
    ws::SpectralWorkspace;
    evidence_items::AbstractVector{PhaseEvidenceItem}=PhaseEvidenceItem[],
    baseline_phase_rad::Union{Nothing, AbstractVector{Float64}}=nothing,
    baseline_provenance::PhaseEvidenceKind=EVIDENCE_RECONSTRUCTED_MINIMUM,
    arbitrary_spec::Union{Nothing, ArbitraryPhaseCurve, ArbitraryPhaseBlend}=nothing,
)::UnifiedPhaseTarget
    freqs = Float64[(k - 1) * fs_hz / ws.n_fft for k in 1:(ws.n_rfft)]
    if mode == PHASE_POLICY_LINEAR
        return UnifiedPhaseTarget(
            PHASE_POLICY_LINEAR,
            freqs,
            zeros(Float64, ws.n_rfft),
            nothing,
            EVIDENCE_KNOWN_MODEL,
        )
    elseif mode == PHASE_POLICY_MINIMUM
        phi_min = _kolmogorov_minphase_from_rfft_mag(mag_rfft, ws)
        return UnifiedPhaseTarget(
            PHASE_POLICY_MINIMUM,
            freqs,
            phi_min,
            nothing,
            EVIDENCE_RECONSTRUCTED_MINIMUM,
        )
    elseif mode == PHASE_POLICY_NATURAL
        base = baseline_phase_rad === nothing ? _kolmogorov_minphase_from_rfft_mag(mag_rfft, ws) : baseline_phase_rad
        nat = build_natural_phase_target(
            freqs,
            fs_hz,
            base,
            evidence_items;
            baseline_provenance=baseline_provenance,
        )
        return UnifiedPhaseTarget(
            PHASE_POLICY_NATURAL,
            freqs,
            nat.intrinsic_phase_rad,
            nat.operator_c,
            EVIDENCE_JUSTIFIED_CORRECTION,
        )
    elseif mode == PHASE_POLICY_ARBITRARY
        arbitrary_spec !== nothing ||
            throw(ArgumentError("PHASE_POLICY_ARBITRARY requires arbitrary_spec (ArbitraryPhaseCurve or ArbitraryPhaseBlend)"))
        if arbitrary_spec isa ArbitraryPhaseCurve
            return build_arbitrary_phase_target(freqs, fs_hz, arbitrary_spec)
        else
            phi_min = _kolmogorov_minphase_from_rfft_mag(mag_rfft, ws)
            base = baseline_phase_rad === nothing ? phi_min : baseline_phase_rad
            nat = build_natural_phase_target(freqs, fs_hz, base, evidence_items; baseline_provenance=baseline_provenance)
            return build_arbitrary_phase_target(
                freqs,
                fs_hz,
                arbitrary_spec;
                phi_minimum_rad=phi_min,
                phi_natural_rad=nat.intrinsic_phase_rad,
            )
        end
    else
        throw(ArgumentError("Unsupported PhasePolicyMode: $mode"))
    end
end

"""
    synthesize_prescribed_phase_fir(mag_rfft, target::UnifiedPhaseTarget, n_taps, fs_hz, ws;
                                    delay_samples=nothing, taper_fraction=0.05) -> Vector{Float64}

Synthesize a real causal FIR filter of length `n_taps` from a prescribed magnitude `mag_rfft`
and `UnifiedPhaseTarget`, applying causalization delay `D_c` strictly outside Operator C.
"""
function synthesize_prescribed_phase_fir(
    mag_rfft::AbstractVector{Float64},
    target::UnifiedPhaseTarget,
    n_taps::Int,
    fs_hz::Float64,
    ws::SpectralWorkspace;
    delay_samples::Union{Nothing, Float64}=nothing,
    taper_fraction::Float64=0.05,
)::Vector{Float64}
    n_taps >= 3 && n_taps <= ws.n_fft ||
        throw(ArgumentError("n_taps must satisfy 3 <= n_taps <= ws.n_fft"))
    length(mag_rfft) == ws.n_rfft || throw(ArgumentError("mag_rfft length mismatch"))

    d_c = if delay_samples !== nothing
        delay_samples
    elseif target.mode == PHASE_POLICY_MINIMUM
        0.0
    else
        0.5 * Float64(n_taps - 1)
    end

    phi_impl = apply_causalization(target.intrinsic_phase_rad, target.frequencies_hz, fs_hz, d_c)

    H_des = ws.spec_buf
    @inbounds for k in 1:(ws.n_rfft)
        if k == 1 || k == ws.n_rfft
            H_des[k] = ComplexF64(mag_rfft[k] * cos(phi_impl[k]), 0.0)
        else
            H_des[k] = mag_rfft[k] * cis(phi_impl[k])
        end
    end
    h_full = irfft!(ws.real_buf2, ws, H_des)
    h = Vector{Float64}(undef, n_taps)
    @inbounds for i in 1:n_taps
        h[i] = h_full[i]
    end

    n_taper = clamp(round(Int, taper_fraction * n_taps), 0, n_taps >> 2)
    if n_taper > 0
        @inbounds for i in 0:(n_taper - 1)
            w = 0.5 * (1.0 - cos(π * (i + 1) / (n_taper + 1)))
            if d_c > 0.0
                h[i + 1] *= w
            end
            h[n_taps - i] *= w
        end
    end
    return h
end
