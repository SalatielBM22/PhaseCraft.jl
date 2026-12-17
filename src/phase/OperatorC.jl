# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Natural Phase, Numerical Validity & Operator C (Canonical All-Pass Evidence Contract)

"""
    PhaseEvidenceItem

One explicitly evidenced phase contribution for Natural Phase (Operator C).
Strictly separates `alpha` (policy correction weight) from `confidence` (epistemic metadata).
When `reference_frame == REF_FRAME_OBSERVED`, `bulk_delay_samples` must be declared explicitly.
"""
struct PhaseEvidenceItem
    label::String
    evidence::PhaseEvidenceKind
    reference_phase_rad::Vector{Float64}
    analyzed_phase_rad::Vector{Float64}
    alpha::Vector{Float64}
    support::Vector{Float64}
    confidence::Float64
    reference_frame::PhaseReferenceFrame
    bulk_delay_samples::Union{Nothing, Float64}
    validity::Vector{NumericalValidity}

    function PhaseEvidenceItem(
        label::AbstractString,
        evidence::PhaseEvidenceKind,
        reference_phase_rad::AbstractVector{<:Real},
        analyzed_phase_rad::AbstractVector{<:Real};
        alpha::Union{Real, AbstractVector{<:Real}}=1.0,
        support::Union{Nothing, AbstractVector{<:Real}}=nothing,
        confidence::Real=1.0,
        reference_frame::PhaseReferenceFrame=REF_FRAME_INTRINSIC,
        bulk_delay_samples::Union{Nothing, Real}=nothing,
        validity::Union{Nothing, AbstractVector{NumericalValidity}}=nothing,
    )
        n = length(reference_phase_rad)
        n >= 2 || throw(ArgumentError("PhaseEvidenceItem requires at least 2 frequency points"))
        length(analyzed_phase_rad) == n ||
            throw(ArgumentError("reference_phase_rad and analyzed_phase_rad length mismatch"))
        ref_v = Float64.(reference_phase_rad)
        ana_v = Float64.(analyzed_phase_rad)
        all(isfinite, ref_v) || throw(ArgumentError("reference_phase_rad contains non-finite values"))
        all(isfinite, ana_v) || throw(ArgumentError("analyzed_phase_rad contains non-finite values"))

        alpha_v = alpha isa Real ? fill(Float64(alpha), n) : Float64.(alpha)
        length(alpha_v) == n || throw(ArgumentError("alpha length mismatch"))
        all(isfinite, alpha_v) || throw(ArgumentError("alpha contains non-finite values"))

        supp_v = support === nothing ? ones(Float64, n) : Float64.(support)
        length(supp_v) == n || throw(ArgumentError("support length mismatch"))
        all(x -> isfinite(x) && 0.0 <= x <= 1.0, supp_v) ||
            throw(ArgumentError("support values must lie in [0, 1]"))

        conf_f = Float64(confidence)
        0.0 <= conf_f <= 1.0 || throw(ArgumentError("confidence must lie in [0, 1]"))

        bd = bulk_delay_samples === nothing ? nothing : Float64(bulk_delay_samples)
        if reference_frame == REF_FRAME_OBSERVED && bd === nothing
            throw(ArgumentError("REF_FRAME_OBSERVED requires explicit bulk_delay_samples (no heuristic estimation)"))
        end
        if bd !== nothing && !isfinite(bd)
            throw(ArgumentError("bulk_delay_samples must be finite"))
        end

        val_v = validity === nothing ? fill(NUM_VALID, n) : Vector{NumericalValidity}(validity)
        length(val_v) == n || throw(ArgumentError("validity length mismatch"))

        return new(
            String(label),
            evidence,
            ref_v,
            ana_v,
            alpha_v,
            supp_v,
            conf_f,
            reference_frame,
            bd,
            val_v,
        )
    end
end

"""
    OperatorCResult

Canonical output of Operator C:
    C_E(w) = sum_k S_k(w) * alpha_k(w) * Delta_phi_k(w)
    H_C(w) = exp(j * C_E(w)),  |H_C(w)| == 1.
Strictly excludes causalization delay D_c.
"""
struct OperatorCResult
    frequencies_hz::Vector{Float64}
    c_e_rad::Vector{Float64}
    h_c::Vector{ComplexF64}
    max_unit_mag_dev::Float64
    item_contributions_rad::Vector{Vector{Float64}}
    item_labels::Vector{String}
    valid_mask::BitVector
end

struct NaturalPhaseResult
    frequencies_hz::Vector{Float64}
    baseline_phase_rad::Vector{Float64}
    baseline_provenance::PhaseEvidenceKind
    operator_c::OperatorCResult
    intrinsic_phase_rad::Vector{Float64}
end

"""
    classify_phase_validity(mag_linear; floor_db=-120.0) -> Vector{NumericalValidity}

Classify each frequency bin as `NUM_VALID`, `NUM_FLOOR`, or `NUM_UNDEFINED`.
"""
function classify_phase_validity(
    mag_linear::AbstractVector{<:Real};
    floor_db::Float64=-120.0,
)::Vector{NumericalValidity}
    floor_lin = 10.0^(floor_db / 20.0)
    out = Vector{NumericalValidity}(undef, length(mag_linear))
    @inbounds for i in eachindex(mag_linear)
        m = Float64(mag_linear[i])
        if !isfinite(m) || m <= 0.0
            out[i] = NUM_UNDEFINED
        elseif m < floor_lin
            out[i] = NUM_FLOOR
        else
            out[i] = NUM_VALID
        end
    end
    return out
end

function _unwrap_radians(phi::AbstractVector{Float64})::Vector{Float64}
    n = length(phi)
    out = Vector{Float64}(undef, n)
    n == 0 && return out
    @inbounds begin
        prev = phi[1]
        out[1] = prev
        offset = 0.0
        for i in 2:n
            curr = phi[i]
            d = curr - prev
            if d > π
                offset -= 2π * ceil((d - π) / (2π))
            elseif d < -π
                offset += 2π * ceil((-d - π) / (2π))
            end
            out[i] = curr + offset
            prev = curr
        end
    end
    return out
end

# Unwrap only across NUM_VALID bins: floor / undefined bins never add a phase step, and a gap is bridged by the
# minimal step between the valid bins on either side. The 2π level is fixed at the lowest valid bin, where the
# excess phase of a causal all-pass is closest to its DC value 0; anchoring at a mid-band bin instead would
# pick the wrong branch whenever |excess| > π there (e.g. above an LR4 crossover), which alpha < 1 turns into a
# constant phase rotation. With every bin valid this equals a plain unwrap from the first bin.
function _unwrap_validity_guided(
    wrapped::AbstractVector{Float64},
    validity::AbstractVector{NumericalValidity},
)::Vector{Float64}
    out = zeros(Float64, length(wrapped))
    prev = 0
    @inbounds for i in eachindex(wrapped)
        validity[i] == NUM_VALID || continue
        if prev == 0
            out[i] = wrapped[i]
        else
            d = wrapped[i] - wrapped[prev]
            out[i] = out[prev] + d - 2π * round(d / (2π))
        end
        prev = i
    end
    return out
end

# Most-supported valid bin; ties go to the bin closest (in log frequency) to the geometric centre of the valid band
function _support_anchor(freqs_hz, total_support, valid)::Int
    idx = findall(valid)
    isempty(idx) && return 0
    smax = maximum(total_support[idx])
    cand = filter(i -> total_support[i] == smax, idx)
    pos = filter(i -> freqs_hz[i] > 0.0, idx)
    isempty(pos) && return cand[1]
    lc = 0.5 * (log(freqs_hz[pos[1]]) + log(freqs_hz[pos[end]]))
    return argmin(i -> freqs_hz[i] > 0.0 ? abs(log(freqs_hz[i]) - lc) : Inf, cand)
end

# Rate limiter run outward from the anchor: |ΔC/Δω| <= tau_max (samples) between every pair of neighbouring bins,
# including the steps into and out of invalid regions, so C_E has a bounded slope and never jumps. A slope-bounded
# C_E that is 0 at DC (real filter) obeys |C_E(ω)| <= tau_max * ω, so the target is clamped to that envelope first;
# the limiter then keeps it, which pins C_E(0) = 0 exactly.
function _limit_phase_slope(c, freqs_hz, fs_hz, anchor::Int, tau_max::Float64)
    env = [tau_max * 2π * freqs_hz[i] / fs_hz for i in eachindex(c)]
    c = clamp.(c, -env, env)
    out = copy(c)
    for (range_, step) in ((anchor + 1):length(c) => -1, (anchor - 1):-1:1 => 1)
        for i in range_
            j = i + step
            lim = tau_max * abs(2π * (freqs_hz[i] - freqs_hz[j]) / fs_hz)
            out[i] = clamp(out[j] + clamp(c[i] - out[j], -lim, lim), -env[i], env[i]) # outer clamp: rounding only
        end
    end
    return out
end

"""
    compute_operator_c(freqs_hz, fs_hz, items; max_induced_gd_ms=nothing) -> OperatorCResult

Compute the canonical evidence-backed phase correction Operator C (`|H_C(w)| == 1`, `confidence != alpha`,
explicit `bulk_delay_samples` de-embedding, causalization delay `D_c` strictly excluded). Each item's phase
difference is unwrapped over its `NUM_VALID` bins only (`_unwrap_validity_guided`), so phase noise in floor /
undefined bins cannot shift the valid band by `2π m`.

With `max_induced_gd_ms`, the summed `C_E` is rate-limited outward from the most-supported valid bin so that
`|dC_E/dω| <= max_induced_gd_ms * fs_hz / 1000` samples everywhere and `C_E(0) = 0`: the induced group delay is
bounded and the steps at validity boundaries become ramps (so `C_E` may then be non-zero next to invalid bins,
while `item_contributions_rad` stay exactly zero there).
"""
function compute_operator_c(
    freqs_hz::AbstractVector{Float64},
    fs_hz::Float64,
    items::AbstractVector{PhaseEvidenceItem};
    max_induced_gd_ms::Union{Nothing, Float64}=nothing,
)::OperatorCResult
    n = length(freqs_hz)
    n >= 2 || throw(ArgumentError("freqs_hz requires at least 2 points"))
    fs_hz > 0.0 || throw(ArgumentError("fs_hz must be positive"))
    max_induced_gd_ms === nothing || (isfinite(max_induced_gd_ms) && max_induced_gd_ms > 0.0) ||
        throw(ArgumentError("max_induced_gd_ms must be positive and finite"))

    c_e = zeros(Float64, n)
    contribs = Vector{Vector{Float64}}(undef, length(items))
    labels = Vector{String}(undef, length(items))
    any_valid = falses(n)
    total_support = zeros(Float64, n)

    for (idx, item) in enumerate(items)
        length(item.reference_phase_rad) == n ||
            throw(ArgumentError("Evidence item '$(item.label)' grid length mismatch ($n expected)"))

        phi_r = copy(item.reference_phase_rad)
        phi_a = copy(item.analyzed_phase_rad)

        if item.reference_frame == REF_FRAME_OBSERVED
            d_bulk = item.bulk_delay_samples::Float64
            @inbounds for i in 1:n
                w = 2π * freqs_hz[i] / fs_hz
                phi_a[i] += w * d_bulk
            end
        end

        wrapped_diff = Vector{Float64}(undef, n)
        @inbounds for i in 1:n
            z = cis(phi_r[i] - phi_a[i])
            wrapped_diff[i] = angle(z)
        end
        delta_phi = _unwrap_validity_guided(wrapped_diff, item.validity)

        contrib = zeros(Float64, n)
        @inbounds for i in 1:n
            if item.validity[i] == NUM_VALID
                contrib[i] = item.support[i] * item.alpha[i] * delta_phi[i]
                c_e[i] += contrib[i]
                total_support[i] += item.support[i]
                any_valid[i] = true
            end
        end
        contribs[idx] = contrib
        labels[idx] = item.label
    end

    if max_induced_gd_ms !== nothing
        anchor = _support_anchor(freqs_hz, total_support, any_valid)
        anchor > 0 && (c_e = _limit_phase_slope(c_e, freqs_hz, fs_hz, anchor, max_induced_gd_ms * fs_hz / 1000.0))
    end

    h_c = Vector{ComplexF64}(undef, n)
    max_dev = 0.0
    @inbounds for i in 1:n
        z = cis(c_e[i])
        h_c[i] = z
        dev = abs(abs(z) - 1.0)
        if dev > max_dev
            max_dev = dev
        end
    end

    return OperatorCResult(
        Float64.(freqs_hz),
        c_e,
        h_c,
        max_dev,
        contribs,
        labels,
        any_valid,
    )
end

"""
    build_natural_phase_target(freqs_hz, fs_hz, baseline_phase_rad, items; baseline_provenance=EVIDENCE_RECONSTRUCTED_MINIMUM)

Construct the Natural Phase intrinsic target `phi_N(w) = phi_B(w) + C_E(w)`.
"""
function build_natural_phase_target(
    freqs_hz::AbstractVector{Float64},
    fs_hz::Float64,
    baseline_phase_rad::AbstractVector{Float64},
    items::AbstractVector{PhaseEvidenceItem};
    baseline_provenance::PhaseEvidenceKind=EVIDENCE_RECONSTRUCTED_MINIMUM,
)::NaturalPhaseResult
    length(baseline_phase_rad) == length(freqs_hz) ||
        throw(ArgumentError("baseline_phase_rad length mismatch"))
    op_c = compute_operator_c(freqs_hz, fs_hz, items)
    phi_n = baseline_phase_rad .+ op_c.c_e_rad
    return NaturalPhaseResult(
        Float64.(freqs_hz),
        Float64.(baseline_phase_rad),
        baseline_provenance,
        op_c,
        phi_n,
    )
end

"""
    apply_causalization(phi_intrinsic_rad, freqs_hz, fs_hz, delay_samples) -> Vector{Float64}

Apply explicit FIR implementation delay `D_c` strictly outside Operator C (`phi_impl = phi_intrinsic - w * D_c`).
"""
function apply_causalization(
    phi_intrinsic_rad::AbstractVector{Float64},
    freqs_hz::AbstractVector{Float64},
    fs_hz::Float64,
    delay_samples::Float64,
)::Vector{Float64}
    length(phi_intrinsic_rad) == length(freqs_hz) ||
        throw(ArgumentError("phi_intrinsic_rad and freqs_hz length mismatch"))
    isfinite(delay_samples) || throw(ArgumentError("delay_samples must be finite"))
    out = Vector{Float64}(undef, length(freqs_hz))
    @inbounds for i in eachindex(freqs_hz)
        w = 2π * freqs_hz[i] / fs_hz
        out[i] = phi_intrinsic_rad[i] - w * delay_samples
    end
    return out
end
