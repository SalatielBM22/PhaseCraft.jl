module PhaseEngine

using LinearAlgebra
using ..Spec
using ..SpectralFFTL
using ..Contracts

export SchurCohnCertification,
    MinimumPhaseFactorResult,
    PhaseEvidenceItem,
    OperatorCResult,
    NaturalPhaseResult,
    ArbitraryPhaseCurve,
    ArbitraryPhaseBlend,
    UnifiedPhaseTarget,
    classify_phase_validity,
    certify_schur_cohn,
    scaled_autocorrelation_residual,
    factor_minimum_phase_pei_lin,
    factor_minimum_phase_mian_nainer,
    factor_minimum_phase_orchard_willson,
    factor_minimum_phase_a9,
    compute_operator_c,
    build_natural_phase_target,
    apply_causalization,
    build_arbitrary_phase_target,
    build_phase_target,
    synthesize_prescribed_phase_fir

# ---------------------------------------------------------------------------
# Data structures (immutable contracts)
# ---------------------------------------------------------------------------

struct SchurCohnCertification
    status::Symbol
    max_reflection_coeff::Float64
    min_margin::Float64
    bits::Int
    order::Int
end

struct MinimumPhaseFactorResult
    taps::Vector{Float64}
    method_used::MinimumPhaseMethod
    autocorr_rel_residual::Float64
    schur_cohn::SchurCohnCertification
    regularization_gamma::Float64
end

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
        for i in 1:n
            s = wl[i] + wm[i] + wn[i]
            (wl[i] >= 0.0 && wm[i] >= 0.0 && wn[i] >= 0.0 && abs(s - 1.0) <= 1e-6) ||
                throw(ArgumentError("Blend weights at index $i must be non-negative and sum to 1 (got $s)"))
        end
        return new(wl, wm, wn, Float64(anchor_phase_rad))
    end
end

struct UnifiedPhaseTarget
    mode::PhasePolicyMode
    frequencies_hz::Vector{Float64}
    intrinsic_phase_rad::Vector{Float64}
    operator_c::Union{Nothing, OperatorCResult}
    provenance::PhaseEvidenceKind
end

# ---------------------------------------------------------------------------
# Numerical validity & helpers
# ---------------------------------------------------------------------------

"""
    classify_phase_validity(mag_linear; floor_db=-120.0) -> Vector{NumericalValidity}

Classify each frequency bin as `NUM_VALID`, `NUM_FLOOR`, or `NUM_UNDEFINED`.
Exact spectral zeros (|H| == 0) are `NUM_UNDEFINED`; bins below `floor_db` are `NUM_FLOOR`.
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

# ---------------------------------------------------------------------------
# Autocorrelation residual & Root-Free Schur-Cohn 256-bit certification
# ---------------------------------------------------------------------------

function _full_autocorrelation(h::AbstractVector{Float64})::Vector{Float64}
    N = length(h)
    r = zeros(Float64, 2N - 1)
    @inbounds for k in 0:(N - 1)
        s = 0.0
        for i in 1:(N - k)
            s += h[i] * h[i + k]
        end
        r[N + k] = s
        r[N - k] = s
    end
    return r
end

"""
    scaled_autocorrelation_residual(h, p_target) -> Float64

Overflow-safe scaled relative L2 autocorrelation residual `||h * rev(h) - p_target||_2 / ||p_target||_2`.
"""
function scaled_autocorrelation_residual(
    h::AbstractVector{Float64},
    p_target::AbstractVector{Float64},
)::Float64
    r_h = _full_autocorrelation(h)
    length(r_h) == length(p_target) ||
        throw(ArgumentError("Autocorrelation length $(length(r_h)) != target $(length(p_target))"))
    scale = maximum(abs, p_target)
    scale <= 0.0 && return 0.0
    num = 0.0
    den = 0.0
    @inbounds for i in eachindex(p_target)
        a = r_h[i] / scale
        b = p_target[i] / scale
        num += (a - b)^2
        den += b^2
    end
    return sqrt(num / max(den, 1e-300))
end

"""
    certify_schur_cohn(h; bits=256) -> SchurCohnCertification

Conservative root-free Schur-Cohn step-down reflection-coefficient certification
in extended `BigFloat` precision (`bits=256` default). Avoids ill-conditioned
companion-matrix polynomial root-finding (`np.roots` failure above N ~ 128).
"""
function certify_schur_cohn(
    h::AbstractVector{<:Real};
    bits::Int=256,
)::SchurCohnCertification
    N = length(h)
    N >= 1 || throw(ArgumentError("Empty FIR vector"))
    if N == 1
        st = h[1] == 0 ? :leading_zero : :strictly_minimum_phase
        return SchurCohnCertification(st, 0.0, 1.0, bits, 0)
    end
    # Trim trailing exact zeros so degree reflects actual polynomial order
    last_nz = N
    while last_nz > 1 && h[last_nz] == 0
        last_nz -= 1
    end
    if h[1] == 0
        return SchurCohnCertification(:leading_zero, Inf, -Inf, bits, last_nz - 1)
    end
    M = last_nz - 1
    if M == 0
        return SchurCohnCertification(:strictly_minimum_phase, 0.0, 1.0, bits, 0)
    end

    return setprecision(BigFloat, bits) do
        a = BigFloat[BigFloat(h[i]) for i in 1:last_nz]
        a ./= a[1]
        tol = max(BigFloat(1e-12), BigFloat(256) * eps(BigFloat) * BigFloat(M))
        max_k = BigFloat(0)
        has_boundary = false
        has_outside = false

        for m in M:-1:1
            km = a[m + 1]
            ak = abs(km)
            if ak > max_k
                max_k = ak
            end
            if ak > BigFloat(1) + tol
                has_outside = true
                break
            elseif abs(ak - BigFloat(1)) <= tol
                has_boundary = true
                break
            end
            denom = BigFloat(1) - km * km
            next_a = Vector{BigFloat}(undef, m)
            @inbounds for j in 1:m
                next_a[j] = (a[j] - km * a[m + 2 - j]) / denom
            end
            next_a ./= next_a[1]
            a = next_a
        end

        status = if has_outside
            :non_minimum_phase
        elseif has_boundary
            :unit_circle_boundary
        else
            :strictly_minimum_phase
        end
        return SchurCohnCertification(
            status,
            Float64(max_k),
            Float64(BigFloat(1) - max_k),
            bits,
            M,
        )
    end
end

# ---------------------------------------------------------------------------
# A9 Minimum-Phase Spectral Factorization Matrix
# ---------------------------------------------------------------------------

function _cepstrum_recursion_eq7(c2::AbstractVector{Float64}, M::Int)::Vector{Float64}
    h = zeros(Float64, M + 1)
    h[1] = exp(clamp(c2[1], -700.0, 700.0))
    @inbounds for n in 1:M
        acc = c2[n + 1] * h[1]
        for k in 1:(n - 1)
            acc += (Float64(k) / Float64(n)) * c2[k + 1] * h[n - k + 1]
        end
        h[n + 1] = acc
    end
    return h
end

"""
    factor_minimum_phase_pei_lin(h_proto; n_fft=0, mag_floor=1e-12, certify_bits=256) -> MinimumPhaseFactorResult

Pei & Lin (2006, IEEE TCAS-II) real-cepstrum minimum-phase FIR conversion.
Zero phase unwrapping, zero root-finding, NO DC-gain normalization (valid for HPF/BPF/notch/EQ).
"""
function factor_minimum_phase_pei_lin(
    h_proto::AbstractVector{Float64};
    n_fft::Int=0,
    mag_floor::Float64=1e-12,
    certify_bits::Int=256,
)::MinimumPhaseFactorResult
    N = length(h_proto)
    N >= 2 || throw(ArgumentError("Need at least 2 taps"))
    L = n_fft > 0 ? next_pow2(max(n_fft, 16 * N)) : next_pow2(max(4096, 16 * N))
    ws = SpectralWorkspace(L)

    H = eval_freq_response!(ws.spec_buf, ws, h_proto)
    log_mag = ws.spec_buf2
    @inbounds for k in 1:(ws.n_rfft)
        log_mag[k] = ComplexF64(log(max(abs(H[k]), mag_floor)), 0.0)
    end
    # Real cepstrum c_r = irfft(log|H|)
    c_r = irfft!(ws.real_buf2, ws, log_mag)

    # Causalized minimum-phase cepstrum c_min
    c_causal = zeros(Float64, N)
    c_causal[1] = c_r[1]
    @inbounds for n in 2:N
        c_causal[n] = 2.0 * c_r[n]
    end
    h_min = _cepstrum_recursion_eq7(c_causal, N - 1)

    p_target = _full_autocorrelation(h_proto)
    res = scaled_autocorrelation_residual(h_min, p_target)
    sc = certify_schur_cohn(h_min; bits=certify_bits)
    return MinimumPhaseFactorResult(h_min, MP_REAL_CEPSTRUM_PEI_LIN, res, sc, 0.0)
end

"""
    factor_minimum_phase_mian_nainer(p_autocorr; alpha_grid=(0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0), certify_bits=256)

Mian & Nainer (1982, IEEE TCAS) off-unit-circle complex cepstrum spectral factorization of an
odd-length `2M+1` symmetric non-negative power polynomial `p_autocorr` into an `M+1`-tap
minimum-phase FIR. Searches order-scaled radii `rho = exp(alpha / M)` and selects the candidate
with minimum overflow-safe scaled relative L2 residual.
"""
function factor_minimum_phase_mian_nainer(
    p_autocorr::AbstractVector{Float64};
    alpha_grid::Tuple=(0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0),
    certify_bits::Int=256,
)::MinimumPhaseFactorResult
    Lp = length(p_autocorr)
    isodd(Lp) && Lp >= 3 || throw(ArgumentError("p_autocorr must have odd length 2M+1 >= 3"))
    M = (Lp - 1) >> 1
    L = next_pow2(max(512, 16 * Lp))
    ws = SpectralWorkspace(L)

    best_h = Vector{Float64}()
    best_res = Inf

    for alpha in alpha_grid
        rho = exp(Float64(alpha) / Float64(M))
        (2.0 * M * log(rho) <= 600.0) || continue

        # Off-circle evaluation: P(rho * e^{jw}) = FFT(p[n] * rho^{-n})
        fill!(ws.c_buf, zero(ComplexF64))
        @inbounds for n in 0:(2M)
            ws.c_buf[n + 1] = ComplexF64(p_autocorr[n + 1] * rho^(-n), 0.0)
        end
        fft!(ws.c_buf2, ws, ws.c_buf)

        # Root-free winding number n_2 via argument principle
        winding = 0.0
        @inbounds for k in 1:L
            kn = (k == L) ? 1 : (k + 1)
            winding += angle(ws.c_buf2[kn] * conj(ws.c_buf2[k]))
        end
        winding /= 2π
        n2 = round(Int, -winding)
        if !(0 <= n2 <= M && abs(winding + n2) <= 5e-4)
            continue
        end

        # Branch-normalized complex log
        raw_phase = Vector{Float64}(undef, L)
        @inbounds for k in 1:L
            raw_phase[k] = angle(ws.c_buf2[k])
        end
        unwrapped = _unwrap_radians(raw_phase)
        # Remove constant +-pi branch offset if P(rho) < 0 on positive real axis
        branch_offset = round(unwrapped[1] / π) * π

        log_P = ws.c_buf
        @inbounds for k in 1:L
            wk = 2π * (k - 1) / L
            lm = log(max(abs(ws.c_buf2[k]), 1e-300)) + n2 * log(rho)
            ph = (unwrapped[k] - branch_offset) + n2 * wk
            log_P[k] = ComplexF64(lm, ph)
        end
        ifft!(ws.c_buf2, ws, log_P)

        # Radial undo & causal projection
        c2 = Vector{Float64}(undef, M + 1)
        c2[1] = 0.5 * real(ws.c_buf2[1])
        @inbounds for k in 1:M
            c_pos = real(ws.c_buf2[k + 1]) * (rho^k)
            c_neg = real(ws.c_buf2[L - k + 1]) * (rho^(-k))
            c2[k + 1] = 0.5 * (c_pos + c_neg)
        end

        h_cand = _cepstrum_recursion_eq7(c2, M)
        if all(isfinite, h_cand)
            res = scaled_autocorrelation_residual(h_cand, p_autocorr)
            if res < best_res
                best_res = res
                best_h = h_cand
            end
        end
    end

    if isempty(best_h)
        throw(ErrorException("Mian-Nainer off-circle factorization failed to converge across alpha_grid"))
    end
    sc = certify_schur_cohn(best_h; bits=certify_bits)
    return MinimumPhaseFactorResult(best_h, MP_MIAN_NAINER_OFFCIRCLE, best_res, sc, 0.0)
end

"""
    factor_minimum_phase_orchard_willson(p_autocorr; gamma_eps=1e-9, max_iter=60, tol=1e-13, certify_bits=256)

Olivier & Barnard (2022) strictly positive-definite Toeplitz lifting (`W = G + gamma*I`,
`gamma = max(0, -lambda_min) + gamma_eps`) + Cholesky warm-start + Orchard & Willson (2003) /
Wilson-Vostry Newton-Levenberg-Marquardt refinement to IEEE binary64 machine floor.
"""
function factor_minimum_phase_orchard_willson(
    p_autocorr::AbstractVector{Float64};
    gamma_eps::Float64=1e-6,
    max_iter::Int=80,
    tol::Float64=1e-13,
    certify_bits::Int=256,
)::MinimumPhaseFactorResult
    Lp = length(p_autocorr)
    isodd(Lp) && Lp >= 3 || throw(ArgumentError("p_autocorr must have odd length 2M+1 >= 3"))
    M = (Lp - 1) >> 1
    N = M + 1

    # One-sided autocorrelation r[0..M] = p[M+1 .. 2M+1]
    r_raw = Float64[p_autocorr[M + 1 + k] for k in 0:M]

    # Estimate minimum spectrum value on dense FFT grid to determine strict PD lift gamma
    L_spec = next_pow2(max(2048, 16 * Lp))
    ws = SpectralWorkspace(L_spec)
    fill!(ws.real_buf, 0.0)
    ws.real_buf[1] = r_raw[1]
    @inbounds for k in 1:M
        ws.real_buf[k + 1] = r_raw[k + 1]
        ws.real_buf[L_spec - k + 1] = r_raw[k + 1]
    end
    rfft!(ws.spec_buf, ws, ws.real_buf)
    min_spec = minimum(real, ws.spec_buf)
    gamma = max(0.0, -min_spec) + gamma_eps * max(abs(r_raw[1]), 1.0)

    r_pd = copy(r_raw)
    r_pd[1] += gamma

    # Locally-Toeplitz symmetric PD Cholesky warm-start (order 2N)
    Q = min(2 * N, 128)
    W = Matrix{Float64}(undef, Q, Q)
    @inbounds for j in 1:Q, i in 1:Q
        lag = abs(i - j)
        W[i, j] = lag <= M ? r_pd[lag + 1] : 0.0
    end
    F = cholesky(Symmetric(W))
    U = F.U
    # Extract last N entries of last row (minimum-phase symmetry-point factor)
    h = Vector{Float64}(undef, N)
    @inbounds for k in 0:M
        h[k + 1] = U[Q - k, Q]
    end
    if h[1] < 0.0
        h .= -h
    end

    # Orchard-Willson / Wilson Newton-Levenberg-Marquardt refinement on e_k(h) = sum_i h[i]h[i+k] - r_pd[k]
    lambda_lm = 1e-10
    e = Vector{Float64}(undef, N)
    J = zeros(Float64, N, N)

    function eval_err!(err::Vector{Float64}, c::Vector{Float64})
        @inbounds for k in 0:M
            s = 0.0
            for i in 1:(N - k)
                s += c[i] * c[i + k]
            end
            err[k + 1] = s - r_pd[k + 1]
        end
        return norm(err)
    end

    r_norm = max(norm(r_pd), 1e-30)
    err_norm = eval_err!(e, h)

    for _ in 1:max_iter
        if err_norm / r_norm <= tol
            break
        end
        fill!(J, 0.0)
        @inbounds for k in 0:M
            for i in 1:(N - k)
                J[k + 1, i] += h[i + k]
                J[k + 1, i + k] += h[i]
            end
        end
        # Solve via augmented Householder QR (avoids squaring condition number kappa(J'J) = kappa(J)^2)
        delta = try
            if lambda_lm <= 1e-13
                qr(J) \ (-e)
            else
                A_aug = vcat(J, sqrt(lambda_lm) * Matrix{Float64}(I, N, N))
                b_aug = vcat(-e, zeros(Float64, N))
                qr(A_aug) \ b_aug
            end
        catch
            lambda_lm *= 10.0
            continue
        end
        h_try = h .+ delta
        e_try = similar(e)
        new_norm = eval_err!(e_try, h_try)
        if new_norm < err_norm
            h .= h_try
            e .= e_try
            err_norm = new_norm
            lambda_lm = max(lambda_lm * 0.25, 1e-14)
        else
            lambda_lm = min(lambda_lm * 8.0, 1e6)
        end
    end

    # Ensure positive leading tap convention
    if h[1] < 0.0
        h .= -h
    end

    p_pd = copy(p_autocorr)
    p_pd[M + 1] += gamma
    res = scaled_autocorrelation_residual(h, p_pd)
    sc = certify_schur_cohn(h; bits=certify_bits)
    return MinimumPhaseFactorResult(h, MP_ORCHARD_WILLSON_PD, res, sc, gamma)
end

"""
    factor_minimum_phase_a9(h_proto; method=MP_AUTO_A9, certify_bits=256) -> MinimumPhaseFactorResult

A9 Minimum-Phase Factorization Policy Selector.
- `MP_REAL_CEPSTRUM_PEI_LIN`: fast 2-FFT real cepstrum (Pei-Lin 2006).
- `MP_MIAN_NAINER_OFFCIRCLE`: off-circle complex cepstrum (Mian-Nainer 1982).
- `MP_ORCHARD_WILLSON_PD`: strictly positive-definite Cholesky + Orchard-Willson LM (Olivier-Barnard 2022).
- `MP_AUTO_A9`: runs Pei-Lin first; if residual > 1e-8 or Schur-Cohn is not strictly minimum phase,
  automatically escalates to Mian-Nainer and (for N <= 128) Orchard-Willson PD, returning the
  strictly certified candidate with lowest autocorrelation residual.
"""
function factor_minimum_phase_a9(
    h_proto::AbstractVector{Float64};
    method::MinimumPhaseMethod=MP_AUTO_A9,
    certify_bits::Int=256,
)::MinimumPhaseFactorResult
    if method == MP_REAL_CEPSTRUM_PEI_LIN
        return factor_minimum_phase_pei_lin(h_proto; certify_bits=certify_bits)
    elseif method == MP_MIAN_NAINER_OFFCIRCLE
        return factor_minimum_phase_mian_nainer(_full_autocorrelation(h_proto); certify_bits=certify_bits)
    elseif method == MP_ORCHARD_WILLSON_PD
        return factor_minimum_phase_orchard_willson(_full_autocorrelation(h_proto); certify_bits=certify_bits)
    elseif method == MP_AUTO_A9
        cand_pl = factor_minimum_phase_pei_lin(h_proto; certify_bits=certify_bits)
        if cand_pl.schur_cohn.status == :strictly_minimum_phase && cand_pl.autocorr_rel_residual <= 1e-8
            return cand_pl
        end
        p = _full_autocorrelation(h_proto)
        best = cand_pl
        try
            cand_mn = factor_minimum_phase_mian_nainer(p; certify_bits=certify_bits)
            if (cand_mn.schur_cohn.status == :strictly_minimum_phase &&
                best.schur_cohn.status != :strictly_minimum_phase) ||
               (cand_mn.autocorr_rel_residual < best.autocorr_rel_residual)
                best = cand_mn
            end
        catch
        end
        if length(h_proto) <= 128 &&
           (best.schur_cohn.status != :strictly_minimum_phase || best.autocorr_rel_residual > 1e-10)
            try
                cand_ow = factor_minimum_phase_orchard_willson(p; certify_bits=certify_bits)
                if (cand_ow.schur_cohn.status == :strictly_minimum_phase &&
                    best.schur_cohn.status != :strictly_minimum_phase) ||
                   (cand_ow.autocorr_rel_residual < best.autocorr_rel_residual)
                    best = cand_ow
                end
            catch
            end
        end
        return best
    else
        throw(ArgumentError("Method $method is a magnitude->phase method; pass a FIR factorization method"))
    end
end

# ---------------------------------------------------------------------------
# Natural Phase & Operator C (Canonical SM Acoustics Contract)
# ---------------------------------------------------------------------------

"""
    compute_operator_c(freqs_hz, fs_hz, items::AbstractVector{PhaseEvidenceItem}) -> OperatorCResult

Compute the canonical evidence-backed phase correction Operator C:
    Delta_phi_k(w) = unwrap(arg(exp(j * (phi_{R,k}(w) - phi_{A,k}(w)))))
    C_E(w)         = sum_k S_k(w) * alpha_k(w) * Delta_phi_k(w)   (masked to NUM_VALID bins)
    H_C(w)         = exp(j * C_E(w)),   with |H_C(w)| == 1.

Strict invariants enforced:
- `confidence` is NEVER substituted for `alpha` (`confidence != alpha`).
- `REF_FRAME_OBSERVED` items are de-embedded using their explicit `bulk_delay_samples`.
- Causalization delay `D_c` is strictly excluded from `C_E`.
"""
function compute_operator_c(
    freqs_hz::AbstractVector{Float64},
    fs_hz::Float64,
    items::AbstractVector{PhaseEvidenceItem},
)::OperatorCResult
    n = length(freqs_hz)
    n >= 2 || throw(ArgumentError("freqs_hz requires at least 2 points"))
    fs_hz > 0.0 || throw(ArgumentError("fs_hz must be positive"))

    c_e = zeros(Float64, n)
    contribs = Vector{Vector{Float64}}(undef, length(items))
    labels = Vector{String}(undef, length(items))
    any_valid = falses(n)

    for (idx, item) in enumerate(items)
        length(item.reference_phase_rad) == n ||
            throw(ArgumentError("Evidence item '$(item.label)' grid length mismatch ($n expected)"))

        phi_r = copy(item.reference_phase_rad)
        phi_a = copy(item.analyzed_phase_rad)

        # Explicit de-embedding for OBSERVED reference frames (never heuristic)
        if item.reference_frame == REF_FRAME_OBSERVED
            d_bulk = item.bulk_delay_samples::Float64
            @inbounds for i in 1:n
                w = 2π * freqs_hz[i] / fs_hz
                phi_a[i] += w * d_bulk
            end
        end

        # Wrapped principal difference then unwrapped: unwrap(arg(exp(j*(phi_R - phi_A))))
        wrapped_diff = Vector{Float64}(undef, n)
        @inbounds for i in 1:n
            z = cis(phi_r[i] - phi_a[i])
            wrapped_diff[i] = angle(z)
        end
        delta_phi = _unwrap_radians(wrapped_diff)

        contrib = zeros(Float64, n)
        @inbounds for i in 1:n
            if item.validity[i] == NUM_VALID
                # Strictly uses alpha (policy weight), NEVER confidence
                contrib[i] = item.support[i] * item.alpha[i] * delta_phi[i]
                c_e[i] += contrib[i]
                any_valid[i] = true
            end
        end
        contribs[idx] = contrib
        labels[idx] = item.label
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

Construct the Natural Phase intrinsic target:
    phi_N(w) = phi_B(w) + C_E(w).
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

Apply explicit FIR implementation delay `D_c` strictly outside Operator C (`D_c not in C_E`):
    phi_impl(w) = phi_intrinsic(w) - w * D_c.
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

# ---------------------------------------------------------------------------
# Arbitrary Phase (Direct curve or Group-Delay Domain Blend)
# ---------------------------------------------------------------------------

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
        # group_delay_samples -> seconds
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
        # Linear phase reference has zero intrinsic group delay (tau_L = 0)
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

# ---------------------------------------------------------------------------
# Unified Phase Target Builder & Prescribed-Phase Complex FIR Synthesis
# ---------------------------------------------------------------------------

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
    # Causal lifter for minimum-phase log spectrum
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

Unified phase-target entry point for LINEAR, MINIMUM, NATURAL (Operator C), and ARBITRARY policies.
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

    # Default causalization delay: 0 for minimum phase, (N-1)/2 for linear/natural/arbitrary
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
        # Enforce real DC and Nyquist bins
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

    # Gentle cosine tail taper (Tukey-like) only on the outer taper_fraction to prevent hard truncation ringing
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

end # module PhaseEngine
