# SPDX-License-Identifier: MPL-2.0
module CrossoversAndPhase

using ..Contracts: EVIDENCE_KNOWN_MODEL, REF_FRAME_INTRINSIC, NumericalValidity, NUM_VALID
using ..PhaseEngine: PhaseEvidenceItem
using ..SpectralFFTL: unwrap_phase!

export CrossoverSpec,
    AllpassSection,
    LinkwitzTransformSpec,
    eval_crossover_response,
    eval_allpass_response,
    eval_linkwitz_transform,
    crossover_phase_linearizer,
    linkwitz_transform_dc_gain_db

struct CrossoverSpec
    family::Symbol
    pass_type::Symbol
    order::Int
    fc_hz::Float64
    fc_high_hz::Union{Nothing, Float64}
    phase_mode::Symbol
    brickwall_transition_oct::Float64
    hk_ratio::Float64

    function CrossoverSpec(
        family::Symbol,
        pass_type::Symbol,
        order::Int,
        fc_hz::Real;
        fc_high_hz::Union{Nothing, Real}=nothing,
        phase_mode::Symbol=:linear,
        brickwall_transition_oct::Real=0.05,
        hk_ratio::Real=1.5,
    )
        family in (:butterworth, :linkwitz_riley, :bessel, :brickwall, :horbach_keele) ||
            throw(ArgumentError("Unsupported crossover family :$family"))
        pass_type in (:low_pass, :high_pass, :band_pass) ||
            throw(ArgumentError("Unsupported pass_type :$pass_type"))
        phase_mode in (:linear, :minimum) ||
            throw(ArgumentError("phase_mode must be :linear or :minimum"))
        fc = Float64(fc_hz)
        fc > 0.0 && isfinite(fc) || throw(ArgumentError("fc_hz must be finite and > 0"))
        fch = fc_high_hz === nothing ? nothing : Float64(fc_high_hz)
        if pass_type == :band_pass
            (fch !== nothing && isfinite(fch) && fch > fc) ||
                throw(ArgumentError("band_pass requires fc_high_hz > fc_hz"))
        end
        if family == :linkwitz_riley
            (iseven(order) && order >= 2) ||
                throw(ArgumentError("Linkwitz-Riley requires even order >= 2, got $order"))
        elseif family == :butterworth
            order >= 1 || throw(ArgumentError("Butterworth requires order >= 1, got $order"))
        elseif family == :bessel
            1 <= order <= 10 || throw(ArgumentError("Bessel-Thomson supports order in 1..10, got $order"))
        else # :brickwall, :horbach_keele
            phase_mode == :linear ||
                throw(ArgumentError("Crossover family :$family is strictly linear-phase (:linear)"))
        end
        bto = Float64(brickwall_transition_oct)
        bto > 0.0 && isfinite(bto) || throw(ArgumentError("brickwall_transition_oct must be > 0"))
        hkr = Float64(hk_ratio)
        hkr > 1.0 && isfinite(hkr) || throw(ArgumentError("hk_ratio must be > 1.0"))
        return new(family, pass_type, order, fc, fch, phase_mode, bto, hkr)
    end
end

struct AllpassSection
    order::Int
    fc_hz::Float64
    q::Float64
    invert_phase::Bool

    function AllpassSection(
        order::Int,
        fc_hz::Real;
        q::Real=1.0 / sqrt(2.0),
        invert_phase::Bool=false,
    )
        order in (1, 2) || throw(ArgumentError("AllpassSection supports order 1 or 2, got $order"))
        fc = Float64(fc_hz)
        qf = Float64(q)
        fc > 0.0 && isfinite(fc) || throw(ArgumentError("fc_hz must be finite and > 0"))
        qf > 0.0 && isfinite(qf) || throw(ArgumentError("q must be finite and > 0"))
        return new(order, fc, qf, invert_phase)
    end
end

struct LinkwitzTransformSpec
    f0_hz::Float64
    q0::Float64
    fp_hz::Float64
    qp::Float64
    phase_mode::Symbol
    max_boost_db::Float64
    clamp_boost::Bool

    function LinkwitzTransformSpec(
        f0_hz::Real,
        q0::Real,
        fp_hz::Real,
        qp::Real;
        phase_mode::Symbol=:minimum,
        max_boost_db::Real=18.0,
        clamp_boost::Bool=false,
    )
        f0 = Float64(f0_hz)
        q0f = Float64(q0)
        fp = Float64(fp_hz)
        qpf = Float64(qp)
        mb = Float64(max_boost_db)
        (f0 > 0.0 && fp > 0.0 && q0f > 0.0 && qpf > 0.0) ||
            throw(ArgumentError("LinkwitzTransformSpec requires positive f0_hz, q0, fp_hz, qp"))
        phase_mode in (:linear, :minimum) ||
            throw(ArgumentError("phase_mode must be :linear or :minimum"))
        dc_db = 40.0 * log10(f0 / fp)
        if dc_db > mb && !clamp_boost
            throw(ArgumentError(
                "Linkwitz Transform DC boost ($(round(dc_db; digits=2)) dB) exceeds max_boost_db=$(mb) dB; set clamp_boost=true or raise fp_hz"
            ))
        end
        return new(f0, q0f, fp, qpf, phase_mode, mb, clamp_boost)
    end
end

@inline linkwitz_transform_dc_gain_db(lt::LinkwitzTransformSpec)::Float64 = 40.0 * log10(lt.f0_hz / lt.fp_hz)

# ---------------------------------------------------------------------------
# Analog prototype evaluators (Butterworth, Linkwitz-Riley, Bessel-Thomson)
# ---------------------------------------------------------------------------

function _butterworth_poles(n::Int)::Vector{ComplexF64}
    return ComplexF64[cis(π * (2k + n - 1) / (2n)) for k in 1:n]
end

@inline function _eval_butterworth_point(u::Float64, poles::Vector{ComplexF64}, is_hp::Bool)::ComplexF64
    s = ComplexF64(0.0, u)
    den = one(ComplexF64)
    @inbounds for p in poles
        den *= (s - p)
    end
    num = is_hp ? (s^length(poles)) : one(ComplexF64)
    return num / den
end

# Exact reverse Bessel polynomial theta_N(s): theta_0=1, theta_1=s+1, theta_n=(2n-1)*theta_{n-1} + s^2*theta_{n-2}
function _eval_reverse_bessel(n::Int, s::ComplexF64)::ComplexF64
    n == 0 && return one(ComplexF64)
    t0 = one(ComplexF64)
    t1 = s + one(ComplexF64)
    s2 = s * s
    for k in 2:n
        t2 = (2k - 1) * t1 + s2 * t0
        t0, t1 = t1, t2
    end
    return t1
end

function _bessel_3db_scale(n::Int)::Float64
    dc = real(_eval_reverse_bessel(n, zero(ComplexF64)))
    lo = 0.5
    hi = Float64(2n + 4)
    for _ in 1:80
        mid = 0.5 * (lo + hi)
        val = abs2(dc / _eval_reverse_bessel(n, ComplexF64(0.0, mid)))
        if val > 0.5
            lo = mid
        else
            hi = mid
        end
    end
    return 0.5 * (lo + hi)
end

const _BESSEL_3DB_CACHE = Float64[_bessel_3db_scale(n) for n in 1:10]

function _eval_single_pass(
    family::Symbol,
    is_hp::Bool,
    order::Int,
    fc::Float64,
    phase_mode::Symbol,
    bto::Float64,
    hkr::Float64,
    freqs_hz::AbstractVector{Float64},
)::Vector{ComplexF64}
    n = length(freqs_hz)
    H = Vector{ComplexF64}(undef, n)
    is_min = phase_mode == :minimum

    if family == :butterworth
        poles = _butterworth_poles(order)
        @inbounds for i in 1:n
            h = _eval_butterworth_point(freqs_hz[i] / fc, poles, is_hp)
            H[i] = is_min ? h : ComplexF64(abs(h), 0.0)
        end
    elseif family == :linkwitz_riley
        m = order >> 1
        poles = _butterworth_poles(m)
        @inbounds for i in 1:n
            hb = _eval_butterworth_point(freqs_hz[i] / fc, poles, is_hp)
            hlr = hb * hb
            H[i] = is_min ? hlr : ComplexF64(abs(hlr), 0.0)
        end
    elseif family == :bessel
        dc = real(_eval_reverse_bessel(order, zero(ComplexF64)))
        w3 = _BESSEL_3DB_CACHE[order]
        @inbounds for i in 1:n
            u = freqs_hz[i] / fc
            h = if !is_hp
                dc / _eval_reverse_bessel(order, ComplexF64(0.0, w3 * u))
            else
                u <= 0.0 ? zero(ComplexF64) : (dc / _eval_reverse_bessel(order, ComplexF64(0.0, w3 / u)))
            end
            H[i] = is_min ? h : ComplexF64(abs(h), 0.0)
        end
    elseif family == :brickwall
        half_d = 0.5 * bto
        @inbounds for i in 1:n
            f = freqs_hz[i]
            lp = if f <= 0.0
                1.0
            else
                x = log2(f / fc)
                if x <= -half_d
                    1.0
                elseif x >= half_d
                    0.0
                else
                    0.5 * (1.0 - sin(π * x / bto))
                end
            end
            H[i] = ComplexF64(is_hp ? (1.0 - lp) : lp, 0.0)
        end
    else # :horbach_keele (linear-phase symmetric C2 complementary transition over [fc/R, fc*R])
        log_r = log(hkr)
        inv_2logr = 1.0 / (2.0 * log_r)
        @inbounds for i in 1:n
            f = freqs_hz[i]
            hp = if f <= 0.0
                0.0
            else
                t = (log(f / fc) + log_r) * inv_2logr
                if t <= 0.0
                    0.0
                elseif t >= 1.0
                    1.0
                else
                    # Quintic C2 Hermite smoother: S(0)=0, S(1)=1, S(0.5)=0.5, S(1-t)=1-S(t)
                    t * t * t * (10.0 + t * (-15.0 + 6.0 * t))
                end
            end
            H[i] = ComplexF64(is_hp ? hp : (1.0 - hp), 0.0)
        end
    end
    return H
end

"""
    eval_crossover_response(xo::CrossoverSpec, freqs_hz) -> Vector{ComplexF64}

Evaluate an arbitrary-slope Butterworth, Linkwitz-Riley, Bessel-Thomson, Brickwall, or
Horbach-Keele crossover across `freqs_hz`.
"""
function eval_crossover_response(
    xo::CrossoverSpec,
    freqs_hz::AbstractVector{Float64},
)::Vector{ComplexF64}
    if xo.pass_type == :low_pass
        return _eval_single_pass(xo.family, false, xo.order, xo.fc_hz, xo.phase_mode, xo.brickwall_transition_oct, xo.hk_ratio, freqs_hz)
    elseif xo.pass_type == :high_pass
        return _eval_single_pass(xo.family, true, xo.order, xo.fc_hz, xo.phase_mode, xo.brickwall_transition_oct, xo.hk_ratio, freqs_hz)
    else # :band_pass = HP(fc_hz) * LP(fc_high_hz)
        H_hp = _eval_single_pass(xo.family, true, xo.order, xo.fc_hz, xo.phase_mode, xo.brickwall_transition_oct, xo.hk_ratio, freqs_hz)
        H_lp = _eval_single_pass(xo.family, false, xo.order, xo.fc_high_hz::Float64, xo.phase_mode, xo.brickwall_transition_oct, xo.hk_ratio, freqs_hz)
        return H_hp .* H_lp
    end
end

"""
    eval_allpass_response(ap::AllpassSection, freqs_hz) -> Vector{ComplexF64}

Evaluate an exact 1st-order (`-90 deg` at `fc_hz`) or 2nd-order (`-180 deg` at `fc_hz`) unity-magnitude
allpass section (`|H| == 1`). When `ap.invert_phase == true`, returns `conj(H)` for phase linearization.
"""
function eval_allpass_response(
    ap::AllpassSection,
    freqs_hz::AbstractVector{Float64},
)::Vector{ComplexF64}
    n = length(freqs_hz)
    H = Vector{ComplexF64}(undef, n)
    fc = ap.fc_hz
    q = ap.q
    if ap.order == 1
        @inbounds for i in 1:n
            u = freqs_hz[i] / fc
            h = ComplexF64(1.0, -u) / ComplexF64(1.0, u)
            H[i] = ap.invert_phase ? conj(h) : h
        end
    else
        @inbounds for i in 1:n
            u = freqs_hz[i] / fc
            re = 1.0 - u * u
            im = u / q
            h = ComplexF64(re, -im) / ComplexF64(re, im)
            H[i] = ap.invert_phase ? conj(h) : h
        end
    end
    return H
end

"""
    crossover_phase_linearizer(xo::CrossoverSpec, freqs_hz; label="xo_linearizer", alpha=1.0,
                               support=nothing, validity=nothing) -> PhaseEvidenceItem

Build an evidence-backed `PhaseEvidenceItem` (`EVIDENCE_KNOWN_MODEL`, `REF_FRAME_INTRINSIC`)
capturing the exact minimum phase of an analog crossover (`:linkwitz_riley`, `:butterworth`, `:bessel`)
so `OperatorC` / `build_natural_phase_target` removes its phase rotation (`H_C = exp(-j * phi_xo)`).
"""
function crossover_phase_linearizer(
    xo::CrossoverSpec,
    freqs_hz::AbstractVector{Float64};
    label::AbstractString="xo_linearizer",
    alpha::Union{Real, AbstractVector{<:Real}}=1.0,
    support::Union{Nothing, AbstractVector{<:Real}}=nothing,
    validity::Union{Nothing, AbstractVector{NumericalValidity}}=nothing,
)::PhaseEvidenceItem
    xo.family in (:butterworth, :linkwitz_riley, :bessel) ||
        throw(ArgumentError("crossover_phase_linearizer requires an analog prototype (:butterworth, :linkwitz_riley, :bessel)"))
    xo_min = CrossoverSpec(
        xo.family, xo.pass_type, xo.order, xo.fc_hz;
        fc_high_hz=xo.fc_high_hz, phase_mode=:minimum,
    )
    H_min = eval_crossover_response(xo_min, freqs_hz)
    phi_xo = Vector{Float64}(undef, length(freqs_hz))
    unwrap_phase!(phi_xo, H_min)
    return PhaseEvidenceItem(
        label,
        EVIDENCE_KNOWN_MODEL,
        zeros(Float64, length(freqs_hz)),
        phi_xo;
        alpha=alpha,
        support=support,
        confidence=1.0,
        reference_frame=REF_FRAME_INTRINSIC,
        validity=validity,
    )
end

"""
    eval_linkwitz_transform(lt::LinkwitzTransformSpec, freqs_hz) -> Vector{ComplexF64}

Evaluate the generalized Linkwitz Transform biquad:
    H_LT(jw) = ((w0^2 - w^2) + j*(w0/Q0)*w) / ((wp^2 - w^2) + j*(wp/Qp)*w)
with asymptotic DC gain `40*log10(f0/fp)` dB, preserving exact 2nd-order minimum-phase stability
when `clamp_boost=true` caps `fp` at `f0 * 10^(-max_boost_db/40)`.
"""
function eval_linkwitz_transform(
    lt::LinkwitzTransformSpec,
    freqs_hz::AbstractVector{Float64},
)::Vector{ComplexF64}
    fp_eff = lt.fp_hz
    if lt.clamp_boost && linkwitz_transform_dc_gain_db(lt) > lt.max_boost_db
        fp_eff = lt.f0_hz * 10.0^(-lt.max_boost_db / 40.0)
    end
    w0 = 2π * lt.f0_hz
    wp = 2π * fp_eff
    w0_2 = w0 * w0
    wp_2 = wp * wp
    a0 = w0 / lt.q0
    ap = wp / lt.qp
    is_min = lt.phase_mode == :minimum

    n = length(freqs_hz)
    H = Vector{ComplexF64}(undef, n)
    @inbounds for i in 1:n
        w = 2π * freqs_hz[i]
        w2 = w * w
        h = ComplexF64(w0_2 - w2, a0 * w) / ComplexF64(wp_2 - w2, ap * w)
        H[i] = is_min ? h : ComplexF64(abs(h), 0.0)
    end
    return H
end

end # module CrossoversAndPhase
