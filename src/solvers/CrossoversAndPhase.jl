# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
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
    hk_atten_db::Float64

    function CrossoverSpec(
        family::Symbol,
        pass_type::Symbol,
        order::Int,
        fc_hz::Real;
        fc_high_hz::Union{Nothing, Real}=nothing,
        phase_mode::Symbol=:linear,
        brickwall_transition_oct::Real=0.05,
        hk_ratio::Real=1.5,
        hk_atten_db::Real=-6.0,
    )
        family in (:butterworth, :linkwitz_riley, :bessel, :brickwall, :hermite_c2, :horbach_keele) ||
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
        else # :brickwall, :hermite_c2, :horbach_keele
            phase_mode == :linear ||
                throw(ArgumentError("Crossover family :$family is strictly linear-phase (:linear)"))
        end
        bto = Float64(brickwall_transition_oct)
        bto > 0.0 && isfinite(bto) || throw(ArgumentError("brickwall_transition_oct must be > 0"))
        hkr = Float64(hk_ratio)
        hkr > 1.0 && isfinite(hkr) || throw(ArgumentError("hk_ratio must be > 1.0"))
        hka = Float64(hk_atten_db)
        hka < 0.0 && isfinite(hka) || throw(ArgumentError("hk_atten_db must be finite and < 0 dB"))
        # Denominator C_outer - C_inner of the Horbach-Keele crossover stays > 0 on [fc, R*fc] iff (R+1)*arccos(a) < 2pi
        family == :horbach_keele && (hkr + 1.0) * acos(10.0^(hka / 20.0)) >= 2π &&
            throw(ArgumentError("Horbach-Keele requires (hk_ratio + 1) * arccos(10^(hk_atten_db/20)) < 2pi"))
        return new(family, pass_type, order, fc, fch, phase_mode, bto, hkr, hka)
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
        (all(isfinite, (f0, q0f, fp, qpf, mb)) && f0 > 0.0 && fp > 0.0 && q0f > 0.0 && qpf > 0.0) ||
            throw(ArgumentError("LinkwitzTransformSpec requires finite positive f0_hz, q0, fp_hz, qp and finite max_boost_db"))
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
    # where u^order leaves the Float64 range, numerator and denominator are accumulated as one ratio
    abs(u)^length(poles) > 1e300 && return prod(p -> (is_hp ? s : one(s)) / (s - p), poles)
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
    xo::CrossoverSpec,
    is_hp::Bool,
    fc::Float64,
    freqs_hz::AbstractVector{Float64},
)::Vector{ComplexF64}
    family, order, bto, hkr = xo.family, xo.order, xo.brickwall_transition_oct, xo.hk_ratio
    n = length(freqs_hz)
    H = Vector{ComplexF64}(undef, n)
    is_min = xo.phase_mode == :minimum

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
                # LP -> HP: s -> 1/s with s = j*u gives 1/s = -j/u (conjugate branch would flip the phase sign)
                u <= 0.0 ? zero(ComplexF64) : (dc / _eval_reverse_bessel(order, ComplexF64(0.0, -w3 / u)))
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
    elseif family == :hermite_c2 # symmetric quintic C2 complementary transition over [fc/R, fc*R]
        log_r = log(hkr)
        inv_2logr = 1.0 / (2.0 * log_r)
        @inbounds for i in 1:n
            f = freqs_hz[i]
            t = f <= 0.0 ? 0.0 : clamp((log(f / fc) + log_r) * inv_2logr, 0.0, 1.0)
            # Quintic Hermite smoother: S(0)=0, S(1)=1, S(1-t)=1-S(t), S' = S'' = 0 at both ends
            hp = t * t * t * (10.0 + t * (-15.0 + 6.0 * t))
            H[i] = ComplexF64(is_hp ? hp : (1.0 - hp), 0.0)
        end
    else # :horbach_keele, Horbach & Keele (AES 32nd Conf., 2007), Part 1 slides 10-11
        a = 10.0^(xo.hk_atten_db / 20.0)
        phi_c = acos(a)
        @inbounds for i in 1:n
            u = freqs_hz[i] / fc
            w_lp = if u <= 1.0
                1.0
            elseif u >= hkr
                0.0
            else
                c_out = cos(phi_c * u)        # outer pair C_i at its critical frequency fc
                c_in = cos(phi_c * u / hkr)   # inner pair C_{i+1}, spacing x_i / R
                (a - c_in) / (c_out - c_in)
            end
            H[i] = ComplexF64(is_hp ? (1.0 - w_lp) : w_lp, 0.0)
        end
    end
    return H
end

"""
    eval_crossover_response(xo::CrossoverSpec, freqs_hz) -> Vector{ComplexF64}

Evaluate an arbitrary-slope Butterworth, Linkwitz-Riley, Bessel-Thomson 
(analog prototypes, `:linear` returns `|H|`, `:minimum` the causal response; HP uses `s -> 1/s`), Brickwall,
`:hermite_c2`, or `:horbach_keele` crossover across `freqs_hz`.

`:hermite_c2` is a zero-phase quintic (C2) complementary transition over `[fc/R, fc*R]` (`R = hk_ratio`).

`:horbach_keele` follows Horbach & Keele (AES 32nd Int. Conf., 2007, Part 1): a symmetric driver pair at
`+/- x_i` radiates `C_i(f) = cos(2*pi*f*x_i*sin(theta0)/c)` off-axis. Forcing the off-axis response
`w*C_i + (1-w)*C_{i+1}` to the prescribed attenuation `a = 10^(hk_atten_db/20)` at `theta0` gives the
zero-phase low-pass `w(f) = (a - C_{i+1}) / (C_i - C_{i+1})`. `fc_hz` is the critical frequency
`f_c = c*arccos(a) / (2*pi*x_i*sin(theta0))` of the outer pair (`w = 1`) and `R = hk_ratio = x_i/x_{i+1}`
the spacing ratio, so the transition spans `[f_c, R*f_c]` and the on-axis sum `H_LP + H_HP == 1`.
Model limits: far-field monopole pairs in the vertical plane, at most two pairs active per frequency,
no driver directivity or baffle diffraction; the transition is defined only for
`(R + 1)*arccos(a) < 2*pi` (enforced; monotonicity in `[0, 1]` is checked numerically in tests, not proven).
Part 2 recommends `R` in 2..2.5 and pair spacing 0.4-0.6 wavelength at `f_c` (up to 4:1 at the expense of
polar uniformity).

With `bilinear_fs_hz`, each corner of a `:minimum` prototype is evaluated as its bilinear-transform digital
filter (prewarped at that corner): causal, discrete minimum phase, and a low/high-pass pair keeps its analog
sum. Magnitude departs from the analog prototype towards Nyquist.
"""
function eval_crossover_response(
    xo::CrossoverSpec,
    freqs_hz::AbstractVector{Float64};
    bilinear_fs_hz::Union{Nothing, Float64}=nothing,
)::Vector{ComplexF64}
    pass(is_hp, fc) = _eval_single_pass(xo, is_hp, fc, bilinear_fs_hz === nothing ? freqs_hz : _prewarp(freqs_hz, fc, bilinear_fs_hz))
    xo.pass_type == :low_pass && return pass(false, xo.fc_hz)
    xo.pass_type == :high_pass && return pass(true, xo.fc_hz)
    return pass(true, xo.fc_hz) .* pass(false, xo.fc_high_hz::Float64) # :band_pass
end

# Analog frequencies at which the prototype equals its bilinear-transform digital filter with the corner kept at fc < fs/2.
# The ratio cap keeps the prototype finite at Nyquist.
_prewarp(freqs_hz, fc::Float64, fs_hz::Float64) =
    Float64[fc * min(tan(π * min(f / fs_hz, 0.5)) / tan(π * fc / fs_hz), 1e6) for f in freqs_hz] # π * 0.5 < π/2: tan stays positive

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
