# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module FarrowAndSplines

using Clarabel
using JuMP
using LinearAlgebra

export ModifiedFarrowResult,
    FarrowImagingAudit,
    design_modified_farrow,
    design_transposed_farrow,
    eval_modified_farrow_taps,
    verify_farrow_imaging,
    bspline_prefilter,
    bspline_eval,
    omoms3_prefilter,
    omoms3_eval

"""
    ModifiedFarrowResult

Vesma & Saramaki (2007) Modified or Transposed Farrow ASRC subfilter bank `C_p(z)` (`p = 0..P`).
Even `p` subfilters are strictly Type-II even-symmetric; odd `p` subfilters are strictly Type-IV
odd-antisymmetric around midpoint `(N - 1)/2` using centered delay `mu_tilde = mu - 0.5 in [-0.5, 0.5]`.
"""
struct ModifiedFarrowResult
    subfilters::Vector{Vector{Float64}} # C_0..C_P, each length N (even)
    n_taps::Int
    degree_P::Int
    alpha::Float64                      # passband edge / (fs/2)
    is_transposed::Bool
    passband_ripple_db::Float64
    worst_case_imaging_db::Float64
    max_phase_err_rad::Float64
    n_phases_audited::Int
end

struct FarrowImagingAudit
    n_phases::Int
    passband_ripple_db::Float64
    worst_case_imaging_db::Float64
    max_phase_err_rad::Float64
    max_group_delay_err_samples::Float64
end

# 16-point Gauss-Legendre nodes & weights on [-0.5, 0.5] (exact for degree <= 31 polynomials)
function _gauss_legendre_half(n_pts::Int=16)::Tuple{Vector{Float64}, Vector{Float64}}
    # Golub & Welsch (1969) symmetric tridiagonal eigendecomposition for Legendre on [-1, 1]
    beta = Float64[i / sqrt(4.0 * i * i - 1.0) for i in 1:(n_pts - 1)]
    J = SymTridiagonal(zeros(Float64, n_pts), beta)
    F = eigen(J)
    nodes = 0.5 .* F.values
    weights = F.vectors[1, :] .^ 2 # integral on [-0.5, 0.5] has length 1 -> weight_[-1,1] / 2 = v[1]^2
    return nodes, weights
end

# Exact real basis function Phi_{p, k}(Omega) for even-N Vesma-Saramaki Modified Farrow:
#   H_a(Omega) = sum_{p=0}^P sum_{k=1}^K c_{p,k} * Phi_{p,k}(Omega)
# Even p: Type-II (+c at K-k, +c at K-1+k) -> 2*cos(Omega * d_k) * int_{-0.5}^{0.5} mu^p cos(Omega*mu) dmu
# Odd  p: Type-IV (-c at K-k, +c at K-1+k) -> 2*sin(Omega * d_k) * int_{-0.5}^{0.5} mu^p sin(Omega*mu) dmu
function _farrow_basis_val(
    p::Int,
    k::Int,
    Omega::Float64,
    gl_nodes::Vector{Float64},
    gl_weights::Vector{Float64},
)::Float64
    d_k = Float64(k) - 0.5
    acc = 0.0
    if iseven(p)
        @inbounds for j in eachindex(gl_nodes)
            u = gl_nodes[j]
            acc += gl_weights[j] * (u^p) * cos(Omega * u)
        end
        return 2.0 * cos(Omega * d_k) * acc
    else
        @inbounds for j in eachindex(gl_nodes)
            u = gl_nodes[j]
            acc += gl_weights[j] * (u^p) * sin(Omega * u)
        end
        return 2.0 * sin(Omega * d_k) * acc
    end
end

"""
    eval_modified_farrow_taps(subfilters, mu_tilde) -> Vector{Float64}

Evaluate impulse response `h[n](mu_tilde) = sum_{p=0}^P C_p[n] * mu_tilde^p` via Horner's rule
for centered fractional delay `mu_tilde = mu - 0.5 in [-0.5, 0.5]`.
"""
function eval_modified_farrow_taps(
    subfilters::AbstractVector{<:AbstractVector{Float64}},
    mu_tilde::Float64,
)::Vector{Float64}
    P = length(subfilters) - 1
    N = length(subfilters[1])
    h = copy(subfilters[P + 1])
    for p in (P - 1):-1:0
        cp = subfilters[p + 1]
        @inbounds for i in 1:N
            h[i] = fma(h[i], mu_tilde, cp[i])
        end
    end
    return h
end

"""
    verify_farrow_imaging(subfilters, alpha; n_phases=128, n_images=4, n_freq=64) -> FarrowImagingAudit

Independently audit a Modified/Transposed Farrow filter across `n_phases` (`64..256`) fractional
delays `mu_tilde in [-0.5, 0.5]`, certifying worst-case passband magnitude ripple, phase error,
group-delay flatness, and continuous-time spectral image rejection across replicas `r = 1..n_images`.
"""
function verify_farrow_imaging(
    subfilters::AbstractVector{<:AbstractVector{Float64}},
    alpha::Float64;
    n_phases::Int=128,
    n_images::Int=4,
    n_freq::Int=64,
)::FarrowImagingAudit
    N = length(subfilters[1])
    P = length(subfilters) - 1
    K = N >> 1
    mid = 0.5 * Float64(N - 1)
    wp = alpha * π

    # 1. Sweep n_phases fractional delays mu_tilde in [-0.5, 0.5] for discrete passband accuracy
    max_mag_dev = 0.0
    max_ph_err = 0.0
    max_gd_err = 0.0
    mus = range(-0.5, 0.5; length=n_phases)
    ws = range(0.0, wp; length=n_freq)

    for mu in mus
        h = eval_modified_farrow_taps(subfilters, Float64(mu))
        d_target = mid + Float64(mu)
        for w in ws
            re_h = 0.0; im_h = 0.0
            re_dh = 0.0; im_dh = 0.0
            @inbounds for n in 0:(N - 1)
                s, c = sincos(w * n)
                hn = h[n + 1]
                re_h += hn * c
                im_h -= hn * s
                re_dh += (n * hn) * c
                im_dh -= (n * hn) * s
            end
            H = ComplexF64(re_h, im_h)
            mag = abs(H)
            md = abs(mag - 1.0)
            md > max_mag_dev && (max_mag_dev = md)
            H_ideal = cis(-w * d_target)
            ph_err = abs(angle(H * conj(H_ideal)))
            ph_err > max_ph_err && (max_ph_err = ph_err)
            m2 = abs2(H)
            if m2 > 1e-12
                gd = real(ComplexF64(re_dh, im_dh) * conj(H)) / m2
                gde = abs(gd - d_target)
                gde > max_gd_err && (max_gd_err = gde)
            end
        end
    end

    # 2. Continuous-time worst-case image rejection across replicas [2*pi*r - wp, 2*pi*r + wp]
    gl_nodes, gl_weights = _gauss_legendre_half(20)
    worst_img = 0.0
    for r in 1:n_images
        for Om in range(2π * r - wp, 2π * r + wp; length=n_freq)
            Ha = 0.0
            for p in 0:P
                cp = subfilters[p + 1]
                for k in 1:K
                    # Even p: hp[K-k+1] = +c_{p,k}, hp[K+k] = +c_{p,k}
                    # Odd  p: hp[K-k+1] = -c_{p,k}, hp[K+k] = +c_{p,k} (delay = (N-1)/2 + mu_tilde)
                    c_pk = cp[K + k]
                    Ha += c_pk * _farrow_basis_val(p, k, Float64(Om), gl_nodes, gl_weights)
                end
            end
            a = abs(Ha)
            a > worst_img && (worst_img = a)
        end
    end

    pb_rip_db = 20.0 * log10((1.0 + max_mag_dev) / max(1.0 - max_mag_dev, 1e-12))
    img_db = 20.0 * log10(max(worst_img, 1e-16))
    return FarrowImagingAudit(n_phases, pb_rip_db, img_db, max_ph_err, max_gd_err)
end

function _synthesize_farrow_core(
    n_taps::Int,
    degree_P::Int,
    alpha::Float64;
    is_transposed::Bool=false,
    n_images::Int=4,
    pb_weight::Float64=1.0,
    sb_weight::Float64=1.0,
    n_pb_grid::Int=48,
    n_sb_grid::Int=40,
    n_phases_audit::Int=128,
)::ModifiedFarrowResult
    iseven(n_taps) && n_taps >= 4 || throw(ArgumentError("Modified Farrow requires even n_taps >= 4"))
    degree_P >= 1 || throw(ArgumentError("Polynomial degree P must be >= 1"))
    0.02 <= alpha <= 0.92 || throw(ArgumentError("Normalized passband edge alpha must lie in [0.02, 0.92]"))

    K = n_taps >> 1
    wp = alpha * π
    gl_nodes, gl_weights = _gauss_legendre_half(20)

    # Pure LP over JuMP + Clarabel minimizing max weighted continuous-time error |H_a(Omega) - D_a(Omega)|
    model = Model(Clarabel.Optimizer)
    set_silent(model)
    set_attribute(model, "tol_gap_abs", 1e-12)
    set_attribute(model, "tol_gap_rel", 1e-12)
    set_attribute(model, "tol_feas", 1e-12)

    # The basis is nearly singular: unbounded, the solver stalls at arbitrary banks that can overflow Q5.23 (+-16).
    # Where the bound is active (extreme n_taps, P or alpha) it costs minimax error, e.g. 0.6 dB at N = 4, P = 7
    @variable(model, -8.0 <= c[0:degree_P, 1:K] <= 8.0)
    @variable(model, delta >= 0.0)
    @objective(model, Min, delta)

    # Passband constraints: |H_a(Omega) - 1| <= delta / pb_weight
    for Om in range(0.0, wp; length=n_pb_grid)
        expr = sum(
            _farrow_basis_val(p, k, Float64(Om), gl_nodes, gl_weights) * c[p, k]
            for p in 0:degree_P, k in 1:K
        )
        @constraint(model, pb_weight * (expr - 1.0) <= delta)
        @constraint(model, pb_weight * (1.0 - expr) <= delta)
    end

    # Image stopbands: |H_a(2*pi*r +- w)| <= delta / sb_weight for r = 1..n_images
    for r in 1:n_images
        for Om in range(2π * r - wp, 2π * r + wp; length=n_sb_grid)
            expr = sum(
                _farrow_basis_val(p, k, Float64(Om), gl_nodes, gl_weights) * c[p, k]
                for p in 0:degree_P, k in 1:K
            )
            @constraint(model, sb_weight * expr <= delta)
            @constraint(model, -sb_weight * expr <= delta)
        end
    end

    optimize!(model)
    st = termination_status(model)
    st in (MOI.OPTIMAL, MOI.ALMOST_OPTIMAL) ||
        throw(ErrorException("Modified Farrow Clarabel LP failed with status $st"))

    # Reconstruct full even-length subfilters enforcing exact Type-II (even p) / Type-IV (odd p) symmetry
    # so that h[n](mu_tilde) = sum_p C_p[n] * mu_tilde^p yields fractional delay (N-1)/2 + mu_tilde.
    subfilters = Vector{Vector{Float64}}(undef, degree_P + 1)
    for p in 0:degree_P
        hp = zeros(Float64, n_taps)
        sgn_left = iseven(p) ? 1.0 : -1.0
        for k in 1:K
            v = value(c[p, k])
            hp[K - k + 1] = sgn_left * v
            hp[K + k] = v
        end
        subfilters[p + 1] = hp
    end

    audit = verify_farrow_imaging(subfilters, alpha; n_phases=n_phases_audit, n_images=n_images)
    return ModifiedFarrowResult(
        subfilters,
        n_taps,
        degree_P,
        alpha,
        is_transposed,
        audit.passband_ripple_db,
        audit.worst_case_imaging_db,
        audit.max_phase_err_rad,
        audit.n_phases,
    )
end

"""
    design_modified_farrow(n_taps, degree_P, alpha; kwargs...) -> ModifiedFarrowResult

Vesma & Saramaki (2007) minimax Modified Farrow interpolator (`f_out >= f_in`) via `JuMP + Clarabel`.
Enforces exact Type-II (even `p`) and Type-IV (odd `p`) midpoint symmetry around `(n_taps - 1)/2`
and certifies worst-case imaging across `n_phases_audit` (`64..256`) fractional phases `mu_tilde`.
"""
design_modified_farrow(n_taps::Int, degree_P::Int, alpha::Float64; kwargs...) =
    _synthesize_farrow_core(n_taps, degree_P, alpha; is_transposed=false, kwargs...)

"""
    design_transposed_farrow(n_taps, degree_P, alpha; kwargs...) -> ModifiedFarrowResult

Babić, Vesma, Saramäki & Renfors (2002) minimax Transposed Farrow ASRC subfilter synthesis (`f_out < f_in`)
via `JuMP + Clarabel`. Optimizes the Type-II/Type-IV polynomial subfilters `C_p(z)` for the caller-specified
decimated-domain normalized passband edge `alpha` and marks `is_transposed = true` (`FARROW_TRANSPOSED`).
"""
design_transposed_farrow(n_taps::Int, degree_P::Int, alpha::Float64; kwargs...) =
    _synthesize_farrow_core(n_taps, degree_P, alpha; is_transposed=true, kwargs...)

# ---------------------------------------------------------------------------
# Unser (1999) Causal/Anti-Causal IIR Prefiltered B-Splines (n=3, 5) & O-MOMS
# ---------------------------------------------------------------------------

function _causal_anticausal_pole!(c::Vector{Float64}, z_pole::Float64)
    M = length(c)
    if M == 1
        c[1] *= -z_pole / ((1.0 - z_pole) * (1.0 - z_pole))
        return c
    end
    # Exact underflow-safe mirror-symmetric periodic boundary initialization (Unser 1999; Getreuer 2011)
    z_m1 = z_pole^(M - 1)
    z_2m2 = z_m1 * z_m1
    if abs(z_m1) < 1e-16
        k_max = min(M - 1, ceil(Int, -40.0 / log(abs(z_pole))))
        c0 = c[1]
        zk = 1.0
        @inbounds for k in 1:k_max
            zk *= z_pole
            c0 += zk * c[k + 1]
        end
        c[1] = c0
    else
        c0 = c[1] + z_m1 * c[M]
        @inbounds for k in 1:(M - 2)
            c0 += (z_pole^k + z_pole^(2 * M - 2 - k)) * c[k + 1]
        end
        c[1] = c0 / (1.0 - z_2m2)
    end
    # Causal forward pass: c+[k] = x[k] + z_i * c+[k-1]
    @inbounds for k in 2:M
        c[k] = c[k] + z_pole * c[k - 1]
    end
    # Anti-causal mirror-symmetric boundary & backward pass
    c[M] = (z_pole / (z_pole * z_pole - 1.0)) * (c[M] + z_pole * c[M - 1])
    @inbounds for k in (M - 1):-1:1
        c[k] = z_pole * (c[k + 1] - c[k])
    end
    return c
end

"""
    bspline_prefilter(x; degree=3) -> Vector{Float64}

Exact Unser (1999) / Getreuer (2011) causal + anti-causal all-pole IIR prefilter `(b^n)^{-1}(z)` for cubic
(`degree=3`) or quintic (`degree=5`) B-spline knot interpolation with exact mirror-symmetric boundaries.
"""
function bspline_prefilter(x::AbstractVector{<:Real}; degree::Int=3)::Vector{Float64}
    c = Float64.(x)
    if degree == 3
        z1 = -2.0 + sqrt(3.0)
        c .*= 6.0
        _causal_anticausal_pole!(c, z1)
    elseif degree == 5
        z1 = -0.4305753470999738
        z2 = -0.04309628820326465
        c .*= 120.0
        _causal_anticausal_pole!(c, z1)
        _causal_anticausal_pole!(c, z2)
    else
        throw(ArgumentError("bspline_prefilter supports degree 3 or 5 (got $degree)"))
    end
    return c
end

@inline function _mirror_idx(k::Int, M::Int)::Int
    M == 1 && return 1
    p = 2 * (M - 1)
    r = mod(k, p)
    return (r <= M - 1 ? r : p - r) + 1
end

"""
    bspline_eval(coeffs, t; degree=3) -> Float64

Evaluate prefiltered B-spline `s(t) = sum_k c[k] beta^n(t - k)` at continuous 0-based coordinate `t`.
"""
function bspline_eval(coeffs::AbstractVector{Float64}, t::Float64; degree::Int=3)::Float64
    M = length(coeffs)
    if degree == 3
        k0 = floor(Int, t)
        u = t - Float64(k0)
        om = 1.0 - u
        w0 = (om * om * om) / 6.0
        w1 = (4.0 - 6.0 * u * u + 3.0 * u * u * u) / 6.0
        w2 = (1.0 + 3.0 * u + 3.0 * u * u - 3.0 * u * u * u) / 6.0
        w3 = (u * u * u) / 6.0
        return w0 * coeffs[_mirror_idx(k0 - 1, M)] +
               w1 * coeffs[_mirror_idx(k0, M)] +
               w2 * coeffs[_mirror_idx(k0 + 1, M)] +
               w3 * coeffs[_mirror_idx(k0 + 2, M)]
    elseif degree == 5
        k0 = floor(Int, t)
        u = t - Float64(k0)
        om = 1.0 - u
        u2 = u * u; u3 = u2 * u; u4 = u2 * u2; u5 = u4 * u
        w0 = (om^5) / 120.0
        w1 = (26.0 - 50.0 * u + 20.0 * u2 + 20.0 * u3 - 20.0 * u4 + 5.0 * u5) / 120.0
        w2 = (66.0 - 60.0 * u2 + 30.0 * u4 - 10.0 * u5) / 120.0
        w3 = (26.0 + 50.0 * u + 20.0 * u2 - 20.0 * u3 - 20.0 * u4 + 10.0 * u5) / 120.0
        w4 = (1.0 + 5.0 * u + 10.0 * u2 + 10.0 * u3 + 5.0 * u4 - 5.0 * u5) / 120.0
        w5 = u5 / 120.0
        return w0 * coeffs[_mirror_idx(k0 - 2, M)] +
               w1 * coeffs[_mirror_idx(k0 - 1, M)] +
               w2 * coeffs[_mirror_idx(k0, M)] +
               w3 * coeffs[_mirror_idx(k0 + 1, M)] +
               w4 * coeffs[_mirror_idx(k0 + 2, M)] +
               w5 * coeffs[_mirror_idx(k0 + 3, M)]
    else
        throw(ArgumentError("bspline_eval supports degree 3 or 5"))
    end
end

"""
    omoms3_prefilter(x) -> Vector{Float64}

Exact Blu, Thévenaz & Unser (2001, IEEE TIP) / Getreuer (2011) cubic O-MOMS causal + anti-causal IIR
prefilter with pole `z1 = (-13 + sqrt(105)) / 8` and gain `21/4`.
"""
function omoms3_prefilter(x::AbstractVector{<:Real})::Vector{Float64}
    c = Float64.(x) .* (21.0 / 4.0)
    z1 = (-13.0 + sqrt(105.0)) / 8.0
    _causal_anticausal_pole!(c, z1)
    return c
end

@inline function _omoms3_kernel(x::Float64)::Float64
    ax = abs(x)
    if ax < 1.0
        return (0.5 * ax^3 - ax^2 + 1.0 / 14.0 * ax + 13.0 / 21.0)
    elseif ax < 2.0
        return (-ax^3 / 6.0 + ax^2 - 85.0 / 42.0 * ax + 29.0 / 21.0)
    else
        return 0.0
    end
end

"""
    omoms3_eval(coeffs, t) -> Float64

Evaluate prefiltered cubic O-MOMS interpolant at continuous 0-based coordinate `t`.
"""
function omoms3_eval(coeffs::AbstractVector{Float64}, t::Float64)::Float64
    M = length(coeffs)
    k0 = floor(Int, t)
    acc = 0.0
    for dk in -1:2
        k = k0 + dk
        acc += coeffs[_mirror_idx(k, M)] * _omoms3_kernel(t - Float64(k))
    end
    return acc
end

end # module FarrowAndSplines
