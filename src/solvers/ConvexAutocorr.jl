# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module ConvexAutocorr

using Clarabel
using JuMP
using LinearAlgebra
using ..SpectralFFTL
using ..PhaseEngine:
    MinimumPhaseFactorResult,
    factor_minimum_phase_orchard_willson,
    certify_schur_cohn

export ConvexAutocorrResult,
    design_convex_autocorr_lp,
    design_convex_autocorr_socp,
    design_convex_autocorr_kyp_sdp,
    design_convex_minphase_fir,
    design_convex_autocorr_magnitude

"""
    ConvexAutocorrResult{T<:AbstractFloat}

Result of Fejer-Riesz convex autocorrelation synthesis (`R(w) = r[0] + 2 sum_{t=1}^{n-1} r[t] cos(w t)`).
"""
struct ConvexAutocorrResult{T<:AbstractFloat}
    r_lags::Vector{T}            # r[1] = r[0], r[t+1] = r[t] for t = 1..n-1
    p_full::Vector{Float64}      # symmetric odd-length 2n-1 power polynomial
    formulation::Symbol          # :lp | :socp | :kyp_sdp
    objective_value::Float64
    min_spectrum_grid::Float64
    intersample_eps::Float64
    status::String
end

function _build_symmetric_p(r_lags::AbstractVector{<:Real})::Vector{Float64}
    n = length(r_lags)
    p = Vector{Float64}(undef, 2n - 1)
    p[n] = Float64(r_lags[1])
    @inbounds for k in 1:(n - 1)
        v = Float64(r_lags[k + 1])
        p[n + k] = v
        p[n - k] = v
    end
    return p
end

# Smallest value of the power spectrum on [0, pi]: grid, then golden-section search in every valley of it. The grid alone
# misses the tip of a narrow valley, and the spectrum would stay slightly negative there.
function _eval_min_power_spectrum(r_lags::AbstractVector{<:Real}, n_dense::Int)::Float64
    r = Float64.(r_lags)
    R(w) = r[1] + 2.0 * sum(r[t + 1] * cos(t * w) for t in 1:(length(r) - 1); init=0.0)
    s = [R(π * k / n_dense) for k in 0:n_dense]
    min_val = minimum(s)
    g = (sqrt(5.0) - 1.0) / 2.0
    for k in 2:n_dense
        s[k] <= s[k - 1] && s[k] <= s[k + 1] || continue
        a, b = π * (k - 2) / n_dense, π * k / n_dense
        for _ in 1:30
            x, y = b - g * (b - a), a + g * (b - a)
            R(x) < R(y) ? (b = y) : (a = x)
        end
        min_val = min(min_val, R(0.5 * (a + b)))
    end
    return min_val
end

# Without the exact band edges, where the ripple peaks, the solution exceeds the limits between the last grid point and the edge
_uniform_grid_with_edges(::Type{T}, K::Int, wp::Float64, ws::Float64) where {T<:AbstractFloat} =
    sort!(unique!(vcat(T[T(π) * T(k) / T(K) for k in 0:K], T(wp), T(ws))))

function _make_clarabel_model(::Type{T}) where {T<:AbstractFloat}
    if T === Float64
        m = Model(Clarabel.Optimizer)
        set_silent(m)
        set_attribute(m, "tol_gap_abs", 1e-10)
        set_attribute(m, "tol_gap_rel", 1e-10)
        set_attribute(m, "tol_feas", 1e-10)
        return m
    else
        m = GenericModel{T}(Clarabel.Optimizer{T})
        set_silent(m)
        set_attribute(m, "tol_gap_abs", T(1e-12))
        set_attribute(m, "tol_gap_rel", T(1e-12))
        set_attribute(m, "tol_feas", T(1e-12))
        set_attribute(m, "max_iter", 60)
        return m
    end
end

"""
    design_convex_autocorr_lp(n_taps, wp, ws; passband_ripple_db=0.2, n_grid=0,
                              intersample_eps=1e-9, precision=Float64) -> ConvexAutocorrResult

Fejer-Riesz convex autocorrelation LP (Wu, Boyd & Vandenberghe 1999) over `JuMP + Clarabel`
supporting both `Float64` and `BigFloat`, with a strict intersample non-negativity margin
`R(w_k) >= intersample_eps > 0`. The grid is uniform with `max(16 * n_taps, 160)` intervals or, with
`adaptive_grid` (default above 512 taps), clustered at the band edges: `K = max(4 * n_taps, 512)` points per
`pi` of passband and stopband width, `K / 16` in the transition. `n_grid > 0` replaces the 16n rule or `K`.
"""
function _adaptive_band_grid(w_lo::T, w_hi::T, n_pts::Int; concentrate_edge::Symbol=:hi)::Vector{T} where {T<:AbstractFloat}
    n = max(n_pts, 4)
    # Cosine-clustered density near transition edge concentrates constraints where minimax ripples peak.
    out = Vector{T}(undef, n)
    @inbounds for k in 0:(n - 1)
        u = T(k) / T(n - 1)
        s = if concentrate_edge == :hi
            sin(T(0.5) * T(π) * u)
        elseif concentrate_edge == :lo
            one(T) - cos(T(0.5) * T(π) * u)
        else
            T(0.5) * (one(T) - cos(T(π) * u))
        end
        out[k + 1] = w_lo + (w_hi - w_lo) * s
    end
    return out
end

function design_convex_autocorr_lp(
    n_taps::Int,
    wp::Float64,
    ws::Float64;
    passband_ripple_db::Float64=0.2,
    n_grid::Int=0,
    intersample_eps::Float64=1e-9,
    precision::Type{T}=Float64,
    adaptive_grid::Bool=(n_taps > 512),
)::ConvexAutocorrResult{T} where {T<:AbstractFloat}
    n_taps >= 3 || throw(ArgumentError("n_taps must be >= 3"))
    0.0 < wp < ws < π || throw(ArgumentError("Require 0 < wp < ws < pi"))
    intersample_eps > 0.0 || throw(ArgumentError("intersample_eps must be strictly positive"))

    omegas = if adaptive_grid
        K_base = n_grid > 0 ? n_grid : max(4 * n_taps, 512)
        n_pb = max(16, round(Int, K_base * (wp / π)))
        n_sb = max(16, round(Int, K_base * ((π - ws) / π)))
        n_tr = max(8, K_base ÷ 16)
        sort!(unique!(vcat(
            _adaptive_band_grid(zero(T), T(wp), n_pb; concentrate_edge=:hi),
            _adaptive_band_grid(T(wp), T(ws), n_tr; concentrate_edge=:both),
            _adaptive_band_grid(T(ws), T(π), n_sb; concentrate_edge=:lo),
        )))
    else
        K = n_grid > 0 ? n_grid : max(16 * n_taps, 160)
        _uniform_grid_with_edges(T, K, wp, ws)
    end
    K = length(omegas) - 1

    u_pb = T(10.0^(passband_ripple_db / 10.0))
    l_pb = inv(u_pb)
    eps_t = T(intersample_eps)

    model = _make_clarabel_model(T)
    @variable(model, r[1:n_taps])
    @variable(model, t_stop >= eps_t)

    @objective(model, Min, t_stop)

    for w in omegas
        expr = r[1] + sum(T(2) * cos(T(lag) * w) * r[lag + 1] for lag in 1:(n_taps - 1))
        @constraint(model, expr >= eps_t)
        if w <= T(wp)
            @constraint(model, expr >= l_pb)
            @constraint(model, expr <= u_pb)
        elseif w >= T(ws)
            @constraint(model, expr <= t_stop)
        end
    end

    optimize!(model)
    st = string(termination_status(model))
    st in ("OPTIMAL", "ALMOST_OPTIMAL") ||
        throw(ErrorException("ConvexAutocorr LP failed with status $st"))

    r_val = T[value(r[i]) for i in 1:n_taps]
    min_spec = _eval_min_power_spectrum(r_val, max(4 * K, 1024))
    if min_spec < intersample_eps
        r_val[1] += T(intersample_eps - min_spec)
        min_spec = _eval_min_power_spectrum(r_val, max(4 * K, 1024))
    end
    p_full = _build_symmetric_p(r_val)
    return ConvexAutocorrResult{T}(
        r_val,
        p_full,
        :lp,
        Float64(objective_value(model)),
        min_spec,
        intersample_eps,
        st,
    )
end

"""
    design_convex_autocorr_socp(n_taps, omegas, target_mag, weights;
                                intersample_eps=1e-9, precision=Float64) -> ConvexAutocorrResult

Convex autocorrelation SOCP minimizing weighted L2 magnitude-squared error with strict
Fejer-Riesz non-negativity margin `R(w_k) >= intersample_eps > 0` over `JuMP + Clarabel`.
"""
function design_convex_autocorr_socp(
    n_taps::Int,
    omegas::AbstractVector{<:Real},
    target_mag::AbstractVector{<:Real},
    weights::AbstractVector{<:Real};
    intersample_eps::Float64=1e-9,
    precision::Type{T}=Float64,
)::ConvexAutocorrResult{T} where {T<:AbstractFloat}
    n_taps >= 3 || throw(ArgumentError("n_taps must be >= 3"))
    K = length(omegas)
    (length(target_mag) == K && length(weights) == K && K >= n_taps) ||
        throw(ArgumentError("Grid lengths must match and K >= n_taps"))
    intersample_eps > 0.0 || throw(ArgumentError("intersample_eps must be strictly positive"))

    eps_t = T(intersample_eps)
    model = _make_clarabel_model(T)
    @variable(model, r[1:n_taps])
    @variable(model, s_epi >= zero(T))
    @variable(model, resid[1:K])

    @objective(model, Min, s_epi)
    @constraint(model, vcat(s_epi, resid) in SecondOrderCone())

    for k in 1:K
        w = T(omegas[k])
        sw = sqrt(T(max(weights[k], 1e-12)))
        target_p = T(target_mag[k])^2
        expr = r[1] + sum(T(2) * cos(T(lag) * w) * r[lag + 1] for lag in 1:(n_taps - 1))
        @constraint(model, expr >= eps_t)
        @constraint(model, resid[k] == sw * (expr - target_p))
    end

    optimize!(model)
    st = string(termination_status(model))
    st in ("OPTIMAL", "ALMOST_OPTIMAL") ||
        throw(ErrorException("ConvexAutocorr SOCP failed with status $st"))

    r_val = T[value(r[i]) for i in 1:n_taps]
    min_spec = _eval_min_power_spectrum(r_val, max(16 * n_taps, 1024))
    if min_spec < intersample_eps
        r_val[1] += T(intersample_eps - min_spec)
        min_spec = _eval_min_power_spectrum(r_val, max(16 * n_taps, 1024))
    end
    p_full = _build_symmetric_p(r_val)
    return ConvexAutocorrResult{T}(
        r_val,
        p_full,
        :socp,
        Float64(objective_value(model)),
        min_spec,
        intersample_eps,
        st,
    )
end

"""
    design_convex_autocorr_kyp_sdp(n_taps, wp, ws; passband_ripple_db=0.25, n_grid=0,
                                   intersample_eps=1e-7, precision=Float64) -> ConvexAutocorrResult

KYP-SDP Fejer-Riesz formulation (Dumitrescu 2017) in the autocorrelation variables of Wu, Boyd &
Vandenberghe (1999), over `JuMP + Clarabel`. The exact LMI implies `R(w) - intersample_eps >= 0`
for all `w in [0, pi]` via the Positive-Real half-spectrum
`F(z) = (r[0] - eps)/2 + sum_{t=1}^{n-1} r[t] z^{-t}` with **`D = (r[0] - eps) / 2`**
(so `D + D' = r[0] - eps`, never doubling DC!). Passband and stopband magnitude bounds remain
discretized on a dense grid (`K = max(n_grid, 10 * n_taps, 120)`).
"""
function design_convex_autocorr_kyp_sdp(
    n_taps::Int,
    wp::Float64,
    ws::Float64;
    passband_ripple_db::Float64=0.25,
    n_grid::Int=0,
    intersample_eps::Float64=1e-7,
    precision::Type{T}=Float64,
)::ConvexAutocorrResult{T} where {T<:AbstractFloat}
    n_taps >= 3 || throw(ArgumentError("n_taps must be >= 3"))
    0.0 < wp < ws < π || throw(ArgumentError("Require 0 < wp < ws < pi"))
    intersample_eps >= 0.0 || throw(ArgumentError("intersample_eps must be >= 0"))

    m_dim = n_taps - 1
    K = max(n_grid, 10 * n_taps, 120)
    omegas = _uniform_grid_with_edges(T, K, wp, ws)

    u_pb = T(10.0^(passband_ripple_db / 10.0))
    l_pb = inv(u_pb)
    eps_t = T(intersample_eps)

    model = _make_clarabel_model(T)
    @variable(model, r[1:n_taps])
    @variable(model, P[1:m_dim, 1:m_dim], Symmetric)
    @variable(model, t_stop >= max(eps_t, T(1e-12)))

    @objective(model, Min, t_stop)

    # Canonical shift realization (A, B, C, D) of F(z) = (r[0] - eps)/2 + sum_{t=1}^{m_dim} r[t] z^{-t}:
    # A_{i+1, i} = 1 (nilpotent lower shift), B = e_1, C = [r[2], ..., r[n_taps]], D = (r[1] - eps) / 2.
    # Then:
    #   (A' P A)_{i, j} = P_{i+1, j+1} for i,j <= m_dim-1, else 0
    #   (A' P B)_i      = P_{i+1, 1}   for i <= m_dim-1, else 0
    #   B' P B          = P_{1, 1}
    #   D + D'          = r[1] - eps   (exact D = (r[0] - eps)/2)
    M_kyp = Matrix{GenericAffExpr{T, GenericVariableRef{T}}}(undef, n_taps, n_taps)
    for j in 1:m_dim, i in 1:m_dim
        apa = (i < m_dim && j < m_dim) ? P[i + 1, j + 1] : zero(T)
        M_kyp[i, j] = P[i, j] - apa
    end
    for i in 1:m_dim
        apb = i < m_dim ? P[i + 1, 1] : zero(T)
        entry = r[i + 1] - apb
        M_kyp[i, n_taps] = entry
        M_kyp[n_taps, i] = entry
    end
    # Exact D + D' = 2 * D = r[1] - eps_t (D = (r[0] - eps)/2)
    M_kyp[n_taps, n_taps] = (r[1] - eps_t) - P[1, 1]
    @constraint(model, Symmetric(M_kyp) in PSDCone())

    # Band magnitude-squared specifications
    for w in omegas
        expr = r[1] + sum(T(2) * cos(T(lag) * w) * r[lag + 1] for lag in 1:m_dim)
        if w <= T(wp)
            @constraint(model, expr >= l_pb)
            @constraint(model, expr <= u_pb)
        elseif w >= T(ws)
            @constraint(model, expr <= t_stop)
        end
    end

    optimize!(model)
    st = string(termination_status(model))
    st in ("OPTIMAL", "ALMOST_OPTIMAL") ||
        throw(ErrorException("ConvexAutocorr KYP-SDP failed with status $st"))

    r_val = T[value(r[i]) for i in 1:n_taps]
    min_spec = _eval_min_power_spectrum(r_val, max(4 * K, 1024))
    if min_spec < intersample_eps
        r_val[1] += T(intersample_eps - min_spec)
        min_spec = _eval_min_power_spectrum(r_val, max(4 * K, 1024))
    end
    p_full = _build_symmetric_p(r_val)
    return ConvexAutocorrResult{T}(
        r_val,
        p_full,
        :kyp_sdp,
        Float64(objective_value(model)),
        min_spec,
        intersample_eps,
        st,
    )
end

"""
    design_convex_autocorr_magnitude(omegas, target_pow, weights, upper_pow, n_taps; scale_pow=target_pow,
                                     trust=nothing, intersample_eps=1e-12, time_limit_s=30.0)

Fejer-Riesz convex QP for an arbitrary power target (EQ curves), `omegas` in rad/sample on `[0, pi]`: minimize
`sum_k w_k ((R(w_k) - T_k) / S_k)^2` over points with `w_k > 0` (`S = T` is the relative power error; a
Gauss-Newton step on `ln(R / P)` at `R0` uses `T = R0 (1 - ln(R0 / P))`, `S = R0`), optionally inside the trust
region `|R - S| <= trust * S` there; cap `R(w_k) <= upper_pow_k` where `w_k == 0` and keep
`R(w_k) >= intersample_eps` everywhere. Returns a `ConvexAutocorrResult{Float64}`.
Throws unless Clarabel reaches an optimal point within `time_limit_s`.
"""
function design_convex_autocorr_magnitude(
    omegas::AbstractVector{Float64},
    target_pow::AbstractVector{Float64},
    weights::AbstractVector{Float64},
    upper_pow::AbstractVector{Float64},
    n_taps::Int;
    scale_pow::AbstractVector{Float64}=target_pow,
    trust::Union{Nothing, Float64}=nothing,
    intersample_eps::Float64=1e-12,
    time_limit_s::Float64=30.0,
)::ConvexAutocorrResult{Float64}
    n_taps >= 3 || throw(ArgumentError("n_taps must be >= 3"))
    K = length(omegas)
    K == length(target_pow) == length(weights) == length(upper_pow) == length(scale_pow) ||
        throw(ArgumentError("Grid vectors must have equal length"))
    fit = findall(>(0.0), weights)
    isempty(fit) && throw(ArgumentError("No weighted (in-band) grid points"))
    all(>(0.0), view(scale_pow, fit)) || throw(ArgumentError("scale_pow must be > 0 on weighted points"))
    model = _make_clarabel_model(Float64)
    set_attribute(model, "time_limit", time_limit_s)
    @variable(model, r[1:n_taps])
    R = [r[1] + sum(2.0 * cos(lag * omegas[k]) * r[lag + 1] for lag in 1:(n_taps - 1)) for k in 1:K]
    @objective(model, Min, sum(weights[k] * ((R[k] - target_pow[k]) / scale_pow[k])^2 for k in fit))
    if trust !== nothing
        @constraint(model, [k in fit], R[k] <= (1.0 + trust) * scale_pow[k])
        @constraint(model, [k in fit], R[k] >= (1.0 - trust) * scale_pow[k])
    end
    @constraint(model, [k in 1:K], R[k] >= intersample_eps)
    @constraint(model, [k in 1:K; weights[k] <= 0.0], R[k] <= upper_pow[k])
    optimize!(model)
    st = string(termination_status(model))
    st in ("OPTIMAL", "ALMOST_OPTIMAL") || throw(ErrorException("Magnitude autocorrelation LP failed with status $st"))
    r_val = Float64[value(r[i]) for i in 1:n_taps]
    min_spec = _eval_min_power_spectrum(r_val, max(4 * K, 1024))
    if min_spec < intersample_eps # restore the strict positive-realness margin lost between grid points
        r_val[1] += intersample_eps - min_spec
        min_spec = _eval_min_power_spectrum(r_val, max(4 * K, 1024))
    end
    return ConvexAutocorrResult{Float64}(r_val, _build_symmetric_p(r_val), :qp, Float64(objective_value(model)), min_spec, intersample_eps, st)
end

"""
    design_convex_minphase_fir(n_taps, wp, ws; formulation=:lp, passband_ripple_db=0.2,
                               intersample_eps=1e-8, gamma_eps=1e-6, precision=Float64,
                               certify_bits=256) -> NamedTuple

End-to-end Problem C convex minimum-phase FIR synthesis:
1. Solves Fejer-Riesz convex autocorrelation (`:lp` or `:kyp_sdp`) via `JuMP + Clarabel`.
2. Factors `p_full` into `n_taps` minimum-phase coefficients via the strictly positive lift of Olivier-Barnard, a Schur
   recursion and full Orchard-Willson Newton steps.
3. Certifies strict minimum-phase confinement via 256-bit `BigFloat` Schur-Cohn.
"""
function design_convex_minphase_fir(
    n_taps::Int,
    wp::Float64,
    ws::Float64;
    formulation::Symbol=:lp,
    passband_ripple_db::Float64=0.2,
    intersample_eps::Float64=1e-8,
    gamma_eps::Float64=1e-6,
    precision::Type{T}=Float64,
    certify_bits::Int=256,
) where {T<:AbstractFloat}
    ac = if formulation == :kyp_sdp
        design_convex_autocorr_kyp_sdp(
            n_taps, wp, ws;
            passband_ripple_db=passband_ripple_db,
            intersample_eps=intersample_eps,
            precision=precision,
        )
    elseif formulation == :lp
        design_convex_autocorr_lp(
            n_taps, wp, ws;
            passband_ripple_db=passband_ripple_db,
            intersample_eps=intersample_eps,
            precision=precision,
        )
    else
        throw(ArgumentError("Unsupported formulation: $formulation (use :lp or :kyp_sdp)"))
    end

    fac = factor_minimum_phase_orchard_willson(
        ac.p_full;
        gamma_eps=gamma_eps,
        certify_bits=certify_bits,
    )
    return (
        autocorr=ac,
        factor=fac,
        taps=fac.taps,
        schur_cohn=fac.schur_cohn,
    )
end

end # module ConvexAutocorr
