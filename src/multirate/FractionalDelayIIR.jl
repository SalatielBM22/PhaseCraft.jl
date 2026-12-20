# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module FractionalDelayIIR

using LinearAlgebra
using ..PhaseEngine: SchurCohnCertification, certify_schur_cohn

export ThiranAllpassResult,
    WlsAllpassResult,
    AllpassCascadeResult,
    design_thiran_allpass,
    design_wls_allpass_fd,
    apply_allpass_fd,
    eval_allpass_fd_response,
    cascade_allpass_fd

"""
    ThiranAllpassResult

Closed-form maximally flat all-pass fractional-delay IIR filter (Thiran, 1971; Laakso et al., 1996):
`H(z) = z^{-N} A(z^{-1}) / A(z)` with `a = [1, a_1, ..., a_N]` and `b = reverse(a)`.
All-pass property guarantees `|H(e^{jω})| == 1` identically.
"""
struct ThiranAllpassResult
    order::Int
    delay::Float64
    a::Vector{Float64}
    b::Vector{Float64}
    schur_cohn::SchurCohnCertification
    max_mag_dev::Float64
    max_phase_delay_err::Float64
    max_group_delay_err::Float64
    wp_rad::Float64
    optimal_range_warning::Bool
end

"""
    WlsAllpassResult

Iteratively reweighted least-squares (Steiglitz–McBride / Laakso et al., 1996) fractional-delay
all-pass IIR filter solved strictly via Householder QR (never normal equations) and certified
strictly stable via `BigFloat(256)` Schur–Cohn step-down.
"""
struct WlsAllpassResult
    order::Int
    delay::Float64
    a::Vector{Float64}
    b::Vector{Float64}
    schur_cohn::SchurCohnCertification
    max_mag_dev::Float64
    max_phase_delay_err::Float64
    max_group_delay_err::Float64
    rms_phase_err_rad::Float64
    wp_rad::Float64
    iterations::Int
    converged::Bool
end

"""
    AllpassCascadeResult

Cascaded fractional-delay all-pass stage bank for fine driver/crossover alignment.
"""
struct AllpassCascadeResult
    stages::Vector{Union{ThiranAllpassResult, WlsAllpassResult}}
    total_delay::Float64
    max_mag_dev::Float64
end

"""
    eval_allpass_fd_response(a, omegas) -> NamedTuple

Evaluate frequency response `H(e^{jω})`, unwrapped phase `phi_rad`, phase delay `phase_delay`,
and analytical group delay `group_delay` of an all-pass filter with denominator `a = [1, a_1, ..., a_N]`.
"""
function eval_allpass_fd_response(a::AbstractVector{<:Real}, omegas::AbstractVector{<:Real})
    N = length(a) - 1
    N >= 0 || throw(ArgumentError("Denominator vector a must be non-empty"))
    a64 = Float64.(a)
    a0 = a64[1]
    a0 != 0.0 || throw(ArgumentError("Leading denominator coefficient a[1] must be non-zero"))
    an = a64 ./ a0

    M = length(omegas)
    H = Vector{ComplexF64}(undef, M)
    phi_A = Vector{Float64}(undef, M)
    gd = Vector{Float64}(undef, M)

    @inbounds for idx in 1:M
        w = Float64(omegas[idx])
        re_a = an[1]
        im_a = 0.0
        re_da = 0.0
        im_da = 0.0
        for k in 1:N
            s, c = sincos(w * k)
            ak = an[k + 1]
            re_a += ak * c
            im_a -= ak * s
            re_da += (k * ak) * c
            im_da -= (k * ak) * s
        end
        Av = ComplexF64(re_a, im_a)
        dAv = ComplexF64(re_da, im_da)
        H[idx] = cis(-w * N) * conj(Av) / Av
        phi_A[idx] = atan(im_a, re_a)
        gd[idx] = N - 2.0 * real(dAv / Av)
    end

    # Unwrap arg A(e^{jω}) so phi_H(ω) = -N*ω - 2*phi_A(ω) is continuous
    phi_A_un = copy(phi_A)
    @inbounds for idx in 2:M
        d = phi_A_un[idx] - phi_A_un[idx - 1]
        while d > π
            d -= 2π
        end
        while d < -π
            d += 2π
        end
        phi_A_un[idx] = phi_A_un[idx - 1] + d
    end

    phi_H = Vector{Float64}(undef, M)
    pd = Vector{Float64}(undef, M)
    @inbounds for idx in 1:M
        w = Float64(omegas[idx])
        phi_H[idx] = -N * w - 2.0 * phi_A_un[idx]
        pd[idx] = abs(w) < 1e-12 ? gd[idx] : (-phi_H[idx] / w)
    end
    return (H=H, phi_rad=phi_H, phase_delay=pd, group_delay=gd)
end

function _audit_allpass(a::Vector{Float64}, D::Float64, wp::Float64, n_grid::Int)
    ws = range(0.0, wp; length=max(n_grid, 64))
    ev = eval_allpass_fd_response(a, ws)
    max_mag_dev = maximum(abs(abs(z) - 1.0) for z in ev.H)
    max_pd_err = maximum(abs(p - D) for p in ev.phase_delay)
    max_gd_err = maximum(abs(g - D) for g in ev.group_delay)
    rms_ph = sqrt(sum((ev.phi_rad[i] + D * ws[i])^2 for i in eachindex(ws)) / length(ws))
    return (
        max_mag_dev=max_mag_dev,
        max_pd_err=max_pd_err,
        max_gd_err=max_gd_err,
        rms_ph=rms_ph,
    )
end

"""
    design_thiran_allpass(N, D; bigfloat_bits=256, wp_rad=0.75π, n_grid=512) -> ThiranAllpassResult

Synthesize a maximally flat order-`N` Thiran all-pass fractional-delay filter with DC group delay `D`
(Thiran, 1971, DOI `10.1109/TCT.1971.1083363`; Laakso et al., 1996, eq. 68).

Computed in `BigFloat(bigfloat_bits)` to prevent catastrophic cancellation at higher orders (`N <= 16`).
Throws `ArgumentError` for `D <= N - 1` (exact Thiran stability boundary). Optimal ripple/flatness
occurs for `D ∈ [N - 0.5, N + 0.5]`. Fail-closed stability certification via `BigFloat(bigfloat_bits)`
Schur–Cohn step-down (`certify_schur_cohn`).
"""
function design_thiran_allpass(
    N::Int,
    D::Real;
    bigfloat_bits::Int=256,
    wp_rad::Real=0.75π,
    n_grid::Int=512,
)::ThiranAllpassResult
    N >= 1 || throw(ArgumentError("Thiran order N must be >= 1, got $N"))
    Df = Float64(D)
    isfinite(Df) || throw(ArgumentError("Target delay D must be finite"))
    Df > Float64(N - 1) || throw(ArgumentError(
        "Thiran all-pass requires D > N - 1 for stability (got D=$Df for N=$N; optimal range [$(N - 0.5), $(N + 0.5)])"
    ))
    wp = Float64(wp_rad)
    (0.0 < wp < Float64(π)) || throw(ArgumentError("wp_rad must lie strictly in (0, π)"))
    bigfloat_bits >= 128 || throw(ArgumentError("bigfloat_bits must be >= 128"))

    a = setprecision(BigFloat, bigfloat_bits) do
        Db = BigFloat(D)
        coeffs = Vector{BigFloat}(undef, N + 1)
        coeffs[1] = one(BigFloat)
        for k in 1:N
            binom = BigFloat(binomial(big(N), big(k)))
            prod_term = one(BigFloat)
            for n in 0:N
                num = Db - BigFloat(N) + BigFloat(n)
                den = Db - BigFloat(N) + BigFloat(k + n)
                prod_term *= num / den
            end
            sgn = iseven(k) ? one(BigFloat) : -one(BigFloat)
            coeffs[k + 1] = sgn * binom * prod_term
        end
        Float64[Float64(v) for v in coeffs]
    end
    b = reverse(a)

    sc = certify_schur_cohn(a; bits=bigfloat_bits)
    sc.status == :strictly_minimum_phase || throw(ErrorException(
        "Thiran all-pass denominator failed strict Schur-Cohn stability (status=$(sc.status), max_k=$(sc.max_reflection_coeff))"
    ))

    aud = _audit_allpass(a, Df, wp, n_grid)
    opt_warn = !(Float64(N) - 0.5 <= Df <= Float64(N) + 0.5)
    return ThiranAllpassResult(
        N, Df, a, b, sc, aud.max_mag_dev, aud.max_pd_err, aud.max_gd_err, wp, opt_warn,
    )
end

"""
    design_wls_allpass_fd(N, D, wp; n_grid=256, max_iter=20, tol=1e-11, bigfloat_bits=256) -> WlsAllpassResult

Design a wideband weighted least-squares (WLS) fractional-delay all-pass filter of order `N` and
target delay `D` over `[0, wp]` (Laakso et al., 1996, §III-B) using iterative equation-error
reweighting (`w_i = 1 / |A^{(t-1)}(e^{jω_i})|`) initialized from Thiran.

Every linear subproblem is solved strictly via **Householder QR** (`qr(J) \\ r`), never normal
equations. Fail-closed stability certification is enforced via `BigFloat(bigfloat_bits)` Schur–Cohn
step-down.
"""
function design_wls_allpass_fd(
    N::Int,
    D::Real,
    wp::Real;
    n_grid::Int=256,
    max_iter::Int=20,
    tol::Float64=1e-11,
    bigfloat_bits::Int=256,
)::WlsAllpassResult
    N >= 1 || throw(ArgumentError("WLS all-pass order N must be >= 1"))
    Df = Float64(D)
    isfinite(Df) && Df > Float64(N - 1) ||
        throw(ArgumentError("WLS all-pass requires finite D > N - 1 (got D=$Df for N=$N)"))
    wpf = Float64(wp)
    (0.0 < wpf < Float64(π)) || throw(ArgumentError("wp must lie strictly in (0, π)"))
    n_grid >= 4 * N || throw(ArgumentError("n_grid must be >= 4*N"))
    max_iter >= 1 || throw(ArgumentError("max_iter must be >= 1"))

    # Exact integer delay shortcut
    if isapprox(Df, Float64(N); atol=1e-15)
        a = zeros(Float64, N + 1)
        a[1] = 1.0
        sc = certify_schur_cohn(a; bits=bigfloat_bits)
        aud = _audit_allpass(a, Df, wpf, max(512, n_grid))
        return WlsAllpassResult(N, Df, a, reverse(a), sc, aud.max_mag_dev, aud.max_pd_err, aud.max_gd_err, aud.rms_ph, wpf, 0, true)
    end

    # Initialize from closed-form Thiran in BigFloat(256)
    init = design_thiran_allpass(N, Df; bigfloat_bits=bigfloat_bits, wp_rad=wpf, n_grid=max(512, n_grid))
    a_prev = copy(init.a)

    # Exclude ω = 0 (identically 0 = 0 equation) to keep Householder-QR rows informative
    ws = collect(range(wpf / Float64(n_grid), wpf; length=n_grid))
    # Trapezoidal integration weights scaled to match continuous L2 phase error
    q_w = ones(Float64, n_grid)
    q_w[end] = 0.5
    betas = 0.5 .* (Df - Float64(N)) .* ws

    # Precompute unweighted trig matrix: sum_{k=1}^N a_k sin(k*ω + β(ω)) = -sin(β(ω))
    S = Matrix{Float64}(undef, n_grid, N)
    rhs0 = Vector{Float64}(undef, n_grid)
    @inbounds for i in 1:n_grid
        wi = ws[i]
        bi = betas[i]
        rhs0[i] = -sin(bi)
        for k in 1:N
            S[i, k] = sin(Float64(k) * wi + bi)
        end
    end

    converged = false
    iters_done = 0
    J = similar(S)
    r = similar(rhs0)
    a_curr = copy(a_prev)

    for it in 1:max_iter
        iters_done = it
        @inbounds for i in 1:n_grid
            wi = ws[i]
            re_a = a_prev[1]
            im_a = 0.0
            for k in 1:N
                s, c = sincos(wi * k)
                ak = a_prev[k + 1]
                re_a += ak * c
                im_a -= ak * s
            end
            mag_a = hypot(re_a, im_a)
            w_eff = sqrt(q_w[i]) / max(mag_a, 1e-12)
            r[i] = w_eff * rhs0[i]
            for k in 1:N
                J[i, k] = w_eff * S[i, k]
            end
        end

        # Householder QR (strictly avoids normal equations J' * J)
        sol = qr(J) \ r
        a_cand = Vector{Float64}(undef, N + 1)
        a_cand[1] = 1.0
        a_cand[2:end] .= sol

        # Fail-closed or damped step guard if a candidate leaves the unit circle
        sc_cand = certify_schur_cohn(a_cand; bits=bigfloat_bits)
        if sc_cand.status != :strictly_minimum_phase
            # Try geometric damping toward the last certified stable iterate
            accepted = false
            for alpha in (0.5, 0.25, 0.125, 0.0625)
                a_try = (1.0 - alpha) .* a_prev .+ alpha .* a_cand
                a_try[1] = 1.0
                if certify_schur_cohn(a_try; bits=bigfloat_bits).status == :strictly_minimum_phase
                    a_cand = a_try
                    accepted = true
                    break
                end
            end
            accepted || throw(ErrorException(
                "WLS all-pass failed Schur-Cohn stability certification at iter $it (status=$(sc_cand.status), max_k=$(sc_cand.max_reflection_coeff))"
            ))
        end

        delta = norm(a_cand .- a_prev)
        a_curr = a_cand
        a_prev = a_cand
        if delta < tol
            converged = true
            break
        end
    end

    sc = certify_schur_cohn(a_curr; bits=bigfloat_bits)
    sc.status == :strictly_minimum_phase || throw(ErrorException(
        "WLS all-pass final denominator failed Schur-Cohn stability (status=$(sc.status), max_k=$(sc.max_reflection_coeff))"
    ))

    aud = _audit_allpass(a_curr, Df, wpf, max(512, n_grid))
    return WlsAllpassResult(
        N, Df, a_curr, reverse(a_curr), sc,
        aud.max_mag_dev, aud.max_pd_err, aud.max_gd_err, aud.rms_ph,
        wpf, iters_done, converged,
    )
end

"""
    apply_allpass_fd(x, a) -> Vector{Float64}
    apply_allpass_fd(x, res::Union{ThiranAllpassResult, WlsAllpassResult}) -> Vector{Float64}

Direct-form I causal time-domain evaluation of an all-pass filter `H(z) = z^{-N} A(z^{-1})/A(z)`.
"""
function apply_allpass_fd(x::AbstractVector{<:Real}, a::AbstractVector{<:Real})::Vector{Float64}
    N = length(a) - 1
    N >= 0 || throw(ArgumentError("Denominator vector a must be non-empty"))
    a0 = Float64(a[1])
    a0 != 0.0 || throw(ArgumentError("a[1] must be non-zero"))
    an = Float64.(a) ./ a0
    bn = reverse(an)

    M = length(x)
    y = Vector{Float64}(undef, M)
    x64 = Float64.(x)
    @inbounds for n in 1:M
        acc = bn[1] * x64[n]
        kmax = min(N, n - 1)
        for k in 1:kmax
            acc = fma(bn[k + 1], x64[n - k], acc)
            acc = fma(-an[k + 1], y[n - k], acc)
        end
        y[n] = acc
    end
    return y
end

apply_allpass_fd(x::AbstractVector{<:Real}, res::Union{ThiranAllpassResult, WlsAllpassResult})::Vector{Float64} =
    apply_allpass_fd(x, res.a)

"""
    cascade_allpass_fd(x, stages) -> (y::Vector{Float64}, meta::AllpassCascadeResult)

Cascade multiple fractional-delay all-pass sections (e.g., driver/crossover sub-sample alignment)
and report total delay and worst-case magnitude deviation across `[0, π]`.
"""
function cascade_allpass_fd(
    x::AbstractVector{<:Real},
    stages::AbstractVector,
)
    !isempty(stages) || throw(ArgumentError("stages must be non-empty"))
    typed_stages = Union{ThiranAllpassResult, WlsAllpassResult}[
        s isa Union{ThiranAllpassResult, WlsAllpassResult} ? s :
            throw(ArgumentError("All stages must be ThiranAllpassResult or WlsAllpassResult"))
        for s in stages
    ]
    y = Float64.(x)
    total_d = 0.0
    ws = range(0.0, Float64(π); length=512)
    H_tot = ones(ComplexF64, length(ws))
    for st in typed_stages
        y = apply_allpass_fd(y, st)
        total_d += st.delay
        H_tot .*= eval_allpass_fd_response(st.a, ws).H
    end
    max_dev = maximum(abs(abs(z) - 1.0) for z in H_tot)
    return (y=y, meta=AllpassCascadeResult(typed_stages, total_d, max_dev))
end

end # module FractionalDelayIIR
