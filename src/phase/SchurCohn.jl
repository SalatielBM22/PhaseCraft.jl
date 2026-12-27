# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Autocorrelation residual & Root-Free Schur-Cohn 256-bit certification

struct SchurCohnCertification
    status::Symbol
    max_reflection_coeff::Float64
    min_margin::Float64
    bits::Int
    order::Int
end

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

"""
    certify_minphase_schur_cohn(h; bits=256) -> (status::Symbol, max_reflection::Float64)

Backwards-compatible tuple wrapper around `certify_schur_cohn` (trims trailing taps <= 1e-15).
"""
function certify_minphase_schur_cohn(
    h::AbstractVector{<:Real};
    bits::Int=256,
)::Tuple{Symbol, Float64}
    last_nz = findlast(x -> abs(Float64(x)) > 1e-15, h)
    last_nz === nothing && return (:non_minimum_phase, Inf)
    abs(Float64(h[1])) > 1e-15 || return (:non_minimum_phase, Inf)
    sc = certify_schur_cohn(@view(h[1:last_nz]); bits=bits)
    st = sc.status == :leading_zero ? :non_minimum_phase : sc.status
    return (st, sc.max_reflection_coeff)
end

"""
    certify_minphase_argument_principle(h; oversample=8) -> SchurCohnCertification

`O(N log N)` minimum-phase test, not a certificate, for orders where the `O(N^2)` `BigFloat` step-down is impractical. On the
`FFTL` spectrum (`n_fft = next_pow2(oversample * N)`) `|H|` must stay above `1e-12 max|H|` and the unwrapped
phase over `[0, pi]` must end where it starts: every zero outside the unit circle (or leading delay) adds
`-pi`. Status `:argument_principle_minphase` or `:non_minimum_phase`; no reflection coefficients are computed
(`max_reflection_coeff = NaN`, `bits = 0`, `min_margin = min|H| / max|H|`).
"""
function certify_minphase_argument_principle(h::AbstractVector{<:Real}; oversample::Int=8)::SchurCohnCertification
    N = length(h)
    N >= 1 || throw(ArgumentError("Empty FIR vector"))
    oversample >= 1 || throw(ArgumentError("oversample must be >= 1"))
    ws = SpectralWorkspace(next_pow2(max(oversample * N, 16)))
    H = eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, Float64.(h))
    mag = abs.(H)
    lo, hi = extrema(mag)
    phi = unwrap_phase!(similar(mag), H)
    # shortcut: a zero outside the unit circle but closer to it than ~pi/n_fft can pass; use certify_schur_cohn when that matters
    ok = lo > 1e-12 * hi && round(Int, (phi[end] - phi[1]) / π) == 0
    return SchurCohnCertification(ok ? :argument_principle_minphase : :non_minimum_phase, NaN, lo / hi, 0, N - 1)
end

"""
    certify_minphase_auto(h; bits=256, max_exact_taps=4096, oversample=8) -> SchurCohnCertification

Single entry point for minimum-phase certification at any order: the exact `BigFloat(bits)` Schur-Cohn
step-down (`O(N^2)`, about 6 s at 4096 taps) when `length(h) <= max_exact_taps` or when it stops at step 1 (`|k_M| = |h_N / h_1| >= 1`,
e.g. symmetric taps); otherwise `certify_minphase_argument_principle` (`O(N log N)`, status
`:argument_principle_minphase`, no reflection coefficients).
"""
function certify_minphase_auto(
    h::AbstractVector{<:Real};
    bits::Int=256,
    max_exact_taps::Int=4096,
    oversample::Int=8,
)::SchurCohnCertification
    exact = length(h) <= max_exact_taps || abs(h[end]) >= abs(h[1])
    return exact ? certify_schur_cohn(h; bits=bits) : certify_minphase_argument_principle(h; oversample=oversample)
end
