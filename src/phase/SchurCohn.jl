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
