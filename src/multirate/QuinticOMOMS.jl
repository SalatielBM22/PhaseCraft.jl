# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module QuinticOMOMS

using ..FarrowAndSplines: _mirror_idx

export omoms5_poles,
    omoms5_prefilter,
    omoms5_eval,
    omoms5_kernel

# Exact Blu, Thevenaz & Unser (2001, IEEE TIP 10(7):1069-1080) quintic O-MOMS:
#   phi_oMOMS^5(x) = (1 + (1/33) d^2/dx^2 + (1/7920) d^4/dx^4) beta^5(x)
# Exact knot values: q0 = 229/440, q1 = 112/495, q2 = 107/7920 (q0 + 2*q1 + 2*q2 == 1).

"""
    omoms5_poles(; bigfloat_bits=256) -> NamedTuple

Compute the two exact real poles inside the unit circle (`z1 ≈ -0.475813`, `z2 ≈ -0.070926`)
and exact prefilter gain `7920 / 107` of the discrete quintic O-MOMS interpolation polynomial
`q(z) = q2*(z^2 + z^-2) + q1*(z + z^-1) + q0` in `BigFloat(bigfloat_bits)`.
"""
function omoms5_poles(; bigfloat_bits::Int=256)
    bigfloat_bits >= 128 || throw(ArgumentError("bigfloat_bits must be >= 128"))
    return setprecision(BigFloat, bigfloat_bits) do
        a = BigFloat(107)
        b = BigFloat(1792)
        c = BigFloat(4122) - BigFloat(2) * a # 3908 (substitution u = z + z^-1)
        disc = sqrt(b * b - BigFloat(4) * a * c)
        u1 = (-b + disc) / (BigFloat(2) * a)
        u2 = (-b - disc) / (BigFloat(2) * a)

        root_inside(u) = begin
            d = sqrt(u * u - BigFloat(4))
            r1 = (u + d) / BigFloat(2)
            r2 = (u - d) / BigFloat(2)
            abs(r1) < one(BigFloat) ? r1 : r2
        end
        z1 = root_inside(u1)
        z2 = root_inside(u2)
        gain = BigFloat(7920) / BigFloat(107)
        return (
            z1=Float64(z1),
            z2=Float64(z2),
            gain=Float64(gain),
            q0=Float64(BigFloat(229) / BigFloat(440)),
            q1=Float64(BigFloat(112) / BigFloat(495)),
            q2=Float64(BigFloat(107) / BigFloat(7920)),
        )
    end
end

# Exact mirror-symmetric boundary causal + anti-causal pole pass (Unser, 1999; Getreuer, 2011).
# Uses the closed-form periodic mirror factor 1 / (1 - z^{2M-2}) so knot interpolation holds to
# machine precision even for short vectors (M >= 2), with zero truncation bias.
function _causal_anticausal_pole_exact!(c::Vector{Float64}, z_pole::Float64)
    M = length(c)
    if M == 1
        c[1] *= -z_pole / ((1.0 - z_pole) * (1.0 - z_pole))
        return c
    end
    z_m1 = z_pole^(M - 1)
    z_2m2 = z_m1 * z_m1
    if abs(z_m1) < 1e-16
        # Avoid 0.0 / 0.0 = NaN underflow (e.g. z2 ≈ -0.0709, M >= 284): truncate tail cleanly.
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

    @inbounds for k in 2:M
        c[k] = c[k] + z_pole * c[k - 1]
    end
    c[M] = (z_pole / (z_pole * z_pole - 1.0)) * (c[M] + z_pole * c[M - 1])
    @inbounds for k in (M - 1):-1:1
        c[k] = z_pole * (c[k + 1] - c[k])
    end
    return c
end

"""
    omoms5_prefilter(x; bigfloat_bits=256) -> Vector{Float64}

Exact Blu, Thévenaz & Unser (2001, *IEEE TIP* 10(7):1069–1080) quintic O-MOMS causal +
anti-causal all-pole IIR prefilter with `BigFloat(bigfloat_bits)` poles and exact mirror-symmetric
boundary initialization (Unser 1999; Getreuer 2011). Guarantees exact knot interpolation `|s(k) - x[k]| < 1e-13`.
"""
function omoms5_prefilter(x::AbstractVector{<:Real}; bigfloat_bits::Int=256)::Vector{Float64}
    isempty(x) && return Float64[]
    p = omoms5_poles(; bigfloat_bits=bigfloat_bits)
    c = Float64.(x) .* p.gain
    _causal_anticausal_pole_exact!(c, p.z1)
    _causal_anticausal_pole_exact!(c, p.z2)
    return c
end

"""
    omoms5_kernel(x::Float64) -> Float64

Symmetric piecewise degree-5 quintic O-MOMS basis function supported on `(-3, 3)`:
`phi_oMOMS^5(x) = beta^5(x) + (1/33) beta^5''(x) + (1/7920) beta^5''''(x)`.
"""
@inline function omoms5_kernel(x::Float64)::Float64
    ax = abs(x)
    if ax < 1.0
        u = ax
        return 229.0 / 440.0 + u * (-1.0 / 792.0 + u * (-9.0 / 22.0 + u * (-5.0 / 99.0 + u * (0.25 - u / 12.0))))
    elseif ax < 2.0
        u = ax - 1.0
        return 112.0 / 495.0 + u * (-611.0 / 1584.0 + u * (7.0 / 66.0 + u * (19.0 / 99.0 + u * (-1.0 / 6.0 + u / 24.0))))
    elseif ax < 3.0
        u = ax - 2.0
        return 107.0 / 7920.0 + u * (-41.0 / 720.0 + u * (13.0 / 132.0 + u * (-35.0 / 396.0 + u * (1.0 / 24.0 - u / 120.0))))
    else
        return 0.0
    end
end

"""
    omoms5_eval(coeffs, t) -> Float64

Evaluate prefiltered quintic O-MOMS interpolant `s(t) = sum_k c[k] phi_oMOMS^5(t - k)` at
continuous 0-based coordinate `t` with mirror-symmetric boundary indexing.
"""
function omoms5_eval(coeffs::AbstractVector{Float64}, t::Float64)::Float64
    M = length(coeffs)
    M >= 1 || throw(ArgumentError("coeffs must be non-empty"))
    k0 = floor(Int, t)
    acc = 0.0
    @inbounds for dk in -2:3
        k = k0 + dk
        acc = fma(coeffs[_mirror_idx(k, M)], omoms5_kernel(t - Float64(k)), acc)
    end
    return acc
end

end # module QuinticOMOMS
