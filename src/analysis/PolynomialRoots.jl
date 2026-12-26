# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module PolynomialRoots

using LinearAlgebra
using DoubleFloats

export fir_zeros

"""Newton ratio `p(z)/p'(z)` for `p(z) = Σ c[k] z^(d-k+1)`; the reversed form keeps `|z| > 1` free of overflow."""
function _newton_ratio(c::Vector{Double64}, z::Complex{Double64})::Complex{Double64}
    d = length(c) - 1
    if abs2(z) <= 1
        p, dp = Complex{Double64}(c[1]), zero(z)
        @inbounds for k in 2:(d + 1)
            dp = dp * z + p
            p = p * z + c[k]
        end
        return iszero(p) ? zero(z) : p / dp
    end
    w = inv(z)
    q, dq = Complex{Double64}(c[d + 1]), zero(z)
    @inbounds for k in d:-1:1
        dq = dq * w + q
        q = q * w + c[k]
    end
    return iszero(q) ? zero(z) : q / (w * (d * q - w * dq))
end

"""
    fir_zeros(h; max_iter=40) -> (zeros, n_poles_origin, max_radius)

Finite zeros of `H(z) = Σ h[n] z^-n` and the multiplicity of its pole at `z = 0`.

Companion-matrix eigenvalues are only the starting point: they are ill-conditioned for high orders
with zeros near `|z| = 1` (Chen & Parks, 1986), so every root is refined by the simultaneous
iterations of Aberth (1973) in `Double64`. `max_radius` is the largest a-posteriori inclusion radius
`d * |p(z)/p'(z)|`: a disc of that radius around each returned value holds an exact zero of `H`, up to `Double64` rounding.
"""
function fir_zeros(h::AbstractVector{<:Real}; max_iter::Int=40)
    tol = 1e-15 * maximum(abs, h; init=0.0)
    i0, i1 = findfirst(v -> abs(v) > tol, h), findlast(v -> abs(v) > tol, h)
    i0 === nothing && return (zeros=ComplexF64[], n_poles_origin=0, max_radius=0.0)
    n_origin = i1 - firstindex(h)
    d = i1 - i0
    d == 0 && return (zeros=ComplexF64[], n_poles_origin=n_origin, max_radius=0.0)

    hc = Float64[h[i] for i in i0:i1]
    C = diagm(-1 => ones(d - 1))
    C[1, :] .= .-@view(hc[2:end]) ./ hc[1]
    c = Double64.(hc)
    z = Complex{Double64}.(eigvals!(C))
    done = falses(d)
    @inbounds for _ in 1:max_iter
        for i in 1:d
            done[i] && continue
            zi = z[i]
            nr = _newton_ratio(c, zi)
            s = zero(ComplexF64) # Float64 is enough here: only the Newton term sets the final accuracy
            for j in 1:d
                dz = ComplexF64(zi - z[j])
                iszero(dz) || (s += inv(dz))
            end
            step = nr / (1 - nr * s)
            isfinite(step) || continue # p'(z) = 0 at this point: leave it, `max_radius` will not certify it
            z[i] = zi - step
            done[i] = abs(step) <= 1e-22 * abs(zi)
        end
        all(done) && break
    end
    radius = d * maximum(v -> Float64(abs(_newton_ratio(c, v))), z)
    return (zeros=ComplexF64.(z), n_poles_origin=n_origin, max_radius=radius)
end

end # module PolynomialRoots
