# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Minimum-phase factor of a linear-phase FIR with zeros on the unit circle (Problem B; ADR-0004): the zeros leave the
# spectrum before the logarithm, so Kolmogorov only sees a strictly positive remainder and no positive-definite lift is needed.

# Zero-phase amplitude A(w), H = A exp(-jw(N-1)/2) (times j if antisymmetric), by the Chebyshev recurrence in Double64
function _zero_phase_amplitude(h::Vector{Float64}, sym::Bool, w::Double64)::Double64
    N = length(h)
    f = sym ? cos : sin
    first_lag = isodd(N) ? 1.0 : 0.5
    prev, cur, c2 = f((first_lag - 1.0) * w), f(first_lag * w), 2.0 * cos(w)
    acc = isodd(N) && sym ? Double64(h[(N + 1) >> 1]) : zero(Double64)
    @inbounds for k in ((N >> 1) + 1 + isodd(N)):N
        acc += 2.0 * h[k] * cur
        prev, cur = cur, c2 * cur - prev
    end
    return acc
end

# Illinois regula falsi on a sign-change bracket
function _refine_zero(A, a::Double64, b::Double64, fa::Double64, fb::Double64)::Double64
    for _ in 1:80
        x = b - fb * (b - a) / (fb - fa)
        a < x < b || b < x < a || return abs(fa) < abs(fb) ? a : b
        fx = A(x)
        iszero(fx) && return x
        if (fx < 0) != (fb < 0)
            a, fa = b, fb
        else
            fa *= 0.5
        end
        b, fb = x, fx
        abs(b - a) < 1e-29 && break
    end
    return b
end

function _hits_zero(zs::Vector{Double64}, w::Double64)::Bool
    i = searchsortedfirst(zs, w - 1e-13)
    return i <= length(zs) && zs[i] < w + 1e-13
end

struct _UnitCircleSplit
    zeros::Vector{Double64}       # angles in (0, pi), one per conjugate pair
    at_dc::Int                    # multiplicity at z = 1
    at_nyquist::Int               # multiplicity at z = -1
    log_remainder::Vector{Float64}
    phase_remainder::Vector{Float64}
    ws::SpectralWorkspace
end

function _split_unit_circle_zeros(h::Vector{Float64}, sym::Bool)::_UnitCircleSplit
    N = length(h)
    # The symmetry type forces simple zeros at z = 1 or -1. Elsewhere A is even about 0 and pi, so a value there at
    # rounding level is a double zero (e.g. any highpass made by spectral inversion); that rounding is removed from A.
    floor_h = 4.0 * eps() * sum(abs, h)
    a0, api = _zero_phase_amplitude(h, sym, zero(Double64)), _zero_phase_amplitude(h, sym, Double64(π))
    at_dc = !sym ? 1 : abs(a0) <= floor_h ? 2 : 0
    at_nyquist = sym == iseven(N) ? 1 : abs(api) <= floor_h ? 2 : 0
    e0, epi = at_dc == 2 ? a0 : zero(a0), at_nyquist == 2 ? api : zero(api)
    A = w -> _zero_phase_amplitude(h, sym, w) - 0.5 * (e0 * (1.0 + cos(w)) + epi * (1.0 - cos(w)))
    L = next_pow2(max(4096, 16 * N))
    while true
        ws = SpectralWorkspace(L)
        n = ws.n_rfft
        w = Double64[Double64(π) * (k - 1) / (n - 1) for k in 1:n]
        amp = A.(w)
        zs = Double64[]
        for k in 1:(n - 1)
            if iszero(amp[k])
                k > 1 && push!(zs, w[k])
            elseif !(k == 1 && at_dc > 0) && !(k == n - 1 && at_nyquist > 0) && !iszero(amp[k + 1]) &&
                   (amp[k] < 0) != (amp[k + 1] < 0)
                push!(zs, _refine_zero(A, w[k], w[k + 1], amp[k], amp[k + 1]))
            end
        end
        function log_remainder(x::Double64, ax::Double64)::Float64
            s = log(abs(Float64(ax)))
            for z in zs
                s -= log(abs(4.0 * sin(Float64(x + z) / 2) * sin(Float64(x - z) / 2)))
            end
            at_dc > 0 && (s -= at_dc * log(2.0 * sin(Float64(x) / 2)))
            at_nyquist > 0 && (s -= at_nyquist * log(2.0 * sin(Float64(Double64(π) - x) / 2)))
            return s
        end
        # On a zero the remainder is 0/0 but smooth. Both neighbours are averaged, since one alone is off by its slope and
        # that single sample raises a flat floor under the whole cepstrum; about 0 and pi it is even, and one is enough.
        beside(x) = log_remainder(x, A(x))
        lg = map(1:n) do k
            k == 1 && at_dc > 0 && return beside(w[k] + 1e-9)
            k == n && at_nyquist > 0 && return beside(w[k] - 1e-9)
            _hits_zero(zs, w[k]) && return 0.5 * (beside(w[k] + 1e-9) + beside(w[k] - 1e-9))
            return log_remainder(w[k], amp[k])
        end
        all(isfinite, lg) || throw(ErrorException("Unit-circle zero extraction: the remainder still vanishes on the grid"))
        ws.spec_buf .= lg
        c = irfft!(ws.real_buf2, ws, ws.spec_buf)
        half = L >> 1
        # The cepstrum of a zero-free remainder decays geometrically; a missed (even-order or very close) zero leaves a 1/n tail
        if maximum(abs, @view c[(half - half >> 3):(half + 1)]) <= 1e-12
            @views c[2:half] .*= 2.0
            c[(half + 2):L] .= 0.0
            return _UnitCircleSplit(zs, at_dc, at_nyquist, lg, imag.(rfft!(ws.spec_buf, ws, c)), ws)
        end
        L < max(1 << 17, 64 * N) || throw(ErrorException(
            "Unit-circle zero extraction: zeros of even order or closer to the circle than the grid resolves"))
        L *= 4
    end
end

# Zeros go back at radius 1 - margin. |1 - rho e^(jt)|^2 = rho |1 - e^(jt)|^2 + (1 - rho)^2, so dividing by sqrt(rho)
# leaves |H| changed to second order in the margin except at the zeros themselves.
function _join_unit_circle_zeros(s::_UnitCircleSplit, N::Int, margin::Float64)::Vector{Float64}
    ws, rho = s.ws, 1.0 - margin
    gain = -0.5 * log(rho)
    spec = Vector{ComplexF64}(undef, ws.n_rfft)
    for k in 1:(ws.n_rfft)
        w = Double64(π) * (k - 1) / (ws.n_rfft - 1)
        lm, ph = s.log_remainder[k], s.phase_remainder[k]
        add(t) = begin
            u = complex(margin + 2.0 * rho * sin(t / 2)^2, -rho * sin(t)) # 1 - rho e^(jt) without cancellation
            lm += log(abs(u)) + gain
            ph += angle(u)
        end
        for z in s.zeros
            add(Float64(z - w))
            add(Float64(-z - w))
        end
        for _ in 1:s.at_dc
            add(Float64(-w))
        end
        for _ in 1:s.at_nyquist
            add(Float64(Double64(π) - w))
        end
        spec[k] = lm == -Inf ? 0.0im : exp(lm) * cis(ph)
    end
    x = irfft!(ws.real_buf, ws, spec)
    peak = maximum(abs, x)
    maximum(abs, @view x[(N + 1):end]) <= 1e-10 * peak ||
        throw(ErrorException("Unit-circle zero extraction: the factor does not close in $N taps"))
    return x[1:N]
end

"""
    factor_minimum_phase_zero_extraction(h_proto; zero_margin=1e-8, certify_bits=256) -> MinimumPhaseFactorResult

Problem B for a linear-phase `h_proto` (types I-IV) whose zeros on the unit circle are simple: equiripple and windowed
stopbands, band-stop filters, exact notches. The real amplitude `A(w)` changes sign at each of them, so they are
bracketed on a grid and refined in `Double64` without polynomial root-finding. Dividing them out leaves a strictly
positive remainder, which Kolmogorov factors to `Float64` accuracy; the zeros return at radius `1 - zero_margin`.
`|H|` changes to second order in `zero_margin` except at the zeros, whose depth is proportional to it;
`zero_margin = 0` keeps them on the circle (minimum phase, not strictly), and a double zero at `z = 1` or `-1` needs
about `1e-6` to stay inside after the taps are rounded. The Schur-Cohn step-down is exact up to 4096 taps, because the
argument principle cannot resolve zeros this close to the circle. `regularization_gamma` reports the margin.

Throws `ArgumentError` if `h_proto` is not linear phase, and `ErrorException` if the remainder is not strictly
positive (zeros of even order inside `(0, pi)`, or of order 3 or more at `z = 1` or `-1`), instead of returning an approximate factor.
"""
function factor_minimum_phase_zero_extraction(
    h_proto::AbstractVector{Float64};
    zero_margin::Float64=1e-8,
    certify_bits::Int=256,
)::MinimumPhaseFactorResult
    0.0 <= zero_margin <= 0.01 || throw(ArgumentError("zero_margin must lie in [0, 0.01] (got $zero_margin)"))
    h, split = _linear_phase_split(h_proto)
    return _zero_extraction_result(h, split, zero_margin, certify_bits)
end

function _linear_phase_split(h_proto::AbstractVector{Float64})
    N = length(h_proto)
    N >= 3 && all(isfinite, h_proto) && any(!iszero, h_proto) ||
        throw(ArgumentError("Unit-circle zero extraction needs at least 3 finite taps, not all zero"))
    even, odd = 0.5 .* (h_proto .+ reverse(h_proto)), 0.5 .* (h_proto .- reverse(h_proto))
    sym = norm(odd) <= norm(even)
    norm(sym ? odd : even) <= 1e-9 * norm(h_proto) ||
        throw(ArgumentError("Unit-circle zero extraction needs a linear-phase (symmetric or antisymmetric) prototype"))
    h = sym ? even : odd
    return h, _split_unit_circle_zeros(h, sym)
end

function _zero_extraction_result(h::Vector{Float64}, split::_UnitCircleSplit, margin::Float64, bits::Int)
    taps = _join_unit_circle_zeros(split, length(h), margin)
    res = scaled_autocorrelation_residual(taps, _full_autocorrelation(h))
    return MinimumPhaseFactorResult(taps, MP_UNIT_CIRCLE_EXTRACTION, res, certify_minphase_auto(taps; bits=bits, max_exact_taps=4096), margin)
end
