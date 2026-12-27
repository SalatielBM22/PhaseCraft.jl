#!/usr/bin/env julia
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Builds certificate.json: a PhaseCraft lowpass and a minimum-phase filter in Q1.23, with what verify_certificate.py and
# FormalProof.lean need to prove their properties in exact arithmetic. Floating point only proposes numbers here; both
# checkers start again from the integer coefficients.
# Usage: julia --project=. experiments/formal_proof/build_certificate.jl
using JSON3
using PhaseCraft
using PhaseCraft.ContinuousBounds: bound_fir_band_continuous
using PhaseCraft.FilipRemez: design_remez_lowpass
using PhaseCraft.FixedPoint: QFormatSpec
using PhaseCraft.ManifestV0Exporter: quantize_taps_to_int64
using PhaseCraft.TfsAndApodizing: _factor_pd_minphase_kolmogorov

const Q = Rational{BigInt}
const FRAC = 23
const DEN = big(2)^16 # breakpoints are multiples of 1/DEN

# Integer coefficients of 2^23*A(x), x = cos(w), A the zero-phase response: h[M] + 2*sum(h[M+k]*T_k(x))
function amplitude_poly(w::Vector{Int64})::Vector{BigInt}
    M = length(w) ÷ 2
    prev, cur = [big(1); zeros(BigInt, M)], [big(0); big(1); zeros(BigInt, M - 1)]
    p = w[M+1] .* prev
    for k in 1:M
        p .+= 2w[M+1+k] .* cur
        prev, cur = cur, 2 .* [big(0); cur[1:M]] .- prev
    end
    return p
end

# Coefficients in t of (1+t)^n * F((a + b*t)/(1+t)); all positive implies F > 0 on [a, b]
function mobius(F::Vector{Q}, a::Q, b::Q)::Vector{Q}
    lin(c, d, p) = [c .* p; Q(0)] .+ [Q(0); d .* p]
    q, u = [F[end]], [Q(1)]
    for c in reverse(F[1:end-1])
        u = lin(Q(1), Q(1), u)
        q = lin(a, b, q) .+ c .* u
    end
    return q
end

# Breakpoints of [a, b] such that every F is certified on every piece
function subdivide(Fs, a::BigInt, b::BigInt)::Vector{BigInt}
    all(F -> all(>(0), mobius(F, a // DEN, b // DEN)), Fs) && return [a, b]
    b - a > 1 || error("no certificate at 1/$DEN resolution near $(Float64(a // DEN))")
    m = (a + b) ÷ 2
    return [subdivide(Fs, a, m); subdivide(Fs, m, b)[2:end]]
end

limits(P, target, δ) = [Q[(k == 1 ? δ + s * target : 0) - s * P[k] // big(2)^FRAC for k in eachindex(P)] for s in (1, -1)]
str(x::Q) = "$(numerator(x))/$(denominator(x))"

function main()
    r = design_remez_lowpass(63, π / 6, π / 3)
    w = quantize_taps_to_int64(r.taps_f64, QFormatSpec(1, FRAC))
    P = amplitude_poly(w)
    δ = Q(1 // 25_000) # -87.96 dB
    # Pieces run slightly past the band, so half-open pieces cover the closed band
    x_p = big(56755) # 56755/65536 < sqrt(3)/2 = cos(pi/6)
    stop = subdivide(limits(P, 0, δ), -DEN, DEN ÷ 2 + 1)
    pass = subdivide(limits(P, 1, δ), x_p, DEN + 1)

    # The largest stopband amplitude, enclosed: a point that reaches `lower`, and a proof that `upper` is not reached
    A(x) = evalpoly(x, P) // big(2)^FRAC
    grid = [Q(k, 2^16) for k in -big(2)^16:big(2)^15]
    x_peak = argmax(x -> abs(A(x)), grid)
    lower = floor(BigInt, abs(A(x_peak)) * big(10)^12) // big(10)^12
    upper = lower * (1 + 1 // 2000)

    hmp = _factor_pd_minphase_kolmogorov(design_remez_lowpass(63, 0.40π, 0.56π; sb_weight=10.0).taps_f64, 63; pd_lift_db=-100.0)
    cb = bound_fir_band_continuous(w ./ exp2(FRAC), π / 3, π; n_fft=65_536)
    cert = (
        description="Exact rational certificate; see README.md. All numbers that matter are integers or integer ratios.",
        frac_bits=FRAC,
        lowpass=(taps_int=w, delta=str(δ), breakpoint_denominator=Int(DEN), stopband_breakpoints=Int.(stop), passband_breakpoints=Int.(pass),
            stopband_peak=(at_x=str(x_peak), lower=str(lower), upper=str(upper))),
        minimum_phase=(taps_int=quantize_taps_to_int64(hmp, QFormatSpec(1, FRAC)),),
        # Not used by the proof: what the Float64 envelope of ContinuousBounds.jl says about the same stopband
        continuous_bounds_jl=(n_fft=cb.n_fft, grid_max=cb.grid_max_mag, upper=cb.continuous_upper_mag),
    )
    path = joinpath(@__DIR__, "certificate.json")
    open(io -> (JSON3.pretty(io, cert); println(io)), path, "w")
    println("Wrote $path: $(length(stop) - 1) stopband and $(length(pass) - 1) passband pieces; ",
        "peak in [$(Float64(lower)), $(Float64(upper))], ContinuousBounds upper $(cb.continuous_upper_mag)")
end

main()
