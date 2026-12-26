#!/usr/bin/env julia
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Alternatives of ADR-0004: minimum-phase factorization of Remez lowpass filters with zeros on the unit circle.
# Usage: julia --project=. experiments/baselines/run_minphase_factorization.jl [--full]
#   --full also solves the N = 61 SDP (several minutes) and writes results/minphase_factorization.json
# The extraction receives the taps of the prototype, where the zeros on the circle are simple. The other methods receive
# its autocorrelation, as they are defined, where the same zeros are double.

using Clarabel
using Dates
using DoubleFloats: Double64
using JSON3
using JuMP
using LinearAlgebra
using Statistics: median
using PhaseCraft
using PhaseCraft.FilipRemez: design_remez_lowpass
using PhaseCraft.PhaseEngine: certify_minphase_auto, factor_minimum_phase_orchard_willson,
    factor_minimum_phase_zero_extraction, scaled_autocorrelation_residual, _full_autocorrelation

const OUT_PATH = joinpath(@__DIR__, "results", "minphase_factorization.json")
const CASES = ((N=31, stop=0.50, sb=80.0), (N=61, stop=0.42, sb=80.0), (N=101, stop=0.40, sb=100.0)) # passband edge 0.30 pi

# r = [r_0, r_1, ..., r_{N-1}] in every method below; each returns the N taps of the factor

# Bauer: last row of the Cholesky factor of the banded Toeplitz matrix of the given order
function bauer(r::Vector{Float64}, order::Int)::Vector{Float64}
    N = length(r)
    rows = [zeros(N) for _ in 1:N] # ring buffer: rows[mod1(i, N)][k + 1] = L[i, i - k]
    for i in 1:order
        row = zeros(N)
        for k in min(N - 1, i - 1):-1:0
            prev = k == 0 ? row : rows[mod1(i - k, N)]
            s = r[k + 1]
            for m in 1:min(N - 1 - k, i - k - 1)
                s -= row[k + m + 1] * prev[m + 1]
            end
            k == 0 && s <= 0 && error("Bauer: the Toeplitz matrix of order $i is not positive definite")
            row[k + 1] = k == 0 ? sqrt(s) : s / prev[1]
        end
        rows[mod1(i, N)] = row
    end
    return rows[mod1(order, N)]
end

# Riccati equation P = A P A' + (G - A P C')(r_0 - C P C')^-1 (G - A P C')' from the stable deflating subspace of its
# symplectic pencil (ordered generalized Schur form)
function riccati(r::Vector{Float64})::Vector{Float64}
    n = length(r) - 1
    A = diagm(1 => ones(n - 1))
    C = [1.0; zeros(n - 1)]'
    G = r[2:end]
    F = A - G * C ./ r[1]
    S = schur(complex([F' zeros(n, n); -G * G' ./ r[1] I(n)]), complex([I(n) -C' * C ./ r[1]; zeros(n, n) F]))
    stable = falses(2n)
    stable[sortperm(abs.(S.α) ./ max.(abs.(S.β), 1e-300))[1:n]] .= true # |lambda| = 1 has no stable half: take the n smallest
    Z = ordschur(S, stable).Z[:, 1:n]
    P = real(Z[(n + 1):end, :] / Z[1:n, :])
    P = (P + P') / 2
    re = r[1] - P[1, 1]
    return sqrt(re) .* [1.0; (G - A * P[:, 1]) ./ re]
end

# Wilson's Newton iteration on sum_i g_i g_(i+k) = r_k, in Double64. At zeros on the circle the Jacobian is singular in the
# limit and convergence drops from quadratic to linear.
function wilson_newton(r::Vector{Float64}, g0::Vector{Float64}, steps::Int)::Vector{Float64}
    N = length(r)
    g = Double64.(g0)
    for _ in 1:steps
        J = [(i + j - 1 <= N ? g[i + j - 1] : zero(Double64)) + (j >= i ? g[j - i + 1] : zero(Double64)) for i in 1:N, j in 1:N]
        g -= J \ [sum(g[i] * g[i + k] for i in 1:(N - k)) - r[k + 1] for k in 0:(N - 1)]
    end
    return Float64.(g)
end

# Tighter than the defaults: it improves the KYP reading, and leaves the Gram SDP (which stops at ALMOST_OPTIMAL) as it is
function tight_clarabel(; time_limit_s::Float64=600.0)
    model = Model(Clarabel.Optimizer)
    set_silent(model)
    set_time_limit_sec(model, time_limit_s)
    for tol in ("tol_gap_abs", "tol_gap_rel", "tol_feas")
        set_attribute(model, tol, 1e-10)
    end
    return model
end

# Fejér-Riesz as an SDP: among the Gram matrices Q of R, the one with the largest Q[1, 1] is h h'
function gram_sdp(r::Vector{Float64})
    N = length(r)
    model = tight_clarabel()
    @variable(model, Q[1:N, 1:N], PSD)
    @constraint(model, [k = 0:(N - 1)], sum(Q[i, i + k] for i in 1:(N - k)) == r[k + 1])
    @objective(model, Max, Q[1, 1])
    optimize!(model)
    q = value.(Q)
    return q[:, 1] ./ sqrt(q[1, 1]), string(termination_status(model))
end

# Taps read from the matrix P of the KYP inequality, d0 = sqrt(r_0 - P[1, 1]), h[n] = (r_n - P[n + 1, 1]) / d0. The
# constraint is the one in ConvexAutocorr; `extremal` adds the objective that a design problem does not have.
function kyp_taps(r::Vector{Float64}; extremal::Bool)::Vector{Float64}
    n = length(r) - 1
    A = diagm(-1 => ones(n - 1))
    model = tight_clarabel()
    @variable(model, P[1:n, 1:n], Symmetric)
    col = r[2:end] - A' * P[:, 1]
    @constraint(model, Symmetric([P-A' * P * A col; col' r[1]-P[1, 1]]) in PSDCone())
    extremal && @objective(model, Min, P[1, 1])
    optimize!(model)
    p = value.(P)
    d0 = sqrt(r[1] - p[1, 1])
    return [d0; [(r[k + 1] - (k < n ? p[k + 1, 1] : 0.0)) / d0 for k in 1:n]]
end

function main(full::Bool)
    rows, warm = Any[], Set{String}()
    function record(method, N, f; note="")
        method in warm || (f(); push!(warm, method)) # compile first, so that the time leaves compilation out
        t = @elapsed out = f()
        t < 1 && (t = median([t; [@elapsed(f()) for _ in 1:4]])) # median of 5, except for the slow SDP
        taps, status = out isa Tuple ? out : (out, note)
        h, p = protos[N]
        res = scaled_autocorrelation_residual(taps, p)
        push!(rows, (method=method, N=N, residual=res, seconds=round(t; sigdigits=2), note=status,
            schur_cohn=string(certify_minphase_auto(taps).status)))
        println(rpad(method, 34), " N=", rpad(N, 4), " residual=", rpad(round(res; sigdigits=2), 9), " ", rows[end].seconds, " s  ",
            rows[end].schur_cohn, "  ", status)
        return res
    end
    protos = Dict(c.N => (h = design_remez_lowpass(c.N, 0.3π, c.stop * π; target_stopband_db=c.sb).taps_f64;
        (h, _full_autocorrelation(h))) for c in CASES)
    for (; N) in CASES
        h, p = protos[N]
        r = p[N:end]
        res = record("zero_extraction", N, () -> factor_minimum_phase_zero_extraction(h).taps)
        @assert res < 1e-12
        record("riccati_ordered_schur", N, () -> riccati(r))
        record("riccati_wilson_newton_double64", N, () -> wilson_newton(r, riccati(r), 6); note="6 steps")
        for order in (32N, 128N)
            record("bauer", N, () -> bauer(r, order); note="order $order")
        end
        (N == 31 || full && N == 61) && record("gram_sdp_clarabel", N, () -> gram_sdp(r))
    end

    # Control without unit-circle zeros, and the two readings of the KYP matrix, on R + 1e-3 r_0
    h, p = protos[31]
    lifted = copy(p)
    lifted[31] *= 1.001
    protos[31] = (h, lifted)
    r = lifted[31:end]
    @assert record("riccati_ordered_schur (R > 0)", 31, () -> riccati(r)) < 1e-12
    feasible = record("kyp_p_feasible (R > 0)", 31, () -> kyp_taps(r; extremal=false))
    extremal = record("kyp_p_extremal (R > 0)", 31, () -> kyp_taps(r; extremal=true))
    @assert extremal < 1e-3 * feasible
    record("orchard_willson (R > 0)", 31, () -> factor_minimum_phase_orchard_willson(lifted).taps)

    full || return nothing
    open(OUT_PATH, "w") do io
        JSON3.pretty(io, (generated_utc=string(now(UTC)), julia=string(VERSION), cpu=Sys.CPU_NAME, arch=string(Sys.ARCH),
            blas_threads=BLAS.get_num_threads(), cases=CASES, results=rows))
        println(io)
    end
end

main("--full" in ARGS)
