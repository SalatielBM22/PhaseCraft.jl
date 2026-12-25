# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module SparseAndFWL

using Clarabel
using HiGHS
using JuMP
using LinearAlgebra
using ..FixedPoint: QFormatSpec, quantize_qmn

export SparseLPResult,
    FWLMILPResult,
    design_sparse_fir_reweighted_l1_lp,
    design_fwl_fir_milp,
    design_minimax_lp_type1

struct SparseLPResult
    taps::Vector{Float64}
    active_indices::Vector{Int}
    n_taps::Int
    n_active::Int
    sparsity_ratio::Float64
    max_passband_err::Float64
    max_stopband_err::Float64
    solver_used::Symbol
end

struct FWLMILPResult
    taps_q::Vector{Float64}
    taps_int::Vector{Int64}
    qformat::QFormatSpec
    minimax_error::Float64
    realized_pb_err::Float64
    realized_sb_err::Float64
    solver_used::Symbol
    fallback_used::Bool
    termination_status::String
end

function _type1_cos_row(w::Float64, M::Int)::Vector{Float64}
    row = Vector{Float64}(undef, M + 1)
    row[1] = 1.0
    @inbounds for m in 1:M
        row[m + 1] = 2.0 * cos(m * w)
    end
    return row
end

function _recover_type1_taps(c::AbstractVector{Float64})::Vector{Float64}
    M = length(c) - 1
    N = 2M + 1
    h = Vector{Float64}(undef, N)
    h[M + 1] = c[1]
    @inbounds for m in 1:M
        h[M + 1 - m] = c[m + 1]
        h[M + 1 + m] = c[m + 1]
    end
    return h
end

function _realized_band_errors(
    h::AbstractVector{Float64},
    wp::Float64,
    ws::Float64;
    n_dense::Int=2048,
)::Tuple{Float64, Float64}
    N = length(h)
    M = (N - 1) >> 1
    pb_err = 0.0
    sb_err = 0.0
    @inbounds for k in 0:n_dense
        w = π * k / n_dense
        if w <= wp || w >= ws
            amp = h[M + 1]
            for m in 1:M
                amp += 2.0 * h[M + 1 - m] * cos(m * w)
            end
            if w <= wp
                e = abs(amp - 1.0)
                if e > pb_err; pb_err = e; end
            else
                e = abs(amp)
                if e > sb_err; sb_err = e; end
            end
        end
    end
    return pb_err, sb_err
end

"""
    design_sparse_fir_reweighted_l1_lp(n_taps, wp, ws; delta_p=0.02, delta_s=0.01,
                                       reweight_iters=4, prune_tol=1e-4, n_grid=0) -> SparseLPResult

Iterative reweighted-L1 (Candès, Wakin & Boyd, 2008) sparse linear-phase Type-I FIR, posed as an LP
after the 1-norm sparse-filter LPs of Baran, Wei & Oppenheim (2010, IEEE TSP), solved
over `JuMP + HiGHS` (with automatic `Clarabel` LP fallback). Minimizes weighted L1 norm of
taps subject to exact Chebyshev passband/stopband error bounds, followed by active-support refit
and dense-grid realization verification.
"""
function design_sparse_fir_reweighted_l1_lp(
    n_taps::Int,
    wp::Float64,
    ws::Float64;
    delta_p::Float64=0.02,
    delta_s::Float64=0.01,
    reweight_iters::Int=4,
    prune_tol::Float64=1e-4,
    eps_rw::Float64=1e-3,
    n_grid::Int=0,
)::SparseLPResult
    isodd(n_taps) && n_taps >= 5 || throw(ArgumentError("Type-I sparse LP requires odd n_taps >= 5"))
    0.0 < wp < ws < π || throw(ArgumentError("Require 0 < wp < ws < pi"))

    M = (n_taps - 1) >> 1
    K = max(n_grid, 16 * n_taps, 256)
    w_pb = Float64[wp * k / (K ÷ 2) for k in 0:(K ÷ 2)]
    w_sb = Float64[ws + (π - ws) * k / (K ÷ 2) for k in 0:(K ÷ 2)]

    # Symmetry multiplicity weights: center tap counted once, symmetric pairs counted twice
    mult = Float64[i == 1 ? 1.0 : 2.0 for i in 1:(M + 1)]
    rw_w = ones(Float64, M + 1)
    c_sol = zeros(Float64, M + 1)
    solver_used = :HiGHS

    for _ in 1:reweight_iters
        model = Model(HiGHS.Optimizer)
        set_silent(model)
        @variable(model, c[1:(M + 1)])
        @variable(model, u[1:(M + 1)] >= 0.0)
        @constraint(model, [i = 1:(M + 1)], c[i] <= u[i])
        @constraint(model, [i = 1:(M + 1)], -c[i] <= u[i])

        for w in w_pb
            row = _type1_cos_row(w, M)
            expr = sum(row[i] * c[i] for i in 1:(M + 1))
            @constraint(model, expr <= 1.0 + delta_p)
            @constraint(model, expr >= 1.0 - delta_p)
        end
        for w in w_sb
            row = _type1_cos_row(w, M)
            expr = sum(row[i] * c[i] for i in 1:(M + 1))
            @constraint(model, expr <= delta_s)
            @constraint(model, expr >= -delta_s)
        end

        @objective(model, Min, sum(mult[i] * rw_w[i] * u[i] for i in 1:(M + 1)))
        optimize!(model)
        st = termination_status(model)
        if !(st in (MOI.OPTIMAL, MOI.ALMOST_OPTIMAL))
            # Clean fallback to Clarabel LP
            m_fb = Model(Clarabel.Optimizer)
            set_silent(m_fb)
            @variable(m_fb, cf[1:(M + 1)])
            @variable(m_fb, uf[1:(M + 1)] >= 0.0)
            @constraint(m_fb, [i = 1:(M + 1)], cf[i] <= uf[i])
            @constraint(m_fb, [i = 1:(M + 1)], -cf[i] <= uf[i])
            for w in w_pb
                row = _type1_cos_row(w, M)
                expr = sum(row[i] * cf[i] for i in 1:(M + 1))
                @constraint(m_fb, expr <= 1.0 + delta_p)
                @constraint(m_fb, expr >= 1.0 - delta_p)
            end
            for w in w_sb
                row = _type1_cos_row(w, M)
                expr = sum(row[i] * cf[i] for i in 1:(M + 1))
                @constraint(m_fb, expr <= delta_s)
                @constraint(m_fb, expr >= -delta_s)
            end
            @objective(m_fb, Min, sum(mult[i] * rw_w[i] * uf[i] for i in 1:(M + 1)))
            optimize!(m_fb)
            termination_status(m_fb) in (MOI.OPTIMAL, MOI.ALMOST_OPTIMAL) ||
                throw(ErrorException("Baran sparse LP infeasible for given delta_p=$delta_p, delta_s=$delta_s"))
            c_sol = value.(cf)
            solver_used = :Clarabel
        else
            c_sol = value.(c)
        end

        for i in 1:(M + 1)
            rw_w[i] = 1.0 / (abs(c_sol[i]) + eps_rw)
        end
    end

    # Prune near-zero taps and perform debiased Chebyshev refit on active support
    peak = max(maximum(abs, c_sol), 1e-12)
    active_c = findall(x -> abs(x) >= prune_tol * peak, c_sol)
    if !(1 in active_c)
        pushfirst!(active_c, 1)
    end

    m_refit = Model(HiGHS.Optimizer)
    set_silent(m_refit)
    @variable(m_refit, ca[1:length(active_c)])
    @variable(m_refit, t_err >= 0.0)
    @objective(m_refit, Min, t_err)
    for w in w_pb
        row = _type1_cos_row(w, M)
        expr = sum(row[active_c[j]] * ca[j] for j in eachindex(active_c))
        @constraint(m_refit, expr - 1.0 <= t_err * delta_p)
        @constraint(m_refit, 1.0 - expr <= t_err * delta_p)
    end
    for w in w_sb
        row = _type1_cos_row(w, M)
        expr = sum(row[active_c[j]] * ca[j] for j in eachindex(active_c))
        @constraint(m_refit, expr <= t_err * delta_s)
        @constraint(m_refit, -expr <= t_err * delta_s)
    end
    optimize!(m_refit)
    if termination_status(m_refit) in (MOI.OPTIMAL, MOI.ALMOST_OPTIMAL)
        c_final = zeros(Float64, M + 1)
        ca_val = value.(ca)
        for (j, idx) in enumerate(active_c)
            c_final[idx] = ca_val[j]
        end
        c_sol = c_final
    else
        for i in 1:(M + 1)
            if !(i in active_c)
                c_sol[i] = 0.0
            end
        end
    end

    h = _recover_type1_taps(c_sol)
    active_idx = findall(x -> x != 0.0, h)
    pb_err, sb_err = _realized_band_errors(h, wp, ws; n_dense=max(16 * n_taps, 2048))
    return SparseLPResult(
        h,
        active_idx,
        n_taps,
        length(active_idx),
        1.0 - length(active_idx) / n_taps,
        pb_err,
        sb_err,
        solver_used,
    )
end

"""
    design_fwl_fir_milp(n_taps, wp, ws, qfmt::QFormatSpec; pb_weight=1.0, sb_weight=1.0,
                        time_limit_sec=10.0, n_grid=0) -> FWLMILPResult

Exact Finite Word-Length (FWL) Type-I linear-phase FIR MILP (Kodek 1980; modern FWL context: Kodek 2024, DSP 144:104275, DOI 10.1016/j.dsp.2023.104275)
formulated as a Type-I integer linear program over `JuMP + HiGHS`. Optimizes signed two's-complement integer coefficients directly inside
`[-2^(W-1), 2^(W-1)-1]`. If MILP exceeds `time_limit_sec` without a feasible incumbent, falls back
cleanly to `Clarabel` continuous minimax LP + convergent round-half-to-even + dense revalidation.
"""
function design_fwl_fir_milp(
    n_taps::Int,
    wp::Float64,
    ws::Float64,
    qfmt::QFormatSpec;
    pb_weight::Float64=1.0,
    sb_weight::Float64=1.0,
    time_limit_sec::Float64=10.0,
    n_grid::Int=0,
)::FWLMILPResult
    isodd(n_taps) && n_taps >= 5 || throw(ArgumentError("Type-I FWL MILP requires odd n_taps >= 5"))
    0.0 < wp < ws < π || throw(ArgumentError("Require 0 < wp < ws < pi"))

    M = (n_taps - 1) >> 1
    K = max(n_grid, 12 * n_taps, 192)
    w_pb = Float64[wp * k / (K ÷ 2) for k in 0:(K ÷ 2)]
    w_sb = Float64[ws + (π - ws) * k / (K ÷ 2) for k in 0:(K ÷ 2)]

    scale = ldexp(1.0, qfmt.frac_bits)
    inv_scale = inv(scale)
    lo_int = -(Int64(1) << (qfmt.total_bits - 1))
    hi_int = (Int64(1) << (qfmt.total_bits - 1)) - Int64(1)

    model = Model(HiGHS.Optimizer)
    set_silent(model)
    set_time_limit_sec(model, time_limit_sec)
    @variable(model, Float64(lo_int) <= cint[1:(M + 1)] <= Float64(hi_int), Int)
    @variable(model, delta >= 0.0)
    @objective(model, Min, delta)

    for w in w_pb
        row = _type1_cos_row(w, M)
        expr = sum((row[i] * inv_scale) * cint[i] for i in 1:(M + 1))
        @constraint(model, pb_weight * (expr - 1.0) <= delta)
        @constraint(model, pb_weight * (1.0 - expr) <= delta)
    end
    for w in w_sb
        row = _type1_cos_row(w, M)
        expr = sum((row[i] * inv_scale) * cint[i] for i in 1:(M + 1))
        @constraint(model, sb_weight * expr <= delta)
        @constraint(model, -sb_weight * expr <= delta)
    end

    optimize!(model)
    st = termination_status(model)
    has_incumbent = has_values(model) && primal_status(model) in (MOI.FEASIBLE_POINT, MOI.NEARLY_FEASIBLE_POINT)

    if has_incumbent && st in (MOI.OPTIMAL, MOI.TIME_LIMIT, MOI.SOLUTION_LIMIT)
        c_int = Int64[round(Int64, value(cint[i])) for i in 1:(M + 1)]
        c_flt = Float64[Float64(v) * inv_scale for v in c_int]
        h_q = _recover_type1_taps(c_flt)
        h_int = Vector{Int64}(undef, n_taps)
        h_int[M + 1] = c_int[1]
        for m in 1:M
            h_int[M + 1 - m] = c_int[m + 1]
            h_int[M + 1 + m] = c_int[m + 1]
        end
        pb_e, sb_e = _realized_band_errors(h_q, wp, ws; n_dense=max(16 * n_taps, 2048))
        return FWLMILPResult(
            h_q,
            h_int,
            qfmt,
            Float64(objective_value(model)),
            pb_e,
            sb_e,
            :HiGHS,
            false,
            string(st),
        )
    end

    # Clean Clarabel continuous minimax LP fallback + convergent round-half-to-even
    fb = design_minimax_lp_type1(n_taps, wp, ws; pb_weight=pb_weight, sb_weight=sb_weight, n_grid=n_grid)
    h_q, h_int = quantize_qmn(fb.taps, qfmt)
    pb_e, sb_e = _realized_band_errors(h_q, wp, ws; n_dense=max(16 * n_taps, 2048))
    return FWLMILPResult(
        h_q,
        h_int,
        qfmt,
        max(pb_weight * pb_e, sb_weight * sb_e),
        pb_e,
        sb_e,
        :Clarabel,
        true,
        fb.status,
    )
end

"""
    design_minimax_lp_type1(n_taps, wp, ws; pb_weight=1.0, sb_weight=1.0, n_grid=0) -> (taps, delta, status)

Continuous Type-I weighted minimax lowpass as an LP over `JuMP + Clarabel` on `max(n_grid, 12 n_taps, 192)`
grid points: no exchange iterations, so it stays robust at orders where Float64 Remez breaks down.
"""
function design_minimax_lp_type1(
    n_taps::Int,
    wp::Real,
    ws::Real;
    pb_weight::Real=1.0,
    sb_weight::Real=1.0,
    n_grid::Int=0,
)
    isodd(n_taps) && n_taps >= 3 || throw(ArgumentError("Type-I minimax LP requires odd n_taps >= 3"))
    0.0 < wp < ws < π || throw(ArgumentError("Require 0 < wp < ws < pi"))
    M = (n_taps - 1) >> 1
    K = max(n_grid, 12 * n_taps, 192)
    m_fb = Model(Clarabel.Optimizer)
    set_silent(m_fb)
    @variable(m_fb, cf[1:(M + 1)])
    @variable(m_fb, d_fb >= 0.0)
    @objective(m_fb, Min, d_fb)
    for k in 0:(K ÷ 2), (w, target, wt) in ((wp * k / (K ÷ 2), 1.0, pb_weight), (ws + (π - ws) * k / (K ÷ 2), 0.0, sb_weight))
        row = _type1_cos_row(Float64(w), M)
        expr = sum(row[i] * cf[i] for i in 1:(M + 1))
        @constraint(m_fb, wt * (expr - target) <= d_fb)
        @constraint(m_fb, wt * (target - expr) <= d_fb)
    end
    optimize!(m_fb)
    return (taps=_recover_type1_taps(value.(cf)), delta=value(d_fb), status=string(termination_status(m_fb)))
end

end # module SparseAndFWL
