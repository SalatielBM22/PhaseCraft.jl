# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Sparse FPGA 4-Objective Multi-Objective Optimizer (NSGA-II + Sobol QMC + BLAS=1)

struct SparseFPGACandidate
    x::Vector{Float64}
    sparse::SparseConvexResult
    objectives::Vector{Float64}  # [erb_rms_db, max_gd_ms, mmacs_per_sec, n_taps_eff]
    constraints::Vector{Float64} # [erb_err, gd, preringing, true_peak, min_order]
    feasible::Bool
    erb_rms_err_db::Float64
    max_band_err_db::Float64
    max_gd_ms::Float64
    mean_gd_ms::Float64
    preringing_db::Float64
    true_peak_dbtp::Float64
    baseline_erb_rms_db::Float64
    erb_improvement_db::Float64
end

struct SparseFPGAMOOResult
    algorithm::Symbol
    seed::UInt64
    blas_threads_in_worker::Int
    fftl_threads_in_worker::Int
    all_F::Matrix{Float64}
    feasible_mask::BitVector
    pareto_indices::Vector{Int}
    pareto_F::Matrix{Float64}
    pareto_candidates::Vector{SparseFPGACandidate}
    hv_ref_point::Vector{Float64}
    hypervolume::Float64
    mcdm::MCDMReport
    winner::SparseFPGACandidate
    elapsed_s::Float64
end

"""
    run_sparse_fpga_moo(spec; pop_size=36, f_calls_limit=360, seed=spec.seed, mcdm_weights=[0.30, 0.30, 0.25, 0.15])

Constrained 4-objective metaheuristic optimization coupling Reweighted-L1 Convex Sparse FIR
synthesis with FPGA MAC/s minimization, minimum group delay, and minimum effective tap count.
"""
function run_sparse_fpga_moo(
    spec::FIRDesignSpec;
    pop_size::Int=36,
    f_calls_limit::Int=360,
    seed::UInt64=spec.seed,
    mcdm_weights::Vector{Float64}=[0.30, 0.30, 0.25, 0.15],
)::SparseFPGAMOOResult
    validate_spec(spec)
    t0 = time()
    c = spec.constraints
    n_fft = max(8192, next_pow2(8 * c.n_max))
    n_fft_tp = 4 * n_fft

    freqs = Float64[(k - 1) * c.fs_hz / n_fft for k in 1:((n_fft >> 1) + 1)]
    meas_sm = Synthesis.apply_smoothing(spec.measured.freqs_hz, spec.measured.mag_db, spec.eq_policy)
    meas_db = makima_interp(spec.measured.freqs_hz, meas_sm, freqs)
    targ_db = makima_interp(spec.target.freqs_hz, spec.target.mag_db, freqs)
    erb_w = compute_erb_weights(freqs, c.band_low_hz, c.band_high_hz)
    band_mask = Bool[c.band_low_hz <= f <= c.band_high_hz for f in freqs]
    stop_start = c.band_high_hz + 0.625 * max(0.5 * c.fs_hz - c.band_high_hz, 1.0)
    stop_mask = Bool[f >= stop_start for f in freqs]

    w_sum = sum(erb_w[k] for k in eachindex(freqs) if band_mask[k])
    off0 = sum(erb_w[k] * (meas_db[k] - targ_db[k]) for k in eachindex(freqs) if band_mask[k]) / max(w_sum, 1e-12)
    base_erb = sqrt(sum(erb_w[k] * ((meas_db[k] - off0) - targ_db[k])^2 for k in eachindex(freqs) if band_mask[k]) / max(w_sum, 1e-12))

    n_slots = max(Threads.maxthreadid(), 1)
    workers = [EvalWorkerBuffer(n_fft, n_fft_tp) for _ in 1:n_slots]

    lb = Float64[0.0, -6.0, 0.00015, -2.0, -4.0]
    ub = Float64[1.0, -1.5, 0.060, 1.2, 0.0]
    bounds = BoxConstrainedSpace(lb=lb, ub=ub)

    function eval_one(x_vec::AbstractVector{Float64}, buf::EvalWorkerBuffer)::SparseFPGACandidate
        n_lo = max(13, c.n_min)
        N = round(Int, n_lo + clamp(x_vec[1], 0.0, 1.0) * (c.n_max - n_lo))
        lam = 10.0^clamp(x_vec[2], -6.0, -1.5)
        pr = clamp(x_vec[3], 0.00015, 0.060)
        bscale = 10.0^clamp(x_vec[4], -2.0, 1.2)
        gtrim = clamp(x_vec[5], -4.0, 0.0)

        sp = convex_sparse_fir_fista(
            spec,
            buf.ws,
            N;
            lambda_l1=lam,
            prune_rel=pr,
            reweight_iters=3,
            fista_iters=(N > 128 ? 65 : 100),
            min_active_taps=9,
            min_effective_order=8,
            beta_scale=bscale,
            hf_rolloff_db=0.0,
            gain_trim_db=gtrim,
        )

        eval_freq_response!(buf.H_buf, buf.ws, sp.taps_q17)
        group_delay_samples!(buf.gd_buf, buf.ws, sp.taps_q17)
        compute_metrics_hot!(
            buf.metrics_buf,
            buf.H_buf,
            buf.gd_buf,
            sp.taps_q17,
            meas_db,
            targ_db,
            erb_w,
            band_mask,
            stop_mask,
            c.fs_hz,
        )

        erb_rms = buf.metrics_buf[1]
        max_band_err = buf.metrics_buf[2]
        max_gd_ms = buf.metrics_buf[3]
        pre_db = buf.metrics_buf[4]
        max_gain_db = buf.metrics_buf[5]
        tp_dbtp = compute_true_peak_4x_dbtp!(buf, sp.taps_q17, max_gain_db)

        gd_sum = 0.0
        gd_cnt = 0
        @inbounds for k in eachindex(freqs)
            if band_mask[k]
                gd_sum += buf.gd_buf[k]
                gd_cnt += 1
            end
        end
        mean_gd_ms = gd_cnt > 0 ? (gd_sum / gd_cnt / c.fs_hz) * 1000.0 : 0.0

        mmacs_s = sp.macs_per_sec / 1e6
        g = Float64[
            erb_rms - c.max_band_error_db,
            max_gd_ms - c.max_group_delay_ms,
            pre_db - c.max_preringing_db,
            tp_dbtp - c.max_true_peak_dbtp,
            9.0 - Float64(sp.n_taps_effective),
        ]
        feas = all(<=(0.0), g)
        f = Float64[erb_rms, max_gd_ms, mmacs_s, Float64(sp.n_taps_effective)]

        return SparseFPGACandidate(
            collect(Float64, x_vec),
            sp,
            f,
            g,
            feas,
            erb_rms,
            max_band_err,
            max_gd_ms,
            mean_gd_ms,
            pre_db,
            tp_dbtp,
            base_erb,
            base_erb - erb_rms,
        )
    end

    blas_obs = Ref{Int}(0)
    prev_blas = BLAS.get_num_threads()

    function f_batch(X::AbstractMatrix)
        n = size(X, 1)
        F = Matrix{Float64}(undef, n, 4)
        G = Matrix{Float64}(undef, n, 5)
        H = zeros(Float64, n, 0)
        blas_obs[] = BLAS.get_num_threads()
        Threads.@threads for i in 1:n
            tid = clamp(Threads.threadid(), 1, length(workers))
            ev = eval_one(@view(X[i, :]), workers[tid])
            @inbounds for j in 1:4
                F[i, j] = ev.objectives[j]
            end
            @inbounds for j in 1:5
                G[i, j] = ev.constraints[j]
            end
        end
        return F, G, H
    end

    opts = Options(
        f_calls_limit=f_calls_limit,
        parallel_evaluation=true,
        seed=Int(seed % UInt64(typemax(Int32))),
        store_convergence=false,
        debug=false,
    )
    alg = NSGA2(; N=pop_size, options=opts)

    seq = SobolSeq(lb, ub)
    Sobol.next!(seq)
    X_sobol = Matrix{Float64}(undef, min(pop_size, 24), length(lb))
    for i in 1:size(X_sobol, 1)
        pt = Sobol.next!(seq)
        X_sobol[i, :] .= pt
    end

    res = try
        BLAS.set_num_threads(1)
        Metaheuristics.set_user_solutions!(alg, X_sobol, x -> begin
            ev = eval_one(x, workers[1])
            return (ev.objectives, ev.constraints, Float64[])
        end)
        optimize(f_batch, bounds, alg)
    finally
        BLAS.set_num_threads(prev_blas)
    end

    pop = res.population
    n_pop = length(pop)
    all_F = Matrix{Float64}(undef, n_pop, 4)
    cands = Vector{SparseFPGACandidate}(undef, n_pop)
    feas_mask = BitVector(undef, n_pop)
    for i in 1:n_pop
        ev = eval_one(Float64.(pop[i].x), workers[1])
        cands[i] = ev
        all_F[i, :] .= ev.objectives
        feas_mask[i] = ev.feasible
    end

    feas_idx = findall(feas_mask)
    pool_idx = isempty(feas_idx) ? [argmin([sum(max.(0.0, cands[i].constraints)) for i in 1:n_pop])] : feas_idx
    nd_local = filter_nondominated(all_F[pool_idx, :])
    pareto_indices = pool_idx[nd_local]
    pareto_F = all_F[pareto_indices, :]
    pareto_cands = cands[pareto_indices]

    ref_pt = Float64[
        max(c.max_band_error_db * 1.5, base_erb + 1.0),
        c.max_group_delay_ms * 1.5 + 0.5,
        Float64(c.n_max) * c.fs_hz / 1e6 * 1.1,
        Float64(c.n_max) * 1.1 + 5.0,
    ]
    valid_hv = [all(pareto_F[i, j] < ref_pt[j] for j in 1:4) for i in 1:size(pareto_F, 1)]
    hv_val = (!isempty(feas_idx) && any(valid_hv)) ? Metaheuristics.PerformanceIndicators.hypervolume(pareto_F[valid_hv, :], ref_pt) : 0.0

    mcdm = run_mcdm_selection(pareto_F, mcdm_weights; obj_uncertainties=[0.02, 0.01, 0.048, 1.0])
    winner = pareto_cands[mcdm.consensus_idx]

    return SparseFPGAMOOResult(
        :NSGA2,
        seed,
        blas_obs[],
        1,
        all_F,
        feas_mask,
        pareto_indices,
        pareto_F,
        pareto_cands,
        ref_pt,
        hv_val,
        mcdm,
        winner,
        time() - t0,
    )
end
