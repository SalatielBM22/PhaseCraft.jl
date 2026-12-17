# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Constrained Multi-Objective FIR Optimization Runner (Metaheuristics.jl + Sobol QMC + BLAS=1 Guard)

struct CandidateEval
    x::Vector{Float64}
    n_taps::Int
    phase_class::PhaseClass
    phase_alpha::Float64
    kaiser_beta::Float64
    beta_scale::Float64
    hf_rolloff_db::Float64
    gain_trim_db::Float64
    taps::Vector{Float64}
    taps_q::Vector{Float64}
    objectives::Vector{Float64}
    constraints::Vector{Float64}
    feasible::Bool
    erb_rms_err_db::Float64
    max_band_err_db::Float64
    max_gd_ms::Float64
    preringing_db::Float64
    true_peak_dbtp::Float64
    stopband_atten_db::Float64
    baseline_erb_rms_db::Float64
    erb_improvement_db::Float64
end

struct MOOResult
    algorithm::Symbol
    seed::UInt64
    n_objectives::Int
    blas_threads_in_worker::Int
    fftl_threads_in_worker::Int
    spectral_backend::Symbol         # backend that ran (:auto resolved): :threads or :batched
    all_X::Matrix{Float64}
    all_F::Matrix{Float64}
    all_G::Matrix{Float64}
    feasible_mask::BitVector
    pareto_indices::Vector{Int}
    pareto_F::Matrix{Float64}
    pareto_candidates::Vector{CandidateEval}
    hv_ref_point::Vector{Float64}
    hypervolume::Float64
    igd_plus::Float64
    mcdm::MCDMReport
    winner::CandidateEval
    elapsed_s::Float64
end

function decode_decision_vector(x::AbstractVector{Float64}, spec::FIRDesignSpec)
    c = spec.constraints
    n_raw = round(Int, c.n_min + clamp(x[1], 0.0, 1.0) * (c.n_max - c.n_min))
    n_taps = isodd(n_raw) ? n_raw : (n_raw + 1 <= c.n_max ? n_raw + 1 : max(c.n_min, n_raw - 1))

    n_pc = length(spec.phase_classes)
    pc_idx = clamp(floor(Int, clamp(x[2], 0.0, 0.999999) * n_pc) + 1, 1, n_pc)
    phase_class = spec.phase_classes[pc_idx]

    phase_alpha = clamp(x[3], 0.0, 1.0)
    kaiser_beta = clamp(x[4], 2.0, 11.0)
    beta_scale = 10.0^clamp(x[5], -1.5, 1.5)
    hf_rolloff_db = clamp(x[6], 0.0, 96.0)
    gain_trim_db = clamp(x[7], -6.0, 0.0)
    return (
        n_taps=n_taps,
        phase_class=phase_class,
        phase_alpha=phase_alpha,
        kaiser_beta=kaiser_beta,
        beta_scale=beta_scale,
        hf_rolloff_db=hf_rolloff_db,
        gain_trim_db=gain_trim_db,
    )
end

struct _PrecomputedGrid
    freqs::Vector{Float64}
    meas_db::Vector{Float64}
    targ_db::Vector{Float64}
    erb_weights::Vector{Float64}
    band_mask::Vector{Bool}
    stop_mask::Vector{Bool}
    baseline_erb_rms_db::Float64
end

function _build_eval_grid(spec::FIRDesignSpec, n_fft::Int)::_PrecomputedGrid
    c = spec.constraints
    n_rfft = (n_fft >> 1) + 1
    freqs = Float64[(k - 1) * c.fs_hz / n_fft for k in 1:n_rfft]
    eq = spec.eq_policy
    meas_raw_sm = if eq.smoothing_mode == SMOOTH_ERB
        smooth_erb(spec.measured.freqs_hz, spec.measured.mag_db)
    elseif eq.smoothing_mode == SMOOTH_FRAC_OCTAVE
        smooth_fractional_octave(spec.measured.freqs_hz, spec.measured.mag_db, eq.smoothing_fraction)
    elseif eq.smoothing_mode == SMOOTH_FDW
        smooth_fdw(spec.measured.freqs_hz, spec.measured.mag_db; cycles=eq.fdw_cycles)
    else
        copy(spec.measured.mag_db)
    end
    meas_db = makima_interp(spec.measured.freqs_hz, meas_raw_sm, freqs)
    targ_db = makima_interp(spec.target.freqs_hz, spec.target.mag_db, freqs)
    erb_w = compute_erb_weights(freqs, c.band_low_hz, c.band_high_hz)
    band_mask = Bool[c.band_low_hz <= f <= c.band_high_hz for f in freqs]
    stop_start = c.band_high_hz + 0.625 * max(0.5 * c.fs_hz - c.band_high_hz, 1.0)
    stop_mask = Bool[f >= stop_start for f in freqs]

    w_sum = 0.0
    off_num = 0.0
    for k in 1:n_rfft
        if band_mask[k]
            w_sum += erb_w[k]
            off_num += erb_w[k] * (meas_db[k] - targ_db[k])
        end
    end
    mean_off = w_sum > 0.0 ? off_num / w_sum : 0.0
    err2 = 0.0
    for k in 1:n_rfft
        if band_mask[k]
            e = (meas_db[k] - mean_off) - targ_db[k]
            err2 += erb_w[k] * e * e
        end
    end
    base_rms = w_sum > 0.0 ? sqrt(err2 / w_sum) : 0.0
    return _PrecomputedGrid(freqs, meas_db, targ_db, erb_w, band_mask, stop_mask, base_rms)
end

"""
    score_quantized_taps(taps_q, spec, buf, pgrid) -> NamedTuple

Realized metrics of quantized taps on the MOO evaluation grid and the hard constraints
`g = [erb - max_band_error, gd - max_gd, preringing - max_pre, true_peak - max_tp, min_atten - atten] <= 0`
(shared by `evaluate_candidate` and the memetic polish so both judge candidates identically).
"""
function score_quantized_taps(taps_q::Vector{Float64}, spec::FIRDesignSpec, buf::EvalWorkerBuffer, pgrid::_PrecomputedGrid;
    spectra_ready::Bool=false)
    if !spectra_ready # the batched MOO backend has already written buf.H_buf / buf.gd_buf
        eval_freq_response!(buf.H_buf, buf.ws, taps_q)
        group_delay_samples!(buf.gd_buf, buf.ws, taps_q)
    end
    compute_metrics_hot!(buf.metrics_buf, buf.H_buf, buf.gd_buf, taps_q, pgrid.meas_db, pgrid.targ_db,
        pgrid.erb_weights, pgrid.band_mask, pgrid.stop_mask, spec.constraints.fs_hz)
    m = buf.metrics_buf
    tp = compute_true_peak_4x_dbtp!(buf, taps_q, m[5])
    c = spec.constraints
    g = Float64[m[1] - c.max_band_error_db, m[3] - c.max_group_delay_ms, m[4] - c.max_preringing_db,
        tp - c.max_true_peak_dbtp, c.min_stopband_atten_db - m[6]]
    return (erb=m[1], max_band=m[2], gd=m[3], pre=m[4], tp=tp, stop=m[6], g=g, feasible=all(<=(0.0), g))
end

# Synthesis half of evaluate_candidate: decoded parameters, gain-trimmed f64 taps and quantized taps
function _synthesize_candidate(x::AbstractVector{Float64}, spec::FIRDesignSpec, buf::EvalWorkerBuffer)
    p = decode_decision_vector(x, spec)
    res = synthesize_fir(
        spec,
        buf.ws,
        p.phase_class,
        p.n_taps;
        beta_scale=p.beta_scale,
        phase_alpha=p.phase_alpha,
        kaiser_beta=p.kaiser_beta,
        hf_rolloff_db=p.hf_rolloff_db,
        use_wls_qr=false,
    )
    taps = copy(res.taps)
    if p.gain_trim_db < 0.0
        taps .*= 10.0^(p.gain_trim_db / 20.0)
    end
    return p, taps, quantize_taps(taps, spec.constraints.quantization)
end

function evaluate_candidate(
    x::AbstractVector{Float64},
    spec::FIRDesignSpec,
    buf::EvalWorkerBuffer,
    pgrid::_PrecomputedGrid;
    n_objectives::Int=3,
    syn=_synthesize_candidate(x, spec, buf),
    spectra_ready::Bool=false,
)::CandidateEval
    p, taps, taps_q = syn
    sc = score_quantized_taps(taps_q, spec, buf, pgrid; spectra_ready=spectra_ready)
    erb_rms, max_band_err, max_gd_ms, pre_db, tp_dbtp, stop_atten_db, g, feasible =
        sc.erb, sc.max_band, sc.gd, sc.pre, sc.tp, sc.stop, sc.g, sc.feasible

    f = if n_objectives == 4
        Float64[erb_rms, max_gd_ms, Float64(p.n_taps), pre_db + 140.0]
    else
        Float64[erb_rms, max_gd_ms, Float64(p.n_taps)]
    end

    return CandidateEval(
        collect(Float64, x),
        p.n_taps,
        p.phase_class,
        p.phase_alpha,
        p.kaiser_beta,
        p.beta_scale,
        p.hf_rolloff_db,
        p.gain_trim_db,
        taps,
        taps_q,
        f,
        g,
        feasible,
        erb_rms,
        max_band_err,
        max_gd_ms,
        pre_db,
        tp_dbtp,
        stop_atten_db,
        pgrid.baseline_erb_rms_db,
        pgrid.baseline_erb_rms_db - erb_rms,
    )
end

function _sobol_initial_matrix(lb::Vector{Float64}, ub::Vector{Float64}, n_pts::Int)::Matrix{Float64}
    d = length(lb)
    seq = SobolSeq(lb, ub)
    Sobol.next!(seq)
    X = Matrix{Float64}(undef, n_pts, d)
    for i in 1:n_pts
        pt = Sobol.next!(seq)
        for j in 1:d
            X[i, j] = pt[j]
        end
    end
    return X
end

"""
    run_moo_compiler(spec; algorithm=:NSGA2, pop_size=40, f_calls_limit=320, n_objectives=3,
                     mcdm_weights=nothing, seed=spec.seed, hv_ref_point=nothing, ref_front=nothing,
                     spectral_backend=:threads, array_type=Matrix) -> MOOResult

Execute constrained multi-objective FIR compilation using `Metaheuristics.jl` (`NSGA2`, `SMS_EMOA`,
`NSGA3`, `CCMO`, `ECA`, `SHADE`) with Sobol QMC initialization and `BLAS.set_num_threads(1)` isolation.
`spectral_backend = :batched` (or `:auto` once `pop_size * n_fft >= 2^18`) evaluates each generation's
spectra and group delays with one `BatchedSpectralPlan` (`array_type` storage) instead of per-candidate FFTs;
the metrics still come from the same `compute_metrics_hot!`.
"""
function run_moo_compiler(
    spec::FIRDesignSpec;
    algorithm::Symbol=:NSGA2,
    pop_size::Int=40,
    f_calls_limit::Int=320,
    n_objectives::Int=3,
    mcdm_weights::Union{Nothing, Vector{Float64}}=nothing,
    seed::UInt64=spec.seed,
    hv_ref_point::Union{Nothing, Vector{Float64}}=nothing,
    ref_front::Union{Nothing, Matrix{Float64}}=nothing,
    spectral_backend::Symbol=:threads,
    array_type::Type=Matrix,
)::MOOResult
    validate_spec(spec)
    spectral_backend in (:threads, :batched, :auto) ||
        throw(ArgumentError("spectral_backend must be :threads, :batched or :auto (got :$spectral_backend)"))
    t0 = time()

    c = spec.constraints
    n_fft = max(2048, next_pow2(4 * c.n_max))
    n_fft_tp = 4 * n_fft
    pgrid = _build_eval_grid(spec, n_fft)

    n_slots = max(Threads.maxthreadid(), 1)
    workers = [EvalWorkerBuffer(n_fft, n_fft_tp) for _ in 1:n_slots]
    batched = spectral_backend == :batched || (spectral_backend == :auto && pop_size * n_fft >= (1 << 18))
    plans = Dict{Int, Any}() # generation size -> (plan, H, gd)
    worker() = workers[clamp(Threads.threadid(), 1, length(workers))]

    function eval_population(X::AbstractMatrix)
        n = size(X, 1)
        evs = Vector{CandidateEval}(undef, n)
        if !batched
            Threads.@threads for i in 1:n
                evs[i] = evaluate_candidate(@view(X[i, :]), spec, worker(), pgrid; n_objectives=n_objectives)
            end
            return evs
        end
        syn = Vector{Any}(undef, n)
        Threads.@threads for i in 1:n
            syn[i] = _synthesize_candidate(@view(X[i, :]), spec, worker())
        end
        T = zeros(Float64, maximum(length(s[3]) for s in syn), n) # zero tail padding leaves H and gd unchanged
        for i in 1:n
            T[1:length(syn[i][3]), i] .= syn[i][3]
        end
        plan, H, gd = get!(plans, n) do
            pl = BatchedSpectralPlan(n_fft, n; array_type=array_type)
            (pl, similar(pl.buf, ComplexF64, pl.n_rfft, n), similar(pl.buf, Float64, pl.n_rfft, n))
        end
        eval_batch_freq_and_gd!(H, gd, plan, plan.backend == :device ? array_type(T) : T)
        Hh, gh = Array(H), Array(gd)
        Threads.@threads for i in 1:n
            buf = worker()
            copyto!(buf.H_buf, view(Hh, :, i))
            copyto!(buf.gd_buf, view(gh, :, i))
            evs[i] = evaluate_candidate(@view(X[i, :]), spec, buf, pgrid; n_objectives=n_objectives, syn=syn[i], spectra_ready=true)
        end
        return evs
    end

    hf_lo = max(0.0, c.min_stopband_atten_db * 1.2)
    hf_hi = max(54.0, c.min_stopband_atten_db * 3.0)
    lb = Float64[0.0, 0.0, 0.0, 2.0, -1.5, hf_lo, -6.0]
    ub = Float64[1.0, 1.0, 1.0, 11.0, 1.5, hf_hi, 0.0]
    bounds = BoxConstrainedSpace(lb=lb, ub=ub)

    weights = if mcdm_weights === nothing
        n_objectives == 4 ? [0.45, 0.25, 0.15, 0.15] : [0.55, 0.25, 0.20]
    else
        copy(mcdm_weights)
    end

    ref_pt = if hv_ref_point !== nothing
        copy(hv_ref_point)
    elseif n_objectives == 4
        Float64[
            max(c.max_band_error_db * 1.5, pgrid.baseline_erb_rms_db + 2.0),
            c.max_group_delay_ms * 1.5 + 1.0,
            Float64(c.n_max) * 1.1 + 10.0,
            145.0,
        ]
    else
        Float64[
            max(c.max_band_error_db * 1.5, pgrid.baseline_erb_rms_db + 2.0),
            c.max_group_delay_ms * 1.5 + 1.0,
            Float64(c.n_max) * 1.1 + 10.0,
        ]
    end

    blas_observed = Ref{Int}(0)
    prev_blas = BLAS.get_num_threads()

    function f_batch_moo(X::AbstractMatrix)
        n = size(X, 1)
        F = Matrix{Float64}(undef, n, n_objectives)
        G = Matrix{Float64}(undef, n, 5)
        H = zeros(Float64, n, 0)
        blas_observed[] = BLAS.get_num_threads()
        for (i, ev) in enumerate(eval_population(X))
            @inbounds for j in 1:n_objectives
                F[i, j] = ev.objectives[j]
            end
            @inbounds for j in 1:5
                G[i, j] = ev.constraints[j]
            end
        end
        return F, G, H
    end

    function f_batch_so(X::AbstractMatrix)
        n = size(X, 1)
        F = Vector{Float64}(undef, n)
        G = Matrix{Float64}(undef, n, 5)
        H = zeros(Float64, n, 0)
        blas_observed[] = BLAS.get_num_threads()
        for (i, ev) in enumerate(eval_population(X))
            sc = 0.0
            for j in 1:n_objectives
                sc += weights[j] * (ev.objectives[j] / max(ref_pt[j], 1e-6))
            end
            F[i] = sc
            @inbounds for j in 1:5
                G[i, j] = ev.constraints[j]
            end
        end
        return F, G, H
    end

    is_so = algorithm in (:ECA, :SHADE)
    opts = Options(
        f_calls_limit=f_calls_limit,
        parallel_evaluation=true,
        seed=Int(seed % UInt64(typemax(Int32))),
        store_convergence=false,
        debug=false,
    )

    alg = if algorithm == :NSGA2
        NSGA2(; N=pop_size, options=opts)
    elseif algorithm == :SMS_EMOA
        SMS_EMOA(; N=pop_size, options=opts)
    elseif algorithm == :NSGA3
        NSGA3(; N=pop_size, options=opts)
    elseif algorithm == :CCMO
        CCMO(NSGA2(; N=pop_size, options=opts); options=opts)
    elseif algorithm == :ECA
        ECA(; N=pop_size, options=opts)
    elseif algorithm == :SHADE
        SHADE(; N=pop_size, options=opts)
    else
        throw(ArgumentError("Unsupported algorithm: $algorithm. Use :NSGA2, :SMS_EMOA, :NSGA3, :CCMO, :ECA, or :SHADE."))
    end

    X_sobol = _sobol_initial_matrix(lb, ub, min(pop_size, 32))

    res = try
        BLAS.set_num_threads(1)
        if !is_so && algorithm != :CCMO
            f_single_moo = (x_vec::AbstractVector) -> begin
                ev = evaluate_candidate(x_vec, spec, workers[1], pgrid; n_objectives=n_objectives)
                return (ev.objectives, ev.constraints, Float64[])
            end
            Metaheuristics.set_user_solutions!(alg, X_sobol, f_single_moo)
        end
        optimize(is_so ? f_batch_so : f_batch_moo, bounds, alg)
    finally
        BLAS.set_num_threads(prev_blas)
    end

    pop = res.population
    n_pop = length(pop)
    all_X = Matrix{Float64}(undef, n_pop, length(lb))
    all_F = Matrix{Float64}(undef, n_pop, n_objectives)
    all_G = Matrix{Float64}(undef, n_pop, 5)
    cands = Vector{CandidateEval}(undef, n_pop)
    feas_mask = BitVector(undef, n_pop)

    for i in 1:n_pop
        xi = Float64.(pop[i].x)
        ev = evaluate_candidate(xi, spec, workers[1], pgrid; n_objectives=n_objectives)
        cands[i] = ev
        all_X[i, :] .= xi
        all_F[i, :] .= ev.objectives
        all_G[i, :] .= ev.constraints
        feas_mask[i] = ev.feasible
    end

    feas_idx = findall(feas_mask)
    pool_idx = if !isempty(feas_idx)
        feas_idx
    else
        viols = [sum(max.(0.0, all_G[i, :])) for i in 1:n_pop]
        [argmin(viols)]
    end

    nd_local = filter_nondominated(all_F[pool_idx, :])
    pareto_indices = pool_idx[nd_local]
    pareto_F = all_F[pareto_indices, :]
    pareto_cands = cands[pareto_indices]

    hv_val = if !isempty(feas_idx) && size(pareto_F, 1) >= 1
        valid_hv = [all(pareto_F[i, j] < ref_pt[j] for j in 1:n_objectives) for i in 1:size(pareto_F, 1)]
        if any(valid_hv)
            Metaheuristics.PerformanceIndicators.hypervolume(pareto_F[valid_hv, :], ref_pt)
        else
            0.0
        end
    else
        0.0
    end

    igd_val = if ref_front !== nothing && size(pareto_F, 1) >= 1
        Metaheuristics.PerformanceIndicators.igd_plus(pareto_F, ref_front)
    else
        0.0
    end

    obj_u = n_objectives == 4 ? [0.02, 0.01, 1.0, 0.05] : [0.02, 0.01, 1.0]
    mcdm = run_mcdm_selection(pareto_F, weights; obj_uncertainties=obj_u)
    winner = pareto_cands[mcdm.consensus_idx]

    return MOOResult(
        algorithm,
        seed,
        n_objectives,
        blas_observed[],
        1,
        batched ? :batched : :threads,
        all_X,
        all_F,
        all_G,
        feas_mask,
        pareto_indices,
        pareto_F,
        pareto_cands,
        ref_pt,
        hv_val,
        igd_val,
        mcdm,
        winner,
        time() - t0,
    )
end
