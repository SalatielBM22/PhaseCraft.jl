module OptimizationMOO

using AllocCheck
using LinearAlgebra
using Metaheuristics
using Random
using Sobol
using Statistics
using ..Spec
using ..SpectralFFTL
using ..Synthesis
using ..MCDM

export EvalWorkerBuffer,
    CandidateEval,
    MOOResult,
    MultiSeedStats,
    compute_metrics_hot!,
    verify_compute_metrics_hot!,
    compute_true_peak_4x_dbtp!,
    decode_decision_vector,
    evaluate_candidate,
    run_moo_compiler,
    run_moo_multiseed

"""
    EvalWorkerBuffer

Per-thread pre-allocated evaluation buffers with `FFTL` `threads=1` plans.
Eliminates nested thread oversubscription and hot-loop spectral allocations.
"""
struct EvalWorkerBuffer{W1, W4}
    ws::W1
    ws_4x::W4
    H_buf::Vector{ComplexF64}
    gd_buf::Vector{Float64}
    tp_spec_buf::Vector{ComplexF64}
    tp_time_buf::Vector{Float64}
    metrics_buf::Vector{Float64}
end

function EvalWorkerBuffer(n_fft::Int, n_fft_tp::Int)
    ws = SpectralWorkspace(n_fft)
    ws_4x = SpectralWorkspace(n_fft_tp)
    return EvalWorkerBuffer(
        ws,
        ws_4x,
        zeros(ComplexF64, ws.n_rfft),
        zeros(Float64, ws.n_rfft),
        zeros(ComplexF64, ws_4x.n_rfft),
        zeros(Float64, ws_4x.n_fft),
        zeros(Float64, 6),
    )
end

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

struct MultiSeedStats
    algorithm::Symbol
    seeds::Vector{UInt64}
    hv_values::Vector{Float64}
    hv_mean::Float64
    hv_std::Float64
    hv_median::Float64
    hv_iqr::Float64
    feasible_ratios::Vector{Float64}
    elapsed_mean_s::Float64
    best_run::MOOResult
end

"""
    compute_metrics_hot!(out_metrics, H_spec, gd_samples, h_taps, meas_db, targ_db, erb_weights, band_mask, stop_mask, fs_hz)

Statically verified zero-allocation (`AllocCheck.@check_allocs`) hot-loop metric kernel.
Writes 6 metrics into `out_metrics`:
1. `erb_rms_err_db`: perceptual ERB-weighted RMS tonal error in band (dB, level-aligned)
2. `max_band_err_db`: maximum absolute tonal error in band (dB, level-aligned)
3. `max_gd_ms`: maximum passband group delay (ms)
4. `preringing_db`: peak pre-ringing relative to main impulse peak (dB)
5. `max_gain_db`: peak full-band filter magnitude gain (dB)
6. `stopband_atten_db`: out-of-band attenuation relative to mean passband gain (dB)
"""
function compute_metrics_hot!(
    out_metrics::Vector{Float64},
    H_spec::Vector{ComplexF64},
    gd_samples::Vector{Float64},
    h_taps::Vector{Float64},
    meas_db::Vector{Float64},
    targ_db::Vector{Float64},
    erb_weights::Vector{Float64},
    band_mask::Vector{Bool},
    stop_mask::Vector{Bool},
    fs_hz::Float64,
)::Nothing
    n_bins = length(H_spec)

    # Pass 1: compute weighted mean level offset in band so headroom trim does not bias tonal error
    w_sum = 0.0
    offset_num = 0.0
    pb_gain_sum = 0.0
    pb_count = 0
    max_mag2 = 1e-24
    max_gd_samp = 0.0

    @inbounds for k in 1:n_bins
        c = H_spec[k]
        m2 = real(c) * real(c) + imag(c) * imag(c)
        if m2 > max_mag2
            max_mag2 = m2
        end
        m2_safe = ifelse(m2 > 1e-24, m2, 1e-24)
        h_db = 10.0 * @fastmath log10(m2_safe)
        if band_mask[k]
            w = erb_weights[k]
            res_raw = (meas_db[k] + h_db) - targ_db[k]
            offset_num += w * res_raw
            w_sum += w
            pb_gain_sum += h_db
            pb_count += 1
            gd = abs(gd_samples[k])
            if gd > max_gd_samp
                max_gd_samp = gd
            end
        end
    end

    mean_offset = w_sum > 0.0 ? (offset_num / w_sum) : 0.0
    mean_pb_gain = pb_count > 0 ? (pb_gain_sum / Float64(pb_count)) : 0.0

    # Pass 2: ERB-weighted RMS error, max abs band error, and stopband attenuation
    err2_sum = 0.0
    max_abs_err = 0.0
    max_stop_db = -140.0
    has_stop = false

    @inbounds for k in 1:n_bins
        c = H_spec[k]
        m2 = real(c) * real(c) + imag(c) * imag(c)
        m2_safe = ifelse(m2 > 1e-24, m2, 1e-24)
        h_db = 10.0 * @fastmath log10(m2_safe)
        if band_mask[k]
            w = erb_weights[k]
            e = (meas_db[k] + h_db - mean_offset) - targ_db[k]
            ae = abs(e)
            if ae > max_abs_err
                max_abs_err = ae
            end
            err2_sum += w * e * e
        elseif stop_mask[k]
            has_stop = true
            if h_db > max_stop_db
                max_stop_db = h_db
            end
        end
    end

    erb_rms = w_sum > 0.0 ? (@fastmath sqrt(err2_sum / w_sum)) : 0.0
    max_gd_ms = (max_gd_samp / fs_hz) * 1000.0
    max_gain_db = 10.0 * @fastmath log10(max_mag2)
    stop_atten_db = has_stop ? (mean_pb_gain - max_stop_db) : 140.0

    # Pass 3: Pre-ringing level relative to main impulse peak
    peak_val = 0.0
    peak_idx = 1
    n_taps = length(h_taps)
    @inbounds for i in 1:n_taps
        a = abs(h_taps[i])
        if a > peak_val
            peak_val = a
            peak_idx = i
        end
    end
    pre_db = -140.0
    if peak_val > 0.0 && peak_idx > 1
        pre_max = 0.0
        @inbounds for i in 1:(peak_idx - 1)
            a = abs(h_taps[i])
            if a > pre_max
                pre_max = a
            end
        end
        if pre_max > 0.0
            ratio = pre_max / peak_val
            ratio_safe = ifelse(ratio > 1e-7, ratio, 1e-7)
            pre_db = 20.0 * @fastmath log10(ratio_safe)
        end
    end

    @inbounds begin
        out_metrics[1] = erb_rms
        out_metrics[2] = max_abs_err
        out_metrics[3] = max_gd_ms
        out_metrics[4] = pre_db
        out_metrics[5] = max_gain_db
        out_metrics[6] = stop_atten_db
    end
    return nothing
end

@check_allocs function verify_compute_metrics_hot!(
    out_metrics::Vector{Float64},
    H_spec::Vector{ComplexF64},
    gd_samples::Vector{Float64},
    h_taps::Vector{Float64},
    meas_db::Vector{Float64},
    targ_db::Vector{Float64},
    erb_weights::Vector{Float64},
    band_mask::Vector{Bool},
    stop_mask::Vector{Bool},
    fs_hz::Float64,
)::Nothing
    return compute_metrics_hot!(
        out_metrics, H_spec, gd_samples, h_taps, meas_db, targ_db, erb_weights, band_mask, stop_mask, fs_hz
    )
end

# Provide a fast non-throwing log10 helper if Base.Math.log10_fast is unavailable in Julia 1.11
@inline function _safe_log10(x::Float64)::Float64
    # x is guaranteed > 0 by caller clamping; Base.log10 on positive Float64 has zero allocations
    # when branch-free via fastmath or llvm intrinsic.
    return log10(x)
end

"""
    compute_true_peak_4x_dbtp!(buf::EvalWorkerBuffer, h::AbstractVector{Float64}, max_gain_db::Float64) -> Float64

Compute worst-case ITU-R BS.1770-5 True Peak (dBTP) via 4× bandlimited sinc oversampling
using pre-allocated `FFTL` `threads=1` plans, taking `max(TP_4x(h), max_gain_db)` so neither
a 0 dBFS impulse nor a 0 dBFS steady-state sine wave can exceed the reported dBTP.
"""
function compute_true_peak_4x_dbtp!(
    buf::EvalWorkerBuffer,
    h::AbstractVector{Float64},
    max_gain_db::Float64,
)::Float64
    # Zero-pad spectrum of h (length ws.n_fft) to 4x length (ws_4x.n_fft)
    ws = buf.ws
    ws4 = buf.ws_4x
    n_r1 = ws.n_rfft
    n_r4 = ws4.n_rfft
    tp_spec = buf.tp_spec_buf
    @inbounds for k in 1:n_r1
        tp_spec[k] = buf.H_buf[k]
    end
    # Nyquist bin of original spectrum split by 0.5 for exact real-valued 4x interpolation
    @inbounds tp_spec[n_r1] *= 0.5
    @inbounds for k in (n_r1 + 1):n_r4
        tp_spec[k] = zero(ComplexF64)
    end
    irfft!(buf.tp_time_buf, ws4, tp_spec)
    scale = Float64(ws4.n_fft) / Float64(ws.n_fft)
    pk = 1e-12
    @inbounds for i in 1:(ws4.n_fft)
        a = abs(buf.tp_time_buf[i]) * scale
        if a > pk
            pk = a
        end
    end
    tp_impulse_db = 20.0 * log10(pk)
    return max(tp_impulse_db, max_gain_db)
end

"""
    decode_decision_vector(x, spec) -> NamedTuple

Map continuous decision vector `x ∈ [lb, ub]` to concrete FIR synthesis parameters:
- `x[1] ∈ [0, 1]` -> odd integer `n_taps ∈ [n_min, n_max]`
- `x[2] ∈ [0, 1]` -> `phase_class ∈ spec.phase_classes`
- `x[3] ∈ [0, 1]` -> `phase_alpha`
- `x[4] ∈ [2.0, 11.0]` -> `kaiser_beta`
- `x[5] ∈ [-1.5, 1.5]` -> `log10(beta_scale)` for Kirkeby regularization
- `x[6] ∈ [0.0, 48.0]` -> `hf_rolloff_db` above `band_high_hz`
- `x[7] ∈ [-6.0, 0.0]` -> `gain_trim_db` extra headroom trim
"""
function decode_decision_vector(x::AbstractVector{Float64}, spec::FIRDesignSpec)
    c = spec.constraints
    n_raw = round(Int, c.n_min + clamp(x[1], 0.0, 1.0) * (c.n_max - c.n_min))
    # Force odd length for Type-I linear phase symmetry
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
    elseif eq.smoothing_mode == SMOOTH_FRACTIONAL_OCTAVE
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

    # Compute un-equalized baseline ERB-weighted RMS error (level-aligned)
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

function evaluate_candidate(
    x::AbstractVector{Float64},
    spec::FIRDesignSpec,
    buf::EvalWorkerBuffer,
    pgrid::_PrecomputedGrid;
    n_objectives::Int=3,
)::CandidateEval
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
    taps_q = quantize_taps(taps, spec.constraints.quantization)

    # Evaluate quantized filter so optimization accounts for FWL degradation
    eval_freq_response!(buf.H_buf, buf.ws, taps_q)
    group_delay_samples!(buf.gd_buf, buf.ws, taps_q)
    compute_metrics_hot!(
        buf.metrics_buf,
        buf.H_buf,
        buf.gd_buf,
        taps_q,
        pgrid.meas_db,
        pgrid.targ_db,
        pgrid.erb_weights,
        pgrid.band_mask,
        pgrid.stop_mask,
        spec.constraints.fs_hz,
    )

    erb_rms = buf.metrics_buf[1]
    max_band_err = buf.metrics_buf[2]
    max_gd_ms = buf.metrics_buf[3]
    pre_db = buf.metrics_buf[4]
    max_gain_db = buf.metrics_buf[5]
    stop_atten_db = buf.metrics_buf[6]
    tp_dbtp = compute_true_peak_4x_dbtp!(buf, taps_q, max_gain_db)

    c = spec.constraints
    # Inequality constraints g_i(x) <= 0
    g = Float64[
        erb_rms - c.max_band_error_db,
        max_gd_ms - c.max_group_delay_ms,
        pre_db - c.max_preringing_db,
        tp_dbtp - c.max_true_peak_dbtp,
        c.min_stopband_atten_db - stop_atten_db,
    ]
    feasible = all(<=(0.0), g)

    # Objectives (all minimized)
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
    # Skip first point (often boundary/zero)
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
    run_moo_compiler(spec; algorithm=:NSGA2, pop_size=40, f_calls_limit=400, n_objectives=3,
                     mcdm_weights=nothing, seed=spec.seed, hv_ref_point=nothing, ref_front=nothing) -> MOOResult

Execute constrained multi-objective FIR compilation using `Metaheuristics.jl` (`NSGA2`, `SMS_EMOA`,
`NSGA3`, `CCMO`, `ECA`, `SHADE`) with Sobol QMC initialization, strict `BLAS.set_num_threads(1)` +
`FFTL` `threads=1` per-worker isolation, Hypervolume & IGD+ indicators, and MCDM winner selection.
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
)::MOOResult
    validate_spec(spec)
    t0 = time()

    c = spec.constraints
    n_fft = max(2048, next_pow2(4 * c.n_max))
    n_fft_tp = 4 * n_fft
    pgrid = _build_eval_grid(spec, n_fft)

    # Pre-allocate per-thread worker buffers (FFTL threads=1 inside each SpectralWorkspace)
    n_slots = max(Threads.maxthreadid(), 1)
    workers = [EvalWorkerBuffer(n_fft, n_fft_tp) for _ in 1:n_slots]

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

    # Explicit Hypervolume reference point (strictly dominated by feasible region)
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

    # Batch parallel evaluator for multi-objective algorithms
    function f_batch_moo(X::AbstractMatrix)
        n = size(X, 1)
        F = Matrix{Float64}(undef, n, n_objectives)
        G = Matrix{Float64}(undef, n, 5)
        H = zeros(Float64, n, 0)
        blas_observed[] = BLAS.get_num_threads()
        Threads.@threads for i in 1:n
            tid = clamp(Threads.threadid(), 1, length(workers))
            ev = evaluate_candidate(@view(X[i, :]), spec, workers[tid], pgrid; n_objectives=n_objectives)
            @inbounds for j in 1:n_objectives
                F[i, j] = ev.objectives[j]
            end
            @inbounds for j in 1:5
                G[i, j] = ev.constraints[j]
            end
        end
        return F, G, H
    end

    # Batch parallel evaluator for single-objective algorithms (ECA, SHADE) via scalarized ASF + constraints
    function f_batch_so(X::AbstractMatrix)
        n = size(X, 1)
        F = Vector{Float64}(undef, n)
        G = Matrix{Float64}(undef, n, 5)
        H = zeros(Float64, n, 0)
        blas_observed[] = BLAS.get_num_threads()
        Threads.@threads for i in 1:n
            tid = clamp(Threads.threadid(), 1, length(workers))
            ev = evaluate_candidate(@view(X[i, :]), spec, workers[tid], pgrid; n_objectives=n_objectives)
            # Scalarized normalized cost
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

    # Sobol QMC initialization matrix
    X_sobol = _sobol_initial_matrix(lb, ub, min(pop_size, 32))

    res = try
        # Mandatory HPC guard: prevent nested BLAS thread oversubscription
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

    # Extract final population and evaluate exact CandidateEval records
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

    # Filter feasible non-dominated Pareto front (fallback to least-infeasible if none feasible)
    feas_idx = findall(feas_mask)
    pool_idx = if !isempty(feas_idx)
        feas_idx
    else
        # Rank by total constraint violation sum(max(0, g))
        viols = [sum(max.(0.0, all_G[i, :])) for i in 1:n_pop]
        [argmin(viols)]
    end

    nd_local = filter_nondominated(all_F[pool_idx, :])
    pareto_indices = pool_idx[nd_local]
    pareto_F = all_F[pareto_indices, :]
    pareto_cands = cands[pareto_indices]

    # Hypervolume & IGD+ via Metaheuristics.PerformanceIndicators
    hv_val = if !isempty(feas_idx) && size(pareto_F, 1) >= 1
        # Filter points strictly within reference point for valid HV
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

    # MCDM selection with GUM uncertainty (estimated from quantization floor & spectral grid)
    obj_u = n_objectives == 4 ? [0.02, 0.01, 1.0, 0.05] : [0.02, 0.01, 1.0]
    mcdm = run_mcdm_selection(pareto_F, weights; obj_uncertainties=obj_u)
    winner = pareto_cands[mcdm.consensus_idx]

    return MOOResult(
        algorithm,
        seed,
        n_objectives,
        blas_observed[],
        1,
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

"""
    run_moo_multiseed(spec; seeds, algorithm=:NSGA2, kwargs...) -> MultiSeedStats

Run deterministic multi-seed statistical evaluation and report Hypervolume mean/std/median/IQR,
feasibility ratios, and the highest-HV run.
"""
function run_moo_multiseed(
    spec::FIRDesignSpec;
    seeds::Vector{UInt64}=UInt64[spec.seed, spec.seed + 1, spec.seed + 2],
    algorithm::Symbol=:NSGA2,
    kwargs...,
)::MultiSeedStats
    runs = MOOResult[]
    for s in seeds
        push!(runs, run_moo_compiler(spec; algorithm=algorithm, seed=s, kwargs...))
    end
    hvs = Float64[r.hypervolume for r in runs]
    feas = Float64[count(r.feasible_mask) / max(length(r.feasible_mask), 1) for r in runs]
    times = Float64[r.elapsed_s for r in runs]
    q25 = quantile(hvs, 0.25)
    q75 = quantile(hvs, 0.75)
    best_idx = argmax(hvs)
    return MultiSeedStats(
        algorithm,
        seeds,
        hvs,
        mean(hvs),
        length(hvs) > 1 ? std(hvs) : 0.0,
        median(hvs),
        q75 - q25,
        feas,
        mean(times),
        runs[best_idx],
    )
end

end # module OptimizationMOO
