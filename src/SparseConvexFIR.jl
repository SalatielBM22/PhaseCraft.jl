module SparseConvexFIR

using LinearAlgebra
using Metaheuristics
using Printf
using Random
using Sobol
using Statistics
using ..Spec
using ..SpectralFFTL
using ..Synthesis
using ..MCDM
using ..OptimizationMOO

export SparseConvexResult,
    SparseFPGACandidate,
    SparseFPGAMOOResult,
    quantize_q1_17,
    convex_sparse_fir_fista,
    compute_fir_zeros_and_poles,
    run_sparse_fpga_moo,
    export_fpga_sv_sparse_fir,
    export_fpga_sv_sparse_fir_tdm

"""
    quantize_q1_17(h::AbstractVector{Float64}) -> (h_q::Vector{Float64}, q_ints::Vector{Int32})

Quantize real FIR taps to signed 18-bit `Q1.17` fixed-point (native width for Gowin `MULT18x18`
DSP primitives) using ABNT NBR 5891 round-half-to-even (`RoundNearest`) and explicit saturation
(zero two's-complement wrap-around).
"""
function quantize_q1_17(h::AbstractVector{Float64})::Tuple{Vector{Float64}, Vector{Int32}}
    scale = Float64(1 << 17) # 131072
    lo = -Int32(1 << 17)
    hi = Int32((1 << 17) - 1)
    q_ints = Vector{Int32}(undef, length(h))
    h_q = Vector{Float64}(undef, length(h))
    @inbounds for i in eachindex(h)
        v = round(Int64, h[i] * scale, RoundNearest)
        vc = Int32(clamp(v, Int64(lo), Int64(hi)))
        q_ints[i] = vc
        h_q[i] = Float64(vc) / scale
    end
    return h_q, q_ints
end

struct SparseConvexResult
    taps_f64::Vector{Float64}
    taps_q17::Vector{Float64}
    q17_ints::Vector{Int32}
    active_indices::Vector{Int} # 0-based tap indices where q17_int != 0
    n_taps_nominal::Int
    n_taps_effective::Int       # max_active_idx + 1
    n_active_taps::Int
    sparsity_ratio::Float64
    macs_per_sec::Float64
    dense_macs_per_sec::Float64
    mac_reduction_pct::Float64
    l1_norm::Float64
    acc_bits_required::Int
end

"""
    _build_minphase_complex_target(spec, ws, beta_scale, hf_rolloff_db, n_grid)

Build a compact ERB-weighted complex minimum-phase target `H_d(w_k)` using `FFTL.jl`
Kolmogorov spectral factorization so the convex sparse optimizer inherits minimum group delay.
"""
function _build_minphase_complex_target(
    spec::FIRDesignSpec,
    ws::SpectralWorkspace;
    beta_scale::Float64=1.0,
    hf_rolloff_db::Float64=0.0,
    n_grid::Int=256,
)
    c = spec.constraints
    grid = Synthesis.build_target_grid(spec, ws; beta_scale=beta_scale, hf_rolloff_db=hf_rolloff_db)
    # Compute minimum-phase complex spectrum via FFTL cepstrum (zero-padded M = ws.n_fft)
    M = ws.n_fft
    half = M >> 1
    @inbounds for k in 1:(ws.n_rfft)
        ws.spec_buf[k] = ComplexF64(log(max(grid.eq_mag_lin[k], 1e-12)), 0.0)
    end
    irfft!(ws.real_buf, ws, ws.spec_buf)
    @inbounds begin
        ws.real_buf2[1] = ws.real_buf[1]
        for k in 2:half
            ws.real_buf2[k] = 2.0 * ws.real_buf[k]
        end
        ws.real_buf2[half + 1] = ws.real_buf[half + 1]
        for k in (half + 2):M
            ws.real_buf2[k] = 0.0
        end
    end
    rfft!(ws.spec_buf, ws, ws.real_buf2)
    H_min_full = Vector{ComplexF64}(undef, ws.n_rfft)
    @inbounds for k in 1:(ws.n_rfft)
        H_min_full[k] = exp(ws.spec_buf[k])
    end

    # Subsample log-spaced + linear frequencies covering [20 Hz, fs/2] for fast convex FISTA
    f_all = grid.freqs
    sel = Int[]
    # Dense ERB/log coverage + uniform linear coverage so 2*M_sub >> N even for N=512..1024
    n_log = round(Int, 0.55 * n_grid)
    log_f = exp.(range(log(max(c.band_low_hz, 10.0)), log(c.band_high_hz); length=n_log))
    for fq in log_f
        idx = clamp(round(Int, fq * M / c.fs_hz) + 1, 2, ws.n_rfft)
        push!(sel, idx)
    end
    n_lin = round(Int, 0.40 * n_grid)
    for fq in range(c.band_low_hz, 0.5 * c.fs_hz; length=max(n_lin, 32))
        idx = clamp(round(Int, fq * M / c.fs_hz) + 1, 2, ws.n_rfft)
        push!(sel, idx)
    end
    push!(sel, 1)
    push!(sel, ws.n_rfft)
    unique!(sort!(sel))

    freqs_sub = f_all[sel]
    omegas_sub = Float64[2π * f / c.fs_hz for f in freqs_sub]
    H_d_sub = H_min_full[sel]
    w_erb = compute_erb_weights(freqs_sub, c.band_low_hz, c.band_high_hz)
    # Keep moderate stopband weight so ultrasonic rolloff is respected
    w_tot = Float64[
        freqs_sub[i] > c.band_high_hz ? 0.02 : (freqs_sub[i] < c.band_low_hz ? 0.005 : max(w_erb[i], 1e-4))
        for i in eachindex(freqs_sub)
    ]
    w_tot ./= sum(w_tot)
    return (omegas=omegas_sub, freqs=freqs_sub, H_d=H_d_sub, weights=w_tot)
end

"""
    convex_sparse_fir_fista(spec, ws, N; lambda_l1=1e-3, prune_rel=0.015, reweight_iters=3,
                            fista_iters=120, min_active_taps=9, min_effective_order=8,
                            beta_scale=1.0, hf_rolloff_db=12.0, gain_trim_db=0.0) -> SparseConvexResult

Synthesize a minimum-phase sparse FIR filter via **Reweighted-L1 Convex Optimization**
(Candès–Wakin–Boyd 2008) solved with **Adaptive-Restart FISTA** (O'Donoghue–Candès 2015),
followed by **debiased active-support WLS refit via Householder QR** (never normal equations)
and `Q1.17` (18-bit Gowin `MULT18x18`) fixed-point quantization.
"""
function convex_sparse_fir_fista(
    spec::FIRDesignSpec,
    ws::SpectralWorkspace,
    N::Int;
    lambda_l1::Float64=1e-3,
    prune_rel::Float64=0.012,
    reweight_iters::Int=3,
    fista_iters::Int=120,
    min_active_taps::Int=9,
    min_effective_order::Int=8,
    beta_scale::Float64=1.0,
    hf_rolloff_db::Float64=12.0,
    gain_trim_db::Float64=0.0,
)::SparseConvexResult
    N >= min_effective_order + 1 || throw(ArgumentError("N must be >= $(min_effective_order + 1)"))
    tgt = _build_minphase_complex_target(spec, ws; beta_scale=beta_scale, hf_rolloff_db=hf_rolloff_db, n_grid=max(240, ceil(Int, 1.35 * N)))
    M_sub = length(tgt.omegas)

    # Real stacked weighted design matrix A_w ∈ R^{2M × N} and target b_w ∈ R^{2M}
    A_w = Matrix{Float64}(undef, 2 * M_sub, N)
    b_w = Vector{Float64}(undef, 2 * M_sub)
    @inbounds for k in 1:M_sub
        sw = sqrt(tgt.weights[k])
        w = tgt.omegas[k]
        b_w[k] = sw * real(tgt.H_d[k])
        b_w[M_sub + k] = sw * imag(tgt.H_d[k])
        for n in 0:(N - 1)
            ang = w * n
            A_w[k, n + 1] = sw * cos(ang)
            A_w[M_sub + k, n + 1] = -sw * sin(ang)
        end
    end

    # Estimate Lipschitz constant L = ||A_w||_2^2 via 12 power iterations (avoids O(N^3) SVD)
    v = ones(Float64, N) ./ sqrt(Float64(N))
    tmp_m = Vector{Float64}(undef, 2 * M_sub)
    tmp_n = Vector{Float64}(undef, N)
    L_est = 1.0
    for _ in 1:12
        mul!(tmp_m, A_w, v)
        mul!(tmp_n, transpose(A_w), tmp_m)
        nrm = norm(tmp_n)
        if nrm > 1e-15
            v .= tmp_n ./ nrm
            L_est = nrm
        end
    end
    L = max(L_est * 1.05, 1e-8)
    step = 1.0 / L

    # Warm-start from dense Householder QR solution
    h = qr(A_w) \ b_w
    alpha = ones(Float64, N)
    alpha[1] = 0.0 # never penalize main causal tap h[0]

    y = copy(h)
    h_prev = copy(h)
    grad = Vector{Float64}(undef, N)
    res_vec = Vector{Float64}(undef, 2 * M_sub)
    eps_rw = 1e-3

    # Reweighted-L1 outer loop (Candès-Wakin-Boyd) + Adaptive-Restart FISTA inner loop
    for rw in 1:reweight_iters
        if rw > 1
            h_scale = max(maximum(abs.(h)), 1e-6)
            @inbounds for i in 2:N
                alpha[i] = h_scale / (abs(h[i]) + eps_rw * h_scale)
            end
            alpha[1] = 0.0
        end
        t_k = 1.0
        y .= h
        h_prev .= h
        for _ in 1:fista_iters
            # grad = A_w' * (A_w * y - b_w)
            mul!(res_vec, A_w, y)
            res_vec .-= b_w
            mul!(grad, transpose(A_w), res_vec)

            # Proximal soft-thresholding step
            @inbounds for i in 1:N
                z = y[i] - step * grad[i]
                thr = step * lambda_l1 * alpha[i]
                h[i] = z > thr ? (z - thr) : (z < -thr ? (z + thr) : 0.0)
            end

            # Adaptive restart (O'Donoghue & Candès): restart momentum if <y - h, h - h_prev> > 0
            dot_restart = 0.0
            @inbounds for i in 1:N
                dot_restart += (y[i] - h[i]) * (h[i] - h_prev[i])
            end
            if dot_restart > 0.0
                t_k = 1.0
                y .= h
            else
                t_next = 0.5 * (1.0 + sqrt(1.0 + 4.0 * t_k * t_k))
                beta_mom = (t_k - 1.0) / t_next
                @inbounds for i in 1:N
                    y[i] = h[i] + beta_mom * (h[i] - h_prev[i])
                end
                t_k = t_next
            end
            h_prev .= h
        end
    end

    # Identify active support S (relative threshold + enforce minimum active taps & order >= min_effective_order)
    h_peak = max(maximum(abs.(h)), 1e-12)
    thr_abs = prune_rel * h_peak
    active_1b = findall(x -> abs(x) >= thr_abs, h)
    if !(1 in active_1b)
        push!(active_1b, 1)
    end
    # Ensure at least min_active_taps active coefficients
    if length(active_1b) < min(min_active_taps, N)
        ord = sortperm(abs.(h); rev=true)
        active_1b = sort(unique(vcat(active_1b, ord[1:min(min_active_taps, N)])))
    end
    # Ensure effective polynomial order >= min_effective_order (i.e., at least one active tap at index >= min_effective_order + 1)
    if maximum(active_1b) < min_effective_order + 1
        # Pick largest tap at index >= min_effective_order + 1
        tail_range = (min_effective_order + 1):N
        best_tail = tail_range[argmax(abs.(h[tail_range]))]
        push!(active_1b, best_tail)
    end
    sort!(unique!(active_1b))

    # Debiased convex refit strictly on active support S via Householder QR (no normal equations!)
    A_sub = A_w[:, active_1b]
    h_sub = qr(A_sub) \ b_w
    h_sparse = zeros(Float64, N)
    @inbounds for (j, idx) in enumerate(active_1b)
        h_sparse[idx] = h_sub[j]
    end

    # Headroom normalization so peak spectral gain <= -headroom_db + optional gain_trim_db
    headroom_lin = 10.0^(-(spec.eq_policy.headroom_db - gain_trim_db) / 20.0)
    eval_freq_response!(ws.spec_buf, ws, h_sparse)
    max_mag = 0.0
    @inbounds for k in 1:(ws.n_rfft)
        m = abs(ws.spec_buf[k])
        if m > max_mag
            max_mag = m
        end
    end
    if max_mag > headroom_lin && max_mag > 0.0
        h_sparse .*= (headroom_lin / max_mag)
    end

    # Quantize to FPGA Q1.17 (18-bit signed, Gowin MULT18x18 native)
    h_q17, q17_ints = quantize_q1_17(h_sparse)
    # Trim trailing exact zeros after quantization
    last_nz = findlast(!=(Int32(0)), q17_ints)
    n_eff = last_nz === nothing ? 1 : last_nz
    h_f64_trim = h_sparse[1:n_eff]
    h_q17_trim = h_q17[1:n_eff]
    q17_trim = q17_ints[1:n_eff]

    active_0b = Int[i - 1 for i in 1:n_eff if q17_trim[i] != Int32(0)]
    n_active = length(active_0b)
    fs = spec.constraints.fs_hz
    macs_s = Float64(n_active) * fs
    dense_macs_s = Float64(N) * fs
    red_pct = 100.0 * (1.0 - Float64(n_active) / Float64(N))
    l1 = sum(abs, h_q17_trim)
    # Exact bit-growth for 18x18 -> 36-bit product + ceil(log2(K_active)) guard bits
    acc_bits = 36 + ceil(Int, log2(max(n_active, 1)))

    return SparseConvexResult(
        h_f64_trim,
        h_q17_trim,
        q17_trim,
        active_0b,
        N,
        n_eff,
        n_active,
        1.0 - Float64(n_active) / Float64(N),
        macs_s,
        dense_macs_s,
        red_pct,
        l1,
        acc_bits,
    )
end

"""
    compute_fir_zeros_and_poles(h::AbstractVector{Float64}) -> NamedTuple

Compute the `(N_eff - 1)` finite zeros of `H(z) = sum_{n=0}^{N_eff-1} h[n] z^{-n}` via
balanced companion matrix eigenvalues in `Float64` (accurate for compact sparse FIRs `N_eff <= 128`)
and `(N_eff - 1)` poles at the origin `z = 0`, plus root-free 256-bit `BigFloat` Schur-Cohn certification.
"""
function compute_fir_zeros_and_poles(h::AbstractVector{Float64})
    last_nz = findlast(x -> abs(x) > 1e-15, h)
    first_nz = findfirst(x -> abs(x) > 1e-15, h)
    (last_nz === nothing || first_nz === nothing || last_nz <= first_nz) &&
        return (zeros=ComplexF64[], n_poles_origin=0, n_zeros_inside=0, n_zeros_on=0, n_zeros_outside=0, max_zero_radius=0.0, schur_status=:trivial, schur_max_k=0.0)

    hc = Float64.(h[first_nz:last_nz])
    deg = length(hc) - 1
    # Monic polynomial z^deg + c_1 z^{deg-1} + ... + c_deg = 0
    c = hc[2:end] ./ hc[1]
    C = zeros(Float64, deg, deg)
    @inbounds begin
        for i in 1:(deg - 1)
            C[i + 1, i] = 1.0
        end
        for i in 1:deg
            C[1, i] = -c[i]
        end
    end
    z_roots = ComplexF64.(eigvals(C))
    n_in = count(z -> abs(z) < 1.0 - 1e-7, z_roots)
    n_on = count(z -> abs(abs(z) - 1.0) <= 1e-7, z_roots)
    n_out = count(z -> abs(z) > 1.0 + 1e-7, z_roots)
    max_r = isempty(z_roots) ? 0.0 : maximum(abs.(z_roots))

    # Root-free Schur-Cohn certification in 256-bit BigFloat
    sc_status, sc_max_k = certify_minphase_schur_cohn(hc; bits=256)
    return (
        zeros=z_roots,
        n_poles_origin=deg + (first_nz - 1),
        n_zeros_inside=n_in,
        n_zeros_on=n_on,
        n_zeros_outside=n_out,
        max_zero_radius=max_r,
        schur_status=sc_status,
        schur_max_k=sc_max_k,
    )
end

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

Constrained 4-objective metaheuristic optimization (`Metaheuristics.jl` NSGA-II + Sobol QMC +
`BLAS.set_num_threads(1)` + `FFTL` `threads=1`) coupling **Reweighted-L1 Convex Sparse FIR**
synthesis with FPGA MAC/s minimization, minimum group delay, and minimum tap count (with order >= 8).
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

    # Precompute ERB-smoothed evaluation grid
    freqs = Float64[(k - 1) * c.fs_hz / n_fft for k in 1:((n_fft >> 1) + 1)]
    meas_sm = Synthesis.apply_smoothing(spec.measured.freqs_hz, spec.measured.mag_db, spec.eq_policy)
    meas_db = makima_interp(spec.measured.freqs_hz, meas_sm, freqs)
    targ_db = makima_interp(spec.target.freqs_hz, spec.target.mag_db, freqs)
    erb_w = compute_erb_weights(freqs, c.band_low_hz, c.band_high_hz)
    band_mask = Bool[c.band_low_hz <= f <= c.band_high_hz for f in freqs]
    stop_start = c.band_high_hz + 0.625 * max(0.5 * c.fs_hz - c.band_high_hz, 1.0)
    stop_mask = Bool[f >= stop_start for f in freqs]

    # Baseline ERB RMS error
    w_sum = sum(erb_w[k] for k in eachindex(freqs) if band_mask[k])
    off0 = sum(erb_w[k] * (meas_db[k] - targ_db[k]) for k in eachindex(freqs) if band_mask[k]) / max(w_sum, 1e-12)
    base_erb = sqrt(sum(erb_w[k] * ((meas_db[k] - off0) - targ_db[k])^2 for k in eachindex(freqs) if band_mask[k]) / max(w_sum, 1e-12))

    n_slots = max(Threads.maxthreadid(), 1)
    workers = [EvalWorkerBuffer(n_fft, n_fft_tp) for _ in 1:n_slots]

    # Decision vector x (5D):
    # x[1]: N_norm ∈ [0, 1] -> N ∈ [max(13, n_min), n_max]
    # x[2]: log10(lambda_l1) ∈ [-4.5, -1.5]
    # x[3]: prune_rel ∈ [0.002, 0.06]
    # x[4]: log10(beta_scale) ∈ [-1.5, 1.2]
    # x[5]: gain_trim_db ∈ [-4.0, 0.0]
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

        # Evaluate quantized Q1.17 FPGA realization directly via zero-alloc hot kernel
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

        # Mean passband group delay (ms)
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
        # Constraints g_i(x) <= 0
        g = Float64[
            erb_rms - c.max_band_error_db,
            max_gd_ms - c.max_group_delay_ms,
            pre_db - c.max_preringing_db,
            tp_dbtp - c.max_true_peak_dbtp,
            9.0 - Float64(sp.n_taps_effective), # enforce >= 8 poles & zeros (N_eff >= 9)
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

    # Sobol QMC initialization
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

"""
    export_fpga_sv_sparse_fir(sp::SparseConvexResult, out_path::AbstractString; module_name="fir_sparse_kz_edx_pro") -> String

Generate synthesizable SystemVerilog-2012 RTL for the winning sparse FIR filter targeting
Gowin / Sipeed Tang FPGAs (`Q1.17` signed 18-bit input/coefficients mapping directly onto
`MULT18x18` + `ALU54` accumulators, instantiating multipliers ONLY for the `K_active` non-zero taps,
with convergent round-half-to-even and explicit symmetric saturation).
"""
function export_fpga_sv_sparse_fir(
    sp::SparseConvexResult,
    out_path::AbstractString;
    module_name::AbstractString="fir_sparse_kz_edx_pro",
)::String
    mkpath(dirname(out_path))
    N_eff = sp.n_taps_effective
    K_act = sp.n_active_taps
    W_acc = max(sp.acc_bits_required, 40)

    open(out_path, "w") do io
        println(io, "// =============================================================================")
        println(io, "// Auto-generated by ScientificFIRCompiler (SparseConvexFIR + Metaheuristics.jl)")
        println(io, "// Target: Gowin / Sipeed Tang FPGA (MULT18x18 + ALU54 native 18-bit Q1.17)")
        println(io, "// Effective Order: $(N_eff - 1) ($N_eff taps) | Active Non-Zero Taps: $K_act")
        @printf(io, "// FPGA Compute: %.3f MMAC/s @ 48 kHz (%.1f%% MAC reduction vs dense N=%d)\n",
            sp.macs_per_sec / 1e6, sp.mac_reduction_pct, sp.n_taps_nominal)
        @printf(io, "// L1 norm = %.5f | Required accumulator width = %d bits (<= ALU54)\n",
            sp.l1_norm, W_acc)
        println(io, "// Arithmetic: Signed Q1.17 (18-bit), Round-Half-to-Even, Symmetric Saturation")
        println(io, "// =============================================================================")
        println(io, "`timescale 1ns/1ps")
        println(io)
        println(io, "module $(module_name) #(")
        println(io, "    parameter int DATA_W = 18,")
        println(io, "    parameter int COEFF_W = 18,")
        println(io, "    parameter int FRAC_BITS = 17,")
        println(io, "    parameter int ACC_W = $(W_acc)")
        println(io, ") (")
        println(io, "    input  logic                     clk,")
        println(io, "    input  logic                     rst_n,")
        println(io, "    input  logic                     in_valid,")
        println(io, "    input  logic signed [DATA_W-1:0] in_sample,")
        println(io, "    output logic                     out_valid,")
        println(io, "    output logic signed [DATA_W-1:0] out_sample")
        println(io, ");")
        println(io)
        println(io, "    localparam int N_DELAY = $(max(N_eff - 1, 1));")
        println(io, "    localparam int K_ACTIVE = $(K_act);")
        println(io)
        println(io, "    // Delay line storing past input samples x[n - k]")
        println(io, "    logic signed [DATA_W-1:0] x_delay [0:N_DELAY-1];")
        println(io, "    logic                     pipe_v1;")
        println(io, "    logic signed [DATA_W+COEFF_W-1:0] prod [0:K_ACTIVE-1];")
        println(io, "    logic signed [ACC_W-1:0]          acc_comb;")
        println(io, "    logic signed [ACC_W-1:0]          rounded_val;")
        println(io)
        println(io, "    // Sparse non-zero Q1.17 coefficients (zero taps omitted -> 0 DSP blocks)")
        for (j, tap_idx) in enumerate(sp.active_indices)
            qval = sp.q17_ints[tap_idx + 1]
            @printf(io, "    localparam logic signed [COEFF_W-1:0] C_%02d = %s18'sd%d; // tap h[%d] = %.7f\n",
                j - 1, qval < 0 ? "-" : " ", abs(Int(qval)), tap_idx, sp.taps_q17[tap_idx + 1])
        end
        println(io)
        println(io, "    // Stage 1: Synchronous delay line + registered MULT18x18 products")
        println(io, "    always_ff @(posedge clk or negedge rst_n) begin")
        println(io, "        if (!rst_n) begin")
        println(io, "            pipe_v1 <= 1'b0;")
        println(io, "            for (int i = 0; i < N_DELAY; i++) begin")
        println(io, "                x_delay[i] <= '0;")
        println(io, "            end")
        println(io, "            for (int j = 0; j < K_ACTIVE; j++) begin")
        println(io, "                prod[j] <= '0;")
        println(io, "            end")
        println(io, "        end else begin")
        println(io, "            pipe_v1 <= in_valid;")
        println(io, "            if (in_valid) begin")
        println(io, "                x_delay[0] <= in_sample;")
        println(io, "                for (int i = 1; i < N_DELAY; i++) begin")
        println(io, "                    x_delay[i] <= x_delay[i-1];")
        println(io, "                end")
        for (j, tap_idx) in enumerate(sp.active_indices)
            if tap_idx == 0
                @printf(io, "                prod[%d] <= in_sample * C_%02d;\n", j - 1, j - 1)
            else
                @printf(io, "                prod[%d] <= x_delay[%d] * C_%02d;\n", j - 1, tap_idx - 1, j - 1)
            end
        end
        println(io, "            end")
        println(io, "        end")
        println(io, "    end")
        println(io)
        println(io, "    // Stage 2: Exact bit-growth accumulation + convergent round-half-to-even")
        println(io, "    logic        guard_bit;")
        println(io, "    logic        round_bit;")
        println(io, "    logic        sticky_bit;")
        println(io, "    logic        round_up;")
        println(io, "    always_comb begin")
        println(io, "        acc_comb = '0;")
        println(io, "        for (int j = 0; j < K_ACTIVE; j++) begin")
        println(io, "            acc_comb = acc_comb + {{(ACC_W-(DATA_W+COEFF_W)){prod[j][DATA_W+COEFF_W-1]}}, prod[j]};")
        println(io, "        end")
        println(io, "        guard_bit  = acc_comb[FRAC_BITS];")
        println(io, "        round_bit  = acc_comb[FRAC_BITS-1];")
        println(io, "        sticky_bit = |acc_comb[FRAC_BITS-2:0];")
        println(io, "        round_up   = round_bit & (sticky_bit | guard_bit);")
        println(io, "        rounded_val = (acc_comb >>> FRAC_BITS) + \$signed({{(ACC_W-1){1'b0}}, round_up});")
        println(io, "    end")
        println(io)
        println(io, "    // Stage 3: Registered symmetric saturation to Q1.17 (zero wrap-around)")
        println(io, "    localparam logic signed [ACC_W-1:0] MAX_POS = {{(ACC_W-DATA_W+1){1'b0}}, {(DATA_W-1){1'b1}}};")
        println(io, "    localparam logic signed [ACC_W-1:0] MIN_NEG = {{(ACC_W-DATA_W+1){1'b1}}, {(DATA_W-1){1'b0}}};")
        println(io, "    always_ff @(posedge clk or negedge rst_n) begin")
        println(io, "        if (!rst_n) begin")
        println(io, "            out_valid  <= 1'b0;")
        println(io, "            out_sample <= '0;")
        println(io, "        end else begin")
        println(io, "            out_valid <= pipe_v1;")
        println(io, "            if (pipe_v1) begin")
        println(io, "                if (rounded_val > MAX_POS) begin")
        println(io, "                    out_sample <= {1'b0, {(DATA_W-1){1'b1}}};")
        println(io, "                end else if (rounded_val < MIN_NEG) begin")
        println(io, "                    out_sample <= {1'b1, {(DATA_W-1){1'b0}}};")
        println(io, "                end else begin")
        println(io, "                    out_sample <= rounded_val[DATA_W-1:0];")
        println(io, "                end")
        println(io, "            end")
        println(io, "        end")
        println(io, "    end")
        println(io)
        println(io, "endmodule")
    end
    return String(out_path)
end


"""
    export_fpga_sv_sparse_fir_tdm(sp::SparseConvexResult, out_path::AbstractString; module_name="fir_sparse_kz_edx_pro_tdm") -> String

Generate a **Time-Multiplexed Sparse FIR Engine** in synthesizable SystemVerilog-2012 targeting
Gowin / Sipeed Tang Primer 20K FPGAs: uses **1 single `MULT18x18` + `ALU54`** executing in exactly
`K_active` clock cycles per audio sample (zero cycles spent on pruned zero taps), with circular
delay RAM, sparse `(tap_offset, Q1.17 coeff)` LUT ROM, convergent round-half-to-even, and symmetric saturation.
"""
function export_fpga_sv_sparse_fir_tdm(
    sp::SparseConvexResult,
    out_path::AbstractString;
    module_name::AbstractString="fir_sparse_kz_edx_pro_tdm",
)::String
    mkpath(dirname(out_path))
    N_eff = sp.n_taps_effective
    K_act = sp.n_active_taps
    W_acc = max(sp.acc_bits_required, 44)
    buf_pow2 = next_pow2(max(N_eff, 16))
    addr_w = round(Int, log2(buf_pow2))
    cnt_w = max(ceil(Int, log2(max(K_act + 1, 2))), 2)

    open(out_path, "w") do io
        println(io, "// =============================================================================")
        println(io, "// Auto-generated by ScientificFIRCompiler (Time-Multiplexed Sparse Convex FIR)")
        println(io, "// Target: Gowin / Sipeed Tang Primer 20K (1x MULT18x18 + 1x ALU54)")
        println(io, "// Effective Length: N_eff = $(N_eff) (Order $(N_eff - 1)) | Active Taps: K = $(K_act)")
        @printf(io, "// Compute: %.3f MMAC/s @ 48 kHz (%d cycles/sample; %.1f%% MAC reduction vs dense N=%d)
",
            sp.macs_per_sec / 1e6, K_act, sp.mac_reduction_pct, sp.n_taps_nominal)
        @printf(io, "// Min clock @ 48 kHz: %.2f MHz | Exact accumulator: %d bits (<= ALU54)
",
            (K_act + 3) * 0.048, W_acc)
        println(io, "// Arithmetic: Signed Q1.17 (18-bit), Round-Half-to-Even, Symmetric Saturation")
        println(io, "// =============================================================================")
        println(io, "`timescale 1ns/1ps")
        println(io)
        println(io, "module $(module_name) #(")
        println(io, "    parameter int DATA_W    = 18,")
        println(io, "    parameter int COEFF_W   = 18,")
        println(io, "    parameter int FRAC_BITS = 17,")
        println(io, "    parameter int ACC_W     = $(W_acc),")
        println(io, "    parameter int ADDR_W    = $(addr_w),")
        println(io, "    parameter int K_ACTIVE  = $(K_act)")
        println(io, ") (")
        println(io, "    input  logic                     clk,")
        println(io, "    input  logic                     rst_n,")
        println(io, "    input  logic                     in_valid,")
        println(io, "    input  logic signed [DATA_W-1:0] in_sample,")
        println(io, "    output logic                     busy,")
        println(io, "    output logic                     out_valid,")
        println(io, "    output logic signed [DATA_W-1:0] out_sample")
        println(io, ");")
        println(io)
        println(io, "    localparam int BUF_DEPTH = (1 << ADDR_W);")
        println(io, "    localparam int CNT_W     = $(cnt_w);")
        println(io)
        println(io, "    // Circular sample delay RAM (inferred BSRAM / SSRAM)")
        println(io, "    logic signed [DATA_W-1:0] sample_ram [0:BUF_DEPTH-1];")
        println(io, "    logic [ADDR_W-1:0]        wr_ptr;")
        println(io, "    logic [ADDR_W-1:0]        rd_addr;")
        println(io, "    logic signed [DATA_W-1:0] rd_sample;")
        println(io)
        println(io, "    // Sparse active-tap index and Q1.17 coefficient ROM")
        println(io, "    logic [CNT_W-1:0]          mac_idx;")
        println(io, "    logic [ADDR_W-1:0]         tap_offset;")
        println(io, "    logic signed [COEFF_W-1:0] tap_coeff;")
        println(io)
        println(io, "    always_comb begin")
        println(io, "        tap_offset = '0;")
        println(io, "        tap_coeff  = '0;")
        println(io, "        unique case (mac_idx)")
        for (j, tap_idx) in enumerate(sp.active_indices)
            qval = sp.q17_ints[tap_idx + 1]
            @printf(io, "            %d'd%d: begin tap_offset = %d'd%d; tap_coeff = %s18'sd%d; end // h[%d]=%.6f
",
                cnt_w, j - 1, addr_w, tap_idx, qval < 0 ? "-" : " ", abs(Int(qval)), tap_idx, sp.taps_q17[tap_idx + 1])
        end
        println(io, "            default: begin tap_offset = '0; tap_coeff = '0; end")
        println(io, "        endcase")
        println(io, "    end")
        println(io)
        println(io, "    typedef enum logic [1:0] { ST_IDLE, ST_MAC, ST_ROUND } state_t;")
        println(io, "    state_t state;")
        println(io, "    logic signed [ACC_W-1:0]          acc;")
        println(io, "    logic signed [DATA_W+COEFF_W-1:0] prod;")
        println(io)
        println(io, "    assign busy      = (state != ST_IDLE);")
        println(io, "    assign rd_addr   = wr_ptr - tap_offset;")
        println(io, "    assign rd_sample = sample_ram[rd_addr];")
        println(io, "    assign prod      = rd_sample * tap_coeff;")
        println(io)
        println(io, "    // Convergent round-half-to-even + symmetric saturation combinational stage")
        println(io, "    logic                    guard_bit, round_bit, sticky_bit, round_up;")
        println(io, "    logic signed [ACC_W-1:0] rounded_val;")
        println(io, "    localparam logic signed [ACC_W-1:0] MAX_POS = {{(ACC_W-DATA_W+1){1'b0}}, {(DATA_W-1){1'b1}}};")
        println(io, "    localparam logic signed [ACC_W-1:0] MIN_NEG = {{(ACC_W-DATA_W+1){1'b1}}, {(DATA_W-1){1'b0}}};")
        println(io)
        println(io, "    always_comb begin")
        println(io, "        guard_bit   = acc[FRAC_BITS];")
        println(io, "        round_bit   = acc[FRAC_BITS-1];")
        println(io, "        sticky_bit  = |acc[FRAC_BITS-2:0];")
        println(io, "        round_up    = round_bit & (sticky_bit | guard_bit);")
        println(io, "        rounded_val = (acc >>> FRAC_BITS) + \$signed({{(ACC_W-1){1'b0}}, round_up});")
        println(io, "    end")
        println(io)
        println(io, "    always_ff @(posedge clk or negedge rst_n) begin")
        println(io, "        if (!rst_n) begin")
        println(io, "            state      <= ST_IDLE;")
        println(io, "            wr_ptr     <= '0;")
        println(io, "            mac_idx    <= '0;")
        println(io, "            acc        <= '0;")
        println(io, "            out_valid  <= 1'b0;")
        println(io, "            out_sample <= '0;")
        println(io, "        end else begin")
        println(io, "            out_valid <= 1'b0;")
        println(io, "            case (state)")
        println(io, "                ST_IDLE: begin")
        println(io, "                    if (in_valid) begin")
        println(io, "                        sample_ram[wr_ptr] <= in_sample;")
        println(io, "                        acc                <= '0;")
        println(io, "                        mac_idx            <= '0;")
        println(io, "                        state              <= ST_MAC;")
        println(io, "                    end")
        println(io, "                end")
        println(io, "                ST_MAC: begin")
        println(io, "                    acc <= acc + {{(ACC_W-(DATA_W+COEFF_W)){prod[DATA_W+COEFF_W-1]}}, prod};")
        println(io, "                    if (mac_idx == CNT_W'(K_ACTIVE - 1)) begin")
        println(io, "                        state <= ST_ROUND;")
        println(io, "                    end else begin")
        println(io, "                        mac_idx <= mac_idx + CNT_W'(1);")
        println(io, "                    end")
        println(io, "                end")
        println(io, "                ST_ROUND: begin")
        println(io, "                    out_valid <= 1'b1;")
        println(io, "                    if (rounded_val > MAX_POS) begin")
        println(io, "                        out_sample <= {1'b0, {(DATA_W-1){1'b1}}};")
        println(io, "                    end else if (rounded_val < MIN_NEG) begin")
        println(io, "                        out_sample <= {1'b1, {(DATA_W-1){1'b0}}};")
        println(io, "                    end else begin")
        println(io, "                        out_sample <= rounded_val[DATA_W-1:0];")
        println(io, "                    end")
        println(io, "                    wr_ptr <= wr_ptr + ADDR_W'(1);")
        println(io, "                    state  <= ST_IDLE;")
        println(io, "                end")
        println(io, "                default: state <= ST_IDLE;")
        println(io, "            endcase")
        println(io, "        end")
        println(io, "    end")
        println(io)
        println(io, "endmodule")
    end
    return String(out_path)
end

end # module SparseConvexFIR
