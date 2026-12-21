# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Sparse Reweighted-L1 FISTA (Candes-Wakin-Boyd + O'Donoghue-Candes) & Pole-Zero Analysis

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

function _build_minphase_complex_target(
    spec::FIRDesignSpec,
    ws::SpectralWorkspace;
    beta_scale::Float64=1.0,
    hf_rolloff_db::Float64=0.0,
    n_grid::Int=256,
)
    c = spec.constraints
    grid = Synthesis.build_target_grid(spec, ws; beta_scale=beta_scale, hf_rolloff_db=hf_rolloff_db)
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

    f_all = grid.freqs
    sel = Int[]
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
    w_tot = Float64[
        freqs_sub[i] > c.band_high_hz ? 0.02 : (freqs_sub[i] < c.band_low_hz ? 0.005 : max(w_erb[i], 1e-4))
        for i in eachindex(freqs_sub)
    ]
    w_tot ./= sum(w_tot)
    return (omegas=omegas_sub, freqs=freqs_sub, H_d=H_d_sub, weights=w_tot)
end

"""
    convex_sparse_fir_fista(spec, ws, N; ...) -> SparseConvexResult

Synthesize a minimum-phase sparse FIR via Reweighted-L1 Convex Optimization (Candès, Wakin & Boyd 2008)
solved with Adaptive-Restart FISTA (Beck & Teboulle 2009; O'Donoghue & Candès 2015), debiased active-support
Householder QR refit, and `Q1.17` fixed-point quantization.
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

    h = qr(A_w) \ b_w
    alpha = ones(Float64, N)
    alpha[1] = 0.0

    y = copy(h)
    h_prev = copy(h)
    grad = Vector{Float64}(undef, N)
    res_vec = Vector{Float64}(undef, 2 * M_sub)
    eps_rw = 1e-3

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
            mul!(res_vec, A_w, y)
            res_vec .-= b_w
            mul!(grad, transpose(A_w), res_vec)

            @inbounds for i in 1:N
                z = y[i] - step * grad[i]
                thr = step * lambda_l1 * alpha[i]
                h[i] = z > thr ? (z - thr) : (z < -thr ? (z + thr) : 0.0)
            end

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

    h_peak = max(maximum(abs.(h)), 1e-12)
    thr_abs = prune_rel * h_peak
    active_1b = findall(x -> abs(x) >= thr_abs, h)
    if !(1 in active_1b)
        push!(active_1b, 1)
    end
    if length(active_1b) < min(min_active_taps, N)
        ord = sortperm(abs.(h); rev=true)
        active_1b = sort(unique(vcat(active_1b, ord[1:min(min_active_taps, N)])))
    end
    if maximum(active_1b) < min_effective_order + 1
        tail_range = (min_effective_order + 1):N
        best_tail = tail_range[argmax(abs.(h[tail_range]))]
        push!(active_1b, best_tail)
    end
    sort!(unique!(active_1b))

    A_sub = A_w[:, active_1b]
    h_sub = qr(A_sub) \ b_w
    h_sparse = zeros(Float64, N)
    @inbounds for (j, idx) in enumerate(active_1b)
        h_sparse[idx] = h_sub[j]
    end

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

    h_q17, q17_ints = quantize_q1_17(h_sparse)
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
    # Q1.17 input x Q1.17 coeff -> 36-bit signed product (2 * 18 bits) + tap-accumulation guard bits
    q17_word_bits = 18
    acc_bits = 2 * q17_word_bits + ceil(Int, log2(max(n_active, 1)))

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

Compute the `(N_eff - 1)` finite zeros of `H(z)` via companion matrix eigenvalues (for compact orders)
and root-free 256-bit `BigFloat` Schur-Cohn certification.
"""
function compute_fir_zeros_and_poles(h::AbstractVector{Float64})
    last_nz = findlast(x -> abs(x) > 1e-15, h)
    first_nz = findfirst(x -> abs(x) > 1e-15, h)
    (last_nz === nothing || first_nz === nothing || last_nz <= first_nz) &&
        return (zeros=ComplexF64[], n_poles_origin=0, n_zeros_inside=0, n_zeros_on=0, n_zeros_outside=0, max_zero_radius=0.0, schur_status=:trivial, schur_max_k=0.0)

    hc = Float64.(h[first_nz:last_nz])
    deg = length(hc) - 1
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
