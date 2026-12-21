# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Linear-Phase Householder-QR WLS / IRLS and Windowed FIR Synthesis

"""
    SynthesisResult

Realized FIR tap vector with phase class and diagnostic metadata.
"""
struct SynthesisResult
    taps::Vector{Float64}
    phase_class::PhaseClass
    n_taps::Int
    fs_hz::Float64
    method_name::String
end

"""
    synthesize_linear_wls_qr(freqs_hz, desired_mag, weights, fs_hz, N; irls_iters=0, lp=4.0) -> Vector{Float64}

Type-I linear-phase FIR synthesis via Weighted Least Squares solved strictly with
**Householder QR** (`qr(sqrt.(w_cur) .* A) \\ (sqrt.(w_cur) .* d)` — never forming normal equations `A'A`).
Optional Iteratively Reweighted Least Squares (`irls_iters > 0`) approximates `L_p` / minimax error using
Burrus, Barreto & Selesnick (1994) step damping `a = (1/(p-1))*a_new + ((p-2)/(p-1))*a_prev` for `p > 2`.
"""
function synthesize_linear_wls_qr(
    freqs_hz::AbstractVector{Float64},
    desired_mag::AbstractVector{Float64},
    weights::AbstractVector{Float64},
    fs_hz::Float64,
    N::Int;
    irls_iters::Int=0,
    lp::Float64=4.0,
)::Vector{Float64}
    N_odd = isodd(N) ? N : N + 1
    M = (N_odd - 1) >> 1
    K = length(freqs_hz)
    A = Matrix{Float64}(undef, K, M + 1)
    @inbounds for k in 1:K
        w = 2π * freqs_hz[k] / fs_hz
        A[k, 1] = 1.0
        for m in 1:M
            A[k, m + 1] = cos(m * w)
        end
    end

    w_cur = Float64[max(wi, 1e-12) for wi in weights]
    a = zeros(Float64, M + 1)
    n_passes = max(1, 1 + irls_iters)
    for iter in 1:n_passes
        sw = sqrt.(w_cur)
        Aw = A .* sw
        bw = desired_mag .* sw
        F = qr(Aw)
        a_new = F \ bw
        if iter > 1 && lp > 2.0
            tau = 1.0 / (lp - 1.0)
            a .= tau .* a_new .+ (1.0 - tau) .* a
        else
            a = a_new
        end
        if iter < n_passes
            res = A * a .- desired_mag
            eps_r = 1e-6
            @inbounds for k in 1:K
                w_cur[k] = max(weights[k] * (abs(res[k]) + eps_r)^(lp - 2.0), 1e-12)
            end
        end
    end

    h = Vector{Float64}(undef, N_odd)
    h[M + 1] = a[1]
    @inbounds for m in 1:M
        val = 0.5 * a[m + 1]
        h[M + 1 - m] = val
        h[M + 1 + m] = val
    end
    return h
end

"""
    synthesize_linear_windowed(mag_rfft, ws, N; window_type=:kaiser, kaiser_beta=6.5, cheb_atten_db=70.0) -> Vector{Float64}

Linear-phase Type-I FIR via regularized frequency sampling (`FFTL.plan_irfft`) + Kaiser or Dolph-Chebyshev windowing.
"""
function synthesize_linear_windowed(
    mag_rfft::AbstractVector{Float64},
    ws::SpectralWorkspace,
    N::Int;
    window_type::Symbol=:kaiser,
    kaiser_beta::Float64=6.5,
    cheb_atten_db::Float64=70.0,
    tukey_alpha::Float64=0.5,
    dpss_nw::Float64=3.0,
)::Vector{Float64}
    N_odd = isodd(N) ? N : N + 1
    M = (N_odd - 1) >> 1
    n_fft = ws.n_fft
    @inbounds for k in 1:(ws.n_rfft)
        ws.spec_buf[k] = ComplexF64(mag_rfft[k], 0.0)
    end
    irfft!(ws.real_buf, ws, ws.spec_buf)

    win = build_window(
        window_type, N_odd;
        beta=kaiser_beta, atten_db=cheb_atten_db, alpha=tukey_alpha, nw=dpss_nw,
    )

    h = Vector{Float64}(undef, N_odd)
    @inbounds for i in 1:N_odd
        src = mod(i - 1 - M, n_fft) + 1
        h[i] = ws.real_buf[src] * win[i]
    end
    return h
end
