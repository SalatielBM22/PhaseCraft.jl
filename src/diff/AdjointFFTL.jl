# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module AdjointFFTL

using AllocCheck
using ..SpectralFFTL: SpectralWorkspace, rfft!, irfft!

export AdjointWorkspace,
    forward_spectra!,
    rfft_adjoint!,
    group_delay_smooth!,
    group_delay_forward_and_adjoint!,
    smooth_true_peak_4x_and_adjoint!,
    complex_step_grad,
    verify_adjoint_kernels_noalloc!

"""
    AdjointWorkspace(n_fft)

Pre-allocated buffers for the exact vector-Jacobian products (VJPs) of real FFTL transforms:
`ws` (`n_fft`) and `ws4` (`4 n_fft`, 4x true-peak oversampling), the spectra `H = rfft(h)` and
`D = rfft(n h[n])`, their cotangents `G_H`/`G_D`, the up-sampled spectra `H_up`/`Z_up` and the
time buffers `y_up`, `y_bar`, `tmp_time`. All `FFTL` plans are `threads=1`; no kernel allocates.
"""
struct AdjointWorkspace{W1, W4}
    ws::W1
    ws4::W4
    H::Vector{ComplexF64}
    D::Vector{ComplexF64}
    G_H::Vector{ComplexF64}
    G_D::Vector{ComplexF64}
    H_up::Vector{ComplexF64}
    Z_up::Vector{ComplexF64}
    y_up::Vector{Float64}
    y_bar::Vector{Float64}
    tmp_time::Vector{Float64}
    gd::Vector{Float64}
end

function AdjointWorkspace(n_fft::Int)
    ws = SpectralWorkspace(n_fft)
    ws4 = SpectralWorkspace(4 * n_fft)
    nr, nr4 = ws.n_rfft, ws4.n_rfft
    return AdjointWorkspace(
        ws, ws4,
        zeros(ComplexF64, nr), zeros(ComplexF64, nr), zeros(ComplexF64, nr), zeros(ComplexF64, nr),
        zeros(ComplexF64, nr4), zeros(ComplexF64, nr4),
        zeros(Float64, 4 * n_fft), zeros(Float64, 4 * n_fft), zeros(Float64, n_fft), zeros(Float64, nr),
    )
end

"""
    forward_spectra!(aw, h) -> aw

`aw.H = rfft(h)` and `aw.D = rfft(n h[n])` (`n = 0..N-1`), both zero-padded to `n_fft`.
"""
function forward_spectra!(aw::AdjointWorkspace, h::AbstractVector{Float64})
    M = aw.ws.n_fft
    N = length(h)
    N <= M || throw(ArgumentError("FIR length $N exceeds n_fft $M"))
    t = aw.tmp_time
    @inbounds for n in 1:M
        t[n] = n <= N ? h[n] : 0.0
    end
    rfft!(aw.H, aw.ws, t)
    @inbounds for n in 1:N
        t[n] *= Float64(n - 1)
    end
    rfft!(aw.D, aw.ws, t)
    return aw
end

@inline function _adjoint_spectrum!(S, G_H, n_fft::Int, nr::Int)
    M = Float64(n_fft)
    @inbounds S[1] = ComplexF64(M * real(G_H[1]), 0.0)
    @inbounds S[nr] = ComplexF64(M * real(G_H[nr]), 0.0)
    half = 0.5 * M
    @inbounds for k in 2:(nr - 1)
        S[k] = half * G_H[k]
    end
    return S
end

@inline function _accumulate_taps!(grad_h, tmp, n_taps::Int, ramp::Bool)
    @inbounds for n in 1:n_taps
        grad_h[n] += ramp ? Float64(n - 1) * tmp[n] : tmp[n]
    end
    return grad_h
end

"""
    rfft_adjoint!(grad_h, ws, G_H, n_taps, ramp=false) -> grad_h

Exact pullback of `H = rfft(h)` (`M = n_fft` even): for the cotangent
`G_H[k] = ∂L/∂Re H[k] + j ∂L/∂Im H[k]` it accumulates `grad_h[n] += Re(Σ_k G_H[k] e^{+j2πkn/M})`
through one `irfft` of the scaled spectrum (`M` on DC/Nyquist real parts, `M/2` inside).
`ramp=true` pulls back `D = rfft(n h[n])` instead (`grad_h[n+1] += n tmp[n+1]`).
Uses `ws.spec_buf` and `ws.real_buf` as scratch.
"""
function rfft_adjoint!(
    grad_h::AbstractVector{Float64},
    ws::SpectralWorkspace,
    G_H::AbstractVector{ComplexF64},
    n_taps::Int,
    ramp::Bool=false,
)
    _adjoint_spectrum!(ws.spec_buf, G_H, ws.n_fft, ws.n_rfft)
    _accumulate_taps!(grad_h, irfft!(ws.real_buf, ws, ws.spec_buf), n_taps, ramp)
    return grad_h
end

"""
    group_delay_smooth!(gd_out, H, D; eps_floor=1e-6) -> gd_out

Smooth group delay in samples `τ[k] = Re(D[k] conj(H[k])) / (|H[k]|² + ε²)`.
"""
function group_delay_smooth!(gd_out, H, D; eps_floor::Float64=1e-6)
    e2 = eps_floor * eps_floor
    @inbounds for k in eachindex(gd_out)
        gd_out[k] = real(D[k] * conj(H[k])) / (abs2(H[k]) + e2)
    end
    return gd_out
end

"""
    group_delay_forward_and_adjoint!(gd_out, G_H_acc, G_D_out, H, D, u_gd; eps_floor=1e-6) -> gd_out

Forward smooth group delay (see `group_delay_smooth!`) and its exact VJP for `u[k] = ∂L/∂τ[k]`:
`G_D_out[k] = (u_k/d_k) H[k]` and `G_H_acc[k] += (u_k/d_k)(D[k] - 2 τ[k] H[k])`, `d_k = |H[k]|² + ε²`.
Pull `G_D_out` back to taps with `rfft_adjoint!(grad_h, ws, G_D_out, n_taps, true)`.
"""
function group_delay_forward_and_adjoint!(gd_out, G_H_acc, G_D_out, H, D, u_gd; eps_floor::Float64=1e-6)
    e2 = eps_floor * eps_floor
    @inbounds for k in eachindex(gd_out)
        d = abs2(H[k]) + e2
        tau = real(D[k] * conj(H[k])) / d
        gd_out[k] = tau
        s = u_gd[k] / d
        G_D_out[k] = s * H[k]
        G_H_acc[k] += s * (D[k] - 2.0 * tau * H[k])
    end
    return gd_out
end

"""
    smooth_true_peak_4x_and_adjoint!(G_H_acc, aw, H; beta=40.0) -> p

C∞ log-sum-exp proxy of the 4x zero-padded impulse true peak (same up-sampling as
`HotMetrics.compute_true_peak_4x_dbtp!`):
`p = (1/β) ln Σ_m (e^{β(y_m - y_max)} + e^{-β(y_m + y_max)}) + y_max`, `y = irfft(H_up)`,
bounded by `max|y| <= p <= max|y| + ln(2 M4)/β` (a guaranteed over-estimate, so `p <= limit`
certifies the exact peak). Accumulates `∂p/∂H` into `G_H_acc` exactly (`∂p/∂y_max ≡ 0`).
"""
function smooth_true_peak_4x_and_adjoint!(G_H_acc, aw::AdjointWorkspace, H; beta::Float64=40.0)
    n_r1 = aw.ws.n_rfft
    _tp_upsample!(aw.H_up, H, n_r1)
    p = _tp_lse_pullback!(aw.y_bar, irfft!(aw.y_up, aw.ws4, aw.H_up), beta)
    _tp_fold!(G_H_acc, rfft!(aw.Z_up, aw.ws4, aw.y_bar), n_r1, aw.ws4.n_fft)
    return p
end

@inline function _tp_upsample!(Hu, H, n_r1::Int)
    @inbounds for k in 1:n_r1
        Hu[k] = 4.0 * H[k]
    end
    @inbounds Hu[n_r1] *= 0.5
    @inbounds for k in (n_r1 + 1):length(Hu)
        Hu[k] = zero(ComplexF64)
    end
    return Hu
end

# Shifted LSE (overflow-free for any beta * max|y|) and its pullback y_bar = dp/dy
@inline function _tp_lse_pullback!(yb, y, beta::Float64)::Float64
    ymax = 0.0
    @inbounds for m in eachindex(y)
        ymax = max(ymax, abs(y[m]))
    end
    S = 0.0
    @inbounds for m in eachindex(y)
        ep = exp(beta * (y[m] - ymax))
        en = exp(-beta * (y[m] + ymax))
        S += ep + en
        yb[m] = ep - en
    end
    invS = 1.0 / S
    @inbounds for m in eachindex(yb)
        yb[m] *= invS
    end
    return log(S) / beta + ymax
end

# C2R pullback: DC carries 1/M4, interior bins (n_r1 < n_r4) 2/M4; chain through H_up = 4H (2H at n_r1)
@inline function _tp_fold!(G_H_acc, Z, n_r1::Int, n_fft4::Int)
    M4 = Float64(n_fft4)
    @inbounds G_H_acc[1] += 4.0 * real(Z[1]) / M4
    c = 8.0 / M4
    @inbounds for k in 2:(n_r1 - 1)
        G_H_acc[k] += c * Z[k]
    end
    @inbounds G_H_acc[n_r1] += 0.5 * c * Z[n_r1]
    return G_H_acc
end

"""
    complex_step_grad(loss_fn, h; eps=1e-20) -> Vector{Float64}

Complex-step derivative `∂L/∂h_j = Im L(h + i ε e_j) / ε` (Squire & Trapp 1998): no subtractive
cancellation, so it is exact to machine precision for any holomorphic extension `loss_fn` of `L`.
"""
function complex_step_grad(loss_fn, h::AbstractVector{<:Real}; eps::Float64=1e-20)::Vector{Float64}
    hc = ComplexF64.(h)
    g = Vector{Float64}(undef, length(h))
    for j in eachindex(h)
        hc[j] = complex(Float64(h[j]), eps)
        g[j] = imag(loss_fn(hc)) / eps
        hc[j] = complex(Float64(h[j]), 0.0)
    end
    return g
end

"""
    verify_adjoint_kernels_noalloc!(grad_h, aw, u_gd, n_taps, beta) -> Float64

`AllocCheck.@check_allocs` static proof (non-throwing paths) that every CPU pre/post-FFT kernel of
the VJPs (`rfft` pullback scaling/accumulation, group delay, 4x up-sampling, LSE pullback and
C2R fold) never allocates; the FFTs themselves are `FFTL` `mul!` into preallocated buffers.
"""
@noinline @check_allocs function verify_adjoint_kernels_noalloc!(
    grad_h::Vector{Float64},
    aw::AdjointWorkspace,
    u_gd::Vector{Float64},
    n_taps::Int,
    beta::Float64,
)::Float64
    _adjoint_spectrum!(aw.ws.spec_buf, aw.G_H, aw.ws.n_fft, aw.ws.n_rfft)
    _accumulate_taps!(grad_h, aw.tmp_time, n_taps, true)
    group_delay_forward_and_adjoint!(aw.gd, aw.G_H, aw.G_D, aw.H, aw.D, u_gd)
    _tp_upsample!(aw.H_up, aw.H, aw.ws.n_rfft)
    p = _tp_lse_pullback!(aw.y_bar, aw.y_up, beta)
    _tp_fold!(aw.G_H, aw.Z_up, aw.ws.n_rfft, aw.ws4.n_fft)
    return p
end

end # module AdjointFFTL
