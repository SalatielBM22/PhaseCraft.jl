# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module SpectralFFTL

using FFTL
using LinearAlgebra

export SpectralWorkspace,
    next_pow2,
    rfft!,
    irfft!,
    fft!,
    ifft!,
    dht!,
    eval_freq_response!,
    unwrap_phase!,
    group_delay_samples!,
    hilbert_analytic!,
    bigfloat_fft_oracle,
    bigfloat_kolmogorov_minphase_oracle,
    kolmogorov_simpson_minphase_oracle,
    kolmogorov_trapezoidal_minphase_oracle

@inline function next_pow2(n::Int)::Int
    n <= 1 && return 1
    return 1 << (64 - leading_zeros(n - 1))
end

"""
    SpectralWorkspace{PR, PIR, PF, PIF, PD}

Pre-allocated per-worker FFTL workspace (all plans built with `threads=1`) for zero-allocation
hot-loop spectral evaluation, R2R Hartley transforms (DHT), and Hilbert/cepstral operations.
"""
struct SpectralWorkspace{PR, PIR, PF, PIF, PD}
    n_fft::Int
    n_rfft::Int
    p_rfft::PR
    p_irfft::PIR
    p_fft::PF
    p_ifft::PIF
    p_dht::PD
    real_buf::Vector{Float64}
    real_buf2::Vector{Float64}
    dht_buf::Vector{Float64}
    spec_buf::Vector{ComplexF64}
    spec_buf2::Vector{ComplexF64}
    c_buf::Vector{ComplexF64}
    c_buf2::Vector{ComplexF64}
end

function SpectralWorkspace(n_fft::Int)
    ispow2(n_fft) && n_fft >= 16 || throw(ArgumentError("n_fft must be a power of two >= 16"))
    n_rfft = (n_fft >> 1) + 1
    real_buf = zeros(Float64, n_fft)
    real_buf2 = zeros(Float64, n_fft)
    dht_buf = zeros(Float64, n_fft)
    spec_buf = zeros(ComplexF64, n_rfft)
    spec_buf2 = zeros(ComplexF64, n_rfft)
    c_buf = zeros(ComplexF64, n_fft)
    c_buf2 = zeros(ComplexF64, n_fft)

    # Strictly single-threaded plans to prevent nested oversubscription in MOO workers
    p_rfft = FFTL.plan_rfft(real_buf; threads=1)
    p_irfft = FFTL.plan_irfft(spec_buf, n_fft; threads=1)
    p_fft = FFTL.plan_fft(c_buf; threads=1)
    p_ifft = FFTL.plan_ifft(c_buf; threads=1)
    p_dht = FFTL.plan_r2r(real_buf, FFTL.DHT; threads=1)

    return SpectralWorkspace(
        n_fft,
        n_rfft,
        p_rfft,
        p_irfft,
        p_fft,
        p_ifft,
        p_dht,
        real_buf,
        real_buf2,
        dht_buf,
        spec_buf,
        spec_buf2,
        c_buf,
        c_buf2,
    )
end

@inline function rfft!(out::Vector{ComplexF64}, ws::SpectralWorkspace, inp::Vector{Float64})
    mul!(out, ws.p_rfft, inp)
    return out
end

@inline function irfft!(out::Vector{Float64}, ws::SpectralWorkspace, inp::Vector{ComplexF64})
    mul!(out, ws.p_irfft, inp)
    return out
end

@inline function fft!(out::Vector{ComplexF64}, ws::SpectralWorkspace, inp::Vector{ComplexF64})
    mul!(out, ws.p_fft, inp)
    return out
end

@inline function ifft!(out::Vector{ComplexF64}, ws::SpectralWorkspace, inp::Vector{ComplexF64})
    mul!(out, ws.p_ifft, inp)
    return out
end

@inline function dht!(out::Vector{Float64}, ws::SpectralWorkspace, inp::Vector{Float64})
    mul!(out, ws.p_dht, inp)
    return out
end

"""
    eval_freq_response!(H_out, ws, h) -> Vector{ComplexF64}

Zero-allocation evaluation of the one-sided frequency response `H[k]` (`k = 1..n_rfft`)
of real FIR tap vector `h` via `FFTL.plan_rfft`.
"""
function eval_freq_response!(
    H_out::Vector{ComplexF64},
    ws::SpectralWorkspace,
    h::AbstractVector{Float64},
)::Vector{ComplexF64}
    N = length(h)
    N <= ws.n_fft || throw(ArgumentError("FIR length $N exceeds workspace n_fft $(ws.n_fft)"))
    buf = ws.real_buf
    @inbounds for i in 1:N
        buf[i] = h[i]
    end
    @inbounds for i in (N + 1):(ws.n_fft)
        buf[i] = 0.0
    end
    rfft!(H_out, ws, buf)
    return H_out
end

"""
    unwrap_phase!(phase_out, H) -> Vector{Float64}

Compute unwrapped phase in radians directly from complex frequency response `H` with zero allocations.
"""
function unwrap_phase!(
    phase_out::Vector{Float64},
    H::AbstractVector{ComplexF64},
)::Vector{Float64}
    n = length(H)
    n == 0 && return phase_out
    @inbounds begin
        prev = angle(H[1])
        phase_out[1] = prev
        offset = 0.0
        for i in 2:n
            curr = angle(H[i])
            d = curr - prev
            if d > π
                offset -= 2π
            elseif d < -π
                offset += 2π
            end
            phase_out[i] = curr + offset
            prev = curr
        end
    end
    return phase_out
end

"""
    group_delay_samples!(gd_out, ws, h; mag_floor=1e-6) -> Vector{Float64}

Compute exact FIR group delay in samples via the algebraic identity:
    tau_g(w) = Re( FFT(n * h[n]) / FFT(h[n]) )
avoiding phase-unwrapping discontinuities. Bins with `|H| < mag_floor` are clamped safely.
"""
function group_delay_samples!(
    gd_out::Vector{Float64},
    ws::SpectralWorkspace,
    h::AbstractVector{Float64};
    mag_floor::Float64=1e-6,
)::Vector{Float64}
    N = length(h)
    eval_freq_response!(ws.spec_buf, ws, h)
    buf = ws.real_buf2
    @inbounds for i in 1:N
        buf[i] = Float64(i - 1) * h[i]
    end
    @inbounds for i in (N + 1):(ws.n_fft)
        buf[i] = 0.0
    end
    rfft!(ws.spec_buf2, ws, buf)
    f2 = mag_floor * mag_floor
    @inbounds for k in 1:(ws.n_rfft)
        H = ws.spec_buf[k]
        denom = abs2(H)
        if denom < f2
            gd_out[k] = 0.0
        else
            gd_out[k] = real(ws.spec_buf2[k] * conj(H)) / denom
        end
    end
    return gd_out
end

"""
    hilbert_analytic!(analytic_out, ws, x) -> Vector{ComplexF64}

Compute the discrete-time analytic signal `x_a[n] = x[n] + j H{x[n]}` (Marple 1999,
*IEEE TSP* 47(9):2600-2603) using `FFTL.jl` for Energy Time Curve (ETC) computation.
"""
function hilbert_analytic!(
    analytic_out::Vector{ComplexF64},
    ws::SpectralWorkspace,
    x::AbstractVector{Float64},
)::Vector{ComplexF64}
    N = length(x)
    M = ws.n_fft
    N <= M || throw(ArgumentError("Signal length $N exceeds workspace n_fft $M"))
    @inbounds for i in 1:N
        ws.c_buf[i] = ComplexF64(x[i], 0.0)
    end
    @inbounds for i in (N + 1):M
        ws.c_buf[i] = zero(ComplexF64)
    end
    fft!(ws.c_buf2, ws, ws.c_buf)
    half = M >> 1
    @inbounds begin
        # DC (index 1) and Nyquist (index half+1) unchanged; positive freqs x2; negative freqs x0
        for k in 2:half
            ws.c_buf2[k] *= 2.0
        end
        for k in (half + 2):M
            ws.c_buf2[k] = zero(ComplexF64)
        end
    end
    ifft!(analytic_out, ws, ws.c_buf2)
    return analytic_out
end

"""
    bigfloat_fft_oracle(x::AbstractVector{Float64}; bits::Int=256) -> Vector{Complex{BigFloat}}

Compute high-precision (>128-bit) FFT golden oracle natively via `FFTL.jl`'s generic `BigFloat` path.
"""
function bigfloat_fft_oracle(x::AbstractVector{Float64}; bits::Int=256)::Vector{Complex{BigFloat}}
    bits >= 128 || throw(ArgumentError("Oracle precision must be >= 128 bits"))
    return setprecision(BigFloat, bits) do
        xb = Complex{BigFloat}[Complex{BigFloat}(BigFloat(v), BigFloat(0)) for v in x]
        p = FFTL.plan_fft(xb; threads=1)
        return p * xb
    end
end

"""
    bigfloat_kolmogorov_minphase_oracle(mag_full::AbstractVector{Float64}, n_taps::Int; bits::Int=256, mag_floor::Float64=1e-12) -> Vector{BigFloat}

High-precision (`>= 128-bit`) Kolmogorov spectral factorization oracle executed natively with `FFTL.jl`
on `BigFloat` arrays, returning `n_taps` minimum-phase impulse response coefficients.
"""
function bigfloat_kolmogorov_minphase_oracle(
    mag_full::AbstractVector{Float64},
    n_taps::Int;
    bits::Int=256,
    mag_floor::Float64=1e-12,
)::Vector{BigFloat}
    bits >= 128 || throw(ArgumentError("Oracle precision must be >= 128 bits"))
    M = length(mag_full)
    ispow2(M) || throw(ArgumentError("mag_full length must be a power of two"))
    half = M >> 1
    return setprecision(BigFloat, bits) do
        fl = BigFloat(mag_floor)
        log_mag = Vector{Complex{BigFloat}}(undef, M)
        @inbounds for k in 1:M
            v = BigFloat(mag_full[k])
            log_mag[k] = Complex{BigFloat}(log(v > fl ? v : fl), BigFloat(0))
        end
        p_fft = FFTL.plan_fft(log_mag; threads=1)
        p_ifft = FFTL.plan_ifft(log_mag; threads=1)
        cep = p_ifft * log_mag
        # Causal Kolmogorov lifter
        cep_c = zeros(Complex{BigFloat}, M)
        cep_c[1] = Complex{BigFloat}(real(cep[1]), BigFloat(0))
        for k in 2:half
            cep_c[k] = Complex{BigFloat}(BigFloat(2) * real(cep[k]), BigFloat(0))
        end
        cep_c[half + 1] = Complex{BigFloat}(real(cep[half + 1]), BigFloat(0))
        log_H = p_fft * cep_c
        H_mp = Vector{Complex{BigFloat}}(undef, M)
        @inbounds for k in 1:M
            H_mp[k] = exp(log_H[k])
        end
        h_full = p_ifft * H_mp
        return BigFloat[real(h_full[i]) for i in 1:n_taps]
    end
end

"""
    kolmogorov_simpson_minphase_oracle(log_mag_fn, omegas; n_subdiv=512, n_harm=128) -> Vector{Float64}

Structurally independent **zero-FFT** Kolmogorov minimum-phase oracle using composite Simpson 1/3
quadrature to compute cosine cepstral coefficients `c_n = (2/pi) int_0^pi L(theta) cos(n*theta) dtheta`
and reconstruct `phi_min(w) = -sum_{n=1}^{n_harm} c_n sin(n*w)`.
"""
function kolmogorov_simpson_minphase_oracle(
    log_mag_fn::Function,
    omegas::AbstractVector{Float64};
    n_subdiv::Int=512,
    n_harm::Int=128,
)::Vector{Float64}
    iseven(n_subdiv) && n_subdiv >= 4 || throw(ArgumentError("n_subdiv must be even >= 4"))
    n_harm < (n_subdiv >> 1) || throw(ArgumentError("Quadrature anti-aliasing requires n_harm < n_subdiv/2"))
    step = π / n_subdiv
    thetas = Float64[k * step for k in 0:n_subdiv]
    Lvals = Float64[log_mag_fn(θ) for θ in thetas]

    # Composite Simpson 1/3 weights
    w_simp = Vector{Float64}(undef, n_subdiv + 1)
    w_simp[1] = 1.0
    w_simp[end] = 1.0
    for k in 2:n_subdiv
        w_simp[k] = iseven(k) ? 4.0 : 2.0
    end
    scale = (2.0 / π) * (step / 3.0)

    c = zeros(Float64, n_harm)
    @inbounds for n in 1:n_harm
        acc = 0.0
        for k in 1:(n_subdiv + 1)
            acc += w_simp[k] * Lvals[k] * cos(n * thetas[k])
        end
        c[n] = scale * acc
    end

    phi = Vector{Float64}(undef, length(omegas))
    @inbounds for i in eachindex(omegas)
        w = omegas[i]
        s = 0.0
        for n in 1:n_harm
            s += c[n] * sin(n * w)
        end
        phi[i] = -s
    end
    return phi
end

"""
    kolmogorov_trapezoidal_minphase_oracle(log_mag_fn, omegas; n_subdiv=128, n_harm=64, bits=256) -> Vector{BigFloat}

Zero-FFT Kolmogorov minimum-phase oracle in `BigFloat(bits)` using the periodic trapezoidal rule
(Trefethen & Weideman 2014, SIAM Review 56(3):385-458, DOI 10.1137/130932132). For the smooth even periodic
`L(theta) = ln|H(e^{j theta})|` (`log_mag_fn` receives `BigFloat` angles), the folded rule on `[0, pi]` with
`M = n_subdiv` panels gives `c_n = (2/M) [L(0)/2 + sum_{k=1}^{M-1} L(pi k/M) cos(pi k n/M) + (-1)^n L(pi)/2]`
whose only error is aliasing (`c_n + c_{2M-n} + ...`): exponential in `M`, unlike composite Simpson 1/3.
Returns `phi_min(w) = -sum_{n=1}^{n_harm} c_n sin(n w)` at `omegas`.
"""
function kolmogorov_trapezoidal_minphase_oracle(
    log_mag_fn::Function,
    omegas::AbstractVector{<:Real};
    n_subdiv::Int=128,
    n_harm::Int=64,
    bits::Int=256,
)::Vector{BigFloat}
    bits > 128 || throw(ArgumentError("Oracle precision must be strictly > 128 bits"))
    n_subdiv >= 4 || throw(ArgumentError("n_subdiv must be >= 4"))
    1 <= n_harm < n_subdiv || throw(ArgumentError("Require 1 <= n_harm < n_subdiv"))
    return setprecision(BigFloat, bits) do
        M = n_subdiv
        L = BigFloat[BigFloat(log_mag_fn(BigFloat(pi) * k / M)) for k in 0:M]
        c = BigFloat[(2 / BigFloat(M)) * (L[1] / 2 + (isodd(n) ? -L[M + 1] : L[M + 1]) / 2 +
            sum(L[k + 1] * cospi(BigFloat(k * n) / M) for k in 1:(M - 1))) for n in 1:n_harm]
        BigFloat[-sum(c[n] * sin(n * BigFloat(w)) for n in 1:n_harm) for w in omegas]
    end
end

end # module SpectralFFTL
