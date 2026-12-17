# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module BatchedSpectral

using AllocCheck
using FFTL
using LinearAlgebra: mul!

export BatchedSpectralPlan,
    select_spectral_backend,
    eval_batch_freq_and_gd!,
    verify_batch_kernels_noalloc!

"""
    select_spectral_backend(n_fft, batch_size; preference=:auto, array_type=Matrix) -> Symbol

Pick the execution backend for a batched spectral plan:
- `:cpu_batched`: one single-threaded `FFTL` plan over the `(n_fft, batch_size)` matrix (safe inside
  MOO workers that already parallelize candidates);
- `:cpu_threads`: the same batched plan with `FFTL` internal threads (`Threads.nthreads()`), chosen by
  `:auto` only when Julia runs multi-threaded and the batch holds at least `2^16` samples;
- `:device`: any non-`Array` matrix type (e.g. a GPU array whose package loads `FFTL`'s
  `GPUArraysCore`/`KernelAbstractions` extension); no GPU package is a dependency of this project.
"""
function select_spectral_backend(
    n_fft::Int,
    batch_size::Int;
    preference::Symbol=:auto,
    array_type::Type=Matrix,
)::Symbol
    (ispow2(n_fft) && n_fft >= 16) || throw(ArgumentError("n_fft must be a power of two >= 16"))
    batch_size >= 1 || throw(ArgumentError("batch_size must be >= 1"))
    array_type <: Array || return :device
    preference in (:cpu_batched, :cpu_threads) && return preference
    preference == :auto || throw(ArgumentError("preference must be :auto, :cpu_batched or :cpu_threads"))
    return (Threads.nthreads() > 1 && n_fft * batch_size >= (1 << 16)) ? :cpu_threads : :cpu_batched
end

"""
    BatchedSpectralPlan(n_fft, batch_size; preference=:auto, array_type=Matrix)

One `FFTL.plan_rfft(buf, 1)` over an `(n_fft, batch_size)` matrix (plus its `plan_irfft` inverse) and
the work buffers needed to evaluate `H[k, b]` and group delay `tau_g[k, b]` of `batch_size` FIR
candidates with two batched FFTs. `array_type` injects the storage family (`Matrix` by default).
"""
struct BatchedSpectralPlan{A<:AbstractMatrix{Float64}, C<:AbstractMatrix{ComplexF64}, V<:AbstractVector{Float64}, P, IP}
    n_fft::Int
    n_rfft::Int
    batch_size::Int
    backend::Symbol
    buf::A        # zero-padded taps, one candidate per column
    buf_n::A      # n .* taps (derivative-of-phase numerator)
    spec_n::C     # FFT of buf_n
    ramp::V       # 0, 1, ..., n_fft - 1
    p_rfft::P
    p_irfft::IP
end

function BatchedSpectralPlan(
    n_fft::Int,
    batch_size::Int;
    preference::Symbol=:auto,
    array_type::Type=Matrix,
)
    backend = select_spectral_backend(n_fft, batch_size; preference=preference, array_type=array_type)
    n_rfft = (n_fft >> 1) + 1
    host = zeros(Float64, n_fft, batch_size)
    buf = backend == :device ? array_type(host) : host
    buf_n = similar(buf)
    fill!(buf_n, 0.0)
    spec_n = similar(buf, ComplexF64, n_rfft, batch_size)
    ramp = similar(buf, Float64, n_fft)
    copyto!(ramp, collect(0.0:Float64(n_fft - 1)))
    threads = backend == :cpu_threads ? Threads.nthreads() : 1
    p_rfft = FFTL.plan_rfft(buf, 1; threads=threads)
    p_irfft = FFTL.plan_irfft(spec_n, n_fft, 1; threads=threads)
    return BatchedSpectralPlan(n_fft, n_rfft, batch_size, backend, buf, buf_n, spec_n, ramp, p_rfft, p_irfft)
end

# CPU kernels: dominance guard + GC.@preserve/unsafe_load/unsafe_store! (house pattern of OracleBMOA's FIR
# kernels) so LLVM emits no BoundsError edges and AllocCheck proves them allocation-free under --check-bounds=yes
function _load_taps_cpu!(buf::Matrix{Float64}, buf_n::Matrix{Float64}, ramp::Vector{Float64}, taps::Matrix{Float64})::Nothing
    n_fft, P = size(buf)
    N = size(taps, 1)
    (size(buf_n) == (n_fft, P) && length(ramp) >= n_fft && size(taps, 2) == P && N <= n_fft) || return nothing
    GC.@preserve buf buf_n ramp taps begin
        pb, pbn, pr, pt = pointer(buf), pointer(buf_n), pointer(ramp), pointer(taps)
        for b in 0:(P - 1)
            for i in 1:N
                v = unsafe_load(pt, i + b * N)
                unsafe_store!(pb, v, i + b * n_fft)
                unsafe_store!(pbn, unsafe_load(pr, i) * v, i + b * n_fft)
            end
            for i in (N + 1):n_fft
                unsafe_store!(pb, 0.0, i + b * n_fft)
                unsafe_store!(pbn, 0.0, i + b * n_fft)
            end
        end
    end
    return nothing
end

function _group_delay_cpu!(gd::Matrix{Float64}, H::Matrix{ComplexF64}, spec_n::Matrix{ComplexF64}, f2::Float64)::Nothing
    n = length(H)
    (length(gd) == n && length(spec_n) == n) || return nothing
    GC.@preserve gd H spec_n begin
        pg, ph, ps = pointer(gd), pointer(H), pointer(spec_n)
        for i in 1:n
            h = unsafe_load(ph, i)
            d = abs2(h)
            unsafe_store!(pg, d < f2 ? 0.0 : real(unsafe_load(ps, i) * conj(h)) / d, i)
        end
    end
    return nothing
end

"""
    verify_batch_kernels_noalloc!(buf, buf_n, ramp, taps, gd, H, spec_n, f2) -> Nothing

`AllocCheck.@check_allocs ignore_throw=false` proof that the CPU pre/post-FFT kernels of
`eval_batch_freq_and_gd!` never allocate (the FFTs themselves are `FFTL` `mul!` into preallocated buffers).
"""
@noinline @check_allocs ignore_throw=false function verify_batch_kernels_noalloc!(
    buf::Matrix{Float64}, buf_n::Matrix{Float64}, ramp::Vector{Float64}, taps::Matrix{Float64},
    gd::Matrix{Float64}, H::Matrix{ComplexF64}, spec_n::Matrix{ComplexF64}, f2::Float64,
)::Nothing
    _load_taps_cpu!(buf, buf_n, ramp, taps)
    _group_delay_cpu!(gd, H, spec_n, f2)
    return nothing
end

"""
    eval_batch_freq_and_gd!(H_mat, gd_mat, plan, taps_mat; mag_floor=1e-6) -> (H_mat, gd_mat)

For every column `b` of `taps_mat` (`N x batch_size`, `N <= n_fft`), write the one-sided response
`H_mat[k, b]` and group delay in samples `gd_mat[k, b] = Re{FFT(n h) conj(H)} / |H|^2` (0 where
`|H| < mag_floor`), i.e. exactly `eval_freq_response!` + `group_delay_samples!` per candidate, using
two batched FFTs. CPU plans run explicit-loop kernels (allocation-free); `:device` plans use broadcasts
only, so no scalar indexing reaches a GPU array.
"""
function eval_batch_freq_and_gd!(
    H_mat::AbstractMatrix{ComplexF64},
    gd_mat::AbstractMatrix{Float64},
    plan::BatchedSpectralPlan,
    taps_mat::AbstractMatrix{Float64};
    mag_floor::Float64=1e-6,
)
    N = size(taps_mat, 1)
    N <= plan.n_fft || throw(ArgumentError("FIR length $N exceeds plan n_fft $(plan.n_fft)"))
    size(taps_mat, 2) == plan.batch_size || throw(ArgumentError("taps_mat must have $(plan.batch_size) columns"))
    size(H_mat) == size(gd_mat) == (plan.n_rfft, plan.batch_size) ||
        throw(ArgumentError("H_mat and gd_mat must be ($(plan.n_rfft), $(plan.batch_size))"))
    f2 = mag_floor * mag_floor
    cpu = plan.backend != :device
    if cpu
        _load_taps_cpu!(plan.buf, plan.buf_n, plan.ramp, taps_mat)
    else
        @views plan.buf[1:N, :] .= taps_mat
        @views plan.buf[(N + 1):end, :] .= 0.0
        plan.buf_n .= plan.ramp .* plan.buf
    end
    mul!(H_mat, plan.p_rfft, plan.buf)
    mul!(plan.spec_n, plan.p_rfft, plan.buf_n)
    if cpu
        _group_delay_cpu!(gd_mat, H_mat, plan.spec_n, f2)
    else
        gd_mat .= ifelse.(abs2.(H_mat) .< f2, 0.0, real.(plan.spec_n .* conj.(H_mat)) ./ abs2.(H_mat))
    end
    return H_mat, gd_mat
end

end # module BatchedSpectral
