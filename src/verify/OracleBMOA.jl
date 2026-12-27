# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module OracleBMOA

using AllocCheck
using DoubleFloats
using LinearAlgebra
using Random
using ..SpectralFFTL: SpectralWorkspace, eval_freq_response!, next_pow2, bigfloat_fft_oracle

export BMOAFamilyReport,
    BMOAAuditSummary,
    BMOA_STRESS_FAMILIES,
    bmoa_stress_family,
    classify_bmoa_attribution,
    fir_eval_direct_kernel!,
    fir_eval_fma_kernel!,
    fir_eval_direct_window_kernel!,
    fir_eval_fma_window_kernel!,
    verify_fir_eval_direct_noalloc!,
    verify_fir_eval_fma_noalloc!,
    verify_fir_eval_direct_window_noalloc!,
    verify_fir_eval_fma_window_noalloc!,
    bigfloat_fir_oracle,
    double64_fir_eval,
    fractional_ulp_error,
    run_bmoa_audit,
    direct_bigfloat_dft,
    verify_fftl_bigfloat_parity,
    verify_genericfft_bigfloat_parity

const BMOA_STRESS_FAMILIES = (
    :catastrophic_cancellation,
    :wide_dynamic_range,
    :mixed_magnitudes,
    :near_unit_circle_resonance,
    :sign_alternating_ramp,
)

"""
    bmoa_stress_family(family::Symbol, n_samples::Int; seed=UInt64(20260401)) -> Vector{Float64}

Generate exact quantized IEEE 754 `Float64` input vector `x_q` for one of the 5 deterministic
linear-FIR DSP stress families adapted from Jiang et al. (2026, arXiv:2607.27270v1) BMOA
(`<B, M, O>`). BMOA is an operational diagnostic attribution interface, not a formal proof system.
"""
function bmoa_stress_family(
    family::Symbol,
    n_samples::Int;
    seed::UInt64=UInt64(20260401),
)::Vector{Float64}
    n_samples >= 16 || throw(ArgumentError("n_samples must be >= 16"))
    rng = MersenneTwister(seed)
    x = Vector{Float64}(undef, n_samples)

    if family == :catastrophic_cancellation
        # Opposite-sign large pairs + tiny residual (1e7 dynamic cancellation ratio)
        @inbounds for n in 1:n_samples
            base = isodd(n) ? 1.0e6 : -1.0e6
            x[n] = base + 1.0e-1 * sin(2π * 997.0 * (n - 1) / 48_000.0)
        end
    elseif family == :wide_dynamic_range
        # Geometric amplitude decay across 120 dB (1.0 -> 1e-6)
        @inbounds for n in 1:n_samples
            g = 10.0^(-6.0 * (n - 1) / max(n_samples - 1, 1))
            x[n] = g * cos(2π * 0.137 * (n - 1))
        end
    elseif family == :mixed_magnitudes
        # Interleaved large/small signed impulses stressing accumulation order
        @inbounds for n in 1:n_samples
            r = randn(rng)
            scale = (n % 4 == 1) ? 1.0e4 : ((n % 4 == 2) ? -1.0e4 : 1.0e-3)
            x[n] = scale * (0.5 + 0.5 * r)
        end
    elseif family == :near_unit_circle_resonance
        # Multi-tone excitation near DC, passband edge, and Nyquist
        @inbounds for n in 1:n_samples
            k = Float64(n - 1)
            x[n] = 0.4 * sin(2π * 0.002 * k) + 0.4 * sin(2π * 0.249 * k) + 0.2 * cos(2π * 0.495 * k)
        end
    elseif family == :sign_alternating_ramp
        # Sign-alternating ramp stressing FMA contraction and round-half-to-even ties
        @inbounds for n in 1:n_samples
            s = isodd(n) ? 1.0 : -1.0
            x[n] = s * (Float64(n) / Float64(n_samples) + 2.0^(-24))
        end
    else
        throw(ArgumentError("Unknown BMOA stress family: $family. Valid: $BMOA_STRESS_FAMILIES"))
    end
    return x
end

# ---------------------------------------------------------------------------
# Throw-Free, Zero-Allocation Evaluation Kernels (AllocCheck ignore_throw=false)
# ---------------------------------------------------------------------------

# Shared throw-free core: outputs `n = n0..nx` into `y[n - n0 + 1]`, each summing `k = 1..min(n, nh)` in
# ascending order, so the full (`n0 = 1`) and steady-state (`n0 = nh`) kernels agree bit for bit.
_mul_then_add(hk::Float64, xk::Float64, acc::Float64)::Float64 = acc + (hk * xk)

@inline function _fir_eval_core!(op::F, y::Vector{Float64}, x::Vector{Float64}, h::Vector{Float64}, n0::Int)::Nothing where {F}
    nx = length(x)
    nh = length(h)
    ny = length(y)
    (nx <= 0 || nh <= 0 || n0 < 1 || ny < nx - n0 + 1) && return nothing
    GC.@preserve y x h begin
        py = pointer(y)
        px = pointer(x)
        ph = pointer(h)
        for n in n0:nx
            acc = 0.0
            kmax = n < nh ? n : nh
            for k in 1:kmax
                hk = unsafe_load(ph, k)
                xk = unsafe_load(px, n - k + 1)
                acc = op(hk, xk, acc)
            end
            unsafe_store!(py, acc, n - n0 + 1)
        end
    end
    return nothing
end

"""
    fir_eval_direct_kernel!(y, x, h) -> Nothing

Strict non-contracted (`fmul` then `fadd`, verified zero `llvm.fmuladd`/`fmadd`/`fmla` contraction
under Julia 1.11) causal FIR convolution kernel with explicit dominance guard and `GC.@preserve` +
`unsafe_load`/`unsafe_store!`. Statically verified zero-allocation under `AllocCheck` (`ignore_throw=false`).
"""
fir_eval_direct_kernel!(y::Vector{Float64}, x::Vector{Float64}, h::Vector{Float64})::Nothing =
    _fir_eval_core!(_mul_then_add, y, x, h, 1)

"""
    fir_eval_fma_kernel!(y, x, h) -> Nothing

Explicit IEEE 754 `fma` (FMA-contracted, emitting `@llvm.fma.f64`) causal FIR convolution kernel.
Statically verified zero-allocation under `AllocCheck.@check_allocs ignore_throw=false` even under `--check-bounds=yes`.
"""
fir_eval_fma_kernel!(y::Vector{Float64}, x::Vector{Float64}, h::Vector{Float64})::Nothing = _fir_eval_core!(fma, y, x, h, 1)

"""
    fir_eval_direct_window_kernel!(y, x, h) -> Nothing
    fir_eval_fma_window_kernel!(y, x, h) -> Nothing

Steady-state window of the direct / FMA kernels: only the `length(x) - length(h) + 1` outputs
`n = length(h)..length(x)` (into `y[1..]`), each of which exercises all `N = length(h)` taps, in `O(n_eval * N)`.
Bit-identical to the matching outputs of the full kernels (same core, same summation order).
"""
fir_eval_direct_window_kernel!(y::Vector{Float64}, x::Vector{Float64}, h::Vector{Float64})::Nothing =
    _fir_eval_core!(_mul_then_add, y, x, h, length(h))

fir_eval_fma_window_kernel!(y::Vector{Float64}, x::Vector{Float64}, h::Vector{Float64})::Nothing =
    _fir_eval_core!(fma, y, x, h, length(h))

@noinline @check_allocs ignore_throw=false function verify_fir_eval_direct_noalloc!(
    y::Vector{Float64},
    x::Vector{Float64},
    h::Vector{Float64},
)::Nothing
    return fir_eval_direct_kernel!(y, x, h)
end

@noinline @check_allocs ignore_throw=false function verify_fir_eval_fma_noalloc!(
    y::Vector{Float64},
    x::Vector{Float64},
    h::Vector{Float64},
)::Nothing
    return fir_eval_fma_kernel!(y, x, h)
end

@noinline @check_allocs ignore_throw=false function verify_fir_eval_direct_window_noalloc!(
    y::Vector{Float64}, x::Vector{Float64}, h::Vector{Float64},
)::Nothing
    return fir_eval_direct_window_kernel!(y, x, h)
end

@noinline @check_allocs ignore_throw=false function verify_fir_eval_fma_window_noalloc!(
    y::Vector{Float64}, x::Vector{Float64}, h::Vector{Float64},
)::Nothing
    return fir_eval_fma_window_kernel!(y, x, h)
end

# ---------------------------------------------------------------------------
# >128-Bit BigFloat(256) & Double64 Quantized-Input Oracles + Muller ULP
# ---------------------------------------------------------------------------

"""
    bigfloat_fir_oracle(x_q, h_q; bits=256, first_output=1) -> Vector{BigFloat}

Evaluate exact causal FIR convolution in `>= 256-bit` `BigFloat` precision strictly over the
exact quantized IEEE 754 input vector `x_q` and tap vector `h_q`, for outputs `first_output..length(x_q)`.
"""
function bigfloat_fir_oracle(
    x_q::AbstractVector{Float64},
    h_q::AbstractVector{Float64};
    bits::Int=256,
    first_output::Int=1,
)::Vector{BigFloat}
    bits > 128 || throw(ArgumentError("Oracle precision must be strictly > 128 bits"))
    nx = length(x_q)
    nh = length(h_q)
    return setprecision(BigFloat, bits) do
        xb = BigFloat[BigFloat(v) for v in x_q]
        hb = BigFloat[BigFloat(v) for v in h_q]
        yb = Vector{BigFloat}(undef, nx - first_output + 1)
        @inbounds for n in first_output:nx
            acc = BigFloat(0)
            kmax = min(n, nh)
            for k in 1:kmax
                acc += hb[k] * xb[n - k + 1]
            end
            yb[n - first_output + 1] = acc
        end
        return yb
    end
end

"""
    double64_fir_eval(x_q, h_q; first_output=1) -> Vector{Double64}

Evaluate causal FIR convolution in 106-bit `Double64` (double-double) intermediate precision
over exact quantized inputs `x_q` and taps `h_q`, for outputs `first_output..length(x_q)`.
"""
function double64_fir_eval(
    x_q::AbstractVector{Float64},
    h_q::AbstractVector{Float64};
    first_output::Int=1,
)::Vector{Double64}
    nx = length(x_q)
    nh = length(h_q)
    xd = Double64.(x_q)
    hd = Double64.(h_q)
    yd = Vector{Double64}(undef, nx - first_output + 1)
    @inbounds for n in first_output:nx
        acc = zero(Double64)
        kmax = min(n, nh)
        for k in 1:kmax
            acc += hd[k] * xd[n - k + 1]
        end
        yd[n - first_output + 1] = acc
    end
    return yd
end

"""
    fractional_ulp_error(val::Float64, ref::BigFloat) -> Float64

Fractional ULP distance `|BigFloat(val) - ref| / ulp_f64(ref)`
with `ulp_f64(0) = 2^-1074` and exponent computed directly in `BigFloat` (no `Float64(ref)` rounding).
"""
function fractional_ulp_error(val::Float64, ref::BigFloat)::Float64
    (!isfinite(val) || !isfinite(ref)) && return NaN
    err = abs(BigFloat(val) - ref)
    iszero(ref) && return iszero(err) ? 0.0 : Float64(err / ldexp(BigFloat(1), -1074))
    e = max(exponent(abs(ref)), -1022)
    return Float64(err / ldexp(BigFloat(1), e - 52))
end

struct BMOAFamilyReport
    family::Symbol
    baseline::Symbol                  # B: :strict_ieee754_non_contracted
    mechanism::Symbol                 # M: :fma_contraction | :no_deviation (rule of Jiang et al., 2026, Sec. 3.3)
    outcome::Symbol                   # O: :improvement | :degradation | :neutral | :unknown
    baseline_dev_l2::Float64          # D_s = ||y_fma - y_direct||_2 / ||y_direct||_2
    direct_ref_err_l2::Float64        # E_s vs BigFloat(bits)
    fma_ref_err_l2::Float64           # E_c vs BigFloat(bits)
    double64_ref_err_l2::Float64      # E_double64 vs BigFloat(bits)
    max_ulps_direct::Float64
    max_ulps_fma::Float64
    fma_improved_accuracy::Bool       # strictly outcome === :improvement (E_c < E_s, never <=)
    exceptional_mismatch::Bool        # NaN / Inf / signed-zero (-0.0 vs +0.0) mismatch
    reproducible::Bool                # bit-identical across repeated runs on same x_q
end

"""
    classify_bmoa_attribution(y_dir, y_fma, y_dir2, y_fma2, d_s, e_dir, e_fma) -> NamedTuple

Assign `<B, M, O>` attribution (Jiang et al., 2026, Sec. 2-3, Eq. 1-3) from the controlled
non-contracted vs FMA pair, repeated-run reproducibility buffers, and `BigFloat` reference errors. Where that pair
agrees bit for bit, the paper records `unknown`; here the mechanism is `:no_deviation`, because one pair is all there is.
"""
function classify_bmoa_attribution(
    y_dir::AbstractVector{Float64}, y_fma::AbstractVector{Float64},
    y_dir2::AbstractVector{Float64}, y_fma2::AbstractVector{Float64},
    d_s::Float64, e_dir::Float64, e_fma::Float64,
)
    repro = true
    bit_diff = false
    exc_mismatch = false
    any_nonfinite = !isfinite(e_dir) || !isfinite(e_fma)
    @inbounds for i in eachindex(y_dir)
        a, b = y_fma[i], y_dir[i]
        if reinterpret(UInt64, b) != reinterpret(UInt64, y_dir2[i]) ||
           reinterpret(UInt64, a) != reinterpret(UInt64, y_fma2[i])
            repro = false
        end
        reinterpret(UInt64, a) != reinterpret(UInt64, b) && (bit_diff = true)
        if !isfinite(a) || !isfinite(b)
            any_nonfinite = true
            if isnan(a) != isnan(b) || isinf(a) != isinf(b) || (isinf(a) && isinf(b) && signbit(a) != signbit(b))
                exc_mismatch = true
            end
        elseif iszero(a) && iszero(b) && signbit(a) != signbit(b)
            exc_mismatch = true
        end
    end
    mech = ((isfinite(d_s) && d_s > 0.0) || bit_diff) ? :fma_contraction : :no_deviation
    out = any_nonfinite ? :unknown : (e_fma < e_dir ? :improvement : (e_fma > e_dir ? :degradation : :neutral))
    return (baseline=:strict_ieee754_non_contracted, mechanism=mech, outcome=out,
        fma_improved_accuracy=(out === :improvement), exceptional_mismatch=exc_mismatch, reproducible=repro)
end

struct BMOAAuditSummary
    oracle_bits::Int
    n_taps::Int
    n_samples::Int
    families::Vector{BMOAFamilyReport}
    worst_direct_ulps::Float64
    worst_fma_ulps::Float64
    worst_double64_rel_err::Float64
    zero_alloc_verified::Bool
end

"""
    run_bmoa_audit(h_q; n_samples=128, bits=256, seed=UInt64(20260401),
                   steady_state_only=length(h_q) > 512, n_eval=128) -> BMOAAuditSummary

Execute full BMOA (`<B, M, O>`) attribution across all 5 deterministic stress families over
exact quantized `Float64` inputs `x_q`, separating Baseline deviation `D_s` (`fma` vs `direct`)
from Reference error `E_i` against `BigFloat(bits)` (`>128-bit`), plus `AllocCheck ignore_throw=false`.
The full mode compares outputs `1..n_samples` (transient included). `steady_state_only` (automatic above 512
taps) drives `N + n_eval - 1` stimulus samples and compares only the `n_eval` outputs `n = N..`, each of which
exercises every tap: `O(n_eval * N)` instead of `O(N^2)`, so 192-384 kHz filters audit in seconds;
`n_samples` of the summary then reports `n_eval`.
"""
@noinline function _bigfloat_rel_l2(y_cand::AbstractVector, y_ref::Vector{BigFloat}, ref_norm::BigFloat)::Float64
    acc = BigFloat(0)
    @inbounds for i in eachindex(y_ref)
        d = BigFloat(y_cand[i]) - y_ref[i]
        acc += d * d
    end
    return Float64(sqrt(acc) / ref_norm)
end

@noinline function _run_bmoa_single_family(
    fam::Symbol,
    h_vec::Vector{Float64},
    y_dir::Vector{Float64},
    y_fma::Vector{Float64},
    y_dir2::Vector{Float64},
    y_fma2::Vector{Float64},
    n_x::Int,
    n0::Int,
    bits::Int,
    seed::UInt64,
)::BMOAFamilyReport
    xq = bmoa_stress_family(fam, n_x; seed=seed)
    if n0 == 1
        fir_eval_direct_kernel!(y_dir, xq, h_vec); fir_eval_fma_kernel!(y_fma, xq, h_vec)
        fir_eval_direct_kernel!(y_dir2, xq, h_vec); fir_eval_fma_kernel!(y_fma2, xq, h_vec)
    else
        fir_eval_direct_window_kernel!(y_dir, xq, h_vec); fir_eval_fma_window_kernel!(y_fma, xq, h_vec)
        fir_eval_direct_window_kernel!(y_dir2, xq, h_vec); fir_eval_fma_window_kernel!(y_fma2, xq, h_vec)
    end
    y_d64 = double64_fir_eval(xq, h_vec; first_output=n0)
    y_ref = bigfloat_fir_oracle(xq, h_vec; bits=bits, first_output=n0)

    return setprecision(BigFloat, bits) do
        ref_sq = BigFloat(0)
        @inbounds for v in y_ref
            ref_sq += v * v
        end
        ref_norm = ref_sq > BigFloat(0) ? sqrt(ref_sq) : BigFloat(1)

        d_s = norm(y_fma .- y_dir) / max(norm(y_dir), 1e-300)
        e_dir = _bigfloat_rel_l2(y_dir, y_ref, ref_norm)
        e_fma = _bigfloat_rel_l2(y_fma, y_ref, ref_norm)
        e_d64 = _bigfloat_rel_l2(y_d64, y_ref, ref_norm)

        u_dir = 0.0; u_fma = 0.0
        for i in eachindex(y_ref)
            ud = fractional_ulp_error(y_dir[i], y_ref[i])
            uf = fractional_ulp_error(y_fma[i], y_ref[i])
            (!isfinite(ud) || ud > u_dir) && (u_dir = ud)
            (!isfinite(uf) || uf > u_fma) && (u_fma = uf)
        end
        attr = classify_bmoa_attribution(y_dir, y_fma, y_dir2, y_fma2, d_s, e_dir, e_fma)
        return BMOAFamilyReport(
            fam, attr.baseline, attr.mechanism, attr.outcome,
            d_s, e_dir, e_fma, e_d64, u_dir, u_fma,
            attr.fma_improved_accuracy, attr.exceptional_mismatch, attr.reproducible,
        )
    end
end

function run_bmoa_audit(
    h_q::AbstractVector{Float64};
    n_samples::Int=128,
    bits::Int=256,
    seed::UInt64=UInt64(20260401),
    steady_state_only::Bool=length(h_q) > 512,
    n_eval::Int=128,
)::BMOAAuditSummary
    bits > 128 || throw(ArgumentError("Oracle precision must be strictly > 128 bits"))
    (steady_state_only ? n_eval : n_samples) >= 1 || throw(ArgumentError("n_eval / n_samples must be >= 1"))
    h_vec = Float64.(h_q)
    n0 = steady_state_only ? length(h_vec) : 1
    n_x = steady_state_only ? length(h_vec) + n_eval - 1 : n_samples
    n_out = n_x - n0 + 1
    y_dir = Vector{Float64}(undef, n_out); y_fma = Vector{Float64}(undef, n_out)
    y_dir2 = Vector{Float64}(undef, n_out); y_fma2 = Vector{Float64}(undef, n_out)

    # Static LLVM IR proof with ignore_throw=false on the evaluation kernels actually used
    x0 = bmoa_stress_family(BMOA_STRESS_FAMILIES[1], n_x; seed=seed)
    if steady_state_only
        verify_fir_eval_direct_window_noalloc!(y_dir, x0, h_vec)
        verify_fir_eval_fma_window_noalloc!(y_fma, x0, h_vec)
    else
        verify_fir_eval_direct_noalloc!(y_dir, x0, h_vec)
        verify_fir_eval_fma_noalloc!(y_fma, x0, h_vec)
    end

    reports = BMOAFamilyReport[]
    worst_dir_u = 0.0; worst_fma_u = 0.0; worst_d64_e = 0.0

    for (idx, fam) in enumerate(BMOA_STRESS_FAMILIES)
        rep = _run_bmoa_single_family(fam, h_vec, y_dir, y_fma, y_dir2, y_fma2, n_x, n0, bits, seed + UInt64(idx - 1))
        worst_dir_u = max(worst_dir_u, rep.max_ulps_direct)
        worst_fma_u = max(worst_fma_u, rep.max_ulps_fma)
        worst_d64_e = max(worst_d64_e, rep.double64_ref_err_l2)
        push!(reports, rep)
    end

    return BMOAAuditSummary(bits, length(h_vec), n_out, reports, worst_dir_u, worst_fma_u, worst_d64_e, true)
end

"""
    direct_bigfloat_dft(x, M; bits=256) -> Vector{Complex{BigFloat}}

Direct `M`-point DFT `X[k] = sum_n x[n] * exp(-2*pi*j*k*n/M)` in `BigFloat(bits)`, summed over the
non-zero support of `x` with exact integer twiddle indexing `(k*n) mod M`: no butterflies, so it is
structurally independent of any FFT (`O(M * nnz(x))`).
"""
function direct_bigfloat_dft(x::AbstractVector{<:Real}, M::Int; bits::Int=256)::Vector{Complex{BigFloat}}
    M >= length(x) || throw(ArgumentError("DFT length M=$M must be >= length(x)=$(length(x))"))
    return setprecision(BigFloat, bits) do
        tw = Complex{BigFloat}[cis(-2 * BigFloat(pi) * j / M) for j in 0:(M - 1)]
        support = [(n - 1, BigFloat(x[n])) for n in eachindex(x) if !iszero(x[n])]
        Complex{BigFloat}[sum((xn * tw[mod(k * n, M) + 1] for (n, xn) in support); init=zero(Complex{BigFloat})) for k in 0:(M - 1)]
    end
end

"""
    verify_fftl_bigfloat_parity(h_q; n_fft=0, bits=256) -> NamedTuple

Cross-check `FFTL.jl` (`Float64` and `BigFloat`) against the structurally independent `direct_bigfloat_dft`
in `BigFloat(bits)` (`>128-bit`) precision over exact quantized taps `h_q`.
"""
function verify_fftl_bigfloat_parity(
    h_q::AbstractVector{Float64};
    n_fft::Int=0,
    bits::Int=256,
)
    bits > 128 || throw(ArgumentError("Oracle precision must be strictly > 128 bits"))
    M = n_fft > 0 ? next_pow2(max(n_fft, length(h_q))) : next_pow2(max(length(h_q), 256))
    padded = zeros(Float64, M)
    padded[1:length(h_q)] .= h_q

    ws = SpectralWorkspace(M)
    H_f64 = eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, h_q)
    H_fftl_bf = bigfloat_fft_oracle(padded; bits=bits)
    H_dft_bf = direct_bigfloat_dft(h_q, M; bits=bits)

    rel_fftl = setprecision(BigFloat, bits) do
        Float64(norm(H_fftl_bf .- H_dft_bf) / max(norm(H_dft_bf), BigFloat(1e-60)))
    end
    H_ref_f64 = ComplexF64.(H_dft_bf[1:(ws.n_rfft)])
    rel_f64 = norm(H_f64 .- H_ref_f64) / max(norm(H_ref_f64), 1e-30)
    return (n_fft=M, bits=bits, rel_err_fftl_bf_vs_direct_dft_bf=rel_fftl, rel_err_f64_vs_direct_dft_bf=rel_f64)
end

"""
    verify_genericfft_bigfloat_parity(h_q; n_fft=0, bits=256) -> NamedTuple

Compatibility wrapper around `verify_fftl_bigfloat_parity`, exposing the butterfly-free
`direct_bigfloat_dft` parity metrics under the `*_genericfft_bf` field names.
"""
function verify_genericfft_bigfloat_parity(h_q::AbstractVector{Float64}; kwargs...)
    p = verify_fftl_bigfloat_parity(h_q; kwargs...)
    return merge(p, (rel_err_fftl_bf_vs_genericfft_bf=p.rel_err_fftl_bf_vs_direct_dft_bf,
        rel_err_f64_vs_genericfft_bf=p.rel_err_f64_vs_direct_dft_bf))
end

end # module OracleBMOA
