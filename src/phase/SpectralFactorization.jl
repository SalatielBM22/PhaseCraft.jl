# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Minimum-Phase Spectral Factorization (Problems B & C)
# Strict invariants:
# - Zero DC-gain normalization (valid for HPF, BPF, notch, arbitrary EQ).
# - Olivier-Barnard (2022) strictly PD lift with a fixed margin, not their sweep; Schur recursion + full Newton steps.
# - Mian-Nainer (1982) order-scaled off-circle complex cepstrum & Pei-Lin real cepstrum.

struct MinimumPhaseFactorResult
    taps::Vector{Float64}
    method_used::MinimumPhaseMethod
    autocorr_rel_residual::Float64
    schur_cohn::SchurCohnCertification
    regularization_gamma::Float64
    lifted_rel_residual::Float64
end

MinimumPhaseFactorResult(taps, method_used, res, sc, gamma) =
    MinimumPhaseFactorResult(taps, method_used, res, sc, gamma, res)

function _cepstrum_recursion_eq7(c2::AbstractVector{Float64}, M::Int)::Vector{Float64}
    h = zeros(Float64, M + 1)
    h[1] = exp(clamp(c2[1], -700.0, 700.0))
    @inbounds for n in 1:M
        acc = c2[n + 1] * h[1]
        for k in 1:(n - 1)
            acc += (Float64(k) / Float64(n)) * c2[k + 1] * h[n - k + 1]
        end
        h[n + 1] = acc
    end
    return h
end

"""
    factor_minimum_phase_pei_lin(h_proto; n_fft=0, mag_floor=1e-12, certify_bits=256) -> MinimumPhaseFactorResult

Problem B: Pei-Lin real-cepstrum same-length minimum-phase FIR conversion.
Zero phase unwrapping, zero root-finding, NO DC-gain normalization (valid for HPF/BPF/notch/EQ).
"""
function factor_minimum_phase_pei_lin(
    h_proto::AbstractVector{Float64};
    n_fft::Int=0,
    mag_floor::Float64=1e-12,
    certify_bits::Int=256,
)::MinimumPhaseFactorResult
    N = length(h_proto)
    N >= 2 || throw(ArgumentError("Need at least 2 taps"))
    L = n_fft > 0 ? next_pow2(max(n_fft, 16 * N)) : next_pow2(max(4096, 16 * N))
    ws = SpectralWorkspace(L)

    H = eval_freq_response!(ws.spec_buf, ws, h_proto)
    log_mag = ws.spec_buf2
    @inbounds for k in 1:(ws.n_rfft)
        log_mag[k] = ComplexF64(log(max(abs(H[k]), mag_floor)), 0.0)
    end
    c_r = irfft!(ws.real_buf2, ws, log_mag)

    c_causal = zeros(Float64, N)
    c_causal[1] = c_r[1]
    @inbounds for n in 2:N
        c_causal[n] = 2.0 * c_r[n]
    end
    h_min = _cepstrum_recursion_eq7(c_causal, N - 1)

    p_target = _full_autocorrelation(h_proto)
    res = scaled_autocorrelation_residual(h_min, p_target)
    sc = certify_schur_cohn(h_min; bits=certify_bits)
    return MinimumPhaseFactorResult(h_min, MP_REAL_CEPSTRUM_PEI_LIN, res, sc, 0.0)
end

"""
    factor_minimum_phase_mian_nainer(p_autocorr; alpha_grid=(0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0), certify_bits=256)

Problem B/C: Mian & Nainer (1982, IEEE TCAS) off-unit-circle complex cepstrum spectral factorization of an
odd-length `2M+1` symmetric non-negative power polynomial `p_autocorr` into an `M+1`-tap minimum-phase FIR.
Searches order-scaled radii `rho = exp(alpha / M)` and accepts by scaled relative L2 residual.
"""
function factor_minimum_phase_mian_nainer(
    p_autocorr::AbstractVector{Float64};
    alpha_grid::Tuple=(0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0),
    certify_bits::Int=256,
)::MinimumPhaseFactorResult
    Lp = length(p_autocorr)
    isodd(Lp) && Lp >= 3 || throw(ArgumentError("p_autocorr must have odd length 2M+1 >= 3"))
    M = (Lp - 1) >> 1
    L = next_pow2(max(512, 16 * Lp))
    ws = SpectralWorkspace(L)

    best_h = Vector{Float64}()
    best_res = Inf

    for alpha in alpha_grid
        rho = exp(Float64(alpha) / Float64(M))
        (2.0 * M * log(rho) <= 600.0) || continue

        fill!(ws.c_buf, zero(ComplexF64))
        @inbounds for n in 0:(2M)
            ws.c_buf[n + 1] = ComplexF64(p_autocorr[n + 1] * rho^(-n), 0.0)
        end
        fft!(ws.c_buf2, ws, ws.c_buf)

        winding = 0.0
        @inbounds for k in 1:L
            kn = (k == L) ? 1 : (k + 1)
            winding += angle(ws.c_buf2[kn] * conj(ws.c_buf2[k]))
        end
        winding /= 2π
        n2 = round(Int, -winding)
        if !(0 <= n2 <= M && abs(winding + n2) <= 5e-4)
            continue
        end

        raw_phase = Vector{Float64}(undef, L)
        @inbounds for k in 1:L
            raw_phase[k] = angle(ws.c_buf2[k])
        end
        unwrapped = _unwrap_radians(raw_phase)
        branch_offset = round(unwrapped[1] / π) * π

        log_P = ws.c_buf
        @inbounds for k in 1:L
            wk = 2π * (k - 1) / L
            lm = log(max(abs(ws.c_buf2[k]), 1e-300)) + n2 * log(rho)
            ph = (unwrapped[k] - branch_offset) + n2 * wk
            log_P[k] = ComplexF64(lm, ph)
        end
        ifft!(ws.c_buf2, ws, log_P)

        c2 = Vector{Float64}(undef, M + 1)
        c2[1] = 0.5 * real(ws.c_buf2[1])
        @inbounds for k in 1:M
            c_pos = real(ws.c_buf2[k + 1]) * (rho^k)
            c_neg = real(ws.c_buf2[L - k + 1]) * (rho^(-k))
            c2[k + 1] = 0.5 * (c_pos + c_neg)
        end

        h_cand = _cepstrum_recursion_eq7(c2, M)
        if all(isfinite, h_cand)
            res = scaled_autocorrelation_residual(h_cand, p_autocorr)
            if res < best_res
                best_res = res
                best_h = h_cand
            end
        end
    end

    if isempty(best_h)
        throw(ErrorException("Mian-Nainer off-circle factorization failed to converge across alpha_grid"))
    end
    sc = certify_schur_cohn(best_h; bits=certify_bits)
    return MinimumPhaseFactorResult(best_h, MP_MIAN_NAINER_OFFCIRCLE, best_res, sc, 0.0)
end

# Minimum over [0, π] of R(ω) = r_0 + 2 Σ r_k cos(kω). The FFT grid alone misses the bottom of the valleys between its bins,
# by more than the default lift in some filters, so each local minimum is refined between its neighbours: Newton on R', or
# bisection where that fails. The ends count too: they can be local maxima with a valley before the next bin.
function _min_power_spectrum(r::Vector{Float64})::Float64
    M = length(r) - 1
    L = next_pow2(max(2048, 16 * (2M + 1)))
    ws = SpectralWorkspace(L)
    fill!(ws.real_buf, 0.0)
    ws.real_buf[1] = r[1]
    @inbounds for k in 1:M
        ws.real_buf[k + 1] = ws.real_buf[L - k + 1] = r[k + 1]
    end
    v = real.(rfft!(ws.spec_buf, ws, ws.real_buf))
    dw = 2π / L
    R(ω) = r[1] + 2.0 * sum(r[k + 1] * cos(k * ω) for k in 1:M)
    n = length(v)
    lowest = min(v[1], v[n])
    for i in 1:n
        (v[i] <= v[i == 1 ? 2 : i - 1] && v[i] <= v[i == n ? n - 1 : i + 1]) || continue
        lo, hi = max(i - 2, 0) * dw, min(i, n - 1) * dw
        w = 0.5 * (lo + hi)
        for _ in 1:40
            d1 = d2 = 0.0 # R' and R''
            z = zk = cis(w)
            @inbounds for k in 1:M
                d1 -= 2k * r[k + 1] * imag(zk)
                d2 -= 2.0 * k^2 * r[k + 1] * real(zk)
                zk *= z
            end
            d1 > 0.0 ? (hi = w) : (lo = w)
            next = w - d1 / d2
            (d2 > 0.0 && lo < next < hi) || (next = 0.5 * (lo + hi))
            done = abs(next - w) <= 1e-7 * dw
            w = next
            done && break
        end
        lowest = min(lowest, v[i], R(w))
    end
    return lowest
end

# Row `order - N + 1` of the upper Cholesky factor of the banded Toeplitz matrix with first row `r` (N lags), by the Schur
# recursion: O(N) memory and O(N) work per row, instead of the whole matrix.
function _toeplitz_cholesky_row(r::Vector{Float64}, order::Int)::Vector{Float64}
    N = length(r)
    u = r ./ sqrt(r[1])
    v = copy(u)
    v[1] = 0.0
    for _ in 1:(order - N)
        k = v[2] / u[1]
        pivot = (1.0 - k) * (1.0 + k)
        pivot > 0.0 || throw(ErrorException("Schur recursion: the power spectrum is not positive (pivot $pivot)"))
        c = 1.0 / sqrt(pivot)
        @inbounds for i in 1:N
            a, b = u[i], i < N ? v[i + 1] : 0.0
            u[i] = c * (a - k * b)
            v[i] = c * (b - k * a)
        end
    end
    return u
end

"""
    factor_minimum_phase_orchard_willson(p_autocorr; gamma_eps=1e-6, max_iter=80, tol=1e-13, certify_bits=256)

Problem C: strictly positive-definite lift (Olivier & Barnard, 2022), start from a Cholesky factor, then full Newton steps
on the autocorrelation equations (Wilson / Orchard-Willson), each solved by dense Householder QR.

The lift is `gamma = max(0, -min R) + gamma_eps * r_0`, with `R` the power spectrum of `p_autocorr` and its minimum refined
between the FFT bins. The paper sweeps `gamma` instead, until the residual collapses.

With `R + gamma > 0` every iterate `H` is minimum phase, in exact arithmetic:
- *Start.* The Schur recursion keeps `|U|^2 - |V|^2 = R + gamma` on the unit circle, so `|V| < |U|` there and, by Rouché's
  theorem, no step moves a zero of `U` across the circle. The first `U` has positive real part, hence no zero outside. This
  holds for a **row** of the upper Cholesky factor at any order; `8N` only saves Newton steps. The paper reads a column at
  the center of a padded matrix, which is sure to be minimum phase only in the limit of a large matrix.
- *Step.* `Re(H_new / H) = ((R + gamma) / |H|^2 + 1) / 2 > 0` on the circle, so `H_new` has no zero outside either. No
  damping is needed, and a Levenberg-Marquardt step would not have this property.

Throws `ArgumentError` if an input is not finite, `r_0 <= 0` or `gamma_eps <= 0`, and `ErrorException` if the lifted spectrum
is not positive, a step is not finite or `lifted_rel_residual` stays above `1e-10`. The Schur-Cohn status is reported as
measured. `autocorr_rel_residual` is against the original `p_autocorr`, `lifted_rel_residual` against the lifted one.
"""
function factor_minimum_phase_orchard_willson(
    p_autocorr::AbstractVector{Float64};
    gamma_eps::Float64=1e-6,
    max_iter::Int=80,
    tol::Float64=1e-13,
    certify_bits::Int=256,
)::MinimumPhaseFactorResult
    Lp = length(p_autocorr)
    isodd(Lp) && Lp >= 3 || throw(ArgumentError("p_autocorr must have odd length 2M+1 >= 3"))
    N = (Lp + 1) >> 1
    all(isfinite, p_autocorr) && p_autocorr[N] > 0.0 ||
        throw(ArgumentError("p_autocorr must be finite, with a positive central lag"))
    isfinite(gamma_eps) && gamma_eps > 0.0 || throw(ArgumentError("gamma_eps must be finite and positive (got $gamma_eps)"))

    r_pd = Float64[p_autocorr[k] for k in N:Lp]
    gamma = max(0.0, -_min_power_spectrum(r_pd)) + gamma_eps * r_pd[1]
    r_pd[1] += gamma
    r_norm = norm(r_pd)

    lag_error(c) = _full_autocorrelation(c)[N:Lp] .- r_pd
    c = h = _toeplitz_cholesky_row(r_pd, 8N)
    e = lag_error(c)
    best = norm(e)
    J = Matrix{Float64}(undef, N, N)
    for _ in 1:max_iter
        best <= tol * r_norm && break
        fill!(J, 0.0)
        @inbounds for k in 0:(N - 1), i in 1:(N - k)
            J[k + 1, i] += c[i + k]
            J[k + 1, i + k] += c[i]
        end
        step = qr(J) \ e
        all(isfinite, step) || throw(ErrorException("Newton step of the spectral factorization is not finite"))
        c = c .- step
        e = lag_error(c)
        err = norm(e)
        if err < best
            best, h = err, c
        elseif best <= 1e-10 * r_norm
            break # rounding floor; before it, the first steps may raise the residual
        end
    end

    p_pd = Vector{Float64}(p_autocorr)
    p_pd[N] += gamma
    res_lifted = scaled_autocorrelation_residual(h, p_pd)
    res_lifted <= 1e-10 || throw(ErrorException(
        "Spectral factorization did not converge: relative residual $res_lifted after at most $max_iter steps"))
    res_unlifted = scaled_autocorrelation_residual(h, p_autocorr)
    sc = certify_schur_cohn(h; bits=certify_bits)
    return MinimumPhaseFactorResult(h, MP_ORCHARD_WILLSON_PD, res_unlifted, sc, gamma, res_lifted)
end

"""
    herrmann_schuessler_power_poly(h_lin, delta_2; gamma_eps=1e-9) -> Vector{Float64}

Problem C: Herrmann-Schuessler + Olivier-Barnard (2022) strictly positive-definite lifting
of a `(2N-1)`-tap Type-I linear-phase equiripple prototype `h_lin` into a strictly positive
power polynomial `p[n]` ready for PD Cholesky + Orchard-Willson spectral factorization.
"""
function herrmann_schuessler_power_poly(
    h_lin::AbstractVector{Float64},
    delta_2::Float64;
    gamma_eps::Float64=1e-9,
)::Vector{Float64}
    Lp = length(h_lin)
    isodd(Lp) && Lp >= 3 || throw(ArgumentError("Herrmann-Schuessler prototype must have odd length 2N-1 >= 3"))
    M = (Lp - 1) >> 1
    p = Float64.(h_lin)
    # Symmetrize exact Type-I center
    @inbounds for k in 1:M
        avg = 0.5 * (p[M + 1 - k] + p[M + 1 + k])
        p[M + 1 - k] = avg
        p[M + 1 + k] = avg
    end
    # Lift center tap strictly above semi-definite boundary (margin `gamma_eps`; Olivier-Barnard sweep for it)
    p[M + 1] += abs(delta_2) + abs(gamma_eps)
    return p
end

"""
    factor_minimum_phase_a9(h_proto; method=MP_AUTO_A9, certify_bits=256) -> MinimumPhaseFactorResult

A9 Minimum-Phase Factorization Policy Selector (Problem B/C, strictly zero DC normalization).
"""
function factor_minimum_phase_a9(
    h_proto::AbstractVector{Float64};
    method::MinimumPhaseMethod=MP_AUTO_A9,
    certify_bits::Int=256,
)::MinimumPhaseFactorResult
    if method == MP_REAL_CEPSTRUM_PEI_LIN
        return factor_minimum_phase_pei_lin(h_proto; certify_bits=certify_bits)
    elseif method == MP_MIAN_NAINER_OFFCIRCLE
        return factor_minimum_phase_mian_nainer(_full_autocorrelation(h_proto); certify_bits=certify_bits)
    elseif method == MP_ORCHARD_WILLSON_PD
        return factor_minimum_phase_orchard_willson(_full_autocorrelation(h_proto); certify_bits=certify_bits)
    elseif method == MP_UNIT_CIRCLE_EXTRACTION
        return factor_minimum_phase_zero_extraction(h_proto; certify_bits=certify_bits)
    elseif method == MP_AUTO_A9
        cand_pl = factor_minimum_phase_pei_lin(h_proto; certify_bits=certify_bits)
        if cand_pl.schur_cohn.status == :strictly_minimum_phase && cand_pl.autocorr_rel_residual <= 1e-8
            return cand_pl
        end
        try
            h_sym, split = _linear_phase_split(h_proto)
            for margin in (1e-8, 1e-6) # the second one for double zeros at z = 1 or -1
                cand_ze = _zero_extraction_result(h_sym, split, margin, certify_bits)
                cand_ze.schur_cohn.status == :strictly_minimum_phase && cand_ze.autocorr_rel_residual <= 1e-8 && return cand_ze
            end
        catch e
            e isa Union{ArgumentError, ErrorException} || rethrow() # not linear phase, or zeros of even order
        end
        p = _full_autocorrelation(h_proto)
        best = cand_pl
        try
            cand_mn = factor_minimum_phase_mian_nainer(p; certify_bits=certify_bits)
            if (cand_mn.schur_cohn.status == :strictly_minimum_phase &&
                best.schur_cohn.status != :strictly_minimum_phase) ||
               (cand_mn.autocorr_rel_residual < best.autocorr_rel_residual)
                best = cand_mn
            end
        catch
        end
        if length(h_proto) <= 128 &&
           (best.schur_cohn.status != :strictly_minimum_phase || best.autocorr_rel_residual > 1e-10)
            try
                cand_ow = factor_minimum_phase_orchard_willson(p; certify_bits=certify_bits)
                if (cand_ow.schur_cohn.status == :strictly_minimum_phase &&
                    best.schur_cohn.status != :strictly_minimum_phase) ||
                   (cand_ow.autocorr_rel_residual < best.autocorr_rel_residual)
                    best = cand_ow
                end
            catch
            end
        end
        return best
    else
        throw(ArgumentError("Method $method is a Problem A magnitude->phase method; pass a FIR factorization method"))
    end
end
