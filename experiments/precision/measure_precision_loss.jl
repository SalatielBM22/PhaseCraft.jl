#!/usr/bin/env julia
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Measures, stage by stage, how much precision the compiler loses. Every error is an exact rational difference; only the
# printed value is rounded. Writes precision_loss.json and prints the Markdown table of
# docs/architecture/numerical-precision-and-truncation-map.md.
# Usage: julia -O0 --project=. experiments/precision/measure_precision_loss.jl
using JSON3, LinearAlgebra, Printf
using PhaseCraft
using PhaseCraft.CodegenCommon: round_convergent_shift
using PhaseCraft.CodegenRustDoubleSingle: split_f64_to_ds_f32
using PhaseCraft.ContinuousBounds: bound_fir_band_continuous, _fp_pad
using PhaseCraft.Contracts: ImpulseExportFormat
using PhaseCraft.ConvexAutocorr: design_convex_autocorr_lp
using PhaseCraft.FilipRemez: design_remez_lowpass
using PhaseCraft.FixedPoint: QFormatSpec
using PhaseCraft.FractionalDelayIIR: design_thiran_allpass
using PhaseCraft.ImpulseWriters: realize_impulse_taps
using PhaseCraft.LagrangeAndSincInterp: design_lagrange_fd
using PhaseCraft.Synthesis: synthesize_linear_wls_qr
using PhaseCraft.ManifestV0Exporter: quantize_taps_to_int64
using PhaseCraft.OracleBMOA: direct_bigfloat_dft
using PhaseCraft.PhaseEngine: factor_minimum_phase_orchard_willson
using PhaseCraft.SpectralFFTL: SpectralWorkspace, eval_freq_response!

const Q = Rational{BigInt}
exact(v) = Q.(v)
rows = NamedTuple[]
# max |Δh|, and a bound of |ΔH(e^jw)| at every w: sum |Δh| for taps, |Δr0| + 2 sum |Δr_k| for the lags of an even autocorrelation,
# which is a change of the power |H|^2 (10log10), and nothing for values that are not coefficients of a polynomial in z^-1 (of :none)
function row!(stage, what, a, b; note="", of=:taps)
    d = abs.(exact(a) .- exact(b))
    l1 = of == :none ? nothing : Float64(of == :lags ? 2sum(d) - d[1] : sum(d))
    push!(rows, (stage=stage, step=what, max_tap_error=Float64(maximum(d)), response_error=l1,
        response_error_db=l1 === nothing || l1 == 0 ? nothing : (of == :lags ? 10 : 20) * log10(l1), note=note))
end

# 1. Ingestion: decimal text -> Float64
dec = [18_000 // 96_000, 1 // 10, 1 // 20]
row!("ingest", "TOML decimals 0.1875, 0.1, 0.05 -> Float64", [0.1875, 0.1, 0.05], dec; note="error in the number itself, not in taps", of=:none)

# 2. Solvers: result in working precision against a reference of higher precision (or exact)
wp, ws = π / 6, π / 3
r64 = design_remez_lowpass(63, wp, ws)
r256 = design_remez_lowpass(63, wp, ws; precision_bits=256)
row!("solve", "Remez N=63, Float64 against BigFloat(256)", r64.taps_f64, r256.taps; note="solver stopped at $(r64.precision_bits) bits")
row!("solve", "Remez N=63, BigFloat(256) taps -> Float64", r256.taps_f64, r256.taps; note="first rounding of an escalated design")

lp64 = design_convex_autocorr_lp(16, 0.2π, 0.45π)
lpbf = design_convex_autocorr_lp(16, 0.2π, 0.45π; precision=BigFloat)
row!("solve", "Autocorrelation LP N=16, Clarabel Float64 against BigFloat(256)", lp64.r_lags, lpbf.r_lags; note="stopping tolerance 1e-10, not rounding; change of the power spectrum", of=:lags)

function wls_reference(f, d, w, fs, N)
    A = [cos(m * 2big(π) * big(fk) / fs) for fk in f, m in 0:(N-1)÷2]
    sw = sqrt.(big.(w))
    a = qr(A .* sw) \ (big.(d) .* sw)
    return [reverse(a[2:end]) ./ 2; a[1]; a[2:end] ./ 2]
end
f = collect(range(0.0, 24_000.0; length=512))
keep = @. (f <= 4000.0) | (f >= 8000.0)
d, w = Float64.(f[keep] .<= 4000.0), ones(count(keep))
hq = synthesize_linear_wls_qr(f[keep], d, w, 48_000.0, 63)
row!("solve", "WLS Householder QR N=63, Float64 against BigFloat(256)", hq, wls_reference(f[keep], d, w, 48_000, 63))

p = Float64.(lp64.p_full)
fac = factor_minimum_phase_orchard_willson(p; gamma_eps=1e-6)
h = exact(fac.taps); n = length(h)
r_h = [sum(h[i] * h[i+k] for i in 1:(n-k)) for k in 0:(n-1)]
r_lifted = [exact(p[n]) + exact(fac.regularization_gamma); exact(p[(n+1):end])]
row!("solve", "Spectral factorization N=$n, h*h against r with its lift", r_h, r_lifted; note="change of the power spectrum", of=:lags)
row!("solve", "Spectral factorization N=$n, positive lift of r0", r_lifted[1:1], p[n:n]; note="deliberate: gamma_eps*r0, not rounding; change of the power spectrum", of=:lags)

D = 5.3
lag_exact = [prod((Q(D) - k) / (m - k) for k in 0:10 if k != m) for m in 0:10]
row!("solve", "Lagrange N=10, BigFloat(256) -> Float64 against exact", design_lagrange_fd(10, D).taps_f64, lag_exact)
Dt = 8.3
thi_exact = [(-1)^k * binomial(big(8), k) * prod((Q(Dt) - 8 + m) / (Q(Dt) - 8 + k + m) for m in 0:8) for k in 0:8]
row!("solve", "Thiran N=8, BigFloat(256) -> Float64 against exact", design_thiran_allpass(8, Dt).a, thi_exact; note="coefficients of a denominator", of=:none)

# 3. Coefficient quantization: Float64 -> stored word
taps = r64.taps_f64
for (i, fr) in ((1, 15), (1, 17), (1, 23), (1, 31), (2, 30), (5, 23))
    row!("quantize", "Q$i.$fr", quantize_taps_to_int64(taps, QFormatSpec(i, fr)) .// big(2)^fr, taps)
end
row!("quantize", "Float32", Float32.(taps), taps)
ds = split_f64_to_ds_f32.(taps)
row!("quantize", "DS32 (Float32 pair)", [exact(a) + exact(b) for (a, b) in ds], taps)
direct = quantize_taps_to_int64(r256.taps, QFormatSpec(1, 23))
twice = quantize_taps_to_int64(r256.taps_f64, QFormatSpec(1, 23))
row!("quantize", "Double rounding BigFloat -> Float64 -> Q1.23 against BigFloat -> Q1.23", twice .// big(2)^23, direct .// big(2)^23)

# 4. Files: realized value of each impulse format
for fmt in instances(ImpulseExportFormat)
    row!("file", string(fmt), realize_impulse_taps(taps, fmt), taps)
end

# 5. Runtime: one output sample, worst over a full-scale pseudo-random Q1.23 input
words = quantize_taps_to_int64(taps, QFormatSpec(1, 23))
x = [mod(k * 6_700_417, 2^24) - 2^23 for k in 1:4096]
y_exact = [sum(big(words[i]) * x[m-i+1] for i in 1:63) // big(2)^46 for m in 63:4096]
y_fix = [round_convergent_shift(Int128(sum(Int128(words[i]) * x[m-i+1] for i in 1:63)), 23) // big(2)^23 for m in 63:4096]
function direct_form(::Type{T}, h, x) where {T}
    map(63:length(x)) do m
        s = zero(T)
        for i in 1:63
            s += T(h[i]) * T(x[m-i+1])
        end
        s
    end
end
worst(a, b) = [argmax(abs.(exact(a) .- exact(b)))] |> i -> (a[i], b[i])
row!("run", "Fixed point: Int128 sum, then one half-to-even shift to Q1.23", worst(y_fix, y_exact)...; note="error of one output sample", of=:none)
xs = x ./ 2.0^23
hs = words ./ 2.0^23
row!("run", "Float32 loop, same Q1.23 taps", worst(direct_form(Float32, hs, xs), y_exact)...; note="error of one output sample", of=:none)
row!("run", "Float64 loop, same Q1.23 taps", worst(direct_form(Float64, hs, xs), y_exact)...; note="error of one output sample", of=:none)

# 6. Audit: FFT node error against the reserved margin, and slack of the continuous bound
hf = words ./ 2.0^23
M = 4096
sw = SpectralWorkspace(M)
H = eval_freq_response!(Vector{ComplexF64}(undef, sw.n_rfft), sw, hf)
Hb = direct_bigfloat_dft(hf, M)[1:sw.n_rfft]
node_err = Float64(maximum(abs.(H .- Hb)))
pad = _fp_pad(63, M, sum(abs, hf))
b = bound_fir_band_continuous(hf, ws, Float64(π); n_fft=65536)
cert = JSON3.read(read(joinpath(@__DIR__, "..", "formal_proof", "certificate.json"), String))
audit = (fft_node_error=node_err, reserved_margin=pad, margin_ratio=pad / node_err,
    continuous_upper=b.continuous_upper_mag, proved_peak_upper=let (a, b) = split(cert.lowpass.stopband_peak.upper, "/"); Float64(parse(BigInt, a) // parse(BigInt, b)) end)

open(joinpath(@__DIR__, "precision_loss.json"), "w") do io
    JSON3.pretty(io, (rows=rows, audit=audit))
    println(io)
end
println("| Stage | Step | Largest error of one value | Largest change of the response | Note |\n|---|---|---|---|---|")
for r in rows
    resp = r.response_error === nothing ? "—" : r.response_error == 0 ? "0 (exact)" : @sprintf("%.2e (%.1f dB)", r.response_error, r.response_error_db)
    println("| $(r.stage) | $(r.step) | ", r.max_tap_error == 0 ? "0 (exact)" : @sprintf("%.2e", r.max_tap_error), " | $resp | $(r.note) |")
end
println(audit)
