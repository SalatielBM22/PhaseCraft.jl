<!-- SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22 -->
<!-- SPDX-License-Identifier: Apache-2.0 -->

# Numerical Precision and Truncation Map

This page says where a coefficient loses bits between the recipe and the filter that runs, how many it loses, and which check covers the loss. The numbers come from [`measure_precision_loss.jl`](../../experiments/precision/measure_precision_loss.jl), which compares values as exact rationals.

**In short:** the coefficients are cut once on purpose, when they are stored in the format the recipe asks for. For a 63-tap lowpass in `Q1.23` that changes the response by at most −114 dB. The solver in front of that step is within −219 dB of a 256-bit solution, and the integer arithmetic after it is exact until one final rounding of the output sample.

## Where Bits Are Lost

| Stage | Arithmetic | What is lost | What covers it | Code |
| :--- | :--- | :--- | :--- | :--- |
| Recipe to numbers | TOML decimals become `Float64` | At most half a unit in the last place (ulp) of each number: 0.1 is stored with an error of 5.6e-18 | Nothing: the design is made for the stored number | `RecipeRunner.jl` |
| Remez exchange | `Float64`. If only the taps lose the level of the ripples, `BigFloat(128)` recovers them from the same reference. `BigFloat(128)`, then `BigFloat(256)`, for the exchange itself when the stopband target passes 140 or 180 dB, the transition is under 0.002 rad, or the ripples do not level | Mostly the stopping tolerance (relative leveling gap 1e-9, or the rounding floor $64 \cdot u \cdot C_n$ of the levelled error when that is larger); a result above 1e-6 gets more precision | The audit measures the finished taps | `FilipRemez.jl`, `FilipRemezExtrema.jl` |
| Convex LP, SOCP, KYP-SDP | Clarabel in `Float64`. The autocorrelation LP and SDP also run in `BigFloat` through the Julia API | Stopping tolerance: 1e-10 for autocorrelation problems, 1e-12 for Farrow, the Clarabel default for the others | The audit measures the finished taps. `ALMOST_OPTIMAL` is accepted here, so only the audit decides | `ConvexAutocorr.jl`, `ComplexSOCP.jl`, `FarrowAndSplines.jl` |
| MILP | HiGHS in `Float64`; the variables are integers | Nothing in the taps: the solver value is rounded to the nearest integer. The reported objective is `Float64` | Band errors are measured again on the integer taps | `SparseAndFWL.jl` |
| Weighted least squares | Householder QR in `Float64`, never the normal equations | A few hundred ulp | The audit | `LinearWLS.jl` |
| Lagrange, Thiran, O-MOMS, half-band windows | `BigFloat(256)`, then one rounding to `Float64` | Half an ulp per coefficient | Schur–Cohn in `BigFloat(256)` for the all-pass filters | `LagrangeAndSincInterp.jl`, `FractionalDelayIIR.jl`, `QuinticOMOMS.jl`, `MultistageCascade.jl` |
| Spectral factorization | `Float64` Schur recursion (one Cholesky row) and Newton steps by Householder QR; unit-circle zeros are refined in `Double64` | A deliberate lift of $r_0$ by $10^{-6} r_0$ keeps the matrix positive definite. It is far larger than the rounding error | Autocorrelation residual and Schur–Cohn in `BigFloat(256)` | `SpectralFactorization.jl`, `ZeroExtraction.jl` |
| **Coefficient word** | Exact product in `BigFloat(256)`, then rounding half to even | **The main loss:** up to $2^{-(f+1)}$ per tap with $f$ fractional bits. A tap out of range is an error, never a silent clip | The audit runs on the rounded taps, not on the design | `ManifestV0Exporter.jl` |
| Manifest | Integers, plus decimal strings for the gains. `FLOAT32` is held as `Q1.23`, `FLOAT64` and `DS32` as `Q1.31` | Nothing after a phase policy or a sparse search, which round before the filter is judged. The taps of a dense `FLOAT32` or `FLOAT64` search are rounded once more, and certified again | SHA-256 and an exact comparison in `BigFloat(256)` | `ManifestV0Exporter.jl` |
| Rust, SystemVerilog, Amaranth and C sources | Integers. Float constants are printed with at least 9 (`f32`) or 17 (`f64`) significant digits, enough to read back the same value | `f32` constants: half an ulp of `Float32` | Compiled and simulated in the tests | `CodegenRust.jl`, `ImpulseWriters.jl` |
| Impulse files | See the table below | Rounding to the file format; optional TPDF dither for PCM only | Each file reports its largest tap error and a bound on the response error | `ImpulseWriters.jl`, `ImpulseExport.jl` |
| Fixed-point accumulator | Two's complement, at least `minAccBitsL1Bound` bits. In the manifest it has at most 54 bits, 47 of them fractional (coefficient plus sample) | Nothing: the width follows from $\lVert h \rVert_1$, so the sum cannot overflow | The exporter refuses a narrower accumulator; the sparse RTL derives its width from the sample and coefficient words | `FixedPoint.jl`, `SparseFirSystemVerilog.jl` |
| Output word | One right shift by `outputRightShiftBits`, half to even, then saturation | Half an output step per sample, or the clipping of an overload | Bit-exact against the `Int128` reference | `CodegenCommon.jl` |
| Requantized output | TPDF dither or noise shaping | Adds noise on purpose to decorrelate the error | Reported SQNR and noise-shaper stability | `OutputQuantizer.jl` |

## Measured Loss

The filter is a 63-tap Remez lowpass (passband to π/6, stopband from π/3) unless the row says otherwise. "Largest change of the response" is $\sum_n \lvert \Delta h[n] \rvert$, which no frequency can exceed. For the lags of an autocorrelation it is the change of the power spectrum, stated in dB of power and at most $\lvert \Delta r_0 \rvert + 2 \sum_{k \ge 1} \lvert \Delta r_k \rvert$. A dash marks values that are not the taps of an FIR filter, for which this sum bounds nothing.

| Stage | Step | Largest error of one value | Largest change of the response | Note |
|---|---|---|---|---|
| ingest | TOML decimals 0.1875, 0.1, 0.05 -> Float64 | 5.55e-18 | — | error in the number itself, not in taps |
| solve | Remez N=63, Float64 against BigFloat(256) | 3.62e-13 | 7.20e-12 (-222.9 dB) | solver stopped at 53 bits |
| solve | Remez N=63, BigFloat(256) taps -> Float64 | 1.36e-17 | 7.24e-17 (-322.8 dB) | first rounding of an escalated design |
| solve | Autocorrelation LP N=16, Clarabel Float64 against BigFloat(256) | 1.40e-09 | 1.79e-08 (-77.5 dB) | stopping tolerance 1e-10, not rounding; change of the power spectrum |
| solve | WLS Householder QR N=63, Float64 against BigFloat(256) | 9.41e-15 | 1.70e-13 (-255.4 dB) |  |
| solve | Spectral factorization N=16, h⋆h against r with its lift | 1.16e-16 | 9.49e-16 (-150.2 dB) | change of the power spectrum |
| solve | Spectral factorization N=16, positive lift of r0 | 2.67e-07 | 2.67e-07 (-65.7 dB) | deliberate: gamma_eps*r0, not rounding; change of the power spectrum |
| solve | Lagrange N=10, BigFloat(256) -> Float64 against exact | 4.30e-17 | 8.23e-17 (-321.7 dB) |  |
| solve | Thiran N=8, BigFloat(256) -> Float64 against exact | 1.20e-17 | — | coefficients of a denominator |
| quantize | Q1.15 | 1.49e-05 | 4.95e-04 (-66.1 dB) |  |
| quantize | Q1.17 | 3.74e-06 | 1.28e-04 (-77.9 dB) |  |
| quantize | Q1.23 | 5.80e-08 | 1.97e-06 (-114.1 dB) |  |
| quantize | Q1.31 | 2.27e-10 | 7.70e-09 (-162.3 dB) |  |
| quantize | Q2.30 | 4.59e-10 | 1.44e-08 (-156.8 dB) |  |
| quantize | Q5.23 | 5.80e-08 | 1.97e-06 (-114.1 dB) |  |
| quantize | Float32 | 2.62e-09 | 1.71e-08 (-155.3 dB) |  |
| quantize | DS32 (Float32 pair) | 8.33e-17 | 3.36e-16 (-309.5 dB) |  |
| quantize | Double rounding BigFloat -> Float64 -> Q1.23 against BigFloat -> Q1.23 | 0 (exact) | 0 (exact) |  |
| file | IMPULSE_WAV_F32 | 2.62e-09 | 1.71e-08 (-155.3 dB) |  |
| file | IMPULSE_WAV_F64 | 0 (exact) | 0 (exact) |  |
| file | IMPULSE_WAV_PCM24 | 5.80e-08 | 1.97e-06 (-114.1 dB) |  |
| file | IMPULSE_WAV_PCM16 | 1.49e-05 | 4.95e-04 (-66.1 dB) |  |
| file | IMPULSE_TXT_ASCII | 0 (exact) | 0 (exact) |  |
| file | IMPULSE_BIN_F32 | 2.62e-09 | 1.71e-08 (-155.3 dB) |  |
| file | IMPULSE_BIN_F64 | 0 (exact) | 0 (exact) |  |
| file | IMPULSE_C_HEADER | 0 (exact) | 0 (exact) |  |
| file | IMPULSE_WAV_PCM32 | 2.27e-10 | 7.70e-09 (-162.3 dB) |  |
| file | IMPULSE_BIN_INT32 | 2.27e-10 | 7.70e-09 (-162.3 dB) |  |
| file | IMPULSE_BIN_INT16 | 1.49e-05 | 4.95e-04 (-66.1 dB) |  |
| run | Fixed point: Int128 sum, then one half-to-even shift to Q1.23 | 5.95e-08 | — | error of one output sample |
| run | Float32 loop, same Q1.23 taps | 1.27e-07 | — | error of one output sample |
| run | Float64 loop, same Q1.23 taps | 0 (exact) | — | error of one output sample |

What the numbers say:

- **Double rounding is real but did not matter here.** A design made in `BigFloat` is rounded to `Float64` and then to the coefficient format. The second result can differ from a direct rounding only when a tap lies within about 1e-17 of the midpoint between two words. None of the 63 taps did.
- **`Q1.31` and `Float32` lose about the same in this filter.** `Float32` keeps 24 significant bits of each tap, so small taps lose less than in fixed point, and large ones more.
- **A `Float32` loop loses more than the word length suggests:** with exact `Q1.23` taps, one output sample was off by 1.3e-7. The fixed-point version was off by 6.0e-8, which is its single final rounding.

## Errors of the Audit Itself

The stopband limit is judged in `ContinuousBounds.jl`, which evaluates the response on an FFT grid and then adds everything that could hide between or inside the grid points:

1. The norms are inflated by $\gamma_{4N}$ (Higham, 2002) and rounded up with `nextfloat`.
2. Every grid value gets a margin of $\max(64, 8N + 8\log_2 M) \varepsilon \lVert h \rVert_1$ for the rounding of the FFT. Measured against a direct `BigFloat(256)` transform with $M = 4096$, the real error was 2.9e-16 and the margin 2.1e-13: about 740 times larger.
3. A second-derivative bound covers the space between grid points.
4. The conversion to decibels uses `BigFloat(128)` with directed rounding.

For this filter the exact peak is proved to lie between 3.339699e-5 and 3.341369e-5. The audit reports 3.34507e-5 on a grid of 65536 points, so it errs by 0.01 dB, on the safe side. The proof uses no floating point: see [`experiments/formal_proof`](../../experiments/formal_proof/README.md).

`OracleBMOA.jl` answers a different question, whether a given runtime computes the filter accurately. It compares the output with a `BigFloat(256)` convolution.

## Limits

- The measured table covers one design per solver. The size of the solver errors depends on the specification; the audit of each compiled filter is what counts.
- `BigFloat` for the autocorrelation LP and SDP is only reachable from the Julia API. Its stopping tolerance is 1e-12, so it is not a 256-bit solution.
- Phase and group delay are computed in `Float64` on a grid. Only the magnitude bounds above cover every frequency.
