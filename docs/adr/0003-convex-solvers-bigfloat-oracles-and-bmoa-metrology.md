<!-- SPDX-License-Identifier: Apache-2.0 -->

# ADR-0003: Convex Conic Solvers, `>128-Bit` Quantized-Input Oracles, and BMOA Attribution

* **Status:** Accepted
* **Date:** 2026-12-15
* **Deciders:** SalatielBM22 (`ScientificFIRCompiler`)
* **References:** Wu, Boyd & Vandenberghe (*IEEE CDC* 1996 / 1998); Filip (*ACM TOMS* 43(1), 2016); Olivier & Barnard (*IET Signal Process.*, 2022, DOI `10.1049/sil2.12166`); Orchard & Willson (*IEEE TCAS-I* 50(3), 2003); Baran, Wei & Oppenheim (*IEEE TSP* 58(3), 2010); Kodek (*IEEE TASSP*, 1980; *Digital Signal Process.* 144, 2024); Jiang et al. (2026, BMOA `<B, M, O>`).

## Context

Hand-rolled optimization loops (such as pure FISTA or heuristic grid-search Remez) cannot certify global optimality for constrained magnitude-squared FIR synthesis (Fejér–Riesz LP/SOCP/KYP-SDP), exact FWL integer tap optimization (MILP), or `< -140 dB` minimax Modified Farrow ASRC design. Furthermore, comparing `Float64` realizations against `Float64` references or unquantized analytic spectra conflates input quantization with algorithmic rounding error.

## Decision

1. **Verified Permissive Conic/MILP Solvers via `JuMP`:**
   * **`Clarabel.jl`** (`Apache-2.0`): Primary interior-point solver for LP, SOCP, and KYP-SDP in `ConvexAutocorr.jl`, `FarrowAndSplines.jl`, and LP/SOCP fallbacks in `SparseAndFWL.jl` (supporting both `Float64` and arbitrary-precision `BigFloat` arithmetic).
   * **`HiGHS.jl`** (`MIT`): Primary LP and MILP solver for Baran (2010) reweighted-$L_1$ sparse FIR and Kodek (1980, 2024) FWL MILP optimization in `SparseAndFWL.jl`, with deterministic time/node budgets and clean `Clarabel` continuous fallback.
   * **`FFTL.jl` + `DoubleFloats.jl`:** Permissively licensed (`MIT`) numerical building blocks supporting `Float64`, `Double64` (106-bit intermediate), and `BigFloat(256)` (`>128-bit` golden oracle) paths. *Amended in WO-09.6:* `GenericFFT.jl` and `DSP.jl` were removed because both pull GPL-2.0 `FFTW_jll` (and `MKL_jll`); the independent FFT oracle is the butterfly-free `OracleBMOA.direct_bigfloat_dft`.
2. **Filip (2016) Improved Remez with `BigFloat(256)` Promotion:** Implement second-form barycentric Lagrange interpolation, Chebyshev colleague-matrix continuous extrema rootfinding, and Clenshaw tap recovery, automatically promoting to `BigFloat(256)` when $\delta_s < 10^{-8}$.
3. **Strict Problem A/B/C Separation & Zero DC Normalization:** Separate magnitude-to-phase (Problem A, cross-checked against zero-FFT composite Simpson 1/3), same-length conversion (Problem B: Pei–Lin / Mian–Nainer), and direct equiripple/convex minimum-phase design (Problem C: Herrmann–Schüssler / Convex Autocorrelation + Olivier–Barnard PD Cholesky + Orchard–Willson + `BigFloat(256)` Schur–Cohn).
4. **`>128-Bit` Quantized-Input Oracles, BMOA `<B, M, O>` & Static `AllocCheck`:**
   * Evaluate every `BigFloat(256)` oracle strictly over exact quantized IEEE 754 input vectors $x_q$.
   * Provide all 5 deterministic BMOA stress families (catastrophic cancellation, wide dynamic range, mixed magnitudes, near-unit-circle / narrowband resonance, and sign-alternating impulse/ramp) separating Baseline deviation $D_s$ from Reference error $E_i$.
   * Gate hot evaluation kernels with `AllocCheck.@check_allocs ignore_throw=false` and zero `Any` inference (`@code_warntype`).

## Consequences

* **Positive:** Certified global optima for convex/Farrow/FWL designs; mathematically rigorous `>128-bit` verification; clean separation of numerical accuracy attribution (BMOA) from performance benchmarking.
* **Negative:** Adds `JuMP`, `Clarabel`, `HiGHS`, `DoubleFloats`, and `JSONSchema` to `Project.toml`, increasing first-time precompilation time on ARM64 Termux.
* **Mitigation:** Precompile with `JULIA_NUM_PRECOMPILE_TASKS=1` on memory-constrained Android hosts and keep hot MOO inner loops allocation-free via `SpectralFFTL` + `HotMetrics`.
