<!-- SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22 -->
<!-- SPDX-License-Identifier: Apache-2.0 -->

# ADR-0003: Convex Conic Solvers, `>128-Bit` Quantized-Input Oracles, and BMOA Attribution

* **Status:** Accepted
* **Date:** 2026-12-15
* **Deciders:** SalatielBM22 (`PhaseCraft`)
* **References:** Wu, Boyd & Vandenberghe (*Applied and Computational Control, Signals, and Circuits* 1, 1999); Filip (*ACM TOMS* 43(1), 2016); Olivier & Barnard (*IET Signal Process.* 17(1), 2022, DOI `10.1049/sil2.12166`); Baran, Wei & Oppenheim (*IEEE TSP* 58(3), 2010); Kodek (*IEEE TASSP* 28(3), 1980); Joldes, Muller & Popescu (*ACM TOMS* 44(2), 2017); Jiang et al. (2026, BMOA `<B, M, O>`).

## Context

Hand-written optimization loops (plain FISTA, grid-search Remez) cannot prove global optimality for constrained magnitude-squared FIR synthesis (Fejér–Riesz LP/SOCP/KYP-SDP), exact FWL integer tap optimization (MILP), or `< -140 dB` minimax Modified Farrow ASRC design. Comparing a `Float64` realization with a `Float64` reference, or with an unquantized analytic spectrum, also mixes input quantization into what should be pure algorithmic rounding error.

## Decision

1. **Verified Permissive Conic/MILP Solvers via `JuMP`:**
   * **`Clarabel.jl`** (`Apache-2.0`): Primary interior-point solver for LP, SOCP, and KYP-SDP in `ConvexAutocorr.jl`, `FarrowAndSplines.jl`, and LP/SOCP fallbacks in `SparseAndFWL.jl` (supporting both `Float64` and arbitrary-precision `BigFloat` arithmetic).
   * **`HiGHS.jl`** (`MIT`): Primary LP and MILP solver for reweighted $L_1$ sparse FIR (Candès, Wakin & Boyd, 2008; LP design after Baran, Wei & Oppenheim, 2010) and Kodek (1980) FWL MILP optimization in `SparseAndFWL.jl`, with deterministic time/node budgets and clean `Clarabel` continuous fallback.
   * **`FFTL.jl` + `DoubleFloats.jl`:** Permissively licensed (`MIT`) numerical building blocks supporting `Float64`, `Double64` (106-bit intermediate), and `BigFloat(256)` (`>128-bit` golden oracle) paths. *Update:* `GenericFFT.jl` and `DSP.jl` were dropped because both pull GPL-2.0 `FFTW_jll` (and `MKL_jll`). The independent FFT oracle is now the butterfly-free `OracleBMOA.direct_bigfloat_dft`.
2. **Angular $\omega$ Barycentric Remez Exchange after Filip (2016):** Implement second-form barycentric Lagrange evaluation directly in angular $\omega$ on all $L + 2$ nodes (Filip, 2016; Pachón & Trefethen, 2009; without Chebyshev colleague-matrix rootfinding), a first reference from approximate Fekete points or reference scaling (Filip, 2016), dense-grid extrema search with safeguarded parabolic/golden-section refinement, deterministic 2-cycle single-point exchange fallback, and staged precision: `BigFloat(128)` for the taps alone when only they lose the levelled error, and `Float64` → `BigFloat(128)` → `BigFloat(256)` for the exchange on narrow transitions, deep stopbands ($\delta_s < 10^{-8}$ / $> 140\text{ dB}$), or exchange stalls. The first version of this decision left out the last node, started from uniform nodes only, and repeated the whole exchange in `BigFloat` in every case.
3. **Separate Problems A/B/C, No DC Normalization:** Separate magnitude-to-phase (Problem A, cross-checked against zero-FFT composite Simpson 1/3), same-length conversion (Problem B: Pei–Lin / Mian–Nainer), and direct equiripple/convex minimum-phase design (Problem C: Herrmann–Schüssler / Convex Autocorrelation + Olivier–Barnard PD Cholesky + Orchard–Willson + `BigFloat(256)` Schur–Cohn).
4. **`>128-Bit` Quantized-Input Oracles, BMOA `<B, M, O>` & Static `AllocCheck`:**
   * Evaluate every `BigFloat(256)` oracle on the exact quantized IEEE 754 input vectors $x_q$.
   * Provide 5 deterministic linear-FIR DSP stress families adapted from Jiang et al. (2026) BMOA (`catastrophic cancellation`, `wide dynamic range`, `mixed magnitudes`, `near-unit-circle / narrowband resonance`, and `sign-alternating ramp`), separating Baseline deviation $D_s$ from Reference error $E_i$ into a 4-state outcome (`:improvement`, `:degradation`, `:neutral`, `:unknown`), conservative mechanism attribution, repeated-run reproducibility, and exceptional-value mismatch flags (operational diagnostic interface, not a formal proof system).
   * Prove hot evaluation kernels allocation-free statically with `AllocCheck.@check_allocs` and confirm at runtime that they allocate 0 bytes (`@allocated`).

## Consequences

* **Positive:** Global optima on the design grid, to the solver tolerance, for convex and Farrow designs, and for FWL designs whose search finishes (one stopped by its time limit returns the best filter found); `>128-bit` verification of every realization; numerical-accuracy attribution (BMOA) kept separate from performance benchmarking.
* **Negative:** Adds `JuMP`, `Clarabel`, `HiGHS`, `DoubleFloats`, and `JSONSchema` to `Project.toml`, increasing first-time precompilation time on ARM64 Termux.
* **Mitigation:** Precompile with `JULIA_NUM_PRECOMPILE_TASKS=1` on memory-constrained Android hosts and keep hot MOO inner loops allocation-free via `SpectralFFTL` + `HotMetrics`.
