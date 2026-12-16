<!-- SPDX-License-Identifier: Apache-2.0 -->

# ADR-0001: Modular Ports-and-Adapters Compiler Architecture and File-Size Discipline

* **Status:** Accepted
* **Date:** 2026-12-15
* **Deciders:** SalatielBM22 (`ScientificFIRCompiler`)
* **References:** Parnas (*Commun. ACM* 15(12), 1972); Ousterhout (*A Philosophy of Software Design*, 2018); Cockburn (2005, Ports & Adapters); `OpenStrata` ADR-0001; `TesseraSyn` ADR-0001.

## Context

The initial `v0.1.0` prototype of `ScientificFIRCompiler` consolidated unrelated responsibilities into four monolithic files (`PhaseEngine.jl` at 1,156 LOC, `Synthesis.jl` at 959 LOC, `SparseConvexFIR.jl` at 929 LOC, and `OptimizationMOO.jl` at 769 LOC), duplicated Schur–Cohn certification across modules, and hard-coded workstation file paths inside standalone `bin/compile_kz_*.jl` scripts.

As `ScientificFIRCompiler` assumes its production role as the shared offline synthesis compiler and `>128-bit` mathematical oracle for both `OpenStrata` (SDR DDC/equalization) and `TesseraSyn` (audio ASRC/synthesizer DSP), monolithic modules impede formal review, solver swapping, and independent testing.

## Decision

1. **Layered Directory Decomposition under `src/`:**
   * `src/core/` — Immutable domain types, validated specs, ubiquitous contracts (`Spec.jl`, `Contracts.jl`, `SpectralFFTL.jl`).
   * `src/solvers/` — Orthogonal FIR approximation engines (`LinearWLS.jl`, `WindowingAndEQ.jl`, `FilipRemez.jl`, `ConvexAutocorr.jl`, `SparseAndFWL.jl`).
   * `src/phase/` — Strict Problem A/B/C spectral factorization, `SchurCohn.jl`, `SpectralFactorization.jl`, `OperatorC.jl`, `ArbitraryPhase.jl`, `PhaseEngine.jl`.
   * `src/multirate/` — `HalfBandAndCIC.jl` and `FarrowAndSplines.jl`.
   * `src/quantize/` — Fixed-point quantization, saturation, $Q_{m.n}$ integer formatting, and FWL audits (`FixedPoint.jl`).
   * `src/optimize/` — `MCDM.jl`, `HotMetrics.jl`, `MOORunner.jl`, `SparseFPGAMOO.jl`.
   * `src/verify/` — `OracleBMOA.jl` (`>128-bit` quantized-input oracles + 5 BMOA families + `AllocCheck` proofs) and `PlantValidation.jl`.
   * `src/export/` — `ManifestV0Exporter.jl` (writes `dsp-coeff-manifest.schema.json` manifests), `ExportGate.jl`, `MetrologyExport.jl`, `FPGASystemVerilog.jl`, `PlotsABNT.jl`.
   * `src/cli/` — Declarative TOML/JSON recipe execution (`RecipeRunner.jl`) invoked by `bin/fir_compiler.jl`.
2. **Strict File-Size Ceiling:** Every authored `.jl` file targets **150–400 LOC** with a hard upper ceiling of **500 LOC**. Zero stubs or `TODO`s.
3. **SemVer-Preserving Facade:** `src/ScientificFIRCompiler.jl` re-exports all legacy submodule namespaces (`Spec`, `SpectralFFTL`, `Contracts`, `PhaseEngine`, `Synthesis`, `MCDM`, `OptimizationMOO`, `SparseConvexFIR`, `MetrologyExport`, `PlantValidation`, `ExportGate`, `PlotsABNT`) alongside the new modular namespaces (`Solvers`, `Multirate`, `Quantize`, `Verify`, `ManifestV0`, `CLI`) so existing tests and callers experience zero regression.
4. **Declarative Recipes Replace Ad-Hoc Scripts:** Replace `bin/compile_kz_sparse_fpga.jl` and `bin/compile_kz_hires_sparse_fpga.jl` with versioned TOML recipes under `examples/recipes/` validated against `spec/compiler-recipe.schema.json`.

## Consequences

* **Positive:** Orthogonal solver/phase/multirate boundaries; deterministic auditability; zero duplicated Schur–Cohn or spectral logic; clean SemVer migration path.
* **Negative:** Slightly deeper include graph managed centrally in `src/ScientificFIRCompiler.jl`.
* **Mitigation:** Automated `wc -l src/**/*.jl` ceiling check and full regression tests in `Pkg.test()`.
