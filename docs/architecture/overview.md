<!-- SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22 -->
<!-- SPDX-License-Identifier: Apache-2.0 -->

# PhaseCraft Architecture Overview

## 1. What It Does and Where It Fits

`PhaseCraft.jl` designs filter coefficients offline and checks every quantized result against `>128-bit` reference computations. Its output feeds audio and electroacoustic DSP, SDR and multirate chains, `no_std` Rust firmware and FPGA designs, always through one contract, `spec/dsp-coeff-manifest.schema.json`. The layers, from the command line down to the spectral primitives:

```mermaid
flowchart TB
  CLI["CLI & Declarative Recipes (bin/, src/cli/)<br/>compiler-recipe.schema.json v0.3.0 · check · compile · verify · workflows · doctor"]
  L5["Layer 5: Direct DDSP (src/diff/)<br/>AdjointFFTL · DiffFIRMultiPoint · DiffIIRBiquads (propose only)"]
  L4["Layer 4: Exporters & Analysis (src/export/, src/analysis/)<br/>ManifestV0Exporter · ExportGate · Rust / SV / Amaranth · rePhase-compat · LatexExport · RealizationAnalysis<br/>Compositions: ParametricWorkbench · AutoPlanner"]
  L3["Layer 3: Independent Verification & Certification (src/verify/)<br/>OracleBMOA BigFloat(256) · PlantValidation · IIRFixedPointAudit Int128"]
  L2["Layer 2: Optimize (src/optimize/)<br/>OptimizationMOO (HotMetrics, MOORunner, MCDM) · SparseConvexFIR"]
  L1["Layer 1: Synthesis, Phase, Multirate & Quantization<br/>solvers: WindowCatalog, Remez, WLS, ParametricEQ/PhaseEQ, MultiWayCrossover, WarpedFIR, Convex/SOCP<br/>phase: SchurCohn, OperatorC, SpectralFactorization, ZeroExtraction, OSM bridge<br/>multirate: HalfBand, CIC, Farrow, IFIR/FRM, RRC/PFB · quantize: Qm.n, CSD"]
  L0["Layer 0: Core Contracts, Spectral Primitives & Acoustic IO<br/>src/core/ (Spec, Contracts, SpectralFFTL threads=1, BatchedSpectral)<br/>src/io/ (AcousticImporters, ImpulseMeasurementIO: REW, OSM, FRD, WAV)"]

  CLI --> L5 --> L4 --> L3 --> L2 --> L1 --> L0
```

**Domain Boundary (1D-Only Core).** Every layer in `PhaseCraft.jl` targets strictly **one-dimensional (1D)** digital filters, filter banks, and multirate chains (audio/electroacoustics, SDR, control, embedded/FPGA). Multidimensional 2D/3D filters, spatio-temporal banks, and 1D-to-2D mappings (such as the McClellan transformation; Mersereau, Mecklenbräuker & Quatieri, 1976) are intentionally kept outside the core compiler to preserve bounded mathematical, testing, and certification surfaces; under `MPL-2.0` / `Apache-2.0`, external packages or forks remain completely free to build 2D/3D extensions on top of `PhaseCraft.jl` (for example consuming its certified 1D Type-I linear-phase prototypes directly).

Layers are stacked: each one may use any layer below it and none uses a layer above. `ParametricWorkbench.jl` and `AutoPlanner.jl` live in `src/solvers/` and `src/core/` but compose Layers 1–4 (they call `PlantValidation`, `OracleBMOA` and `ManifestV0Exporter`), so they belong to Layer 4. Layer 5 calls Layers 0–4, so its proposals pass through `PlantValidation`, `OracleBMOA`, `certify_minphase_auto` and `ManifestV0Exporter` like any other realization. `src/analysis/RealizationAnalysis.jl` and `src/export/LatexExport.jl` (+ `LatexPgfplots.jl`) form a strictly read-only analysis and technical-presentation layer included after `DiffIIRBiquads.jl` so they can inspect both FIR manifests and certified IIR/SVF realizations without mutating or re-quantizing coefficients.

## 2. Certified Core vs. Applications & Extensions

| Tier | Modules / Workflows | Boundary |
| :--- | :--- | :--- |
| **Certified Core** | `FIR_SYNTHESIS`, `MULTIRATE_FIR` | Full pipeline: Contract $\to$ Deterministic Synthesis $\to$ response audit by topology (below) + $L_1$ accumulator sizing + `BigFloat(256)` oracle $\to$ multi-target lowering (`Rust` / `SystemVerilog` / `Amaranth`) |
| **Applications & Extensions** | `FRACTIONAL_DELAY` (Farrow) and `ACOUSTIC_WORKBENCH` (FIR banks), which share the Rust / RTL lowering; `IIR_SYNTHESIS` (Cytomic SVF + `IIRFixedPointAudit`), `WARPED_FIR` (all-pass warping $A_\lambda(z)$), analytical/spline interpolators (`Thiran`, `WLS all-pass`, `O-MOMS5`), `PsychoacousticNoiseShaper` | Same contract front-end with dedicated verification outside the default FIR-RTL pipeline (`PsychoacousticNoiseShaper`: PCM error-feedback only; 1-bit $\Sigma\Delta$/DSD out of scope) |

The response audit of the certified core depends on the topology:

* **Single-stage FIR with band edges, half-band, and the equivalent single-stage FIR of IFIR/FRM:** continuous stopband and passband bounds on the quantized taps $h_Q$ (`ContinuousBounds.jl` via `ExportGate.jl`).
* **Multistage cascades:** composite `BigFloat(256)` response on a discrete grid, computed from the quantized taps (with `DS32`, from the design taps, which the generated Rust keeps to about 48 bits; the manifest states the attenuation of its own `Q1.31` integers).
* **Rational sinc:** stopband of the full quantized prototype, by continuous bound or, where that bound is too loose for the length, by dense grid and `BigFloat(256)` sweep at the band edge.
* **CIC + compensation:** the same continuous bounds on the whole cascade. By the noble identity, the CIC and the quantized taps are one FIR at the CIC input rate (`cic_cascade_taps`), with low-rate frequency $\omega$ at $\omega / R$.
* **Sobol and sparse searches:** the target-curve error, group delay, pre-ringing and true peak are measured on the search grid. The stopband of the winner gets a continuous bound, relative to its mean passband gain as in the search.

`rational_sinc` and `multistage` have no continuous passband certificate of the full chain, so a recipe that sets `max_passband_ripple_db` for them is rejected with `ArgumentError`.

`AutoPlanner.jl` is a **deterministic budget-guided selector** (not a globally optimal planner): it selects filter lengths, FFT sizes, and solver routing from error, order, and multiplicative-complexity budgets, leaving certification to the *a posteriori* verification layer.

## 3. Design Rules

* **Dependencies point downward.** A layer uses only the layers below it. `verify/` measures realized taps without looking at optimizer internals, and `export/` writes only realizations that pass its checks. Two files sit in a different layer than their directory suggests: `ParametricWorkbench.jl` (`src/solvers/`) and `AutoPlanner.jl` (`src/core/`) belong to Layer 4.
* **Small files.** `.jl` files under `src/` aim for 150–400 lines, and CI rejects any file over 500. CLI workflow handlers are split by mathematical domain (`FirIirHandlers.jl`, `MultirateHandlers.jl`, `FractionalDelayHandlers.jl`, `AcousticWarpedHandlers.jl`, `PhasePolicyHandler.jl`).
* **Quantization makes a new filter.** Quantizing coefficients (`src/quantize/`) produces a new realization, which is measured again on a dense grid ($8N$ to $16N$ points) before it reaches `ManifestV0Exporter` or `ExportGate`.
* **Direct DDSP proposes, it does not certify.** `src/diff/` optimizers only suggest coefficients. Whether they are used is decided by the same deterministic checks on the quantized realization as everything else (exact metrics, `certify_minphase_auto`, `run_bmoa_audit`, `verify_manifest_v0`).
* **One thread per plan inside MOO workers.** Parallel MOO workers call `BLAS.set_num_threads(1)` and build FFTL plans with `threads=1`, so nested threading cannot oversubscribe the CPU.
