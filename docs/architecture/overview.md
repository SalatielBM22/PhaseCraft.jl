<!-- SPDX-License-Identifier: Apache-2.0 -->

# PhaseCraft Architecture Overview

## 1. What It Does and Where It Fits

`PhaseCraft.jl` designs filter coefficients offline and checks every quantized result against `>128-bit` reference computations. Its output feeds audio and electroacoustic DSP, SDR and multirate chains, `no_std` Rust firmware and FPGA designs, always through one contract, `spec/dsp-coeff-manifest.schema.json`. The layers, from the command line down to the spectral primitives:

```text
┌────────────────────────────────────────────────────────────────────────────────────────────────┐
│ CLI & Declarative Recipes (bin/, src/cli/) · spec/compiler-recipe.schema.json v0.2.0           │
│  bin/phasecraft.jl  --doctor · --recipe · --validate-recipe · --list-workflows · --latex       │
│  Doctor.jl: offline runtime diagnostics (Julia, FFTL, zero-FFTW policy, optional toolchain)    │
│  RecipeRunner.jl: EQ_MOO (optimizer.spectral_backend), SPARSE_FPGA_MOO, PARAMETRIC_REPHASE     │
│   ├─ MultirateRecipeHandlers.jl: MULTIRATE_CIC_COMP, MULTIRATE_HALF_BAND, FARROW_ASRC          │
│   ├─ AdvancedRecipeHandlers.jl: MULTIRATE_IFIR/FRM, LOW_DELAY_SOCP, FWL_CSD, DIFF_FIR/IIR      │
│   └─ ExtendedRecipeHandlers.jl: MULTI_WAY_CROSSOVER, WARPED_FIR, PULSE_SHAPING_RRC, PFB        │
└───────────────────────────────────────────────┬────────────────────────────────────────────────┘
                                                ▼
┌────────────────────────────────────────────────────────────────────────────────────────────────┐
│ Layer 5: Direct DDSP (src/diff/) — gradient optimizers propose, Layers 3-4 certify             │
│  AdjointFFTL.jl: exact rfft / group-delay / 4x true-peak VJPs (complex-step checked)           │
│  DiffFIRMultiPoint.jl: multi-position FIR, L-BFGS + augmented Lagrangian, Kirkeby warm start   │
│  DiffIIRBiquads.jl: polar/Cytomic SVF + eval_svf_time_domain, ForwardDiff + L-BFGS, Q2.30      │
└───────────────────────────────────────────────┬────────────────────────────────────────────────┘
                                                ▼
┌────────────────────────────────────────────────────────────────────────────────────────────────┐
│ Layer 4: Contract-Bound Exporters (src/export/)                                                │
│  ManifestV0Exporter.jl (+ CanonicalJSON, FPGARomExporters .mem/.coe) ──► v0.1.0 manifest       │
│    ├──► audio / electroacoustics: rePhase WAV/TXT, no_std Rust FIR, SOS / Cytomic SVF IIR      │
│    └──► SDR / multirate on FPGA: SystemVerilog, Amaranth (CIC + comp, half-band, Farrow, FRM)  │
│  Codegen{Common,Rust,SystemVerilog,Amaranth}.jl · ExportGate.jl (+ RePhaseWriters.jl)          │
│  MetrologyExport.jl · PlotsABNT.jl · LatexExport.jl + LatexPgfplots.jl (:ieee_en / :abnt_ptbr) │
│  RealizationAnalysis.jl (src/analysis/): canonical Bode/GD/ETC/4x TP, min/excess phase, PZ     │
│  Compositions: ParametricWorkbench.jl (src/solvers/) · AutoPlanner.jl (src/core/, n_taps/n_fft)│
└───────────────────────────────────────────────┬────────────────────────────────────────────────┘
                                                ▼
┌────────────────────────────────────────────────────────────────────────────────────────────────┐
│ Layer 3: Independent Verification & Certification (src/verify/)                                │
│  OracleBMOA.jl: BigFloat(256) over x_q, 5 BMOA stress families, @check_allocs kernels          │
│  PlantValidation.jl: closed-loop plant x FIR on >= 8N bins, SHA-256 / CRC32 binding            │
│  IIRFixedPointAudit.jl: Int128 DF-I limit cycles (granular/overflow/tone), 2nd-order EF        │
└───────────────────────────────────────────────┬────────────────────────────────────────────────┘
                                                ▼
┌────────────────────────────────────────────────────────────────────────────────────────────────┐
│ Layer 2: Optimize (src/optimize/)                                                              │
│  OptimizationMOO.jl: HotMetrics · MOORunner · MultiSeed · MemeticPolish · MCDM.jl              │
│  SparseConvexFIR.jl: SparseFISTA · SparseFPGAMOO · FPGASystemVerilog                           │
└───────────────────────────────────────────────┬────────────────────────────────────────────────┘
                                                ▼
┌────────────────────────────────────────────────────────────────────────────────────────────────┐
│ Layer 1: Synthesis, Phase, Multirate & Quantization                                            │
│  src/solvers/: WindowCatalog (24 windows) · Synthesis (WindowingAndEQ, LinearWLS,              │
│    PhaseSynthesis) · ParametricEQ · ParametricPhaseEQ · CrossoversAndPhase · MultiWayCrossover │
│    WarpedFIR (Bark/ERB) · FilipRemez · ConvexAutocorr · SparseAndFWL · ComplexSOCP             │
│  src/phase/PhaseEngine.jl: SchurCohn · OperatorC · SpectralFactorization · ArbitraryPhase      │
│    OpenSoundMeterBridge.jl (OSM linear |gamma| -> MSC gamma^2 excess-phase bridge)             │
│  src/multirate/: HalfBandAndCIC · FarrowAndSplines · IfirAndFrm · PulseShapingAndPFB           │
│  src/quantize/: FixedPoint (Q_m.n) · CSDSearch (CSD / SPT, design_fwl_auto)                    │
└───────────────────────────────────────────────┬────────────────────────────────────────────────┘
                                                ▼
┌────────────────────────────────────────────────────────────────────────────────────────────────┐
│ Layer 0: Core Contracts, Spectral Primitives & Acoustic IO                                     │
│  src/core/: Spec · Contracts · SpectralFFTL (FFTL, threads=1) · BatchedSpectral                │
│  src/io/AcousticImporters.jl (+ ImpulseMeasurementIO.jl): REW / OSM / FRD / WAV quasi-anechoic │
└────────────────────────────────────────────────────────────────────────────────────────────────┘
```

Layers are stacked: each one may use any layer below it and none uses a layer above. `ParametricWorkbench.jl` and `AutoPlanner.jl` live in `src/solvers/` and `src/core/` but compose Layers 1–4 (they call `PlantValidation`, `OracleBMOA` and `ManifestV0Exporter`), so they belong to Layer 4. Layer 5 calls Layers 0–4, so its proposals pass through `PlantValidation`, `OracleBMOA`, `certify_minphase_auto` and `ManifestV0Exporter` like any other realization. `src/analysis/RealizationAnalysis.jl` and `src/export/LatexExport.jl` (+ `LatexPgfplots.jl`) form a strictly read-only analysis and technical-presentation layer included after `DiffIIRBiquads.jl` so they can inspect both FIR manifests and certified IIR/SVF realizations without mutating or re-quantizing coefficients.

## 2. Design Rules

* **Dependencies point downward.** A layer uses only the layers below it. `verify/` measures realized taps without looking at optimizer internals, and `export/` writes only realizations that pass its checks. Two files sit in a different layer than their directory suggests: `ParametricWorkbench.jl` (`src/solvers/`) and `AutoPlanner.jl` (`src/core/`) belong to Layer 4.
* **Small files.** `.jl` files under `src/` aim for 150–400 lines, and CI rejects any file over 500. Large workflow sets are split into included files (`MultirateRecipeHandlers.jl`, `AdvancedRecipeHandlers.jl`, `ExtendedRecipeHandlers.jl`).
* **Quantization makes a new filter.** Quantizing coefficients (`src/quantize/`) produces a new realization, which is measured again on a dense grid ($8N$–$16N$ points) before it reaches `ManifestV0Exporter` or `ExportGate`.
* **Direct DDSP proposes, it does not certify.** `src/diff/` optimizers only suggest coefficients. Whether they are used is decided by the same deterministic checks on the quantized realization as everything else (exact metrics, `certify_minphase_auto`, `run_bmoa_audit`, `verify_manifest_v0`).
* **One thread per plan inside MOO workers.** Parallel MOO workers call `BLAS.set_num_threads(1)` and build FFTL plans with `threads=1`, so nested threading cannot oversubscribe the CPU.
