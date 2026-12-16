<!-- SPDX-License-Identifier: Apache-2.0 -->

# ScientificFIRCompiler Architecture Overview

## 1. Mission and Role in the Shared Hardware/DSP Ecosystem

`ScientificFIRCompiler` is the shared **offline mathematical synthesis compiler and `>128-bit` golden oracle** serving two downstream hardware/software ecosystems through one byte-identical contract (`spec/dsp-coeff-manifest.schema.json`):

```text
┌────────────────────────────────────────────────────────────────────────────────────────────────┐
│ CLI & Declarative Recipes (bin/, src/cli/) · spec/compiler-recipe.schema.json v0.2.0           │
│  bin/fir_compiler.jl  --recipe · --validate-recipe · --list-workflows · --demo                 │
│  RecipeRunner.jl: EQ_MOO (optimizer.spectral_backend), SPARSE_FPGA_MOO, PARAMETRIC_REPHASE     │
│   ├─ MultirateRecipeHandlers.jl: MULTIRATE_CIC_COMP, MULTIRATE_HALF_BAND, FARROW_ASRC          │
│   └─ AdvancedRecipeHandlers.jl: MULTIRATE_IFIR/FRM, LOW_DELAY_SOCP, FWL_CSD, DIFF_FIR/IIR      │
└───────────────────────────────────────────────┬────────────────────────────────────────────────┘
                                                ▼
┌────────────────────────────────────────────────────────────────────────────────────────────────┐
│ Layer 5: Direct DDSP (src/diff/) — gradient optimizers propose, Layers 3-4 certify             │
│  AdjointFFTL.jl: exact rfft / group-delay / 4x true-peak VJPs (complex-step checked)           │
│  DiffFIRMultiPoint.jl: multi-position FIR, L-BFGS + augmented Lagrangian, Kirkeby warm start   │
│  DiffIIRBiquads.jl: stable polar / Cytomic SVF SOS, ForwardDiff + L-BFGS, BigFloat + Q2.30     │
└───────────────────────────────────────────────┬────────────────────────────────────────────────┘
                                                ▼
┌────────────────────────────────────────────────────────────────────────────────────────────────┐
│ Layer 4: Contract-Bound Exporters (src/export/)                                                │
│  ManifestV0Exporter.jl (+ CanonicalJSON, FPGARomExporters .mem/.coe) ──► v0.1.0 manifest       │
│    ├──► OpenStrata (Amaranth rtl/core/: CIC + comp FIR, half-band, FRM/IFIR, low-delay FIR)    │
│    └──► TesseraSyn (Amaranth rtl/core/accel/: Farrow ASRC; SVF / SOS IIR via no_std Rust)      │
│  Codegen{Common,Rust,SystemVerilog,Amaranth}.jl · ExportGate.jl (+ RePhaseWriters.jl)          │
│  MetrologyExport.jl · PlotsABNT.jl (ABNT NBR 14724 / IBGE)                                     │
│  Compositions: ParametricWorkbench.jl (src/solvers/) · AutoPlanner.jl (src/core/, n_taps/n_fft)│
└───────────────────────────────────────────────┬────────────────────────────────────────────────┘
                                                ▼
┌────────────────────────────────────────────────────────────────────────────────────────────────┐
│ Layer 3: Independent Verification & Certification (src/verify/)                                │
│  OracleBMOA.jl: BigFloat(256) over x_q, 5 BMOA stress families, @check_allocs kernels          │
│  PlantValidation.jl: closed-loop plant x FIR on >= 8N bins, SHA-256 / CRC32 binding            │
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
│    PhaseSynthesis) · ParametricEQ · CrossoversAndPhase · FilipRemez · ConvexAutocorr           │
│    SparseAndFWL · ComplexSOCP                                                                  │
│  src/phase/PhaseEngine.jl: SchurCohn · OperatorC · SpectralFactorization · ArbitraryPhase      │
│  src/multirate/: HalfBandAndCIC · FarrowAndSplines · IfirAndFrm                                │
│  src/quantize/: FixedPoint (Q_m.n) · CSDSearch (CSD / SPT, design_fwl_auto)                    │
└───────────────────────────────────────────────┬────────────────────────────────────────────────┘
                                                ▼
┌────────────────────────────────────────────────────────────────────────────────────────────────┐
│ Layer 0: Core Contracts, Spectral Primitives & Acoustic IO                                     │
│  src/core/: Spec · Contracts · SpectralFFTL (FFTL, threads=1) · BatchedSpectral                │
│  src/io/AcousticImporters.jl: REW / OSM / FRD measurements, coherence, REW filter banks        │
└────────────────────────────────────────────────────────────────────────────────────────────────┘
```

Layers are stacked: each one may use any layer below it and none uses a layer above. `ParametricWorkbench.jl` and `AutoPlanner.jl` live in `src/solvers/` and `src/core/` but compose Layers 1–4 (they call `PlantValidation`, `OracleBMOA` and `ManifestV0Exporter`), so they belong to Layer 4. Layer 5 calls Layers 0–4, so its proposals pass through `PlantValidation`, `OracleBMOA`, `certify_minphase_auto` and `ManifestV0Exporter` like any other realization.

## 2. Dependency Direction & Modularity Rules

* **Strict Inward Dependencies:** `core/` imports no solvers, optimizers, or exporters. `solvers/`, `phase/`, and `multirate/` depend only on `core/` (and verified math packages). `verify/` audits realized tap vectors independently of optimizer internals. `export/` consumes verified realizations and enforces fail-closed cryptographic checks.
* **File-Size Ceiling:** Every `.jl` file under `src/` targets **150–400 LOC** and MUST stay at or below **500 LOC** (CI-enforced). Large workflow sets are split into included files (`MultirateRecipeHandlers.jl`, `AdvancedRecipeHandlers.jl`).
* **Proposal vs. Certification (Direct DDSP):** `src/diff/` optimizers only *propose* coefficients. Acceptance is decided by the same deterministic checks on the quantized realization (exact metrics, `certify_minphase_auto`, `run_bmoa_audit`, `verify_manifest_v0`).
* **No Silent Re-Quantization:** Quantization (`src/quantize/FixedPoint.jl`) creates a new filter realization that MUST be re-verified on a dense frequency grid ($\ge 8N\text{–}16N$) before emission to `ManifestV0Exporter` or `ExportGate`.
* **Thread-Isolation Guard:** Inside multi-threaded MOO workers (`src/optimize/`), `BLAS.set_num_threads(1)` and `FFTL(..., threads=1)` are enforced to eliminate nested thread oversubscription.
