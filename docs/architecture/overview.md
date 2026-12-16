<!-- SPDX-License-Identifier: Apache-2.0 -->

# ScientificFIRCompiler Architecture Overview

## 1. Mission and Role in the Shared Hardware/DSP Ecosystem

`ScientificFIRCompiler` is the shared **offline mathematical synthesis compiler and `>128-bit` golden oracle** serving two downstream hardware/software ecosystems through one byte-identical contract (`spec/dsp-coeff-manifest.schema.json`):

```text
                ┌──────────────────────────────────────────────────────────┐
                │   Declarative Recipe (TOML/JSON) or Julia API Call       │
                │   spec/compiler-recipe.schema.json (v0.2.0)              │
                └──────────────────────────┬───────────────────────────────┘
                                           ▼
┌──────────────────────────────────────────────────────────────────────────────┐
│ Layer 0: Core Contracts, Spectral Primitives & Acoustic IO (src/core/, io/)  │
│  Spec.jl · Contracts.jl · SpectralFFTL.jl · AcousticImporters.jl (REW/OSM)   │
└──────────────────────────┬───────────────────────────┬───────────────────────┘
                           ▼                           ▼
┌─────────────────────────────────────────┐ ┌──────────────────────────────────┐
│ Layer 1: Synthesis, Phase & Multirate   │ │ Layer 2: Quantize & Optimize     │
│  src/solvers/                           │ │  src/quantize/FixedPoint.jl      │
│   · WindowCatalog.jl (Albrecht 2..11)   │ │   (Q1.15/Q1.17/Q1.23/Q1.31/f32)  │
│   · ParametricEQ.jl · CrossoversAndPhase│ │  src/optimize/                   │
│   · ParametricWorkbench.jl (rePhase)    │ │   · HotMetrics.jl (0 alloc IR)   │
│   · FilipRemez.jl (barycentric + BF256) │ │   · MCDM.jl (Knee/TOPSIS/VIKOR)  │
│   · LinearWLS.jl (Householder QR/IRLS)  │ │   · MOORunner.jl / SparseFPGAMOO │
│   · ConvexAutocorr.jl (JuMP+Clarabel)   │ └──────────────────┬───────────────┘
│   · SparseAndFWL.jl (JuMP+HiGHS/FISTA)  │                    │
│   · OperatorC.jl · ArbitraryPhase.jl    │                    │
│  src/multirate/                         │                    │
│   · HalfBandAndCIC.jl (V-N + Hogenauer) │                    │
│   · FarrowAndSplines.jl (V-S + Unser)   │                    │
└──────────────────────────┬──────────────┘                    │
                           └──────────────┬────────────────────┘
                                          ▼
┌──────────────────────────────────────────────────────────────────────────────┐
│ Layer 3: Independent Verification & Certification (src/verify/)              │
│  OracleBMOA.jl (BigFloat 256-bit over x_q, 5 BMOA families, @check_allocs)   │
│  PlantValidation.jl (closed-loop plant×FIR, dense >=8N..16N, SHA-256 bind)   │
└──────────────────────────┬───────────────────────────────────────────────────┘
                           ▼
┌──────────────────────────────────────────────────────────────────────────────┐
│ Layer 4: Contract-Bound Exporters & CLI (src/export/, src/cli/, bin/)        │
│  ManifestV0Exporter.jl ──► spec/dsp-coeff-manifest.schema.json (v0.1.0)      │
│    ├──► OpenStrata (Amaranth rtl/core/: CIC + comp FIR, Half-Band, VSB EQ)   │
│    └──► TesseraSyn (Amaranth rtl/core/accel/: Modified/Transposed Farrow)    │
│  ExportGate.jl (fail-closed rePhase WAV/TXT/BIN/C) · MetrologyExport.jl      │
│  FPGASystemVerilog.jl · PlotsABNT.jl (ABNT NBR 14724 / IBGE)                 │
└──────────────────────────────────────────────────────────────────────────────┘
```

## 2. Dependency Direction & Modularity Rules

* **Strict Inward Dependencies:** `core/` imports no solvers, optimizers, or exporters. `solvers/`, `phase/`, and `multirate/` depend only on `core/` (and verified math packages). `verify/` audits realized tap vectors independently of optimizer internals. `export/` consumes verified realizations and enforces fail-closed cryptographic checks.
* **File-Size Ceiling:** Every `.jl` file under `src/` targets **150–400 LOC** and MUST stay at or below **500 LOC**.
* **No Silent Re-Quantization:** Quantization (`src/quantize/FixedPoint.jl`) creates a new filter realization that MUST be re-verified on a dense frequency grid ($\ge 8N\text{–}16N$) before emission to `ManifestV0Exporter` or `ExportGate`.
* **Thread-Isolation Guard:** Inside multi-threaded MOO workers (`src/optimize/`), `BLAS.set_num_threads(1)` and `FFTL(..., threads=1)` are enforced to eliminate nested thread oversubscription.
