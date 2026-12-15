<!-- SPDX-License-Identifier: Apache-2.0 -->

# Contributing & Engineering Governance

`ScientificFIRCompiler` enforces strict scientific DSP, contract-first, and modular software engineering gates so that every synthesized filter, resampler, and coefficient manifest is mathematically verifiable and bit-exact across Julia, Python/Amaranth, and FPGA/host consumers.

## 1. Mandatory Pre-Merge Gates

Every pull request or milestone MUST verify and report all five engineering gates executed on `~/julia/bin/julia`:

```text
G1: PASS | G2: PASS | G3: PASS | G4: PASS | G5: PASS
```

* **G1 — Mathematical Feasibility, Structural Zeros & Reuse:** Ground every synthesis algorithm, multirate stage, and factorization solver in primary peer-reviewed literature (`docs/references/bibliography.md`). Validate band edges, structural zeros of $Q(\omega)$, Fejér–Riesz strict positive-definiteness ($R(\omega) \ge \epsilon > 0$), and permissively licensed solver reuse (`JuMP`, `Clarabel`, `HiGHS`, `FFTL`, `DSP`, `GenericFFT`, `DoubleFloats`).
* **G2 — Modular Architecture & File-Size Budget:** Respect the layered `src/` decomposition (`core/`, `solvers/`, `phase/`, `multirate/`, `quantize/`, `optimize/`, `verify/`, `export/`, `cli/`). Target **150–400 LOC** per `.jl` file; hard ceiling **500 LOC**. Zero stubs, zero `TODO` placeholders, and zero god-files.
* **G3 — Contract-First & Cross-Language Parity:** Never alter `spec/dsp-coeff-manifest.schema.json` in code first. Keep `spec/dsp-coeff-manifest.schema.json` byte-for-byte synchronized with `SalatielBM22/OpenStrata` and `SalatielBM22/TesseraSyn`, and pass dual SHA-256 (`payloadSha256`, `tapsBinarySha256`) parity against `scripts/verify_manifest_python.py`.
* **G4 — Realized Quantization, Headroom & Zero-Alloc Discipline:** Re-certify every quantized tap vector $h_q[n]$ on a dense grid ($\ge 8N\text{–}16N$), verify $L_1$-norm accumulator bounds (`minAccBitsL1Bound`), enforce explicit saturation and TPDF dither where required, verify zero `Any` type instabilities via `@code_warntype`, and prove zero allocations in hot evaluation kernels via `AllocCheck.@check_allocs ignore_throw=false`.
* **G5 — `>128-Bit` Oracles, Structural Independence & BMOA:** Validate `Float64` realizations strictly against `>= 256-bit` `BigFloat` oracles evaluated over exact quantized inputs $x_q$, cross-check structurally independent methods (e.g., zero-FFT Kolmogorov Simpson 1/3 vs. FFT/DHCT; Olivier–Barnard PD Cholesky + Orchard–Willson vs. Mian–Nainer; Schur–Cohn `BigFloat`), and attribute cross-precision deviations via BMOA (`<B, M, O>`).

## 2. Stratified Licensing & Commit Hygiene

* **Licenses (`REUSE.toml`):** `MPL-2.0` for `src/`, `bin/`, `scripts/`, `test/`, `Project.toml`; `Apache-2.0` for `spec/`, `docs/`, `examples/`, and governance files. Zero `GPL`/`AGPL` code.
* **Commits:** Concise imperative messages (`feat:`, `refactor:`, `docs:`, `test:`, `chore:`). Do not add personal copyright headers or DCO `Signed-off-by:` trailers.
