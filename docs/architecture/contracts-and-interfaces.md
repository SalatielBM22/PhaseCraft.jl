<!-- SPDX-License-Identifier: Apache-2.0 -->

# Contracts and Interface Design Specification

`ScientificFIRCompiler` enforces **Contract-First Engineering** across its internal Julia module boundaries and external cross-language consumers (`OpenStrata` and `TesseraSyn`).

## 1. Authoritative Boundary Registry

| Boundary | Provider | Consumer(s) | Authoritative Artifact | Verification Mechanism |
| :--- | :--- | :--- | :--- | :--- |
| **B1 — Pre-Quantized DSP Coefficient & VLSI Schedule Manifest** | `src/export/ManifestV0Exporter.jl` (Julia) | `OpenStrata` (`rtl/core/`, `sim/cocotb/`), `TesseraSyn` (`rtl/core/accel/`, `sim/cocotb/`) | [`spec/dsp-coeff-manifest.schema.json`](../../spec/dsp-coeff-manifest.schema.json) (`v0.1.0`) | `test/test_manifest_v0_contract.jl` + `scripts/verify_manifest_python.py` (JSON Schema 2020-12 + byte-exact `payloadSha256` & `tapsBinarySha256`) |
| **B2 — Declarative Compiler Recipe** | User / CI TOML or JSON file (`examples/recipes/*.toml`) | `src/cli/RecipeRunner.jl` (+ `MultirateRecipeHandlers.jl`, `AdvancedRecipeHandlers.jl`) & `bin/fir_compiler.jl` | [`spec/compiler-recipe.schema.json`](../../spec/compiler-recipe.schema.json) (`v0.2.0`, additive): 12 workflows (`EQ_MOO`, `SPARSE_FPGA_MOO`, `PARAMETRIC_REPHASE`, `MULTIRATE_CIC_COMP`, `MULTIRATE_HALF_BAND`, `FARROW_ASRC`, `MULTIRATE_IFIR`, `MULTIRATE_FRM`, `LOW_DELAY_SOCP`, `FWL_CSD`, `DIFF_FIR_MULTIPOINT`, `DIFF_IIR_BIQUADS`), typed `[multirate]`, `[advanced_fir]`, `[direct_ddsp]` blocks, `optimizer.spectral_backend` | `validate_recipe` / `bin/fir_compiler.jl --validate-recipe` (JSON Schema 2020-12, `additionalProperties: false`) before execution; `--list-workflows`; CI validates and runs every official recipe; handlers fail closed on quantized metrics (`min_stopband_atten_db`, `max_imaging_db`, `max_erb_err_db`) |
| **B3 — Fail-Closed Production Audio Export** | `src/verify/PlantValidation.jl` or a verified v0.1.0 manifest | `src/export/ExportGate.jl` (+ `RePhaseWriters.jl`: 11 formats, mono/stereo) and the codegen bundle | Overload 1: `PlantValidationReport` bound via `coefficients_fingerprint_sha256`. Overload 2 (by manifest): `export_rephase_bundle(manifest, ...)` / `export_codegen_bundle(manifest, ...)` exporting bank `bank_index` of a manifest | Overload 1: `assert_export_allowed` rejects tampered taps (`ValidationArtifactMismatchError`, never bypassable) and failed specs (`ProductionExportBlockedError`). Overload 2: `assert_export_allowed(manifest)` re-runs schema validation and both SHA-256 hashes before any byte is written |
| **B4 — Solver ↔ Phase Orthogonality** | `src/solvers/*` | `src/phase/*`, `src/optimize/*` | `SynthesisResult`, `MinimumPhaseFactorResult`, `UnifiedPhaseTarget`, `SchurCohnCertification` | Structural independence tests (Simpson 1/3 and the zero-FFT periodic-trapezoid `BigFloat(256)` cepstral oracle `kolmogorov_trapezoidal_minphase_oracle` vs. FFT/DHCT; PD Cholesky+OW vs. Mian–Nainer); every minimum-phase claim goes through `certify_minphase_auto` (exact `BigFloat(256)` Schur–Cohn up to 1024 taps, argument principle above) |
| **B5 — Hot Evaluation Kernel Contract** | `src/optimize/HotMetrics.jl` | `MOORunner.jl`, `SparseFPGAMOO.jl`, `MetrologyExport.jl` | `EvalWorkerBuffer` + `compute_metrics_hot!` | `AllocCheck.@check_allocs ignore_throw=false` + `@code_warntype` zero `Any` |
| **B7 — Contract-Driven Sizing & Batched Spectra** | `src/core/AutoPlanner.jl`, `src/core/BatchedSpectral.jl` | `ParametricWorkbench`, `RecipeRunner` (`auto_taps`, `auto_fft`, `target_sample_rates_hz`), `MOORunner` (`spectral_backend`) | `AutoPlanConfig` → `AutoPlanResult` (`recommended_n_taps`, `recommended_n_fft`, minimum-phase escalation); `BatchedSpectralPlan` + `eval_batch_freq_and_gd!` | `test_wo10_autoplan_batched_memetic.jl`: plans at 48k–384k and SDR rates, contract preserved across rates, batched spectra equal to `SpectralWorkspace` with 0 allocations, `:batched` MOO reproducing the `:threads` front and winner for the same seed |
| **B8 — Direct DDSP Proposal → Deterministic Certification** | `src/diff/DiffFIRMultiPoint.jl`, `src/diff/DiffIIRBiquads.jl` (gradients from `AdjointFFTL.jl` / `ForwardDiff`) | `RecipeRunner` (`DIFF_FIR_MULTIPOINT`, `DIFF_IIR_BIQUADS`), `ManifestV0Exporter`, `ExportGate`, Rust consumers | `DiffFIRResult` (`accepted`, warm-start and proposal `DiffFIRCertification` on quantized taps), `SOSFitResult` + `SOSCertification` | A proposal replaces the deterministic warm start only if its quantized taps keep every hard limit (or strictly reduce the violation) and lower the exact multi-point ERB error; `diff_fir_to_manifest_v0` re-audits any other `coeff_format`; SOS cascades are re-certified against a `BigFloat(256)` DF-I oracle and after `Q2.30` quantization; `test_wo12_direct_ddsp.jl` (complex-step VJPs < 1e-11, `rustc` 2024) |
| **B6 — Drop-In Polyglot Codegen Contract** | `src/export/Codegen{Common,Rust,SystemVerilog,Amaranth}.jl` via `ExportGate` | `OpenStrata`, `TesseraSyn`, standalone Rust/RTL builds | Verified v0.1.0 manifest (`CodegenManifestIR`) + explicit `spdx_license` allowlist | Fail-closed `verify_manifest_v0`, `0 LSB` convergent rounding (`K == 0/1/>=2`) & explicit saturation (`SYMMETRIC_SATURATE` vs `TWOS_COMPLEMENT_SATURATE`), `rustc --edition=2024 -D warnings`, `py_compile` + `verify_taps_hash()`, IEEE 1800-2017 audit |

## 2. Canonical Cryptographic Hashing Rules (`B1`)

To guarantee zero drift between Julia (`SHA.jl`) and Python (`hashlib.sha256`):

1. **`payloadSha256` (`CANONICAL_JSON_UTF8_SORTED_KEYS_COMPACT`):**
   * Recursively sort all JSON object keys lexicographically by UTF-8 codepoint order.
   * Serialize with compact separators `","` and `":"` (no spaces, no trailing newline) and `ensure_ascii=True` ASCII-escaped strings (matching Python `json.dumps(..., sort_keys=True, separators=(",", ":"), ensure_ascii=True)`).
   * Hash the resulting UTF-8 byte stream with SHA-256 and emit 64 lowercase hex characters.
2. **`tapsBinarySha256`:**
   * Iterate `banks` in array order; for each bank iterate `tapsInt` in array order.
   * Encode every tap as a signed two's-complement 64-bit little-endian integer (`htol(Int64(v))` in Julia; `struct.pack("<q", v)` in Python).
   * Concatenate all bytes and compute lowercase 64-hex SHA-256.

## 3. Consistent Error Semantics & Parse-Don't-Validate

* Validate untrusted inputs strictly at API and CLI edges (`FrequencyResponse`, `validate_spec`, `PhaseEvidenceItem`, `ArbitraryPhaseCurve`, `ManifestV0Exporter`).
* Reject invalid configurations loudly via typed exceptions (`ArgumentError`, `ValidationArtifactMismatchError`, `ProductionExportBlockedError`, `DomainError`) rather than silently clamping broken specifications.
* Evolve schemas additively under the One-Version Rule.
