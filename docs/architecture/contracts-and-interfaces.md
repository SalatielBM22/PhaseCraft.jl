<!-- SPDX-License-Identifier: Apache-2.0 -->

# Contracts and Interface Design Specification

`ScientificFIRCompiler` enforces **Contract-First Engineering** across its internal Julia module boundaries and external cross-language consumers (`OpenStrata` and `TesseraSyn`).

## 1. Authoritative Boundary Registry

| Boundary | Provider | Consumer(s) | Authoritative Artifact | Verification Mechanism |
| :--- | :--- | :--- | :--- | :--- |
| **B1 — Pre-Quantized DSP Coefficient & VLSI Schedule Manifest** | `src/export/ManifestV0Exporter.jl` (Julia) | `OpenStrata` (`rtl/core/`, `sim/cocotb/`), `TesseraSyn` (`rtl/core/accel/`, `sim/cocotb/`) | [`spec/dsp-coeff-manifest.schema.json`](../../spec/dsp-coeff-manifest.schema.json) (`v0.1.0`) | `test/test_manifest_v0_contract.jl` + `scripts/verify_manifest_python.py` (JSON Schema 2020-12 + byte-exact `payloadSha256` & `tapsBinarySha256`) |
| **B2 — Declarative Compiler Recipe** | User / CI TOML or JSON file (`examples/recipes/*.toml`) | `src/cli/RecipeRunner.jl` & `bin/fir_compiler.jl` | [`spec/compiler-recipe.schema.json`](../../spec/compiler-recipe.schema.json) (`v0.2.0`) | Boundary validation on load (`validate_spec`, schema assertions) |
| **B3 — Fail-Closed Production Audio Export** | `src/verify/PlantValidation.jl` | `src/export/ExportGate.jl` (rePhase WAV/TXT/BIN/C) | `PlantValidationReport` bound via `coefficients_fingerprint_sha256` | `assert_export_allowed` rejects tampered taps (`ValidationArtifactMismatchError`, never bypassable) and failed specs (`ProductionExportBlockedError`) |
| **B4 — Solver ↔ Phase Orthogonality** | `src/solvers/*` | `src/phase/*`, `src/optimize/*` | `SynthesisResult`, `MinimumPhaseFactorResult`, `UnifiedPhaseTarget` | Structural independence tests (Simpson 1/3 vs. FFT/DHCT; PD Cholesky+OW vs. Mian–Nainer; Schur–Cohn 256-bit) |
| **B5 — Hot Evaluation Kernel Contract** | `src/optimize/HotMetrics.jl` | `MOORunner.jl`, `SparseFPGAMOO.jl`, `MetrologyExport.jl` | `EvalWorkerBuffer` + `compute_metrics_hot!` | `AllocCheck.@check_allocs ignore_throw=false` + `@code_warntype` zero `Any` |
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
