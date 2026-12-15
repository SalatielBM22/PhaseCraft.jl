<!-- SPDX-License-Identifier: Apache-2.0 -->

# `spec/` — Authoritative Boundary Contracts

* **License:** `Apache-2.0` (`SPDX-License-Identifier: Apache-2.0`; see `LICENSING.md` / `REUSE.toml`).

All machine-checkable boundary contracts live exclusively under `spec/`. Never duplicate manifest structures or recipe schemas manually across Julia, Python, Amaranth HDL, or Rust consumers.

## Authoritative Artifacts

* [`dsp-coeff-manifest.schema.json`](dsp-coeff-manifest.schema.json) — **Shared Pre-Quantized DSP Coefficient & VLSI Schedule Manifest (`v0.1.0`, JSON Schema 2020-12)**. Byte-for-byte identical across `ScientificFIRCompiler` (provider), `SalatielBM22/OpenStrata` (`ADR-0007` consumer), and `SalatielBM22/TesseraSyn` (`ADR-0011` consumer). Enforces:
  * `>128-bit` oracle provenance (`oraclePrecisionBits >= 129`, e.g., `256`-bit Julia `BigFloat`);
  * Realized quantized tap verification (`realizedDenseGridFactor >= 8`);
  * Exact $Q_{m.n}$ fixed-point format, $L_1$-norm accumulator bounds (`minAccBitsL1Bound`), and Hogenauer CIC exact width (`cicExactWidthBits`);
  * Parhi VLSI folding schedule validity (`minFoldedEdgeDelay >= 0`) and vendor resource budgets (`XC7A50T`, `LFE5U_25F`, `LFE5U_45F`, `GW5A_25`, `CYCLONE_V`);
  * Dual cryptographic integrity (`payloadSha256` over canonical UTF-8 compact sorted-key JSON; `tapsBinarySha256` over concatenated little-endian signed `int64` bytes across `banks[*].tapsInt`).
* [`compiler-recipe.schema.json`](compiler-recipe.schema.json) — **Declarative Compiler Recipe Schema (`v0.2.0`, JSON Schema 2020-12)** governing TOML/JSON recipes executed by `bin/fir_compiler.jl` (perceptual EQ MOO, sparse FPGA MOO, multirate CIC/Half-Band, and Modified/Transposed Farrow ASRC).

## Contract Change Protocol

1. Propose consumer/provider impact across `ScientificFIRCompiler`, `OpenStrata`, and `TesseraSyn`.
2. Update the authoritative schema under `spec/` first (additive evolution only under the One-Version Rule).
3. Re-run cross-language parity tests (`test/test_manifest_v0_contract.jl` + `scripts/verify_manifest_python.py`).
4. Synchronize `spec/dsp-coeff-manifest.schema.json` across `OpenStrata` and `TesseraSyn` before merging any breaking change.
