<!-- SPDX-License-Identifier: Apache-2.0 -->

# `spec/` — Machine-Checked Contracts

* **License:** `Apache-2.0` (`SPDX-License-Identifier: Apache-2.0`; see `LICENSING.md` / `REUSE.toml`).

The JSON schemas here are the single definition of the data that enters and leaves the compiler. Julia, Python, Rust and HDL code read them; nothing duplicates their structure by hand.

## Schemas

* [`dsp-coeff-manifest.schema.json`](dsp-coeff-manifest.schema.json) — **Pre-quantized DSP coefficient and VLSI schedule manifest (`v0.1.0`, JSON Schema 2020-12)**: the input of every code generator and of any external firmware or HDL that consumes coefficients. It requires:
  * `>128-bit` oracle provenance (`oraclePrecisionBits >= 129`, e.g. `256`-bit Julia `BigFloat`);
  * verification of the realized quantized taps (`realizedDenseGridFactor >= 8`);
  * the exact $Q_{m.n}$ fixed-point format, $L_1$-norm accumulator bounds (`minAccBitsL1Bound`) and the exact Hogenauer CIC width (`cicExactWidthBits`);
  * a valid Parhi folding schedule (`minFoldedEdgeDelay >= 0`) and vendor resource budgets (`XC7A50T`, `LFE5U_25F`, `LFE5U_45F`, `GW5A_25`, `CYCLONE_V`);
  * two SHA-256 hashes (`payloadSha256` over canonical UTF-8 compact sorted-key JSON; `tapsBinarySha256` over the little-endian signed `int64` bytes of all `banks[*].tapsInt`).

  `projectScope` keeps its three `v0.1.0` values (`OPENSTRATA`, `TESSERASYN`, `SHARED`) so existing manifests stay valid; the official recipes use `SHARED`.
* [`compiler-recipe.schema.json`](compiler-recipe.schema.json) — **Declarative recipe schema (`v0.2.0`, JSON Schema 2020-12)** for the TOML / JSON recipes run by `bin/phasecraft.jl` (all twelve workflows; see `--list-workflows`).

## Changing a Schema

1. Describe the effect on every producer and consumer: the Julia exporters, the codegen targets, `scripts/verify_manifest_python.py` and external readers of the manifest.
2. Change the schema first. Within a version, only add optional fields.
3. Re-run the cross-language parity tests (`test/test_manifest_v0_contract.jl` + `scripts/verify_manifest_python.py`).
4. A change that existing manifests or recipes would fail is a new schema version with a new `$id`.
