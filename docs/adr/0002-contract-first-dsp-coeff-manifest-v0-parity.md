<!-- SPDX-License-Identifier: Apache-2.0 -->

# ADR-0002: Contract-First `dsp-coeff-manifest` v0 Parity Between Julia and Python/Amaranth

* **Status:** Accepted
* **Date:** 2026-12-15
* **Deciders:** SalatielBM22 (`ScientificFIRCompiler`, `OpenStrata`, `TesseraSyn`)
* **References:** `OpenStrata` ADR-0007; `TesseraSyn` ADR-0011; `spec/dsp-coeff-manifest.schema.json`; Parhi (*VLSI Digital Signal Processing Systems*, 1999); Hogenauer (*IEEE TASSP*, 1981).

## Context

Both `OpenStrata` (`ADR-0007`) and `TesseraSyn` (`ADR-0011`) use **Amaranth HDL** (`amaranth.lib.wiring`) to generate vendor-neutral parameterized DSP datapaths (Hogenauer CIC decimators, inverse-sinc compensation FIRs, Half-Band cascades, Modified/Transposed Farrow ASRC banks) while strictly forbidding implicit floating-point re-quantization inside HDL generators.

Previously, `ScientificFIRCompiler` exported bespoke SystemVerilog files (`export_fpga_sv_sparse_fir`) and custom JSON metadata without conforming to the shared `spec/dsp-coeff-manifest.schema.json` contract.

## Decision

1. **Single Authoritative Contract:** Copy `spec/dsp-coeff-manifest.schema.json` (`v0.1.0`, JSON Schema 2020-12) byte-for-byte into `ScientificFIRCompiler` as the authoritative cross-repository boundary contract.
2. **Deterministic Canonical Serialization (`src/export/ManifestV0Exporter.jl`):**
   * Emit `payload` using canonical UTF-8 JSON with lexicographically sorted keys and compact separators (`","` and `":"`, zero insignificant whitespace), matching Python `json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=False)`.
   * Compute `integrity.payloadSha256` as lowercase hex SHA-256 over the exact UTF-8 bytes of the canonicalized `payload` object.
   * Compute `integrity.tapsBinarySha256` as lowercase hex SHA-256 over the concatenated little-endian signed 64-bit integer bytes (`htol(Int64(v))` / Python `struct.pack("<q", v)`) of every `banks[*].tapsInt` in order.
   * Compute exact arbitrary-precision `l1NormInt`, `l1NormDecimal`, `dcGainInt`, `dcGainDecimal`, tight `minAccBitsL1Bound = ceil(log2(2^(W_x - 1) * l1NormInt + 1)) + 1`, conservative `minAccBitsTapBound`, Hogenauer `cicExactWidthBits` when `topology == "CIC_DECIMATOR"`, Parhi folding proof (`minFoldedEdgeDelay >= 0` across `foldedEdges`), and `targetResourceBudgets` with `syncResetRequired == true`.
3. **Mandatory Cross-Language Parity Test (`scripts/verify_manifest_python.py`):**
   * `test/test_manifest_v0_contract.jl` MUST synthesize two real production manifests — an `OpenStrata` CIC inverse-sinc compensation FIR and a `TesseraSyn` Vesma–Saramäki Modified Farrow ASRC — and execute `scripts/verify_manifest_python.py` to confirm full JSON Schema 2020-12 validity and **byte-identical** `payloadSha256` and `tapsBinarySha256` between Julia and Python.

## Consequences

* **Positive:** Eliminates silent drift between Julia mathematical synthesis and Python/Amaranth RTL generators; guarantees reproducible, cryptographically verifiable FPGA coefficient delivery across both sister repositories.
* **Negative:** Requires strict floating-point and integer formatting discipline so Julia and Python canonical JSON bytes never diverge on numeric formatting (e.g., decimal representations in `payload` are kept as exact integer/string fields per schema!).
* **Mitigation:** Notice `dsp-coeff-manifest.schema.json` already stores all exact numeric fields inside `payload` as JSON integers or exact decimal strings (`l1NormInt`, `l1NormDecimal`, `dcGainDecimal`, `tapsInt`), leaving only `iterationBoundCycles` (nullable number) as a potential float — formatted deterministically.
