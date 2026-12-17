<!-- SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22 -->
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

  `projectScope` keeps its frozen `v0.1.0` schema enum values (see `dsp-coeff-manifest.schema.json`) so existing manifests stay valid; all official recipes use `SHARED`.
* [`compiler-recipe.schema.json`](compiler-recipe.schema.json) — **Declarative recipe schema (`v0.2.0`, JSON Schema 2020-12)** for the TOML / JSON recipes run by `bin/phasecraft.jl` (all sixteen workflows; see `--list-workflows`). Additive fields on `v0.2.0` cover standalone pure-phase parametric EQ (`parametric_phase`: `phase_bell`, `phase_shelf`, `group_delay_bell`, $|H(\omega)| \equiv 1$, decoupled from `parametric_eq`), `OperatorC` coherence and group-delay controls (`coherence_model`, `coherence_n_averages`, `max_phase_std_deg`, `max_induced_gd_ms`), OpenSoundMeter excess-phase bridge options (`excess_phase_*`), `.wav` quasi-anechoic gating keys (`ir_channel`, `ir_gate_left_ms`, `ir_gate_right_ms`), `[direct_ddsp.fixed_point_state_audit]`, and typed blocks `[multiway_crossover]`, `[warped_fir]`, `[pulse_shaping]`, and `[pfb_channelizer]`.

## Reference Manifest & Cross-Language Check

A pre-generated, verified `v0.1.0` manifest emitted directly from [`examples/recipes/cic_compensation_ddc.toml`](../examples/recipes/cic_compensation_ddc.toml) lives at [`examples/manifests/cic_compensation_ddc.manifest.json`](../examples/manifests/cic_compensation_ddc.manifest.json) so consumers can inspect the exact wire format without running Julia first. Verify it independently in Python:

```bash
python3 scripts/verify_manifest_python.py examples/manifests/cic_compensation_ddc.manifest.json spec/dsp-coeff-manifest.schema.json
```

## Frozen `v0.1.0` Workflow Mapping Conventions

`dsp-coeff-manifest.schema.json` (`v0.1.0`) stays frozen so downstream firmware, HDL, Rust and Python readers never break on new compiler workflows. Recent workflows map into the frozen `v0.1.0` enums while writing workflow-specific details to a companion `<name>_report.json`:

| Workflow | Frozen `v0.1.0` Manifest Mapping | Companion `<name>_report.json` |
| :--- | :--- | :--- |
| `DIFF_FIR_MULTIPOINT` | `oracleProvenance.synthesisMethod = "IRLS_PCLS"` | Multi-position observations, warm-start vs. proposal certifications, augmented-Lagrangian diagnostics and multipliers |
| `FWL_CSD` | `synthesisMethod = "FWL_MILP"`, `quantizationMethod = "CSD_MCM_EXACT"` | `max_spt`, `total_spt_terms`, `adders_estimate`, `gain_db_vs_direct`, `csd_digits_lsb_first` |
| `MULTIRATE_IFIR`, `MULTIRATE_FRM` | Equivalent single-stage taps in `topology = "FIR_SYMMETRIC_FOLDED"`, `synthesisMethod = "FILIP_REMEZ"` | Individual cascaded stage taps (`model_taps`/`mask_taps` or `prototype_taps`/`mask_a_taps`/`mask_c_taps`) and `multiplier_savings_ratio` |
| `MULTI_WAY_CROSSOVER` | One named bank per driver way (`banks[1..W]`), `synthesisMethod = "HOUSEHOLDER_QR_WLS"` | Per-way polarity/delay/True Peak + quantized `acoustic_sum` ripple, RMS error and group-delay spread |
| `PULSE_SHAPING_RRC` | Symmetric pulse-shaping bank in `topology = "FIR_SYMMETRIC_FOLDED"`, `synthesisMethod = "HOUSEHOLDER_QR_WLS"` | Pre/post-quantization `peak_isi_db`, `rms_isi_db`, `eye_opening_ratio`, `aclr_db` and stopband attenuation |
| `PFB_CHANNELIZER` | Native `topology = "FIR_POLYPHASE"` with $M$ named polyphase branch banks (`pfb_ch_0..pfb_ch_{M-1}`), `synthesisMethod = "FILIP_REMEZ"` | `channel_ripple_db`, `adjacent_channel_rejection_db`, end-to-end tone `alias_isolation_db` and `analysis_sum_ripple_db` |

## Changing a Schema

1. Describe the effect on every producer and consumer: the Julia exporters, the codegen targets, `scripts/verify_manifest_python.py` and external readers of the manifest.
2. Change the schema first. Within a version, only add optional fields.
3. Re-run the cross-language parity tests (`test/test_manifest_v0_contract.jl` + `scripts/verify_manifest_python.py`).
4. A change that existing manifests or recipes would fail is a new schema version with a new `$id`.
