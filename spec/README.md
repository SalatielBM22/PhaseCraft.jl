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

  `projectScope` keeps its frozen `v0.1.0` schema enum values (see `dsp-coeff-manifest.schema.json`) so existing manifests stay valid; recipes omit `projectScope` by default and emit `"SHARED"`.
* [`compiler-recipe.schema.json`](compiler-recipe.schema.json) — **Declarative recipe schema (`v0.2.0`, JSON Schema 2020-12)** for the TOML / JSON recipes run by `bin/phasecraft.jl`. Defines **6 canonical domain-contract workflows** (`FIR_SYNTHESIS`, `IIR_SYNTHESIS`, `MULTIRATE_FIR`, `FRACTIONAL_DELAY`, `WARPED_FIR`, `ACOUSTIC_WORKBENCH`), **4 orthogonal blocks** (`[spec]`, `[solver]` with recalibrated 3-band order budgets via `AutoPlanner.plan_solver_budget`, `[phase]` incl. Operator $\mathcal{C}$ and adaptive `pd_lift_db`, `[representation]` with `format` incl. `"DS32"`, target-agnostic `[representation.sparsity]`, `rust_layout`, and `[representation.output_quantizer]`), and `[export]` (`targets`, `fpga_arch`, `module_name`, `spdx_license`, `latex_style`) validated fail-closed against `EXPORT_CAPABILITY_MATRIX`. Existing additive fields (`parametric_phase`, `coherence_*`, `excess_phase_*`, `ir_gate_*`, `[direct_ddsp.fixed_point_state_audit]`, `[advanced_fir]`, `[multiway_crossover]`, `[warped_fir]`) remain supported.

## Reference Manifest & Cross-Language Check

A pre-generated, verified `v0.1.0` manifest emitted directly from [`examples/recipes/cic_compensation_ddc.toml`](../examples/recipes/cic_compensation_ddc.toml) lives at [`examples/manifests/cic_compensation_ddc.manifest.json`](../examples/manifests/cic_compensation_ddc.manifest.json) so consumers can inspect the exact wire format without running Julia first. Verify it independently in Python:

```bash
python3 scripts/verify_manifest_python.py examples/manifests/cic_compensation_ddc.manifest.json spec/dsp-coeff-manifest.schema.json
```

## Frozen `v0.1.0` Workflow Mapping Conventions

`dsp-coeff-manifest.schema.json` (`v0.1.0`) stays frozen so downstream firmware, HDL, Rust and Python readers remain compatible. Workflow configurations map into the frozen `v0.1.0` enums while writing workflow-specific details to a companion `<name>_report.json`:

| Recipe Configuration | Frozen `v0.1.0` Manifest Mapping | Companion `<name>_report.json` |
| :--- | :--- | :--- |
| `FIR_SYNTHESIS` (`target_mode = "multipoint"`, `adjoint_grad`) | `oracleProvenance.synthesisMethod = "IRLS_PCLS"` | Multi-position observations, warm-start vs. proposal certifications, PHR augmented-Lagrangian diagnostics and multipliers |
| `FIR_SYNTHESIS` (`milp` / `csd_local_search`, `CSD`) | `synthesisMethod = "FWL_MILP"`, `quantizationMethod = "CSD_MCM_EXACT"` | `max_spt`, `total_spt_terms`, `adders_estimate`, `gain_db_vs_direct`, `csd_digits_lsb_first` |
| `FIR_SYNTHESIS` / `ACOUSTIC_WORKBENCH` (prescribed phase via `PhasePolicyHandler`) | `synthesisMethod = "CONVEX_AUTOCORR_PD_CHOLESKY_OW"` | Actual prescribed-phase synthesis method (`synthesize_prescribed_phase_fir`, TFS / Operator C / `ArbitraryPhaseBlend`) and phase-policy metrics |
| `MULTIRATE_FIR` (`topology = "auto" \| "ifir" \| "frm"`) | Equivalent single-stage taps in `topology = "FIR_SYMMETRIC_FOLDED"`, `synthesisMethod = "FILIP_REMEZ"` | Selected `mode`/`topology` (`"ifir"` or `"frm"`), cascaded stage taps (`model_taps`/`mask_taps` or `prototype_taps`/`mask_a_taps`/`mask_c_taps`) and `multiplier_savings_ratio` |
| `MULTIRATE_FIR` (`topology = "multistage"`, `MultistageCascade` / `MultistageDecimator`) | `synthesisMethod = "VAIDYANATHAN_NGUYEN_HALF_BAND"` (even when individual stages use Kaiser-windowed design) | Per-stage tap counts, actual stage design method (`kaiser` / half-band), and `BigFloat(256)` composite image/alias rejection |
| `ACOUSTIC_WORKBENCH` (`ways = 1..4`, `ParametricWorkbench` / `MultiWayCrossover`) | One named bank per driver way (`banks[1..W]`); `synthesisMethod = "HOUSEHOLDER_QR_WLS"` for `:windowed` / `:minphase_*`, `"IRLS_PCLS"` for `:iterative_wls_irls` (damped $L_p$ IRLS, not active-set PCLS) | Actual `synthesis_method`, per-way polarity/delay/True Peak + quantized `acoustic_sum` ripple, RMS error and group-delay spread |
| `PulseShapingAndPFB` (Julia API, [`examples/sdr/`](../examples/sdr/)) | `pfb_to_manifest_v0` emits native `topology = "FIR_POLYPHASE"` with $M$ named polyphase branch banks (`pfb_ch_0..pfb_ch_{M-1}`), `synthesisMethod = "FILIP_REMEZ"` (also when falling back to Kaiser windowing) | Programmatic structs expose actual prototype method, RRC/Nyquist `peak_isi_db`, `eye_opening_ratio`, `aclr_db` and PFB `alias_isolation_db` |

## Changing a Schema

1. Describe the effect on every producer and consumer: the Julia exporters, the codegen targets, `scripts/verify_manifest_python.py` and external readers of the manifest.
2. Change the schema first. Within a version, only add optional fields.
3. Re-run the cross-language parity tests (`test/test_manifest_v0_contract.jl` + `scripts/verify_manifest_python.py`).
4. A change that existing manifests or recipes would fail is a new schema version with a new `$id`.
