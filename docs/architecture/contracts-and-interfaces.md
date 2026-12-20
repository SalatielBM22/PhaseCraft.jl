<!-- SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22 -->
<!-- SPDX-License-Identifier: Apache-2.0 -->

# Contracts and Interface Design Specification

Every boundary between modules, and between this compiler and the code that consumes its output (audio DSP, SDR firmware, Rust `no_std` modules, FPGA designs), is a written contract with a test or validator behind it. Each entry below lists who produces the data, who consumes it, what the contract is, and how it is checked.

## 1. Boundaries

### B1 — Coefficient and schedule manifest

* **From → to:** `src/export/ManifestV0Exporter.jl` → the code generators (B6) and any external firmware, HDL generator or simulator that reads coefficients.
* **Contract:** [`spec/dsp-coeff-manifest.schema.json`](../../spec/dsp-coeff-manifest.schema.json) (`v0.1.0`): pre-quantized integer taps, fixed-point formats, accumulator bounds and the VLSI schedule.
* **Checked by:** `test/test_manifest_v0_contract.jl` and `scripts/verify_manifest_python.py` (JSON Schema 2020-12 plus byte-exact `payloadSha256` and `tapsBinarySha256`, Section 2).

### B2 — Declarative recipe

* **From → to:** a TOML / JSON file (`examples/recipes/*.toml`) → `bin/phasecraft.jl` and `src/cli/RecipeRunner.jl` (with `MultirateRecipeHandlers.jl`, `AdvancedRecipeHandlers.jl`, and `ExtendedRecipeHandlers.jl`).
* **Contract:** [`spec/compiler-recipe.schema.json`](../../spec/compiler-recipe.schema.json) (`v0.2.0`, extended only additively). It covers all 13 deterministic workflows (`EQ_MOO`, `SPARSE_FPGA_MOO`, `PARAMETRIC_WORKBENCH`, `MULTIRATE_CIC_COMP`, `MULTIRATE_HALF_BAND`, `FARROW_ASRC`, `MULTIRATE_NARROWBAND`, `LOW_DELAY_SOCP`, `FWL_CSD`, `DIFF_FIR_MULTIPOINT`, `DIFF_IIR_BIQUADS`, `MULTI_WAY_CROSSOVER`, `WARPED_FIR`) — every workflow has at least one official recipe under `examples/recipes/` — typed solver blocks (`[multirate]`, `[advanced_fir]` including `mode = "auto"|"ifir"|"frm"`, `[direct_ddsp]`, `[multiway_crossover]`, `[warped_fir]`), `ir_gate_*` WAV gating keys, `fixed_point_state_audit`, `optimizer.spectral_backend`, standalone `parametric_phase` bands, and opt-in `OperatorC` / OSM excess-phase options.
* **Checked by:** `validate_recipe` / `bin/phasecraft.jl --validate-recipe` (JSON Schema 2020-12 with `additionalProperties: false`) before anything runs; `--list-workflows` prints the 13-workflow catalog; `--doctor [--json]` verifies the offline runtime environment and zero-FFTW policy; `--latex --latex-style <ieee_en|abnt_ptbr>` emits read-only LaTeX/PGFPlots bundles; `test/test_cli_workflows.jl` asserts 13/13 workflow coverage across `examples/recipes/*.toml`. CI validates all 16 recipes and runs all 13 fast deterministic recipes. Handlers stop with an error when a quantized metric misses its bound (`min_stopband_atten_db`, `max_imaging_db`, `max_erb_err_db`, `max_sum_ripple_db`).

### B3 — Audio and codegen export

* **From → to:** `src/verify/PlantValidation.jl` or a verified v0.1.0 manifest → `src/export/ExportGate.jl` (with `RePhaseWriters.jl`: 11 formats, mono or stereo) and the codegen bundle.
* **Contract:** two entry points. From a validation report, the export is bound to the taps through `coefficients_fingerprint_sha256`. From a manifest, `export_rephase_bundle(manifest, ...)` / `export_codegen_bundle(manifest, ...)` export bank `bank_index`.
* **Checked by:** `assert_export_allowed`. With a report it rejects tampered taps (`ValidationArtifactMismatchError`, which `force` cannot override) and failed specs (`ProductionExportBlockedError`). With a manifest it runs `verify_manifest_v0` (schema, both SHA-256 hashes, accumulator bounds) before any byte is written.

### B4 — Solvers and phase engine

* **From → to:** `src/solvers/*` → `src/phase/*` and `src/optimize/*`.
* **Contract:** `SynthesisResult`, `ParametricPhaseBand` (`ParametricPhaseEQ`: pure-phase all-pass $|H(\omega)| \equiv 1$ via `eval_phase_bank_response` and `phase_bands_to_evidence_item`), `MultiWayCrossoverResult` (`MultiWayCrossover`: 2/3/4-way coordinated synthesis + quantized `AcousticSumAudit`), `WFIRDesignResult` / `WFIRCertification` (`WarpedFIR`: Bark bilinear warping or custom $\lambda$, with dual quantization of `weights` and `lambda` and ERB-weighted certification), `PulseShapingResult` / `PFBChannelizerResult` (`PulseShapingAndPFB`), `GatedImpulseRecord` (`ImpulseMeasurementIO`: `.wav` quasi-anechoic gating + Keele 1974 splice), `OpenSoundMeterBridge` (`osm_measurement_to_phase_evidence`, consuming linear OSM $|\gamma|$ squared on import to canonical MSC $\gamma^2$), `MinimumPhaseFactorResult`, `UnifiedPhaseTarget`, `SchurCohnCertification`.
* **Checked by:** independent implementations compared against each other: Simpson 1/3 and the zero-FFT periodic-trapezoid `BigFloat(256)` cepstral oracle (`kolmogorov_trapezoidal_minphase_oracle`) against FFT / DHCT; PD Cholesky + Orchard–Willson against Mian–Nainer. Every minimum-phase claim goes through `certify_minphase_auto` (exact `BigFloat(256)` Schur–Cohn up to 1024 taps, argument principle above).

### B5 — Hot evaluation kernel

* **From → to:** `src/optimize/HotMetrics.jl` → `MOORunner.jl`, `SparseFPGAMOO.jl`, `MetrologyExport.jl`.
* **Contract:** `EvalWorkerBuffer` + `compute_metrics_hot!`, writing six metrics into a preallocated buffer.
* **Checked by:** a static `AllocCheck.@check_allocs` proof (`verify_compute_metrics_hot!`) and a runtime `@allocated == 0` test.

### B6 — Drop-in codegen

* **From → to:** `src/export/Codegen{Common,Rust,RustDoubleSingle,SystemVerilog,Amaranth}.jl` (called through `ExportGate`) → standalone Rust crates (fixed-point `Q` and `f32+f32` Double-Single `RUST_FIR_DS32`) and SystemVerilog / Amaranth designs.
* **Contract:** a verified v0.1.0 manifest (`CodegenManifestIR`) and an `spdx_license` from an explicit allowlist; `export_rust_fir_double_single_taps` also emits `#![no_std]` `#![forbid(unsafe_code)]` Double-Single (`f32+f32`, ~48-bit significand) crates directly from deep-stopband `Float64` taps.
* **Checked by:** `verify_manifest_v0` before generation; `0 LSB` convergent rounding (`K == 0 / 1 / >= 2`) and explicit saturation (`SYMMETRIC_SATURATE` or `TWOS_COMPLEMENT_SATURATE`) shared by fixed-point targets; `BigFloat(256)` oracle parity (`< -240 dB` RMS error on BMOA stress stimulus) for `CodegenRustDoubleSingle`; `rustc --edition=2024 -D warnings`; `py_compile` + `verify_taps_hash()` for Amaranth; IEEE 1800-2017 audit, `verilator --lint-only -Wall`, and Yosys `XC7` post-synthesis resource audits in CI.

### B7 — Contract-driven sizing and batched spectra

* **From → to:** `src/core/AutoPlanner.jl`, `src/core/BatchedSpectral.jl` → `ParametricWorkbench`, `RecipeRunner` (`auto_taps`, `auto_fft`, `target_sample_rates_hz`) and `MOORunner` (`spectral_backend`).
* **Contract:** `AutoPlanConfig` → `AutoPlanResult` (`recommended_n_taps`, `recommended_n_fft`, minimum-phase escalation); `BatchedSpectralPlan` + `eval_batch_freq_and_gd!`.
* **Checked by:** `test/test_autoplan_batched_and_polish.jl`: plans at 48–384 kHz and at SDR rates, the contract preserved across rates, batched spectra equal to `SpectralWorkspace` with 0 allocations, and a `:batched` MOO run reproducing the `:threads` front and winner for the same seed.

### B8 — Direct DDSP proposal → deterministic certification

* **From → to:** `src/diff/DiffFIRMultiPoint.jl`, `src/diff/DiffIIRBiquads.jl` (gradients from `AdjointFFTL.jl` / `ForwardDiff`) → `RecipeRunner` (`DIFF_FIR_MULTIPOINT`, `DIFF_IIR_BIQUADS`), `ManifestV0Exporter`, `ExportGate` and Rust consumers.
* **Contract:** `DiffFIRResult` (`accepted`, plus warm-start and proposal `DiffFIRCertification` measured on quantized taps); `SOSFitResult` + `SOSCertification`; `eval_svf_time_domain` (`Float32`/`Float64`/`BigFloat` Cytomic/Simper TPT SVF time-domain evaluator avoiding low-frequency `Float32` DF-I conditioning loss); optional `IIRFixedPointAuditResult` (`src/verify/IIRFixedPointAudit.jl`: `Int128` DF-I 3-class limit-cycle & 2nd-order error-feedback audit).
* **Checked by:** a proposal replaces the deterministic warm start only if its quantized taps keep every hard limit (or strictly reduce the violation) and lower the exact multi-point ERB error. `diff_fir_to_manifest_v0` re-audits any other `coeff_format`. SOS cascades are re-certified against a `BigFloat(256)` DF-I oracle and after `Q2.30` quantization; `eval_svf_time_domain` is benchmarked in `Float32`/`Float64` against `BigFloat(256)` near $|z| = 1$ (`test/test_adversarial_edge_cases.jl`). `test/test_direct_ddsp_fir_and_iir.jl` covers complex-step VJP checks (< 1e-11) and `rustc` 2024 builds.

### B9 — Canonical realization analysis and LaTeX/PGFPlots presentation

* **From → to:** verified `v0.1.0` manifests, `SOSFitResult`/`SOSCertification` or `run_recipe` outputs → `src/analysis/RealizationAnalysis.jl` (`RealizationDataset`, `MinimumExcessPhaseDecomposition`) → `src/export/LatexExport.jl` (+ `LatexPgfplots.jl`) → `.tex` + `.dat` technical bundles (`:ieee_en` / `:abnt_ptbr`), CLI and future UI.
* **Contract:** strictly read-only presentation boundary: `export_latex_bundle` runs `verify_manifest_v0` first and never alters or re-quantizes taps; `analyze_realization` guards companion-matrix roots at `length(taps) <= max_root_order` (`128`), enforces `< 1e-12 dB` 4× True Peak parity with `HotMetrics`, and preserves narrow notches via `decimate_log_minmax`.
* **Checked by:** `test/test_analysis_latex_and_doctor.jl` and `test/test_sdr_pfb_and_iir_limit_cycles.jl` covering all 13 deterministic workflows (including multi-way overlay `.dat`, WFIR transfer equation, unified `MULTIRATE_NARROWBAND` IFIR/FRM equations, and IIR fixed-point error-feedback datasheet rows) in both `:ieee_en` and `:abnt_ptbr`, checking balanced braces, zero `NaN`/`Inf`, ABNT decimal comma / `Fonte:` rules, tamper fail-closed rejection, and `Doctor` / `compile-filter.yml` parity.

## 2. Canonical Cryptographic Hashing Rules (`B1`)

Julia (`SHA.jl`) and Python (`hashlib.sha256`) must produce the same hashes, byte for byte:

1. **`payloadSha256` (`CANONICAL_JSON_UTF8_SORTED_KEYS_COMPACT`):**
   * Recursively sort all JSON object keys lexicographically by UTF-8 codepoint order.
   * Serialize with compact separators `","` and `":"` (no spaces, no trailing newline) and `ensure_ascii=True` ASCII-escaped strings (matching Python `json.dumps(..., sort_keys=True, separators=(",", ":"), ensure_ascii=True)`).
   * Hash the resulting UTF-8 byte stream with SHA-256 and emit 64 lowercase hex characters.
2. **`tapsBinarySha256`:**
   * Iterate `banks` in array order; for each bank iterate `tapsInt` in array order.
   * Encode every tap as a signed two's-complement 64-bit little-endian integer (`htol(Int64(v))` in Julia; `struct.pack("<q", v)` in Python).
   * Concatenate all bytes and compute lowercase 64-hex SHA-256.

## 3. Declarative CLI vs. Julia Programmatic API

`PhaseCraft.jl` separates reproducible, schema-checked batch compilation (**CLI workflows**) from lower-level building blocks exposed directly in the **Julia API** for custom pipelines, research scripts, and downstream packages.

### Table 1 — Declarative CLI Workflows (13/13 Schema-Validated, 100% Deterministic)

All 13 workflows run via `bin/phasecraft.jl --recipe <file.toml> --out <dir>` under [`spec/compiler-recipe.schema.json`](../../spec/compiler-recipe.schema.json) (`v0.2.0`), with 16 ready-to-run official recipes catalogued in [`examples/recipes/README.md`](../../examples/recipes/README.md):

| Domain | Declarative CLI Workflows | Official Recipes |
| :--- | :--- | :--- |
| **Electroacoustics & Phase** | `EQ_MOO`, `PARAMETRIC_WORKBENCH`, `DIFF_FIR_MULTIPOINT`, `MULTI_WAY_CROSSOVER`, `WARPED_FIR` | `demo_harman_eq`, `loudspeaker_lr24_linkwitz`, `pure_phase_and_magnitude_eq`, `multipoint_room_ddsp`, `three_way_lr24_crossover`, `bark_wfir_room_eq` |
| **Multirate, ASRC & Narrow-Transition** | `MULTIRATE_CIC_COMP`, `MULTIRATE_HALF_BAND`, `FARROW_ASRC`, `MULTIRATE_NARROWBAND` (`mode = "auto" \| "ifir" \| "frm"`), `LOW_DELAY_SOCP` | `cic_compensation_ddc`, `half_band_decimator`, `farrow_asrc_140db`, `ifir_narrowband_lowpass`, `frm_narrowband_lowpass`, `low_delay_socp_lowpass` |
| **Fixed-Point IIR, Sparse & FPGA** | `DIFF_IIR_BIQUADS` (optional `[direct_ddsp.fixed_point_state_audit]`), `SPARSE_FPGA_MOO`, `FWL_CSD` | `cytomic_svf_peq_iir`, `kz_sparse_fpga`, `kz_hires_sparse_fpga`, `csd_multiplierless_lowpass` |

### Table 2 — Advanced Julia API Primitives Without a Dedicated Standalone CLI Workflow

The primitives below are first-class exported Julia APIs with full test coverage, intentionally kept as composable programmatic building blocks (or optional hooks inside existing workflows) rather than separate top-level CLI workflow enums:

| Module | Exported Symbol(s) | Purpose | CLI Hook (if any) | Test Coverage |
| :--- | :--- | :--- | :--- | :--- |
| `ComplexSOCP` | `design_complex_fir_socp` | Asymmetric complex-coefficient I/Q FIR minimax SOCP (Karam & McClellan, 1995) | Julia API only | `test_socp_csd_ifir_frm.jl`, `test_adversarial_edge_cases.jl` |
| `FarrowAndSplines` | `bspline_prefilter`, `bspline_eval`, `omoms3_prefilter`, `omoms3_eval` | Causal/anti-causal IIR-prefiltered B-spline (degree 3/5) and O-MOMS3 block interpolation (Unser, 1999; Blu et al., 2001) | Julia API only (streaming ASRC CLI uses `FARROW_ASRC`) | `test_multirate_cic_and_farrow.jl` |
| `FractionalDelayIIR` | `ThiranAllpassResult`, `WlsAllpassResult`, `design_thiran_allpass`, `design_wls_allpass_fd`, `apply_allpass_fd`, `eval_allpass_fd_response`, `cascade_allpass_fd` | Maximally flat Thiran (1971) and wideband WLS all-pass fractional-delay IIR filters (`\|H\| ≡ 1`) via Householder QR with `BigFloat(256)` Schur–Cohn stability certification and cascade driver-alignment helper | Julia API only | `test_fractional_delay_and_interp.jl` |
| `LagrangeAndSincInterp` | `LagrangeFDResult`, `LagrangeFarrowResult`, `RationalPolyphaseSpec`, `RationalPolyphaseResult`, `design_lagrange_fd`, `design_lagrange_farrow`, `design_rational_polyphase_sinc`, `resample_rational_polyphase` | Closed-form Lagrange fractional-delay FIR and analytical Farrow banks (`P ∈ 1:5`, `BigFloat(256)`) plus reduced `L/M` (`160/147`, `147/160`, etc.) polyphase windowed-sinc SRC (`:kaiser`/`:albrecht`, exact per-phase DC gain `1.0`, `ContinuousBounds`/`BigFloat(256)` certification, integer-phase streaming) | Julia API only | `test_fractional_delay_and_interp.jl` |
| `OMOMSAndBsplinesExt` | `omoms5_poles`, `omoms5_prefilter`, `omoms5_eval`, `omoms5_kernel` | Exact quintic O-MOMS5 (Blu, Thévenaz & Unser, 2001) with `BigFloat(256)` poles, exact periodic mirror-boundary causal/anti-causal IIR prefilter, and degree-5 polynomial reproduction | Julia API only | `test_fractional_delay_and_interp.jl` |
| `PhaseEngine` (`ArbitraryPhase`) | `ArbitraryPhaseCurve`, `ArbitraryPhaseBlend` | Prescribed arbitrary phase/group-delay curves and weighted multi-policy phase blending | `ArbitraryPhaseCurve` accepted via `WorkbenchSpec`; blending is Julia API only | `test_phase_plant_export.jl`, `test_adversarial_edge_cases.jl` |
| `TfsAndApodizing` | `TfsSpec`, `design_tfs_fir`, `build_tfs_phase_blend`, `ApodizingSpec`, `design_apodizing_minphase_fir`, `compute_oscillatory_preringing_db` | Time-Frequency Selective (linear-to-minimum split) FIR and strictly positive-definite minimum-phase anti-pre-ringing apodizing FIR (Craven, 2004; Olivier & Barnard, 2022) | Julia API + `ContinuousBounds` + `BigFloat(256)` Schur–Cohn certification | `test_tfs_apodizing_and_ds.jl` |
| `CodegenRustDoubleSingle` | `split_f64_to_ds_f32`, `export_rust_fir_double_single`, `export_rust_fir_double_single_taps` | `#![no_std]` `#![forbid(unsafe_code)]` Rust Edition 2024 Double-Single (`f32+f32`, ~48-bit) FIR/Farrow codegen using Dekker (1971) Veltkamp `TwoProduct` and Joldes et al. (2017) `AccurateDWPlusDW` | Also selectable via `fpga_export.codegen_targets = ["RUST_FIR_DS32"]` in CLI recipes | `test_tfs_apodizing_and_ds.jl` |
| `MultistageCascade` | `MultistageUpsamplerSpec`, `design_multistage_upsampler`, `eval_cascade_bigfloat_response`, `cascade_to_manifest_v0`, `export_rust_multistage_cascade_ds` | Power-of-two (`×2..×32`) multistage upsampling cascade (base-rate Stage 0 + exact structural-zero half-band `×2` stages), `BigFloat(256)` composite all-image verification (`> 210 dB`), multi-bank `v0.1.0` manifest, and chained `#![no_std]` Rust Double-Single (`f32+f32`) emitter | Julia API + multi-bank manifest (`FIR_POLYPHASE`) + Rust `f32+f32` emitter | `test_multistage_and_noise_shaper.jl` |
| `PsychoacousticNoiseShaper` | `NoiseShaperSpec`, `psychoacoustic_weight_curve`, `design_pcm_noise_shaper`, `requantize_pcm_shaped`, `export_rust_pcm_noise_shaper` | Convex SOCP (`JuMP + Clarabel`) monic FIR error-feedback PCM noise-shaper synthesis with `ContinuousBounds` peak NTF ceiling, `BigFloat(256)` Schur–Cohn minimum-phase certification, 2-LSB TPDF dither simulator, and `0 LSB` bit-exact `#![no_std]` Rust emitter (PCM only; 1-bit SDM/DSD out of scope) | Julia API + `#![no_std]` Rust PCM emitter | `test_multistage_and_noise_shaper.jl` |
| `AcousticImporters` (`ImpulseMeasurementIO`) | `splice_nearfield_farfield` | Keele (1974) near-field woofer/port + quasi-anechoic far-field log-frequency splicing with fail-closed $f_{\text{splice}} \ge f_{\min,\text{valid}}$ | Julia API only (`.wav` quasi-anechoic gating is available in CLI via `ir_gate_*`) | `test_wav_multiway_wfir.jl` |
| `RealizationAnalysis` | `decompose_minimum_excess_phase` | Explicit $H_{\text{obs}}(\omega) = H_{\min}(\omega) \cdot H_{\text{ex}}(\omega)$ factorization over `NUM_VALID` bins with zero $2\pi$ leakage | Julia API only (read-only analysis boundary) | `test_analysis_latex_and_doctor.jl` |
| `AutoPlanner` | `compile_multirate_set` | Batch compilation of a single `WorkbenchSpec` or `FIRDesignSpec` contract across multiple sample rates $f_s$ | Also invoked in `PARAMETRIC_WORKBENCH` when `target_sample_rates_hz` is set | `test_autoplan_batched_and_polish.jl`, `test_parametric_workbench.jl` |
| `PulseShapingAndPFB` | `design_rrc_filter`, `design_nyquist_m_filter`, `design_pfb_channelizer`, `run_pfb_analysis`, `pfb_to_manifest_v0` | Root-Raised Cosine (RRC), exact zero-ISI Nyquist $M$-th band FIR synthesis ($h[D + kM] = 0$ preserved post-quantization), and $M$-channel DFT-polyphase filter bank (PFB) channelizers with `FIR_POLYPHASE` manifest export | Julia API + standalone scripts in [`examples/sdr/`](../../examples/sdr/) (demoted from CLI workflow enums) | `test_sdr_pfb_and_iir_limit_cycles.jl` |

## 4. Error Handling

* Inputs are validated where they enter: API constructors and the CLI (`FrequencyResponse`, `validate_spec`, `PhaseEvidenceItem`, `ArbitraryPhaseCurve`, `ManifestV0Exporter`, `validate_recipe`).
* Invalid configurations raise typed exceptions (`ArgumentError`, `ValidationArtifactMismatchError`, `ProductionExportBlockedError`, `DomainError`); broken specifications are never silently clamped.
* Schemas change only by adding optional fields, so existing manifests and recipes stay valid.
