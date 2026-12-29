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

* **From → to:** a TOML / JSON file (`examples/recipes/*.toml`) → `bin/phasecraft.jl` → `src/cli/RecipeNormalizer.jl` → `src/cli/RecipeRunner.jl` (dispatching `PhasePolicyHandler.jl`, `FirIirHandlers.jl`, `MultirateHandlers.jl`, `FractionalDelayHandlers.jl`, and `AcousticWarpedHandlers.jl`).
* **Contract:** [`spec/compiler-recipe.schema.json`](../../spec/compiler-recipe.schema.json) (`v0.3.0`). A recipe names one of the 6 workflows and has four blocks, in the order of the engineering work:
  * `[specification]`: what the filter must do (sample rates, bands, target response, delay, hard limits, and the CIC decimator to compensate in `[specification.cic]`). `[specification.measurement]` holds measured data and `[specification.phase]` the phase policy (`linear | minimum | maximum | natural | mixed_tfs | apodizing | low_delay`).
  * `[design]`: how the filter is found (`method` or `topology`, length, search budget).
  * `[quantization]`: number formats of the coefficients and samples, `[quantization.sparsity]` and `[quantization.output_quantizer]`.
  * **Formats held by the manifest:** v0.1.0 stores integers only, so `FLOAT32` is held as `Q1.23`, and `FLOAT64` and `DS32` as `Q1.31`. With a phase policy or `[quantization.sparsity]` the conversion comes before the filter is judged; a sparse report names the requested format (`coeff_format`), the integer one (`manifest_coeff_format`) and the samples (`sample_format`). A dense search judges `FLOAT32` and `FLOAT64` taps as such and certifies the integers again. The accumulator holds 47 fractional bits, coefficient plus sample; `check_recipe` refuses a recipe that needs more. Without `input_format`, searches and phase policies use `Q1.23` samples, or `Q1.15` above 24 fractional coefficient bits.
  * `[export]`: what is written (`targets`, RTL architecture, Rust layout, license, LaTeX style).
* **Refusals:** the schema rejects unknown keys. `normalize_recipe` then rejects any option that the chosen design does not read (`RECIPE_ROUTES` in `src/cli/RecipeKeys.jl` lists them), a method that the workflow does not have, a coefficient format that the design cannot judge, a second desired response, and a length above the limit of the method. `check` and `compile` apply the same rules.
* **Limits:** `max_passband_ripple_db` is the peak-to-peak ripple over the passband. `max_erb_rms_error_db` is the RMS error to the target over ERB-spaced frequencies. Both are measured on the quantized filter.
* **Details of the phase policies:** `natural` reproduces the causalized phase of `reference_iir_prototype` without recursion or limit cycles, and reduces to the intrinsic Hilbert minimum phase when no prototype is given. `minimum`, `maximum` and `natural` (without a prototype) take the unit-circle zeros out before the factorization and return them at radius `1 - m` ([ADR-0004](../adr/0004-unit-circle-zero-extraction-for-minimum-phase.md)), with the smallest `m` in `1e-8, 1e-6, 1e-5, 1e-4` that is still minimum phase after quantization. If none is, an adaptive strictly positive-definite lift applies, clamped to `[-220, -100]` dB and raised in `+10` dB steps up to `-80` dB; when that does not survive either, the extracted factor is kept and the report states the status of the quantized taps. `pd_lift_db` selects the lift explicitly. The report states which one was used (`pd_lift_mode`: `zero_extraction`, `auto` or `explicit`; `unit_circle_zero_margin`; `effective_pd_lift_db`). With these three policies a `notch` band strictly between 0 and `fs/2` is a zero of the prototype, and `zero_extraction` keeps it: `notch_hz` and `notch_depth_db` (measured on the quantized taps) are reported, and `solver_warnings` says when the lift limits the depth or the filter is too short for the requested `Q`. These policies accept up to 4096 taps, and `check` refuses longer ones.
* **Checked by:** `check_recipe` / `bin/phasecraft.jl check` (JSON Schema 2020-12 with `additionalProperties: false`); `workflows` prints the 6 workflows; `doctor [--json]` verifies Julia runtime (`>= 1.11`), core solver loading (`FFTL`, `Clarabel`, `HiGHS`, `JuMP`), writable temp directory, and optional external toolchains; `test/test_cli_workflows.jl` and `test/test_canonical_workflows_and_sparse_rust.jl` assert that the 18 official recipes cover the 6 workflows, the refusals above, the length limits, `0 LSB` Rust sparse layouts, and `EXPORT_CAPABILITY_MATRIX` enforcement.

### B3 — Audio and codegen export

* **From → to:** `src/verify/PlantValidation.jl` or a verified v0.1.0 manifest → `src/export/ExportGate.jl` (`ImpulseExport.jl` over `ImpulseWriters.jl`: 11 formats, mono or stereo) and the codegen bundle.
* **Contract:** two entry points. From a validation report, the export is bound to the taps through `coefficients_fingerprint_sha256`. From a manifest, `export_impulse_bundle(manifest, ...)` / `export_codegen_bundle(manifest, ...)` export bank `bank_index`. A file holds the coefficients of the manifest or, if its number format cannot, the nearest values it can hold (round half to even, no dither unless `dither=true`). `*_qualification.json` states for each file whether it is exact and, if not, a bound of its response error at every frequency ($20\log_{10}\lVert \Delta h\rVert_1$ dB). A coefficient outside $[-1, 1)$ is refused by the integer formats. Stereo text becomes `_L.txt` and `_R.txt`.
* **Checked by:** `assert_export_allowed`. With a report it rejects tampered taps (`ValidationArtifactMismatchError`, which `force` cannot override) and failed specs (`ProductionExportBlockedError`). With a manifest it runs `verify_manifest_v0` (schema, both SHA-256 hashes, L1/accumulator bounds, `outputRightShiftBits`, `intBits + fracBits`, and `foldedEdges`) before any byte is written.

### B4 — Solvers and phase engine

* **From → to:** `src/solvers/*` → `src/phase/*` and `src/optimize/*`.
* **Contract:** `SynthesisResult`, `ParametricPhaseBand` (`ParametricPhaseEQ`: pure-phase all-pass $|H(\omega)| \equiv 1$ via `eval_phase_bank_response` and `phase_bands_to_evidence_item`), `MultiWayCrossoverResult` (`MultiWayCrossover`: 2/3/4-way coordinated synthesis + quantized `AcousticSumAudit`), `WFIRDesignResult` / `WFIRCertification` (`WarpedFIR`: Bark bilinear warping or custom $\lambda$, with dual quantization of `weights` and `lambda` and ERB-weighted certification), `PulseShapingResult` / `PFBChannelizerResult` (`PulseShapingAndPFB`), `GatedImpulseRecord` (`ImpulseMeasurementIO`: `.wav` quasi-anechoic gating + near-field splice), `OpenSoundMeterBridge` (`osm_measurement_to_phase_evidence`, consuming linear OSM $|\gamma|$ squared on import to canonical MSC $\gamma^2$), `MinimumPhaseFactorResult`, `UnifiedPhaseTarget`, `SchurCohnCertification`.
* **Checked by:** independent implementations compared against each other: Simpson 1/3 and the zero-FFT periodic-trapezoid `BigFloat(256)` cepstral oracle (`kolmogorov_trapezoidal_minphase_oracle`) against FFT / DHCT; PD Cholesky + Orchard–Willson against Mian–Nainer. Every minimum-phase claim goes through `certify_minphase_auto` (exact `BigFloat(256)` Schur–Cohn up to 4096 taps, argument principle above).

### B5 — Hot evaluation kernel

* **From → to:** `src/optimize/HotMetrics.jl` → `MOORunner.jl`, `SparseFIRMOO.jl`, `MetrologyExport.jl`.
* **Contract:** `EvalWorkerBuffer` + `compute_metrics_hot!`, writing six metrics into a preallocated buffer.
* **Checked by:** a static `AllocCheck.@check_allocs` proof (`verify_compute_metrics_hot!`) and a runtime `@allocated == 0` test.

### B6 — Drop-in codegen & Global Exporter

* **From → to:** `src/export/Codegen{Common,Rust,RustSparse,RustDoubleSingle,SystemVerilog,Amaranth}.jl` + centralized `src/export/GlobalExporter.jl` (called through `ExportGate` and all 6 canonical CLI workflows) → standalone Rust crates (fixed-point `Q` with `:auto | :dense | :sparse_unrolled | :sparse_indexed` layouts and `f32+f32` Double-Single `RUST_FIR_DS32`) and SystemVerilog / Amaranth designs.
* **Contract:** a verified v0.1.0 manifest (`CodegenManifestIR`) and an `spdx_license` from an explicit allowlist; `GlobalExporter.export_global_targets` validates every requested target against `EXPORT_CAPABILITY_MATRIX` fail-closed before writing any byte (`:fir_single`, `:fir_multibank`, `:farrow_bank` → all 11 targets iterating per bank/way on multi-bank RTL; `:iir_sos`, `:allpass_iir`, `:warped_fir` → `manifest`, `wav`, `txt`, `rust_no_std`, `plots`, `latex`; `:omoms_spline` → `wav`, `txt`, `plots`, `latex`).
* **Checked by:** `verify_manifest_v0` before generation; `0 LSB` parity across `:dense`, `:sparse_unrolled`, and `:sparse_indexed` Rust layouts against the Julia `Int128` oracle (`test/test_canonical_workflows_and_sparse_rust.jl`); `0 LSB` of the sparse RTL (parallel and TDM) from `Q2.0` to `Q1.47`, with `ACC_W = DATA_W + COEFF_W + growth` never below `minAccBitsL1Bound`, and bit-identical Double-Single output with and without the zero taps (`test/test_sparse_formats.jl`); `BigFloat(256)` oracle parity (`< -240 dB` RMS error on BMOA stress stimulus) for `CodegenRustDoubleSingle`; `rustc --edition=2024 -D warnings`; `py_compile` + `verify_taps_hash()` for Amaranth; IEEE 1800-2017 audit, `verilator --lint-only -Wall`, and Yosys `XC7` post-synthesis resource audits in CI.

### B7 — Contract-driven sizing and batched spectra

* **From → to:** `src/core/AutoPlanner.jl`, `src/core/BatchedSpectral.jl` → `ParametricWorkbench`, `RecipeRunner` (`auto_taps`, `auto_fft`, `target_sample_rates_hz`) and `MOORunner` (`spectral_backend`).
* **Contract:** `AutoPlanConfig` → `AutoPlanResult` (`recommended_n_taps`, `recommended_n_fft`, minimum-phase escalation); `BatchedSpectralPlan` + `eval_batch_freq_and_gd!`.
* **Checked by:** `test/test_autoplan_batched_and_polish.jl`: plans at 48–384 kHz and at SDR rates, the contract preserved across rates, batched spectra equal to `SpectralWorkspace` with 0 allocations, and a `:batched` MOO run reproducing the `:threads` front and winner for the same seed.

### B8 — Direct DDSP proposal → deterministic certification

* **From → to:** `src/diff/DiffFIRMultiPoint.jl`, `src/diff/DiffIIRBiquads.jl` (gradients from `AdjointFFTL.jl` / `ForwardDiff`) → `RecipeRunner` (`FIR_SYNTHESIS` with `method = "adjoint_grad"` and several measured or synthetic positions, `IIR_SYNTHESIS`), `ManifestV0Exporter`, `ExportGate` and Rust consumers.
* **Contract:** `DiffFIRResult` (`accepted`, plus warm-start and proposal `DiffFIRCertification` measured on quantized taps); `SOSFitResult` + `SOSCertification`; `eval_svf_time_domain` (`Float32`/`Float64`/`BigFloat` Cytomic/Simper TPT SVF time-domain evaluator avoiding low-frequency `Float32` DF-I conditioning loss); optional `IIRFixedPointAuditResult` (`src/verify/IIRFixedPointAudit.jl`: `Int128` DF-I 3-class limit-cycle & 2nd-order error-feedback audit).
* **Checked by:** a proposal replaces the deterministic warm start only if its quantized taps keep every hard limit (or strictly reduce the violation) and lower the exact multi-point ERB error. `diff_fir_to_manifest_v0` re-audits any other `coeff_format`. SOS cascades are re-certified against a `BigFloat(256)` DF-I oracle and after `Q2.30` quantization; `eval_svf_time_domain` is benchmarked in `Float32`/`Float64` against `BigFloat(256)` near $|z| = 1$ (`test/test_adversarial_edge_cases.jl`). `test/test_direct_ddsp_fir_and_iir.jl` covers complex-step VJP checks (< 1e-11) and `rustc` 2024 builds.

### B9 — Canonical realization analysis and LaTeX/PGFPlots presentation

* **From → to:** verified `v0.1.0` manifests, `SOSFitResult`/`SOSCertification` or `compile_recipe` outputs → `src/analysis/RealizationAnalysis.jl` (`RealizationDataset`, `MinimumExcessPhaseDecomposition`) → `src/export/LatexExport.jl` (+ `LatexPgfplots.jl`) → `.tex` + `.dat` technical bundles (`:ieee_en` / `:abnt_ptbr`), CLI and future UI. `src/export/PlotsABNT.jl` builds the figure data from the same `RealizationDataset` (`src/export/RealizedDatasets.jl`), and the `ext/PhaseCraftCairoMakieExt.jl` package extension draws it.
* **Contract:** strictly read-only presentation boundary: `export_latex_bundle` runs `verify_manifest_v0` first and never alters or re-quantizes taps; `analyze_realization` computes FIR zeros up to `max_root_order` (`1025` taps) with an a-posteriori error radius for each zero (`roots_policy = :aberth_certified`), measures the sparsity of any FIR coefficient vector, enforces `< 1e-12 dB` 4× True Peak parity with `HotMetrics`, and preserves narrow notches via `decimate_log_minmax`.
* **Checked by:** `test/test_analysis_latex_and_doctor.jl` and `test/test_sdr_pfb_and_iir_limit_cycles.jl` covering all 6 workflows (including multi-way overlay `.dat`, WFIR transfer equation, `MULTIRATE_FIR` IFIR/FRM equations, and IIR fixed-point error-feedback datasheet rows) in both `:ieee_en` and `:abnt_ptbr`, checking balanced braces, zero `NaN`/`Inf`, every figure of `PlotsABNT` with consecutive numbering, ABNT decimal comma / `Fonte:` rules, tamper fail-closed rejection, and `Doctor` / `compile-filter.yml` parity.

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

### Table 1 — Canonical CLI Workflows (6/6 Schema-Validated)

All 6 workflows run via `bin/phasecraft.jl compile <file.toml> --out <dir>` under [`spec/compiler-recipe.schema.json`](../../spec/compiler-recipe.schema.json) (`v0.3.0`), with 18 official recipes catalogued in [`examples/recipes/README.md`](../../examples/recipes/README.md):

| Workflow | Main Options | Official Recipes |
| :--- | :--- | :--- |
| **`FIR_SYNTHESIS`** | `[design].method = "auto" \| "sobol_qmc" \| "sobol_refine" \| "adjoint_grad" \| "convex_socp" \| "convex_lp" \| "kyp_sdp" \| "wls_qr" \| "milp" \| "csd_local_search"`, or `[specification.phase]` (optionally with `"remez"`); `[quantization.sparsity]` with `sobol_qmc`/`sobol_refine`, in any `Qm.n` format up to 48 bits, `FLOAT32`, `FLOAT64` or `DS32`, for every target that the format allows, with samples in `input_format`: `min_zeros` is a hard limit, `threshold_db` fixes the pruning threshold, and the design is always minimum phase | `demo_harman_eq`, `sparse_fir_sv_parallel`, `sparse_fir_sv_tdm`, `sparse_fir_rust_nostd`, `low_delay_socp_lowpass`, `csd_multiplierless_lowpass`, `multipoint_room_ddsp` |
| **`IIR_SYNTHESIS`** | Cytomic TPT SVF / polar SOS + optional `fixed_point_state_audit` | `cytomic_svf_peq_iir` |
| **`MULTIRATE_FIR`** | `[design].topology = "auto" \| "cic_comp" \| "half_band" \| "ifir" \| "frm" \| "rational_sinc" \| "multistage"`, `[specification]` `direction = "upsample" \| "downsample"` and `rate_factor = 2\|4\|8\|16\|32` for `multistage`. `max_passband_ripple_db` is a fail-closed continuous passband gate for `half_band`, `ifir`, `frm` and `cic_comp` (CIC and compensator together); `rational_sinc` and `multistage` reject it (`ArgumentError`) | `cic_compensation_ddc`, `half_band_decimator`, `ifir_narrowband_lowpass`, `frm_narrowband_lowpass`, `multistage_decimator_8x_ds32_shaped` |
| **`FRACTIONAL_DELAY`** | `[design].method = "modified_farrow" \| "transposed_farrow" \| "lagrange_farrow" \| "thiran_allpass" \| "wls_allpass" \| "omoms5"` | `farrow_asrc_140db` |
| **`WARPED_FIR`** | Bark bilinear or custom $\lambda$ with dual quantization | `bark_wfir_room_eq` |
| **`ACOUSTIC_WORKBENCH`** | One way (PEQ, pure-phase EQ, crossovers, all-pass, Linkwitz transform), or 2 to 4 ways with `[specification.multiway_crossover]` | `loudspeaker_lr24_linkwitz`, `pure_phase_and_magnitude_eq`, `three_way_lr24_crossover` |

**`FilipRemez` Linear-Phase Types I–IV (`src/solvers/FilipRemez.jl`, `FilipRemezExtrema.jl`):**

| Type | Parity / Symmetry | $Q(\omega)$ | Structural Zeros | Supported Helpers & Parity Policy |
| :--- | :--- | :--- | :--- | :--- |
| **I** | Odd $N$, even sym | $1$ | None | `design_remez_{lowpass,highpass,bandpass,bandstop,multiband}` |
| **II** | Even $N$, even sym | $\cos(\omega/2)$ | $\omega = \pi$ | `lowpass`, `bandpass`; **fail-closed** on HPF/BSF unless `auto_adjust_parity=true` ($N \to N+1$) |
| **III** | Odd $N$, odd sym | $\sin\omega$ | $\omega = 0, \pi$ | Band-limited `differentiator`, `hilbert` (rejects non-zero gain at $0$ or $\pi$) |
| **IV** | Even $N$, odd sym | $\sin(\omega/2)$ | $\omega = 0$ | Full-band `differentiator`, wideband `hilbert` up to $\pi$ (rejects non-zero gain at $0$) |

The levelled error and the interpolant use the same barycentric weights on all $L + 2$ nodes, with cancellation-free half-angle cosine differences (`_cos_diff`). The first reference comes from approximate Fekete points ($L \le 300$) or reference scaling ($L > 300$); uniform nodes, with at least 2 per band, are the second attempt. Extrema come from a dense scan in angular $\omega$ with safeguarded parabolic/golden-section refinement, with deterministic 2-cycle detection and a single-point exchange fallback. Precision: `Float64`; `BigFloat(128)` for the taps alone when the exchange is level and they are not; then `BigFloat(128)` (`min_transition_rad < 2e-3`, `target_stopband_db > 140.0` or stall) and `BigFloat(256)` (`target_stopband_db > 180.0`, `target_stopband_delta < 1e-9` or `BigFloat(128)` stall) for the exchange itself, where `BigFloat(128)` starts from the best `Float64` reference. `precision_bits` is the precision of the taps.

**Method Choice and Length Limits (`AutoPlanner.plan_solver_budget`):**

With `method = "auto"`, `FIR_SYNTHESIS` uses `adjoint_grad` for several positions, `convex_socp` when `target_delay_samples` is given, `adjoint_grad` above 2049 taps, and `sobol_qmc` otherwise. The choice depends only on the recipe and is not claimed to be optimal. A method named in the recipe is kept, within the limits below.

| Method | Recommended Length | Accepted Length (warning above) | Refused (`allow_large_order = true` overrides) | Notes |
| :--- | ---: | ---: | ---: | :--- |
| `adjoint_grad` | $65536$, $O(N\log N)$ | Uncapped | None | Equalization and multi-position designs |
| `remez` | $8193$ | $16385$ (`> 8193`) | `> 16385` | Only with `[specification.phase]`; `BigFloat` on narrow transitions / `> 140 dB` |
| `wls_qr` | $2049$ | $8193$ (`> 4097`) | `> 8193` | Householder QR (zero normal equations) |
| `convex_lp` | $2049$ | $8193$ (`> 2049`) | `> 8193` | Adaptive cosine-clustered transition grid |
| `convex_socp` | $1025$ | $4097$ (`> 1025`) | `> 4097` | Adaptive grid |
| `milp` (HiGHS) | $81$ (`<= 61` fast) | $255$ (`> 81`) | `> 255` | `time_limit_s = 60.0`; fallback `convex_lp+csd_local_search` |
| `kyp_sdp` | $129$ | $257$ (`> 129`) | `> 320` (OOM guard) | `ContinuousBounds.jl` certifies $[0, \pi]$ for all other solvers |

**Global Export Capability Matrix (`EXPORT_CAPABILITY_MATRIX`, fail-closed in `GlobalExporter.jl`):**

| IR Class | `manifest` | `wav` / `txt` | `rust_no_std` | `rust_ds32` | `systemverilog` / `amaranth` / `coe` / `mem` | `plots` / `latex` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `:fir_single`, `:fir_multibank`, `:farrow_bank` | ✅ | ✅ | ✅ (`:auto/:dense/:sparse_*`) | ✅ | ✅ (per-bank/way for multibank) | ✅ |
| `:iir_sos`, `:allpass_iir`, `:warped_fir` | ✅ (`v0.1.0`) | ✅ (sampled IR) | ✅ (structural const) | ❌ fail-closed | ❌ fail-closed | ✅ |
| `:omoms_spline` | ❌ fail-closed | ✅ (sampled kernel) | ❌ fail-closed | ❌ fail-closed | ❌ fail-closed | ✅ |

### Table 2 — Advanced Julia API Primitives Without a Dedicated Standalone CLI Workflow

The primitives below are first-class exported Julia APIs with full test coverage, intentionally kept as composable programmatic building blocks (or optional hooks inside existing workflows) rather than separate top-level CLI workflow enums:

| Module | Exported Symbol(s) | Purpose | CLI Hook (if any) | Test Coverage |
| :--- | :--- | :--- | :--- | :--- |
| `ComplexSOCP` | `design_complex_fir_socp` | Asymmetric complex-coefficient I/Q FIR minimax SOCP | Julia API only | `test_socp_csd_ifir_frm.jl`, `test_adversarial_edge_cases.jl` |
| `FarrowAndSplines` | `bspline_prefilter`, `bspline_eval`, `omoms3_prefilter`, `omoms3_eval` | Causal/anti-causal IIR-prefiltered B-spline (degree 3/5) and O-MOMS3 block interpolation (Blu et al., 2001) | Julia API only (streaming ASRC CLI uses `FRACTIONAL_DELAY`) | `test_multirate_cic_and_farrow.jl` |
| `FractionalDelayIIR` | `ThiranAllpassResult`, `WlsAllpassResult`, `design_thiran_allpass`, `design_wls_allpass_fd`, `apply_allpass_fd`, `eval_allpass_fd_response`, `cascade_allpass_fd` | Maximally flat Thiran and wideband WLS all-pass fractional-delay IIR filters ($\lvert H\rvert \equiv 1$) via Householder QR with `BigFloat(256)` Schur–Cohn stability certification and cascade driver-alignment helper | `FRACTIONAL_DELAY` (`method = "thiran_allpass" \| "wls_allpass"`) | `test_fractional_delay_and_interp.jl` |
| `LagrangeAndSincInterp` | `LagrangeFDResult`, `LagrangeFarrowResult`, `RationalPolyphaseSpec`, `RationalPolyphaseResult`, `design_lagrange_fd`, `design_lagrange_farrow`, `design_rational_polyphase_sinc`, `resample_rational_polyphase` | Closed-form Lagrange fractional-delay FIR and analytical Farrow banks ($P \in 1:5$, `BigFloat(256)`) plus reduced `L/M` (`160/147`, `147/160`, etc.) polyphase windowed-sinc SRC (`:kaiser`/`:albrecht`, exact per-phase DC gain `1.0`, `ContinuousBounds`/`BigFloat(256)` certification, integer-phase streaming) | `FRACTIONAL_DELAY` (`method = "lagrange_farrow"`); `MULTIRATE_FIR` (`topology = "rational_sinc"`); `design_lagrange_fd` & `resample_rational_polyphase` are Julia API | `test_fractional_delay_and_interp.jl` |
| `QuinticOMOMS` | `omoms5_poles`, `omoms5_prefilter`, `omoms5_eval`, `omoms5_kernel` | Exact quintic O-MOMS5 (Blu, Thévenaz & Unser, 2001) with `BigFloat(256)` poles, exact periodic mirror-boundary causal/anti-causal IIR prefilter, and degree-5 polynomial reproduction | `FRACTIONAL_DELAY` (`method = "omoms5"`) | `test_fractional_delay_and_interp.jl` |
| `PhaseEngine` (`ArbitraryPhase`) | `ArbitraryPhaseCurve`, `ArbitraryPhaseBlend` | Prescribed arbitrary phase/group-delay curves and weighted multi-policy phase blending | `ArbitraryPhaseCurve` via `WorkbenchSpec`; `ArbitraryPhaseBlend` invoked by `[specification.phase]` (`mixed_tfs` via `PhasePolicyHandler.jl`) | `test_phase_plant_export.jl`, `test_adversarial_edge_cases.jl` |
| `TfsAndApodizing` | `TfsSpec`, `design_tfs_fir`, `build_tfs_phase_blend`, `ApodizingSpec`, `design_apodizing_minphase_fir`, `compute_oscillatory_preringing_db` | Time-Frequency Selective (linear-to-minimum split) FIR and strictly positive-definite minimum-phase anti-pre-ringing apodizing FIR (original PhaseCraft formulations the lifting follows Olivier & Barnard, 2022) | Julia API + `ContinuousBounds` + `BigFloat(256)` Schur–Cohn certification | `test_tfs_apodizing_and_ds.jl` |
| `CodegenRustDoubleSingle` | `split_f64_to_ds_f32`, `export_rust_fir_double_single`, `export_rust_fir_double_single_taps` | `#![no_std]` `#![forbid(unsafe_code)]` Rust Edition 2024 Double-Single (`f32+f32`, ~48-bit) FIR/Farrow codegen using Dekker (1971) Veltkamp `TwoProduct` and Joldes et al. (2017) `AccurateDWPlusDW`; a bank with at least 35 % zero taps runs over the others only | Also selectable via `[export].targets = ["rust_ds32"]` or `[quantization].coeff_format = "DS32"` in CLI recipes | `test_tfs_apodizing_and_ds.jl`, `test_sparse_formats.jl` |
| `MultistageCascade` | `MultistageUpsamplerSpec`, `design_multistage_upsampler`, `eval_cascade_bigfloat_response`, `cascade_to_manifest_v0`, `export_rust_multistage_cascade_ds` | Power-of-two (`×2..×32`) multistage upsampling cascade (base-rate Stage 0 + exact structural-zero half-band `×2` stages), `BigFloat(256)` composite all-image verification (`> 210 dB`), multi-bank `v0.1.0` manifest, and chained `#![no_std]` Rust Double-Single (`f32+f32`) emitter | `MULTIRATE_FIR` (`topology="multistage"`, `direction="upsample"`) | `test_multistage_and_noise_shaper.jl` |
| `MultistageDecimator` | `MultistageDecimatorSpec`, `MultistageDecimatorResult`, `design_multistage_decimator`, `eval_decimator_bigfloat_response`, `apply_multistage_decimator_bigfloat`, `cascade_decimator_to_manifest_v0`, `export_rust_multistage_decimator_ds` | Symmetric power-of-two (`÷2..÷32`) reversed noble-identity multistage decimating cascade (relaxed half-band `÷2` stages first at high rate, DC gain `1.0`), `BigFloat(256)` folded-alias rejection certification, multi-bank `v0.1.0` manifest, and chained `#![no_std]` Rust Double-Single (`f32+f32`) emitter | `MULTIRATE_FIR` (`topology="multistage"`, `direction="downsample"`) | `test_output_quantizer_ds32_and_decimator.jl` |
| `PsychoacousticNoiseShaper` | `NoiseShaperSpec`, `psychoacoustic_weight_curve`, `design_pcm_noise_shaper`, `requantize_pcm_shaped`, `export_rust_pcm_noise_shaper` | Convex SOCP (`JuMP + Clarabel`) monic FIR error-feedback PCM noise-shaper synthesis with `ContinuousBounds` peak NTF ceiling, `BigFloat(256)` Schur–Cohn minimum-phase certification, 2-LSB TPDF dither simulator, and `0 LSB` bit-exact `#![no_std]` Rust emitter (PCM only; 1-bit SDM/DSD out of scope) | `[quantization.output_quantizer]` via `GlobalExporter.jl` + standalone `#![no_std]` Rust emitter | `test_multistage_and_noise_shaper.jl`, `test_output_quantizer_ds32_and_decimator.jl` |
| `AcousticImporters` (`ImpulseMeasurementIO`) | `splice_nearfield_farfield` | Near-field woofer/port + quasi-anechoic far-field log-frequency splicing with fail-closed $f_{\text{splice}} \ge f_{\min,\text{valid}}$ | Julia API only (`.wav` quasi-anechoic gating is available in CLI via `ir_gate_*`) | `test_wav_multiway_wfir.jl` |
| `RealizationAnalysis` | `decompose_minimum_excess_phase` | Explicit $H_{\text{obs}}(\omega) = H_{\min}(\omega) \cdot H_{\text{ex}}(\omega)$ factorization over `NUM_VALID` bins with zero $2\pi$ leakage | Julia API only (read-only analysis boundary) | `test_analysis_latex_and_doctor.jl` |
| `AutoPlanner` | `compile_multirate_set` | Batch compilation of a single `WorkbenchSpec` or `FIRDesignSpec` contract across multiple sample rates $f_s$ | Also invoked in `ACOUSTIC_WORKBENCH` when `target_sample_rates_hz` is set | `test_autoplan_batched_and_polish.jl`, `test_parametric_workbench.jl` |
| `PulseShapingAndPFB` | `design_rrc_filter`, `design_nyquist_m_filter`, `design_pfb_channelizer`, `run_pfb_analysis`, `pfb_to_manifest_v0` | Root-Raised Cosine (RRC), exact zero-ISI Nyquist $M$-th band FIR synthesis ($h[D + kM] = 0$ preserved post-quantization), and $M$-channel DFT-polyphase filter bank (PFB) channelizers with `FIR_POLYPHASE` manifest export | Julia API + standalone scripts in [`examples/sdr/`](../../examples/sdr/) (demoted from CLI workflow enums) | `test_sdr_pfb_and_iir_limit_cycles.jl` |

## 4. Error Handling

* Inputs are validated where they enter: API constructors and the CLI (`FrequencyResponse`, `validate_spec`, `PhaseEvidenceItem`, `ArbitraryPhaseCurve`, `ManifestV0Exporter`, `check_recipe`).
* Invalid configurations raise typed exceptions (`ArgumentError`, `ValidationArtifactMismatchError`, `ProductionExportBlockedError`, `DomainError`); broken specifications are never silently clamped.
* Schemas change only by adding optional fields, so existing manifests and recipes stay valid.
