<!-- SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22 -->
<!-- SPDX-License-Identifier: Apache-2.0 -->

# Official Compiler Recipes (`examples/recipes/`)

* **License:** `Apache-2.0` (`REUSE.toml`).
* **Contract:** Every `.toml` file here conforms to [`spec/compiler-recipe.schema.json`](../../spec/compiler-recipe.schema.json) (`v0.2.0`), uses `projectScope = "SHARED"`, and is validated in CI. Together, these 18 recipes cover **all 6 canonical workflows** (`FIR_SYNTHESIS`, `IIR_SYNTHESIS`, `MULTIRATE_FIR`, `FRACTIONAL_DELAY`, `WARPED_FIR`, `ACOUSTIC_WORKBENCH`; see `bin/phasecraft.jl --list-workflows`). All 13 legacy workflow names remain supported via `RecipeNormalizer.jl`. Programmatic SDR scripts for RRC/Nyquist pulse shaping and 16-channel DFT-PFB channelizers live under [`../sdr/`](../sdr/).

## Catalog (18 Recipes · 6/6 Canonical Workflows)

| Recipe | Canonical Workflow | Legacy Alias | Key Parameters | CLI Command |
| :--- | :--- | :--- | :--- | :--- |
| [`demo_harman_eq.toml`](demo_harman_eq.toml) | `FIR_SYNTHESIS` | `EQ_MOO` | `sobol_qmc`, `Q1.23`, `N = 63..511`, `48 kHz`, Harman target | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/demo_harman_eq.toml --out out/demo` |
| [`kz_sparse_fpga.toml`](kz_sparse_fpga.toml) | `FIR_SYNTHESIS` | `SPARSE_FPGA_MOO` | `sobol_qmc` + `sparsity.mode = "threshold_reopt"`, `Q1.17`, `PARALLEL` SV, `N = 15..96` | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/kz_sparse_fpga.toml --out out/kz_sparse` |
| [`kz_hires_sparse_fpga.toml`](kz_hires_sparse_fpga.toml) | `FIR_SYNTHESIS` | `SPARSE_FPGA_MOO` | `sobol_qmc` + `sparsity.mode = "threshold_reopt"`, `Q1.17`, `TDM` SV, `N = 64..512` | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/kz_hires_sparse_fpga.toml --out out/kz_hires` |
| [`sparse_fir_rust_nostd.toml`](sparse_fir_rust_nostd.toml) | `FIR_SYNTHESIS` | — | Target-agnostic sparse `Q1.17` FIR → `#![no_std]` Rust (`rust_layout = "auto"`) + WAV + manifest (**no FPGA**) | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/sparse_fir_rust_nostd.toml --out out/sparse_rust` |
| [`low_delay_socp_lowpass.toml`](low_delay_socp_lowpass.toml) | `FIR_SYNTHESIS` | `LOW_DELAY_SOCP` | `convex_socp` (`N = 61`, delay `18` vs `30`), `Q1.17`, Rust/SV | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/low_delay_socp_lowpass.toml --out out/low_delay` |
| [`csd_multiplierless_lowpass.toml`](csd_multiplierless_lowpass.toml) | `FIR_SYNTHESIS` | `FWL_CSD` | `csd_local_search`, `CSD` (`N = 81`, `Q1.13`, `max_spt = 3`), Rust/SV | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/csd_multiplierless_lowpass.toml --out out/csd` |
| [`multipoint_room_ddsp.toml`](multipoint_room_ddsp.toml) | `FIR_SYNTHESIS` | `DIFF_FIR_MULTIPOINT` | `adjoint_grad` + `spec.target_mode = "multipoint"` (`3` positions, `N = 255`, `Q1.23`), rePhase + Rust | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/multipoint_room_ddsp.toml --out out/ddsp` |
| [`cytomic_svf_peq_iir.toml`](cytomic_svf_peq_iir.toml) | `IIR_SYNTHESIS` | `DIFF_IIR_BIQUADS` | 5-section Cytomic TPT SVF (`Q2.30`, `r_max = 0.998`), `no_std` Rust + JSON | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/cytomic_svf_peq_iir.toml --out out/svf` |
| [`cic_compensation_ddc.toml`](cic_compensation_ddc.toml) | `MULTIRATE_FIR` | `MULTIRATE_CIC_COMP` | `topology = "cic_comp"`, CIC `N = 5, R = 16` + 31-tap Remez FIR, Rust/SV/Amaranth | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/cic_compensation_ddc.toml --out out/cic` |
| [`half_band_decimator.toml`](half_band_decimator.toml) | `MULTIRATE_FIR` | `MULTIRATE_HALF_BAND` | `topology = "half_band"`, 31-tap Vaidyanathan–Nguyen (`Q1.17`), exact zeros | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/half_band_decimator.toml --out out/hb` |
| [`ifir_narrowband_lowpass.toml`](ifir_narrowband_lowpass.toml) | `MULTIRATE_FIR` | `MULTIRATE_NARROWBAND` | `topology = "auto"` (selects IFIR `0.04π → 0.06π`, `>= 60 dB`), `Q1.23` | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/ifir_narrowband_lowpass.toml --out out/ifir` |
| [`frm_narrowband_lowpass.toml`](frm_narrowband_lowpass.toml) | `MULTIRATE_FIR` | `MULTIRATE_NARROWBAND` | `topology = "frm"` (`0.40π → 0.42π`, `>= 50 dB`), `Q1.17` | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/frm_narrowband_lowpass.toml --out out/frm` |
| [`multistage_decimator_8x_ds32_shaped.toml`](multistage_decimator_8x_ds32_shaped.toml) | `MULTIRATE_FIR` | — | `topology = "multistage"`, `direction = "downsample"`, `rate_factor = 8` (`384→48 kHz`), `format = "DS32"`, `output_quantizer = "psychoacoustic_noise_shaper"` 16-bit, `#![no_std]` Rust | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/multistage_decimator_8x_ds32_shaped.toml --out out/decim8` |
| [`farrow_asrc_140db.toml`](farrow_asrc_140db.toml) | `FRACTIONAL_DELAY` | `FARROW_ASRC` | `method = "modified_farrow"` (`N = 10, P = 5, α = 0.22, Q5.23`, `< -140 dB` imaging) | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/farrow_asrc_140db.toml --out out/farrow` |
| [`bark_wfir_room_eq.toml`](bark_wfir_room_eq.toml) | `WARPED_FIR` | `WARPED_FIR` | 64-tap Bark-warped FIR (`λ ≈ 0.766`, dual `Q1.23`), `no_std` Rust | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/bark_wfir_room_eq.toml --out out/wfir` |
| [`loudspeaker_lr24_linkwitz.toml`](loudspeaker_lr24_linkwitz.toml) | `ACOUSTIC_WORKBENCH` | `PARAMETRIC_WORKBENCH` | `ways = 1`, LR-24 + Linkwitz Transform + allpass + PEQ (`N = 1025`), rePhase + Rust/SV/Amaranth | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/loudspeaker_lr24_linkwitz.toml --out out/loudspeaker` |
| [`pure_phase_and_magnitude_eq.toml`](pure_phase_and_magnitude_eq.toml) | `ACOUSTIC_WORKBENCH` | `PARAMETRIC_WORKBENCH` | `ways = 1`, linear PEQ + standalone `ParametricPhaseEQ` (`N = 1025`), rePhase + Rust | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/pure_phase_and_magnitude_eq.toml --out out/phase_eq` |
| [`three_way_lr24_crossover.toml`](three_way_lr24_crossover.toml) | `ACOUSTIC_WORKBENCH` | `MULTI_WAY_CROSSOVER` | `ways = 3`, coordinated 3-way LR-24 (`300 Hz`/`3 kHz`, `N = 1025`, `Q1.23`), multi-bank manifest + rePhase + Rust | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/three_way_lr24_crossover.toml --out out/xo3` |

## Validation & Reference Manifest

Validate any recipe without running it:

```bash
julia --project=. bin/phasecraft.jl --validate-recipe examples/recipes/pure_phase_and_magnitude_eq.toml
```

A pre-generated, verified `v0.1.0` coefficient manifest produced directly by `cic_compensation_ddc.toml` is committed at [`examples/manifests/cic_compensation_ddc.manifest.json`](../manifests/cic_compensation_ddc.manifest.json).
