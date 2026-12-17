<!-- SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22 -->
<!-- SPDX-License-Identifier: Apache-2.0 -->

# Official Compiler Recipes (`examples/recipes/`)

* **License:** `Apache-2.0` (`REUSE.toml`).
* **Contract:** Every `.toml` file here conforms to [`spec/compiler-recipe.schema.json`](../../spec/compiler-recipe.schema.json) (`v0.2.0`), uses `projectScope = "SHARED"`, and is validated in CI. Together, these 18 recipes cover **all 16 CLI workflows** (`bin/phasecraft.jl --list-workflows`).

## Catalog (18 Recipes · 16/16 Workflows)

| Recipe | Workflow | Key Parameters | CLI Command |
| :--- | :--- | :--- | :--- |
| [`demo_harman_eq.toml`](demo_harman_eq.toml) | `EQ_MOO` | Synthetic transducer + Harman target, `NSGA2`, `N = 63..511`, `48 kHz`, `Q1.23`, GD `<= 6 ms`, pre-ringing `<= -18 dB` | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/demo_harman_eq.toml --out out/demo` |
| [`kz_sparse_fpga.toml`](kz_sparse_fpga.toml) | `SPARSE_FPGA_MOO` | Sparse `Q1.17` minimum-phase FIR (`PARALLEL` SV), `N = 15..96`, `48 kHz`, GD `<= 2.5 ms` | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/kz_sparse_fpga.toml --out out/kz_sparse` |
| [`kz_hires_sparse_fpga.toml`](kz_hires_sparse_fpga.toml) | `SPARSE_FPGA_MOO` | High-resolution sparse `Q1.17` minimum-phase FIR (`TDM` SV), `N = 64..512`, `48 kHz`, band error `<= 0.75 dB` | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/kz_hires_sparse_fpga.toml --out out/kz_hires` |
| [`loudspeaker_lr24_linkwitz.toml`](loudspeaker_lr24_linkwitz.toml) | `PARAMETRIC_WORKBENCH` | LR-24 (`2 kHz`) + Linkwitz Transform (`80 -> 40 Hz`) + 2nd-order allpass + raised-cosine PEQ, `N = 1025`, Albrecht-6, rePhase-compatible WAV/TXT + Rust/SV/Amaranth | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/loudspeaker_lr24_linkwitz.toml --out out/loudspeaker` |
| [`pure_phase_and_magnitude_eq.toml`](pure_phase_and_magnitude_eq.toml) | `PARAMETRIC_WORKBENCH` | Decoupled linear-phase raised-cosine PEQ + standalone `ParametricPhaseEQ` (`phase_bell` `-90° @ 1 kHz`, `group_delay_bell` `+1.5 ms @ 500 Hz`, `max_induced_gd_ms = 2.0`), `N = 1025`, Tukey `α = 0.25`, rePhase-compatible WAV/TXT + Rust | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/pure_phase_and_magnitude_eq.toml --out out/phase_eq` |
| [`cic_compensation_ddc.toml`](cic_compensation_ddc.toml) | `MULTIRATE_CIC_COMP` | Hogenauer CIC (`N = 5`, `R = 16`, `M = 1`) + 31-tap Remez inverse-sinc FIR (`768 -> 48 kHz`), `Q1.15`/`Q2.16`/`Q1.23`, Rust/SV/Amaranth | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/cic_compensation_ddc.toml --out out/cic` |
| [`half_band_decimator.toml`](half_band_decimator.toml) | `MULTIRATE_HALF_BAND` | 31-tap Vaidyanathan–Nguyen half-band (`96 -> 48 kHz`, `ω_p = 0.40π`, `>= 50 dB`), `Q1.17`, exact zero taps, Rust/SV | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/half_band_decimator.toml --out out/hb` |
| [`farrow_asrc_140db.toml`](farrow_asrc_140db.toml) | `FARROW_ASRC` | Vesma–Saramäki Modified Farrow (`N = 10`, `P = 5`, `α = 0.22`, `48 -> 96 kHz`), `Q5.23` banks certified `< -140 dB` imaging, Rust/SV/Amaranth | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/farrow_asrc_140db.toml --out out/farrow` |
| [`ifir_narrowband_lowpass.toml`](ifir_narrowband_lowpass.toml) | `MULTIRATE_IFIR` | Neuvo–Dong–Mitra IFIR `F(z^L)G(z)` (`0.04π -> 0.06π`, `>= 60 dB`), `Q1.23`, equivalent manifest + stage-savings report, Rust/SV | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/ifir_narrowband_lowpass.toml --out out/ifir` |
| [`frm_narrowband_lowpass.toml`](frm_narrowband_lowpass.toml) | `MULTIRATE_FRM` | Lim (1986) FRM sharp lowpass (`0.40π -> 0.42π`, `>= 50 dB`), `Q1.17`, equivalent manifest + stage-savings report, Rust/SV | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/frm_narrowband_lowpass.toml --out out/frm` |
| [`low_delay_socp_lowpass.toml`](low_delay_socp_lowpass.toml) | `LOW_DELAY_SOCP` | Wu–Gao–Teo SOCP lowpass (`N = 61`, target delay `18` samples vs. `30` linear, `0.25π -> 0.35π`, `>= 45 dB`), `Q1.17`, Rust/SV | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/low_delay_socp_lowpass.toml --out out/low_delay` |
| [`csd_multiplierless_lowpass.toml`](csd_multiplierless_lowpass.toml) | `FWL_CSD` | Multiplierless CSD lowpass (`N = 81`, `0.20π -> 0.30π`, `Q1.13`, `max_spt = 3`, `>= 45 dB`), CSD/adder report + Rust/SV | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/csd_multiplierless_lowpass.toml --out out/csd` |
| [`multipoint_room_ddsp.toml`](multipoint_room_ddsp.toml) | `DIFF_FIR_MULTIPOINT` | Direct DDSP multi-position room EQ (`3` synthetic positions, `N = 255`, `n_fft = 4096`, `minimum` phase, `f_S = 250 Hz`, `Q1.23`), rePhase-compatible WAV/TXT + Rust | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/multipoint_room_ddsp.toml --out out/ddsp` |
| [`cytomic_svf_peq_iir.toml`](cytomic_svf_peq_iir.toml) | `DIFF_IIR_BIQUADS` | Direct DDSP 5-section Cytomic TPT SVF cascade fitted to 4 peaking EQs (`r_max = 0.998`, `Q2.30` ERB error `< 0.5 dB`), `no_std` Rust + JSON report | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/cytomic_svf_peq_iir.toml --out out/svf` |
| [`three_way_lr24_crossover.toml`](three_way_lr24_crossover.toml) | `MULTI_WAY_CROSSOVER` | Coordinated 3-way LR-24 (`300 Hz` / `3 kHz`, `:linear`, `N = 1025`, `Q1.23`, acoustic delay alignment, sum ripple `<= 0.25 dB`), multi-bank manifest + rePhase-compatible WAV/TXT + Rust | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/three_way_lr24_crossover.toml --out out/xo3` |
| [`bark_wfir_room_eq.toml`](bark_wfir_room_eq.toml) | `WARPED_FIR` | 64-tap Bark-warped minimum-phase FIR (`48 kHz`, `λ_Bark ≈ 0.766`, `Q1.23` quantized weights + `λ_q`), `no_std` Rust + JSON report | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/bark_wfir_room_eq.toml --out out/wfir` |
| [`rrc_pulse_shaping_sdr.toml`](rrc_pulse_shaping_sdr.toml) | `PULSE_SHAPING_RRC` | Root-Raised Cosine pulse shaper (`sps = 8`, `α = 0.25`, `span = 12`, `30.72 MHz`, `Q1.23`), ISI/eye/ACLR report + manifest + Rust/SV | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/rrc_pulse_shaping_sdr.toml --out out/rrc` |
| [`pfb_channelizer_16ch.toml`](pfb_channelizer_16ch.toml) | `PFB_CHANNELIZER` | 16-channel DFT-polyphase channelizer (`8` taps/ch, `30.72 MHz`, `Q1.17`, alias isolation `>= 60 dB`), `FIR_POLYPHASE` manifest + report | `julia --project=. bin/phasecraft.jl --recipe examples/recipes/pfb_channelizer_16ch.toml --out out/pfb16` |

## Validation & Reference Manifest

Validate any recipe without running it:

```bash
julia --project=. bin/phasecraft.jl --validate-recipe examples/recipes/pure_phase_and_magnitude_eq.toml
```

A pre-generated, verified `v0.1.0` coefficient manifest produced directly by `cic_compensation_ddc.toml` is committed at [`examples/manifests/cic_compensation_ddc.manifest.json`](../manifests/cic_compensation_ddc.manifest.json).
