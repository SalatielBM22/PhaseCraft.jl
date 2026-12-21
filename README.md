<!-- SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22 -->
<!-- SPDX-License-Identifier: Apache-2.0 -->

# PhaseCraft.jl

[![CI](https://github.com/SalatielBM22/PhaseCraft.jl/actions/workflows/ci.yml/badge.svg)](https://github.com/SalatielBM22/PhaseCraft.jl/actions/workflows/ci.yml)
![Julia 1.11+](https://img.shields.io/badge/Julia-1.11%2B-9558B2?logo=julia&logoColor=white)
[![License: MPL-2.0 / Apache-2.0](https://img.shields.io/badge/License-MPL--2.0%20%2F%20Apache--2.0-blue.svg)](LICENSING.md)
[![FFT: FFTL.jl (MIT)](https://img.shields.io/badge/FFT-FFTL.jl%20%28MIT%2C%20zero%20FFTW%29-2ea44f.svg)](https://github.com/JuliaMath/FFTL.jl)

**Offline compilation and post-quantization verification of 1D digital filters, from specification or acoustic measurement to quantized code.**

> **Status (`v0.1.0`, pre-release):** Active research and engineering compiler under academic review. No public release has been tagged yet; all CI figures below reflect deterministic synthetic verification tests, while physical loudspeaker and `XC7A50T` hardware-in-the-loop (HIL) validation lives under [`experiments/fpga_bench/`](experiments/fpga_bench/).

## 1. Motivation & Primary Focus

A filter designed in `Float64` is not the filter that runs. Before it reaches an audio DSP, a `#![no_std]` Rust firmware or an FPGA, its coefficients are rounded to a fixed-point format, its accumulators get a finite width, and a resampler or a crossover may be split into banks or cascades. Each of these steps can break the stopband, the passband ripple or the stability that the design promised. Datasheets and design tools usually report the unquantized design; the deployed filter is rarely re-verified.

`PhaseCraft.jl` closes that gap around a single offline core (the `dsp-coeff-manifest` contract, post-quantization verification against `BigFloat(256)` references and analytic continuous-frequency FIR bounds, and bit-exact code generation):

* **Primary domain — Audio, electroacoustics and HIL FPGA validation:** loudspeaker/headphone EQ, coherence-guided partial excess-phase correction (REW, OpenSoundMeter, `.frd`, `.wav`), multi-way crossovers, and real-time `XC7A50T` + `PCM1808`/`PCM5102A` bench deployment (`experiments/fpga_bench/`).
* **Secondary testbed — 1D multirate and SDR filters:** CIC + compensation, half-band, Farrow ASRC, IFIR/FRM, RRC/Nyquist pulse shaping, and DFT-PFB channelizers share the exact same verification and manifest core to exercise the generality of the 1D contract. Users only run the workflows and target tools they need (pure audio workflows require no FPGA/Rust toolchain).

## 2. Compilation Flow

```mermaid
flowchart LR
  S1["1. Input<br/>TOML recipes · REW<br/>OSM · .frd · .wav"]
  S2["2. Size & Synthesize<br/>AutoPlanner · Remez · WLS-QR<br/>Convex · Multirate · Farrow<br/>Excess-phase EQ · Direct DDSP"]
  S3["3. Quantize & Certify<br/>Qm.n / CSD on every bank<br/>BigFloat(256) on x_q · BMOA<br/>Schur-Cohn · 0-LSB RTL<br/>Fail-closed ExportGate"]
  S4["4. Emit<br/>rePhase-compatible WAV/TXT/BIN<br/>Rust 2024 no_std · SV 1800-2017<br/>Amaranth · .mem / .coe<br/>LaTeX · SHA-256 manifest"]
  S1 --> S2 --> S3 --> S4
```

1. **Input.** A TOML recipe names the workflow, sample rates, band edges and hard limits (stopband attenuation, ripple, group delay, pre-ringing, true peak). Measurements are imported with their coherence; OpenSoundMeter's linear coherence $|\gamma|$ is converted to magnitude-squared coherence $\gamma^2$ on import.
2. **Size and synthesize.** `AutoPlanner` acts as a deterministic budget-guided selector (never claiming global optimality over architecture choice): it derives filter lengths, FFT sizes, and solver routing from order/error/complexity budgets, with every realization certified *a posteriori*. The method fits the problem: Filip's improved Remez, Householder-QR WLS / IRLS, convex autocorrelation LP / SOCP / SDP, low-delay SOCP, half-band, CIC compensation, Modified / Transposed Farrow, IFIR / FRM, coherence-guided partial excess-phase equalization, or Direct DDSP (gradient fitting with exact adjoints, no neural network).
3. **Quantize and verify.** Coefficients are quantized (any signed `Qm.n`, or CSD), re-measured on a dense grid ($\ge 8N$ points), optionally bounded continuously across every $\omega \in [\omega_a, \omega_b]$ via analytic 1st/2nd-order inter-sample envelopes (`ContinuousBounds.jl`), compared with `BigFloat(256)` references and linear-FIR BMOA diagnostic stress families (an operational attribution interface adapted from Jiang et al., 2026, not a formal proof system), and checked for minimum phase via Schur–Cohn or the argument principle where required. Generated RTL is verified for functional arithmetic parity (`0 LSB` in Icarus Verilog and Amaranth) and post-synthesis `XC7` cell counts in Yosys (place-and-route timing closure $F_{\max}$/WNS requires Vivado or `openXC7`). A fail-closed `ExportGate` blocks any output whose checks did not pass.
4. **Emit.** rePhase-compatible WAV / TXT / BIN / C header (mono or stereo), Rust 2024 `#![no_std]`, IEEE 1800-2017 SystemVerilog, Amaranth, `.mem` / `.coe` ROM images, and the `v0.1.0` coefficient manifest with two SHA-256 hashes ([`spec/dsp-coeff-manifest.schema.json`](spec/dsp-coeff-manifest.schema.json)).

## 3. Synthetic Regression Results Verified in CI

Every row below is computed automatically on each push over **deterministic synthetic test fixtures** (not real room or loudspeaker acoustic measurements; see §6 for real-world acoustic and silicon boundaries). "Measured" is what the current code produces; "Test requires" is the bound CI asserts.

| Result | Configuration | Measured | Test requires | Test file |
| :--- | :--- | :--- | :--- | :--- |
| Farrow ASRC imaging | Modified Farrow $N = 10$, $P = 5$, $\alpha = 0.22$, 48 → 96 kHz, `Q5.23` banks (recipe) | −150.9 dB (unquantized design: −155.1 dB) | < −140 dB | `test_adversarial_metrology_and_cli.jl` |
| CIC + compensation | CIC $N = 5$, $R = 16$; 31-tap compensation FIR (Remez) | 67.1 dB stopband, 0.008 dB ripple (WLS-QR: 57.9 dB) | > 55 dB, < 0.05 dB (WLS-QR: > 50 dB) | `test_multirate_cic_and_farrow.jl` |
| FRM | Lowpass 0.40π → 0.42π and 0.40π → 0.41π, 60 dB | 1.9× and 2.8× fewer multipliers, ≥ 60.7 dB | ≥ 1.8× and ≥ 2.5×, ≥ 60 dB | `test_socp_csd_ifir_frm.jl` |
| IFIR | Lowpass 0.04π → 0.06π, 60 dB | 3.3× fewer multipliers, 60.9 dB | ≥ 3.0×, ≥ 60 dB | `test_socp_csd_ifir_frm.jl` |
| Low-delay SOCP | $N = 61$ at 15 samples of delay (linear phase: 30) | 0.032-sample group-delay error, 80.9 dB stopband | < 0.05 sample, > 45 dB | `test_socp_csd_ifir_frm.jl` |
| Cytomic SVF IIR | 5 SVF sections fitted to four RBJ peaking EQs (Bristow-Johnson, 2005) | 6.0·10⁻⁵ dB ERB error (`Q2.30`: 6.1·10⁻⁵ dB); `Float64` vs `BigFloat(256)`: 3.6·10⁻¹³ | < 0.5 dB; < 10⁻¹² | `test_direct_ddsp_fir_and_iir.jl` |
| `AdjointFFTL` VJPs | `rfft`, group delay, 4× true peak vs complex-step derivatives | 1.6·10⁻¹⁵, 4.0·10⁻¹⁴, 2.1·10⁻¹⁵ relative error | < 10⁻¹¹ | `test_direct_ddsp_fir_and_iir.jl` |
| Partial excess-phase EQ | 40 Hz HP + fourth-order all-pass + 4.25 ms delay + incoherent reflection, $\alpha = 0.75$ | 0.014 rad error in 0.5–10 kHz; correction exactly 0 in the reflection band | < 0.03 rad; = 0 | `test_phase_plant_export.jl` |
| $2\pi$ leakage | Random $\pm\pi$ phase in 10–35 Hz floor bins | No change in the 50 Hz–10 kHz band | < 10⁻¹² rad | `test_phase_plant_export.jl` |
| Standalone pure-phase EQ | `PHASE_BELL` −90° (1 kHz) + `GROUP_DELAY_BELL` +1.5 ms (500 Hz), `:windowed` / `:iterative_wls_irls` | 0.010 dB / 0.082 dB max magnitude deviation, < 0.025 rad phase error | < 0.15 dB, < 0.025 rad | `test_parametric_workbench.jl` |
| `Float32` Cytomic TPT SVF vs. DF-I | 25 Hz peaking EQ @ 192 kHz ($r_p = 0.9998$), vs. `BigFloat(256)` on `Q1.23` input | 7.33·10⁻⁵ vs. 5.17·10⁻² relative $L_2$ error ($\approx 705\times$ lower error) | < 10⁻³, > 100× lower than DF-I | `test_adversarial_edge_cases.jl` |
| Multi-way LR-24 & Bark WFIR | 3-way LR-24 `:linear`/`:minimum` (`300 Hz`/`3 kHz`, `N=1025`) & 64-tap Bark WFIR (`λ ≈ 0.766`, `Q1.23`) | < 0.05 dB / < 0.10 dB quantized sum ripple; < 0.35 dB WFIR ERB error (< 10⁻¹³ vs `BigFloat(256)`) | < 0.15 dB / < 0.25 dB; < 0.5 dB, < 10⁻¹² | `test_wav_multiway_wfir.jl` |
| RRC / Nyquist $M$-th band & 16-ch PFB | RRC (`sps=8, α=0.25, span=16`, `Q1.23`), Nyquist-4 (`0` ISI), 16-ch PFB (`K=8`, `Q1.17`) | −46.1 dB peak ISI (`0.995` eye), exact `0.0` Nyquist-4 ISI; 75.7 dB PFB alias isolation | < −40 dB, > 0.99, `= 0.0`; > 60 dB | `test_sdr_pfb_and_iir_limit_cycles.jl` |
| IIR limit cycles & Error Feedback | Resonant 100 Hz / 500 Hz biquad (`Q=8`), `Q1.15`/`Q1.23` `Int128` vs. `BigFloat(256)` | `0 LSB` recovery (saturation) vs. `30 764 LSB` (`:wrap_around`); +57.0 dB exact / +56.8 dB integer EF gain | `0 LSB` sat, > 10⁴ LSB wrap; > 15 dB EF gain | `test_sdr_pfb_and_iir_limit_cycles.jl` |
| Analytic continuous FIR bounds | Phase-centered Lipschitz + 2nd-order Peano/Green bound vs. 65 536-pt & exact off-grid truth (`N = 47..101`, adversarial mid-bin peak & notch) | Continuous outward-rounded IEEE-754 envelope holds on every $\omega$ (catches mid-bin peak/notch missed by discrete FFT; adaptive `n_fft` certifies `> 90 dB` stopband; ABNT NBR 5891 + Rump decimal summary) | zero off-grid violations, Higham/Rump soundness | `test_continuous_bounds.jl` |
| TFS split & PD min-phase apodizing | TFS (`48 kHz`, `1.5→4 kHz`, `N=511`); Kaiser (`44.1 kHz`, `N=255`) & Remez (`48 kHz`, `N=127`) PD apodizers | TFS: `0.0008 dB` ripple, `81.05 dB` cont. stopband, `10⁻⁵` samp GD std, `−77.0 dB` osc. pre-ring (vs. `−15.6 dB` lin.); Apodizers: `129.9 dB` Nyq / `123.3 dB` cont. SB, `−140 dB` osc. pre-ring, `:strictly_minimum_phase` (`max_k ≤ 0.9935`) | `< 0.05 dB`, `> 75 dB`, `< 0.05` samp, strict Schur–Cohn | `test_tfs_apodizing_and_ds.jl` |
| Rust Double-Single (`f32+f32`) | `#![no_std]` Veltkamp–Dekker `TwoProduct` + Joldes `AccurateDWPlusDW` (`RUST_FIR_DS32`), `rustc 2024 -D warnings` vs. `BigFloat(256)` | `< −240 dB` relative RMS error on BMOA stress stimulus (`> 100 dB` lower error than plain `f32`, `< 10⁻¹²` max abs error) | `< −240 dB`, `> 100 dB` gain over `f32`, `0` warnings | `test_tfs_apodizing_and_ds.jl` |
| Multistage upsampler (`×32` & Rust `f32+f32`) | `44.1 → 1 411.2 kHz` (`6` stages: `379/371/67/47/43/39` taps) in `BigFloat(256)` + `×4` Rust `no_std` Double-Single | `×32`: `1.84e-10 dB` ripple, `230.0 dB` base SB, `222.4 dB` worst of 16 images; Rust `×4` `< −225 dB` RMS vs. `BigFloat(256)` | `< 10⁻⁶ dB`, `> 210 dB` all images, `< −225 dB` | `test_multistage_and_noise_shaper.jl` |
| Psychoacoustic PCM noise shaper | `Clarabel` SOCP monic FIR: ord-9 @ `44.1 kHz` (`:psychoacoustic_f` / `:terhardt_quiet`, Terhardt 1979, `Q4.20`) & ord-5 @ `192 kHz` (`:audible_band`) + Rust `0 LSB` TPDF | `44.1 kHz`: `-16.0 dB` (1–6 kHz), `14.91 dB` cont. peak, `max_k = 0.8096`; `192 kHz`: `-26.8 dB` (20 Hz–20 kHz); `0 LSB` Rust parity | `≤ 15 dB` cont. peak, strict Schur–Cohn, `0 LSB` | `test_multistage_and_noise_shaper.jl` |
| Fractional-delay IIR, Lagrange, $L/M$ sinc & O-MOMS5 | Thiran/WLS all-pass (`N=6, D=6.35, ω_p=0.75π`); Lagrange Farrow `P=5` vs Modified `N=10`; `160/147` & `147/160` Kaiser `120 dB`, `3/2` Albrecht-6; O-MOMS5 (`f=0.11`) | WLS vs Thiran `pd_err`: `0.0201` vs `0.1063` (`max_k=0.2687`, `|H|=1`); Lagrange `−77.7 dB` vs Modified `−155.1 dB`; `997 Hz` SFDR `136.7 / 155.9 dB`, `3/2` `150.4 dB` cont.; O-MOMS5 `1.15·10⁻⁶` vs B-spline5 `8.98·10⁻⁶` | strict Schur–Cohn, WLS < Thiran, Modified > 50 dB over Lagrange, SFDR > 110 dB, deg 0–5 `< 10⁻¹³` | `test_fractional_delay_and_interp.jl` |
| Generated code & RTL synthesis | Rust, SystemVerilog and Amaranth from one manifest + Yosys 0.52 `XC7` synthesis (`3` FIRs) | Functional `0 LSB` parity (Icarus Verilog, Amaranth), `0` warnings (`rustc -D warnings`, `verilator --lint-only -Wall`); `8–59 DSP48E1`, `91–944 LUTs`, `526–1 024 FFs`, `24–160 CARRY4` (table below; P&R $F_{\max}$/WNS via Vivado/`openXC7` in `experiments/fpga_bench/`) | exact match, clean lint, non-zero `XC7` synthesis | `test_codegen_rust_sv_amaranth.jl`, CI |

### Post-Synthesis Artix-7 (`xc7`) Resource Audit in CI

Measured by `scripts/audit_yosys_xc7.py` (`Yosys 0.52`, `synth_xilinx -flatten -family xc7`) on the generated SystemVerilog FIR RTL in CI (workflow run `50152400883`; utilization percentages referenced to `XC7A50T` with `120 DSP48E1` slices):

| Generated Module (`*_fir.sv`) | `DSP48E1` | `LUT1–LUT6` | Flip-Flops (`FD*`) | `CARRY4` | Total Cells | `XC7A50T` DSP Share |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `cic_compensation_ddc_fir` | 15 | 377 | 542 | 50 | 1 633 | 12.5% |
| `half_band_decimator_fir` | 8 | 91 | 526 | 24 | 1 197 | 6.7% |
| `low_delay_socp_lowpass_fir` | 59 | 944 | 1 024 | 160 | 3 378 | 49.2% |

*Note: Post-synthesis cell inference confirms real Artix-7 hardware mapping, not place-and-route timing closure ($F_{\max}$, WNS/WHS, routing congestion), which requires Vivado or `openXC7` (`experiments/fpga_bench/rtl/Makefile`).*

## 4. Capabilities

### By domain

* **Acoustic and loudspeaker EQ:** `.wav` impulse-response import with asymmetric quasi-anechoic time gating and Keele (1974) near-field/far-field splicing (`ImpulseMeasurementIO.jl`); perceptual FIR EQ by 100% deterministic constrained multi-objective search (Sobol QMC + coordinate pattern search, with an MCDM consensus winner); a parametric acoustic workbench with 24 windows, parametric magnitude EQ, standalone pure-phase parametric EQ (`ParametricPhaseEQ`: phase bells, phase shelves, and group-delay bells with $|H(\omega)| \equiv 1$, strictly decoupled from magnitude EQ), coordinated 2/3/4-way crossovers with exact Linkwitz (1976) all-pass trees (`MultiWayCrossover.jl`), Bark-warped (or custom $\lambda$) frequency-warped FIR with ERB-weighted certification (`WarpedFIR.jl`), Linkwitz–Riley, Bessel and Horbach–Keele crossovers, allpass sections and Linkwitz transforms; linear, minimum, mixed, apodizing and arbitrary phase; partial correction of measured excess phase (REW, OpenSoundMeter, `.frd`, `.wav`) guided by coherence, with an optional group-delay ceiling.
* **Multirate and SDR:** half-band, power-of-two (`×2..×32`) ultra-rejection multistage upsampling cascades (`MultistageCascade.jl`, `> 210 dB` all-image certification in `BigFloat(256)` + chained `#![no_std]` Rust Double-Single emitter), CIC with compensation FIR, Modified / Transposed Farrow ASRC (below −140 dB imaging), unified narrow-transition IFIR / FRM (`MULTIRATE_FIR`), low-delay almost-linear-phase FIR, and programmatic Julia APIs for complex I/Q FIR, Root-Raised Cosine (RRC) & Nyquist $M$-th band pulse shaping with explicit ISI/eye/ACLR metrology, and $M$-channel DFT-Polyphase Filter Bank (PFB) channelizers (`PulseShapingAndPFB.jl`, [`examples/sdr/`](examples/sdr/)).
* **Fixed point, Double-Single, noise shaping, IIR limit cycles and FPGA codegen:** any signed `Qm.n` format, CSD multiplierless coefficients, sparse FIR, exact accumulator widths, convex SOCP psychoacoustic PCM error-feedback noise shapers with 2-LSB TPDF dither (`PsychoacousticNoiseShaper.jl`, certified via `ContinuousBounds` + `BigFloat(256)` Schur–Cohn; PCM only, 1-bit SDM/DSD out of scope), and exact `Int128` DF-I fixed-point IIR limit-cycle & 1st/2nd-order error-feedback audits (`IIRFixedPointAudit.jl`). Rust 2024 `no_std` (fixed-point `RUST_FIR`, ~48-bit `f32+f32` Double-Single `RUST_FIR_DS32`, multistage upsamplers, and `0 LSB` PCM noise shapers), IEEE 1800-2017 SystemVerilog, Amaranth and `.mem` / `.coe` ROMs share verified contracts.
* **Direct differentiable fitting:** exact adjoints of FFT-based filter metrics (`AdjointFFTL.jl`), multi-position FIR correction with an augmented Lagrangian, and biquad / Cytomic SVF cascades that are stable for every parameter value. The optimizer only proposes coefficients; the deterministic checks above decide whether they are used.

### Certified Core vs. Architectural Extensions

| Tier | Scope | Guarantee / Verification Boundary |
| :--- | :--- | :--- |
| **Certified Core** | `FIR_SYNTHESIS`, `MULTIRATE_FIR`, `FRACTIONAL_DELAY` (Farrow), `ACOUSTIC_WORKBENCH` (FIR banks) | Full pipeline: Contract $\to$ Deterministic Synthesis $\to$ Fail-closed `ExportGate.jl` (continuous post-quantization $h_Q$ stopband bounds via `ContinuousBounds.jl` on single-stage FIR / half-band / IFIR / FRM / phase-policy contracts; composite `BigFloat(256)` image/alias certification on multistage & rational-sinc cascades; `PlantValidation` on acoustic EQ/multiway) + $L_1$ accumulator width + `BigFloat(256)` oracle $\to$ multi-target lowering (`Rust` / `SystemVerilog` / `Amaranth`) |
| **Architectural Extensions** | `IIR_SYNTHESIS` (Cytomic SVF + `IIRFixedPointAudit`), `WARPED_FIR` (all-pass warping $A_\lambda(z)$), analytical/spline interpolators (`Thiran`, `WLS all-pass`, `O-MOMS5`), `PsychoacousticNoiseShaper` | Share the same contract front-end with dedicated domain verification outside the default FIR-RTL pipeline (`PsychoacousticNoiseShaper` covers PCM error-feedback only; 1-bit $\Sigma\Delta$/DSD is explicitly out of scope) |

### Workflows (`bin/phasecraft.jl --recipe`)

`PhaseCraft.jl` organizes compilation along **4 orthogonal axes**: **Contract (`workflow`) × Method (`[solver]`, recalibrated 3-band order budgets via `AutoPlanner.plan_solver_budget`) × Phase (`[phase]`: `linear | minimum | maximum | natural | mixed_tfs | apodizing | low_delay`, incl. Operator $\mathcal{C}$, `ArbitraryPhaseBlend`, and adaptive `pd_lift_db`) × Representation (`[representation]`: `format` incl. `"DS32"` Double-Single `f32+f32`, target-agnostic `sparsity`, and `output_quantizer` incl. 16-bit `psychoacoustic_noise_shaper`)**, followed by a centralized **Global Exporter (`[export].targets` via `GlobalExporter.jl`)**. `MULTIRATE_FIR` covers symmetric power-of-two `×2..×32` upsampling (`MultistageCascade.jl`) and `÷2..÷32` decimation (`MultistageDecimator.jl`, reversed noble-identity order, `BigFloat(256)` alias rejection, `#![no_std]` Rust `DsF32` emitter). `FilipRemez.jl` covers linear-phase **Types I–IV** (`lowpass`, `highpass`, `bandpass`, `bandstop`, `multiband`, `differentiator`, `hilbert`) with angular $\omega$ extrema search, anti-2-cycle single-point exchange fallback, and staged `Float64` → `BigFloat(128)` → `BigFloat(256)` promotion. All recipes use the 6 canonical domain-contract workflows validated against `spec/compiler-recipe.schema.json`:

| Canonical Workflow | Contract & Selectors | Main Outputs (`EXPORT_CAPABILITY_MATRIX`) |
| :--- | :--- | :--- |
| `FIR_SYNTHESIS` | 1D FIR (`sobol_qmc`, `sobol_refine`, `convex_socp`, `milp`, `csd_local_search`, `kyp_sdp`, `adjoint_grad` multipoint) + target-agnostic `[representation.sparsity]` | All 11 targets (`manifest`, `wav`, `txt_rephase`, `rust_no_std` `:auto/:dense/:sparse_unrolled/:sparse_indexed`, `rust_ds32`, `systemverilog`, `amaranth`, `coe`, `mem`, `plots`, `latex`) |
| `IIR_SYNTHESIS` | Stable recursive IIR / Cytomic TPT SVF + `BigFloat(256)` / `Q2.30` / optional FP limit-cycle audit | `manifest` (`SVF_CYTOMIC_CSLOW`/`IIR_SOS_CSLOW`), `wav`, `txt_rephase`, `rust_no_std`, `plots`, `latex` (fails closed on FIR RTL) |
| `MULTIRATE_FIR` | `topology = "auto" \| "cic_comp" \| "half_band" \| "ifir" \| "frm" \| "rational_sinc" \| "multistage"` | All 11 targets (per-bank iteration for multi-stage) |
| `FRACTIONAL_DELAY` | `method = "modified_farrow" \| "transposed_farrow" \| "lagrange_farrow" \| "thiran_allpass" \| "wls_allpass" \| "omoms5"` | All 11 targets (Farrow); sampled IR + structural `rust_no_std` / `manifest` (all-pass); sampled IR + `plots`/`latex` (O-MOMS5) |
| `WARPED_FIR` | Bark/ERB frequency-warped FIR with dual quantization of weights and $\lambda$ | `manifest`, `wav`, `txt_rephase`, `rust_no_std`, `plots`, `latex` |
| `ACOUSTIC_WORKBENCH` | Single- or multi-way (`ways = 1..4`) electroacoustic workbench (PEQ, pure-phase EQ, crossovers, Linkwitz transform, Operator C) | All 11 targets (per-way iteration for multi-way SV/Amaranth) |

Methods and references: [`docs/literature/literature-review.md`](docs/literature/literature-review.md). Layer diagram: [`docs/architecture/overview.md`](docs/architecture/overview.md).

In addition to the 6 canonical CLI workflows above (covering 18 official recipes in [`examples/recipes/`](examples/recipes/)), `PhaseCraft.jl` exports composable Julia API primitives (complex I/Q SOCP, Unser B-splines / O-MOMS3 / O-MOMS5, Thiran & WLS all-pass fractional delay, analytical Lagrange Farrow & arbitrary `L/M` polyphase windowed-sinc SRC, Keele near-field/far-field splicing, `ArbitraryPhaseCurve`/`ArbitraryPhaseBlend`, `TfsAndApodizing`, `CodegenRustDoubleSingle`, `MultistageCascade`, `MultistageDecimator`, `PsychoacousticNoiseShaper`, `decompose_minimum_excess_phase`, `compile_multirate_set`, and `PulseShapingAndPFB`: RRC, Nyquist $M$-th band, and DFT-PFB channelizers, see [`examples/sdr/`](examples/sdr/)); see the full **Declarative CLI vs. Julia Programmatic API** matrix in [`docs/architecture/contracts-and-interfaces.md`](docs/architecture/contracts-and-interfaces.md#3-declarative-cli-vs-julia-programmatic-api).

## 5. Quick Start

Requires Julia 1.11 or newer. Python 3 with `jsonschema` is only needed for the cross-language manifest check.

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'

# Check your local offline runtime environment (Julia, core solvers, temp dir, optional toolchains)
julia --project=. bin/phasecraft.jl --doctor
julia --project=. bin/phasecraft.jl --doctor --json

# What can it build? Is a recipe valid?
julia --project=. bin/phasecraft.jl --list-workflows
julia --project=. bin/phasecraft.jl --validate-recipe examples/recipes/frm_narrowband_lowpass.toml

# Loudspeaker: Linkwitz-Riley 24 dB/oct + Linkwitz transform + allpass, exported as rePhase-compatible files and code
julia --project=. bin/phasecraft.jl --recipe examples/recipes/loudspeaker_lr24_linkwitz.toml --out out/loudspeaker

# Decoupled magnitude + standalone pure-phase parametric EQ + LaTeX/PGFPlots report (ieee_en or abnt_ptbr)
julia --project=. bin/phasecraft.jl --recipe examples/recipes/pure_phase_and_magnitude_eq.toml --out out/phase_eq --latex --latex-style ieee_en
julia --project=. bin/phasecraft.jl --recipe examples/recipes/cic_compensation_ddc.toml --out out/cic --latex --latex-style abnt_ptbr
# Sharp lowpass by frequency-response masking
julia --project=. bin/phasecraft.jl --recipe examples/recipes/frm_narrowband_lowpass.toml --out out/frm

# Sample-rate conversion below -140 dB imaging, and a stable Cytomic SVF parametric EQ as no_std Rust
julia --project=. bin/phasecraft.jl --recipe examples/recipes/farrow_asrc_140db.toml --out out/farrow
julia --project=. bin/phasecraft.jl --recipe examples/recipes/cytomic_svf_peq_iir.toml --out out/svf

# Coordinated 3-way crossover & Bark WFIR room EQ (and programmatic SDR API scripts in examples/sdr/)
julia --project=. bin/phasecraft.jl --recipe examples/recipes/three_way_lr24_crossover.toml --out out/xo3 --latex --latex-style abnt_ptbr
julia --project=. bin/phasecraft.jl --recipe examples/recipes/bark_wfir_room_eq.toml --out out/wfir --latex
julia --project=. examples/sdr/rrc_pulse_shaping_sdr.jl
julia --project=. examples/sdr/pfb_channelizer_16ch.jl out/pfb16

# Check an emitted manifest (or the committed reference manifest in examples/manifests/) in Python
python3 scripts/verify_manifest_python.py examples/manifests/cic_compensation_ddc.manifest.json spec/dsp-coeff-manifest.schema.json

# Full test suite, as CI runs it
julia --project=. -e 'using Pkg; Pkg.test(; julia_args=["--check-bounds=yes"])'
```

See [`examples/recipes/README.md`](examples/recipes/README.md) for all 18 ready-to-run recipes covering all 6 canonical workflows (plus target-agnostic sparse FIR → `#![no_std]` Rust and `÷8` DS32 + 16-bit noise-shaped decimation), [`examples/sdr/`](examples/sdr/) for programmatic RRC/Nyquist/PFB scripts, and [`examples/manifests/`](examples/manifests/) for a pre-generated verified `v0.1.0` reference manifest.

Partial excess-phase correction from an OpenSoundMeter export (`saveTXT`, `saveCSV` or `saveFRD`):

```julia
using PhaseCraft.AcousticImporters, PhaseCraft.PhaseEngine
fs = 48_000.0
meas = load_measurement_auto("speaker_osm.txt")       # linear |γ| from OSM -> γ² on import
freqs = [(k - 1) * fs / 8192 for k in 1:4097]
item = osm_measurement_to_phase_evidence(meas, freqs, fs; bulk_delay_ms=4.25, alpha_policy=0.75)
op = compute_operator_c(freqs, fs, [item]; max_induced_gd_ms=1.0) # |H_C| = 1, bounded induced group delay
```

On memory-constrained machines (for example Termux on Android), set `JULIA_NUM_PRECOMPILE_TASKS=1` for the first precompilation.

### Run in GitHub Actions without installing Julia

You can compile and download a verified filter bundle (manifests, WAV/TXT, Rust, SystemVerilog, Amaranth, and LaTeX/PGFPlots reports — optionally compiled to PDF with Tectonic) directly from GitHub:

1. Open the **Actions** tab and select the **`compile-filter`** workflow ([`.github/workflows/compile-filter.yml`](.github/workflows/compile-filter.yml)).
2. Click **Run workflow**, choose any of the 18 official presets (or `custom_toml` and paste a valid TOML recipe), pick `emit_latex`, `latex_style` (`ieee_en` / `abnt_ptbr`) and `compile_latex_pdf`.
3. Inspect the metrics and SHA-256 hashes in the **Job Summary** and download the `phasecraft-<name>-artifacts` ZIP bundle.

## 6. Known Limits and Scalability Ceilings

### Scope and Non-Goals (1D-Only Boundary)

* **In scope:** offline design, fixed-point quantization, independent `BigFloat(256)` certification, and bit-exact code generation strictly for **one-dimensional (1D)** digital filters and filter banks (audio/electroacoustics, SDR/multirate, control, embedded/FPGA).
* **Out of scope (explicit non-goals):** multidimensional **2D and 3D** filters (image/video processing, spatio-temporal filters, 1D-to-2D mappings such as the **McClellan transformation**, and directional 2D/3D filter banks) are intentionally excluded from the core compiler to keep the mathematical scope, test surface, and certification contracts tightly bounded.
* **Open to forks and external extensions:** no technical or licensing restriction (`MPL-2.0` / `Apache-2.0`) prevents forks or downstream packages from building 2D/3D extensions on top of `PhaseCraft.jl`. Certified 1D Type-I linear-phase prototypes emitted by `PhaseCraft.jl` can be consumed directly as 1D prototypes for McClellan-type 2D transformations in external projects.

### Runtime, Algorithmic and Numerical Ceilings

* **Offline only.** Julia's garbage collector and the conic solvers never run inside real-time audio or SDR callbacks; what ships is a pre-quantized, hashed coefficient set.
* **Exact methods have ceilings, with automatic fallbacks.** `BigFloat(256)` Schur–Cohn certification up to 1024 taps, then the $O(N \log N)$ argument principle; full BMOA transient audits up to 512 taps; exact `HiGHS` FWL MILP is fast interactively up to $N \le 61$ (`AutoPlanner` hard ceiling: `81` taps), then `Clarabel` minimax LP plus CSD local search; KYP-SDP convex design is practical only up to about 120–200 taps, and there the formulation must be chosen by hand. The full table is in Section 10 of [`docs/literature/literature-review.md`](docs/literature/literature-review.md).
* **FRM savings are bounded** by roughly $\sqrt{\pi / (8\Delta\omega)}$ (2.5× at $\Delta\omega = 0.02\pi$); IFIR and FRM pay off only for narrow transitions.
* **Functional `0 LSB` simulation is not silicon timing closure.** `iverilog`, Amaranth simulation, `verilator --lint-only -Wall`, and Yosys `synth_xilinx -family xc7` verify functional bit-exactness and real Artix-7 cell inference (`DSP48E1`, `LUT`, `FF`), not place-and-route timing closure ($F_{\max}$, WNS/WHS, or routing congestion). The parallel `acc_comb` sum tree in `CodegenSystemVerilog.jl` is single-cycle combinational after `prod_reg`; it suits audio clock rates (`12.288 MHz` on `XC7A50T` in `experiments/fpga_bench/rtl/`), whereas high tap counts or `> 100 MHz` targets require pipelined adder trees or TDM folding (`export_fpga_sv_sparse_fir_tdm`) plus Vivado / `openXC7` STA sign-off.
* **Discrete-grid checks vs. continuous bounds vs. KYP-SDP synthesis.** Measuring a filter on a finite FFT grid ($\ge 8N$ points) is sampling, not a formal proof. The two continuous tools solve complementary tasks: **KYP-SDP** (`ConvexAutocorr.jl`; Dumitrescu, 2017; via `Clarabel + JuMP`, zero extra dependency) guarantees **grid-free global non-negativity** $R(\omega) \ge \epsilon$ while enforcing passband/stopband specs on a dense frequency grid at moderate orders ($N \approx 120\text{--}200$), whereas **`ContinuousBounds.jl`** (`bound_fir_band_continuous`, adaptive `certify_fir_stopband_continuous`) performs ***a posteriori* analytic verification** over every continuous $\omega \in [\omega_a, \omega_b]$ for **any** already-synthesized or quantized FIR of **any** order $N$ (1st-order phase-centered Lipschitz + 2nd-order Peano-kernel / Green's-function envelopes with Higham $\gamma_{4N}$ summation inflation, IEEE Std 754-2019 outward rounding, and adaptive `n_fft`; Davis, 1975; Higham, 2002; Rump, 2010; ABNT NBR 5891:2014 nominal reporting + outward-rounded decimal bounds via `summarize_continuous_bound`). BMOA (`OracleBMOA.jl`) is an operational diagnostic interface, not a formal proof system.
* **Global convex/minimax optimality vs. deterministic phase trade-offs.** `FilipRemez`, `ConvexAutocorr` (LP/SOCP/KYP-SDP), and `ComplexSOCP` deliver certified global minimax or convex optimality for their respective formulations. Mixed-phase policies (`mixed_tfs`, `ArbitraryPhaseBlend`, `apodizing`) are deterministic engineering trade-offs (non-convex under bilateral magnitude bounds), validated *a posteriori* by Gate 3 (`ContinuousBounds`, `BigFloat(256)` Schur–Cohn, and branch-invariant phase error).
* **Three-layer experimental bench separation.** Hardware and measurement claims are kept in three disjoint layers: (1) bit-exact digital equivalence (`0 LSB` in `iverilog`, Amaranth, `rustc`, and the ESP32-P4 Phase 1 UDP harness with empirical `mcycle` timing), (2) calibrated analog loopback against a bypass $H(z) = 1$ reference with JCGM GUM uncertainty reporting, and (3) acoustic loudspeaker/room measurements strictly as application demonstrations (outside the arithmetic equivalence proof).
* **Real acoustics vs. synthetic CI fixtures.** Excess-phase correction derived from one position holds only locally (Neely & Allen, 1979; Mourjopoulos, 1994), cannot unwrap across invalid gaps exceeding $\pi$, depends on low-frequency magnitude continuation (`0.12 rad` edge sensitivity in the synthetic fixture), and inherits OpenSoundMeter's 21-frame coherence ceiling. Real rooms add correlated early reflections, nonlinear driver distortion (which depresses coherence $\gamma^2$ where linear phase is still valid), off-axis pre-ringing, and gating truncation bias that synthetic CI fixtures do not model; physical validation on real transducers and hardware is tracked under [`experiments/fpga_bench/`](experiments/fpga_bench/).
* **Toolchain weight (Julia/TTFX) and `FFTL.jl` maturity trade-off.** Compiling filters locally requires Julia 1.11+ plus `JuMP`/`Clarabel`/`HiGHS`, with noticeable first-run precompilation latency (TTFX). Deployed runtime artifacts (`WAV`, `#![no_std]` Rust, SystemVerilog, C headers) have zero Julia dependency, and `.github/workflows/compile-filter.yml` builds bundles remotely without local installation. Replacing GPL `FFTW` with `FFTL.jl` (`v0.3.5`, 2026) trades a licensing constraint for a younger dependency; every `FFTL.jl` verification path is cross-checked in CI against the structurally independent butterfly-free `OracleBMOA.direct_bigfloat_dft` in `BigFloat(256)` (`< 1e-65` relative error for `BigFloat` FFTL, `< 1e-14` for `Float64`).
* **Full risk register:** [`docs/architecture/limitations-and-risks.md`](docs/architecture/limitations-and-risks.md).

## 7. AI-Assisted Development & Verification Boundaries

`FFTL.jl`, the FFT library this package builds on, was developed with a coding agent under domain-expert supervision (Knopp, 2026). `PhaseCraft.jl` follows a similar workflow: generative AI coding assistants accelerate implementation, refactoring, and test authoring, while architecture, layer boundaries, literature selection, numerical contracts, and verification criteria are set and audited by the author.

Automated checks catch **arithmetic, stability, and cross-target translation defects**, regardless of how code was drafted:

* independent `BigFloat(256)` references evaluated on exact quantized inputs, butterfly-free `direct_bigfloat_dft` cross-checks, analytic inter-sample FIR bounds (`ContinuousBounds.jl`), and BMOA diagnostic audits;
* complex-step derivative tests for hand-derived adjoints;
* bit-exact `0 LSB` simulation (Icarus Verilog, Amaranth), `verilator --lint-only -Wall`, Yosys `XC7` synthesis checks, and `rustc --edition=2024 -D warnings`;
* an independent Python verifier (`scripts/verify_manifest_python.py`) for JSON Schema and dual SHA-256 manifest hashes;
* primary-source metadata verification against Crossref, DataCite, and arXiv (`scripts/check_bib_sync.py`).

**What automated oracles do *not* replace:** If a conceptual or physical modeling mistake (for example, a phase sign convention, a coherence-noise assumption, or an acoustic measurement boundary condition) is shared by both the implementation and its synthetic tests, automated CI will still pass. Closing that gap requires independent human/domain review and physical bench measurements (`experiments/fpga_bench/`) — which is why `PhaseCraft.jl` remains at pre-release `v0.1.0` pending formal academic review.

## 8. Acknowledgements, Dependencies and Citation

`PhaseCraft.jl` stands on the work of others. In particular:

* **[`FFTL.jl`](https://github.com/JuliaMath/FFTL.jl)** (Knopp & FFTL.jl contributors, 2026; concept DOI [`10.5281/zenodo.24430374`](https://doi.org/10.5281/zenodo.24430374), pinned `v0.3.5` [`10.5281/zenodo.24732026`](https://doi.org/10.5281/zenodo.24732026); Knopp, 2026, [arXiv:2612.00427](https://arxiv.org/abs/2612.00427) benchmarking `v0.2.0` [`10.5281/zenodo.24430375`](https://doi.org/10.5281/zenodo.24430375)): every FFT in this package runs on it (spectral metrics, Kolmogorov factorization, the adjoints), with no FFTW.
* **[`JuMP`](https://github.com/jump-dev/JuMP.jl)** (Lubin et al., 2023), **[`Clarabel`](https://github.com/oxfordcontrol/Clarabel.jl)** (Goulart & Chen, 2026) and **[`HiGHS`](https://github.com/ERGO-Code/HiGHS)** (Huangfu & Hall, 2018): convex and mixed-integer filter design.
* **[`Sobol.jl`](https://github.com/JuliaMath/Sobol.jl):** deterministic low-discrepancy QMC sampling for `FIR_SYNTHESIS` (`sobol_qmc` / `sobol_refine`, paired with in-tree HSO hypervolume, IGD+, and MCDM consensus selection).
* **[`Optim.jl`](https://github.com/JuliaNLSolvers/Optim.jl)** (Mogensen & Riseth, 2018) and **[`ForwardDiff.jl`](https://github.com/JuliaDiff/ForwardDiff.jl)** (Revels, Lubin & Papamarkou, 2016): Direct DDSP.
* **[`DoubleFloats.jl`](https://github.com/JuliaMath/DoubleFloats.jl)** (extended precision) and **[`AllocCheck.jl`](https://github.com/JuliaLang/AllocCheck.jl)** (static allocation proofs).
* **[Open Sound Meter](https://github.com/psmokotnin/osm)** (Pavel Smokotnin): the measurement tool whose exports `AcousticImporters.jl` reads; its source defines the coherence and file format handled here. It is not a dependency.
* **rePhase** (third-party FIR phase/EQ tool): `PhaseCraft.jl` is an independent project with no affiliation with or endorsement from the author of rePhase. References to rePhase denote export file-format interoperability (WAV, ASCII TXT, raw BIN, and C header layouts) only; it is not a dependency.

Full references: [`docs/references/bibliography.md`](docs/references/bibliography.md) (146 verified entries) and the synchronized BibTeX database [`docs/references/phasecraft.bib`](docs/references/phasecraft.bib) ready for `abntex2` and `biblatex-abnt`.

**How to cite.** [`CITATION.cff`](CITATION.cff) holds the citation metadata (GitHub shows it under "Cite this repository"). Please also cite `FFTL.jl` and the solvers your results depend on.

```bibtex
@software{phasecraft_jl,
  title   = {{PhaseCraft.jl}: offline compilation and certification of digital filters},
  author  = {Barbosa, Salatiel Mangabeira},
  version = {0.1.0},
  year    = {2026},
  url     = {https://github.com/SalatielBM22/PhaseCraft.jl},
  license = {MPL-2.0}
}

@software{fftl_jl,
  title   = {{FFTL.jl}: Fastest Fourier Transform in L{\"u}beck},
  author  = {Knopp, Tobias and {FFTL.jl contributors}},
  version = {0.3.5},
  year    = {2026},
  doi     = {10.5281/zenodo.24732026},
  note    = {Concept DOI (all versions): 10.5281/zenodo.24430374},
  url     = {https://github.com/JuliaMath/FFTL.jl}
}

@misc{knopp2026faster,
  title         = {Faster than the West: agentic engineering of a portable fast Fourier transform},
  author        = {Knopp, Tobias},
  year          = {2026},
  eprint        = {2612.00427},
  archivePrefix = {arXiv},
  primaryClass  = {cs.MS},
  doi           = {10.48550/arXiv.2612.00427}
}
```

## 9. Licensing and Repository Layout

Code (`src/`, `bin/`, `scripts/`, `test/`) is `MPL-2.0`. Documentation, schemas, recipes and `CITATION.cff` are `Apache-2.0` (Copyright © 2026 `SalatielBM22`; see [`LICENSING.md`](LICENSING.md), [`CLA.md`](CLA.md), and `REUSE.toml`). There is no GPL code and no FFTW dependency.

* `src/` — the compiler, in layers: `core/`, `io/`, `solvers/`, `phase/`, `multirate/`, `quantize/`, `optimize/`, `verify/`, `analysis/`, `export/`, `diff/`, `cli/`.
* `bin/phasecraft.jl` — command-line entry point.
* `spec/` — JSON schemas for the coefficient manifest and for recipes.
* `examples/recipes/` — 18 ready-to-run recipes covering all 6 canonical CLI workflows ([`examples/recipes/README.md`](examples/recipes/README.md)).
* `examples/sdr/` — programmatic Julia scripts for RRC/Nyquist pulse shaping and 16-channel DFT-PFB channelizers ([`examples/sdr/README.md`](examples/sdr/README.md)).
* `examples/manifests/` — pre-generated, verified `v0.1.0` reference coefficient manifest.
* `test/` — unit, oracle, cross-language and RTL simulation tests.
* `scripts/` — Python manifest verifier, Markdown/MathJax linter, BibTeX sync checker, ABNT plot renderers, and reproducible reference case-study bundle (`reproduce_case_studies.sh`).
* `docs/` — architecture, decision records, literature review, bibliography, and CI overview ([`docs/ci.md`](docs/ci.md)).
