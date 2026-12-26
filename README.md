<!-- SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22 -->
<!-- SPDX-License-Identifier: Apache-2.0 -->

# PhaseCraft.jl

[![CI](https://github.com/SalatielBM22/PhaseCraft.jl/actions/workflows/ci.yml/badge.svg)](https://github.com/SalatielBM22/PhaseCraft.jl/actions/workflows/ci.yml)
![Julia 1.11+](https://img.shields.io/badge/Julia-1.11%2B-9558B2?logo=julia&logoColor=white)
[![License: MPL-2.0 / Apache-2.0](https://img.shields.io/badge/License-MPL--2.0%20%2F%20Apache--2.0-blue.svg)](LICENSING.md)
[![FFT: FFTL.jl (MIT)](https://img.shields.io/badge/FFT-FFTL.jl%20%28MIT%2C%20zero%20FFTW%29-2ea44f.svg)](https://github.com/JuliaMath/FFTL.jl)

**A filter designed in `Float64` is not the filter that runs.**

`PhaseCraft.jl` (`v0.1.0`, pre-release) is an offline, deterministic **post-quantization certification compiler** for 1D digital filters. Given a declarative TOML contract, it synthesizes fixed-point or extended-precision coefficients, **certifies continuously over every $\omega \in [\omega_a, \omega_b]$ with outward-rounded analytic envelopes** (not just on an FFT grid) that the **quantized** taps $h_Q$ still satisfy stopband and exact $L_1$ accumulator bounds, seals them in a dual-SHA-256 manifest, and emits bit-exact (`0 LSB`) code for `#![no_std]` Rust, IEEE Std 1800-2017 SystemVerilog, and Amaranth HDL. If any check fails, `ExportGate` blocks emission and writes zero bytes.

## Certified Core vs. Applications & Extensions

| Scope | Workflows / Modules | Verification & Emission Pipeline |
| :--- | :--- | :--- |
| **Certified Core** *(primary thesis)* | `FIR_SYNTHESIS` & `MULTIRATE_FIR` (quantized 1D FIR, half-band, CIC+comp, IFIR/FRM, multistage cascades) | Full pipeline: Contract $\to$ Deterministic synthesis $\to$ response audit by topology (below) + exact `BigInt` $L_1$ accumulator bound + Schur–Cohn / BMOA $\to$ Fail-closed `ExportGate` $\to$ Manifest `v0.1.0` + `0 LSB` Rust / SystemVerilog / Amaranth.<br/>• FIR single-stage / half-band / IFIR-eq / FRM-eq $\to$ **continuous post-quantization bound (`ContinuousBounds.jl`) on $h_Q$** (stopband + passband)<br/>• Multistage cascades (`×2..×32` / `÷2..÷32`) $\to$ **composite `BigFloat(256)` cascade audit** (discrete grid, quantized taps; with `DS32`, design taps for the Rust and `Q1.31` taps for the manifest)<br/>• `CIC+comp` $\to$ **composite `Float64`-grid cascade check** on the quantized taps + `telemetry_only` isolated FIR bound |
| **Applications & Extensions** *(reuse contract)* | `FRACTIONAL_DELAY` (Farrow, Thiran, WLS all-pass, O-MOMS5), `ACOUSTIC_WORKBENCH` (FIR banks & multi-way crossovers), `IIR_SYNTHESIS` (polar SOS / Cytomic TPT SVF + `IIRFixedPointAudit`), `WARPED_FIR` (Bark/ERB $A_\lambda(z)$), `PsychoacousticNoiseShaper` (PCM error-feedback only; 1-bit $\Sigma\Delta$/DSD out of scope) | Same TOML front-end and `BigFloat(256)` / `Int128` verification; Farrow and acoustic FIR banks share the `0 LSB` Rust/RTL lowering, while recursive, warped, and spline extensions emit Rust / WAV / JSON / LaTeX outside the default FIR-RTL continuous-bound pipeline |

## Quick Start

Requires Julia 1.11+ (`--project=.`) and Python 3 (`jsonschema`, `numpy`). Optional toolchains (`rustc`, `verilator`, `iverilog`, `yosys`, `amaranth`) are audited via `doctor` (set `JULIA_NUM_PRECOMPILE_TASKS=1` on low-RAM hosts; or run remotely without local Julia via [`.github/workflows/compile-filter.yml`](.github/workflows/compile-filter.yml)).

```bash
git clone https://github.com/SalatielBM22/PhaseCraft.jl.git && cd PhaseCraft.jl
julia --project=. -e 'using Pkg; Pkg.instantiate()'

# 1. Specify: a TOML recipe holds the requirements; check it before designing
julia --project=. bin/phasecraft.jl check examples/recipes/low_delay_socp_lowpass.toml
# 2. Compile: design, quantize, verify and export (low-delay FIR in Q1.17, Rust and SystemVerilog)
julia --project=. bin/phasecraft.jl compile examples/recipes/low_delay_socp_lowpass.toml --out out_demo --no-plots
# 3. Verify the delivered coefficients, without the recipe
julia --project=. bin/phasecraft.jl verify out_demo/low_delay_socp_lowpass.manifest.json

# With figures (Bode, frequency response, impulse/ETC, step, poles and zeros, sparsity, Pareto) in PDF, SVG and PNG
julia --project=plots -e 'using Pkg; Pkg.instantiate()'
julia --project=plots bin/phasecraft.jl compile examples/recipes/low_delay_socp_lowpass.toml --out out_demo

# Second, independent implementation: check the SHA-256 manifest, L1 accumulator bound, and emitted Rust
python3 scripts/verify_manifest_python.py out_demo/low_delay_socp_lowpass.manifest.json spec/dsp-coeff-manifest.schema.json
rustc --edition=2024 --crate-type=lib -D warnings -o out_demo/fir.rlib out_demo/low_delay_socp_lowpass_fir.rs
```

`out_demo/` contains the sealed `*.manifest.json`, companion `*_report.json` (with `continuous_post_quantization_bound` and `continuous_passband_bound` evaluated on `quantized_manifest_taps`), `#![no_std]` Rust (`*_fir.rs`), IEEE Std 1800-2017 SystemVerilog (`*_pkg.sv`, `*_fir.sv`), and `.mem`/`.coe` ROM images. Run `bin/phasecraft.jl workflows` or `bin/phasecraft.jl doctor` to inspect all 6 workflows and local toolchains.

The same flow from Julia, with the whole public API:

```julia
using PhaseCraft

run_doctor()                                   # environment and toolchains
list_workflows()                               # what a recipe can ask for
check_recipe("filter.toml")                    # specification: schema and allowed options
compile_recipe("filter.toml", "out"; render_plots=false) # design, quantize, verify, export
verify_manifest("out/filter.manifest.json")    # delivered coefficients
```

`compile_recipe` stops with an error, and delivers no filter, when the design misses the limits of the recipe. The building blocks stay available by module, for example `PhaseCraft.FilipRemez.design_remez_lowpass`.

## Pipeline & Verified CI Snapshot

```mermaid
flowchart LR
  C["TOML Contract<br/>(JSON Schema 2020-12)"] --> S["Deterministic Synthesis<br/>(Remez · WLS · Convex · Multirate)"]
  S --> Q["Quantize h_Q & Certify<br/>(ContinuousBounds · L1 · BigFloat-256)"]
  Q --> G{"ExportGate<br/>(Fail-Closed)"}
  G -- "PASS" --> E["Manifest v0.1.0 (SHA-256)<br/>Rust no_std · SV · Amaranth · LaTeX"]
  G -- "FAIL" --> X["Blocked (0 bytes written)"]
```

Every push runs `Pkg.test` (`--check-bounds=yes`), 18 schema-validated recipes, independent Python manifest verification, `verilator --lint-only -Wall`, `iverilog` + Amaranth `0 LSB` simulation, Yosys Artix-7 (`xc7`) synthesis, and `rustc --edition=2024 -D warnings` (full 21-case synthetic regression & Yosys `xc7` tables in [`docs/ci.md`](docs/ci.md)):

| Case (Verified in CI / `Pkg.test`) | Quantized Realization | Post-Quantization Certificate / Hardware Evidence |
| :--- | :--- | :--- |
| `low_delay_socp_lowpass.toml` | `Q1.17`, `N = 61`, delay 18 samples | Continuous stopband: `-52.48 dB` nominal / **`-52.35 dB` outward upper bound**; passband gate `certified_pass`: ripple `0.0407 dB` nominal / **`0.0408 dB` upper bound** ≤ `0.1 dB`; Yosys `xc7`: `59 DSP48E1` (Yosys inference over `N = 61`), `944 LUTs`, `1 024 FFs` |
| `half_band_decimator.toml` | `Q1.17`, `N = 31`, exact half-band zeros | Continuous stopband: `-57.31 dB` nominal / **`-57.28 dB` outward upper bound**; passband gate `certified_pass`: ripple `0.0236 dB` nominal / **`0.0236 dB` upper bound** ≤ `0.1 dB`; Yosys `xc7`: `8 DSP48E1`, `91 LUTs`, `526 FFs` |
| `cic_compensation_ddc.toml` | `Q2.16`, `R = 16`, `N_cic = 5`, `N_comp = 31` | `0 LSB` parity (`iverilog`, Amaranth, `rustc`); Yosys `xc7`: `16 DSP48E1`, `132 LUTs`, `491 FFs`. The CIC cascade is audited on the composite grid; the continuous report of the isolated FIR is `telemetry_only` |
| `ExportGate` adversarial (`Q1.7` vs. `-60 dB`) | Intentionally coarse taps | **Blocked (`ProductionExportBlockedError`)**: `-27.87 dB` continuous upper bound, zero bytes emitted |

*IFIR/FRM:* the reported `1.9×–3.3×` multiplier reduction refers to the staged factorization. The current RTL emitter instantiates the equivalent single-stage FIR (`manifest bank = equivalent single-stage taps`), so the emitted RTL does not realize that saving.

## Validation Status & Known Boundaries

| Layer | Current Status (`v0.1.0`) | Scope & Honest Limit |
| :--- | :--- | :--- |
| **1. Internal & Cross-Tool Verification** | **Automated in CI** | `BigFloat(256)` oracles, `ContinuousBounds.jl` (Peano/Lipschitz + Higham $\gamma_{4N}$ + IEEE Std 754-2019 outward rounding), `0 LSB` RTL/Rust simulation, Yosys `xc7` cell inference, `155` synced references (`111` verified DOIs). |
| **2. External Baselines (`scipy.signal`)** | **Measured** ([run `51711458935`](https://github.com/SalatielBM22/PhaseCraft.jl/actions/runs/51711458935)) | `PhaseCraft.jl` vs. `scipy.signal` under the same `Q1.23` `ContinuousBounds` + Schur–Cohn ruler (table below; all 6 cases in [`experiments/baselines/`](experiments/baselines/README.md)). Synthesis time favors SciPy in every case. |
| **3. Physical Silicon & Analog/Acoustic Bench** | **Planned / staged** ([`esp32p4_hil/`](experiments/esp32p4_hil/README.md), [`fpga_bench/`](experiments/fpga_bench/README.md)) | Strictly separated into 3 layers: (1) digital `0 LSB` + `mcycle` profiling on ESP32-P4 and P&R timing closure ($F_{\max}$/WNS via Vivado/`openXC7`), (2) analog loopback calibrated by $H(z) = 1$ bypass with GUM uncertainty, (3) acoustics as application demo only. |

**External baseline** (`ubuntu-latest`, Linux x86_64; `PhaseCraft.jl v0.1.0` on Julia `1.11.9` vs. `scipy.signal v1.18.1` / NumPy `2.5.5`; `Q1.23` taps; stopband nominal / continuous upper bound):

| Case | `PhaseCraft.jl` (dB) | `scipy.signal` (dB) | Post-quantization structure | Median synthesis, PC vs. SciPy |
| :--- | ---: | ---: | :--- | ---: |
| `lpf_minimax_65` | `-68.05 / -67.94` | `-68.02 / -67.91` | `minAcc = 48` bits for both | `6.39` vs. `0.14 ms` |
| `minphase_pd_63` | `-93.30 / -93.04` | `-94.35 / -94.04` | PC `strictly_minimum_phase` (`max_k = 0.7692`); SciPy `non_minimum_phase` (`max_k = 1.7801`) | `8.75` vs. `1.74 ms` |
| `halfband_decim_31` | `-57.37 / -57.34` | `-57.33 / -57.30` | exact structural zeros: PC `14/14`, SciPy `0/14` | `1.13` vs. `0.09 ms` |

Independent cross-check: NumPy (`pocketfft`) and `FFTL.jl` differ by at most `4.556e-11 dB` over the 5 `PhaseCraft.jl` designs, including the 2 narrow HPFs. On 600 random quantized FIRs, `ContinuousBounds` had **0 envelope violations**, while the discrete `8N` grid, even with the exact band edges added, fell below the true stopband peak in **507/600** (49 by more than `0.1 dB`, worst case `0.62 dB`) ([method and data](experiments/baselines/README.md#certification-benchmark-600-filters)).

*Minimum-phase comparison:* `PhaseCraft.jl` applies a `-100 dB` positive-definite (PD) lift before factoring; out of the box, `scipy.signal.minimum_phase` does not. Its equiripple zeros therefore sit at $|z| = 1$ and escape by only about `0.1%` after `Q1.23` rounding, which is enough to break strict Schur–Cohn. The `minphase_pd_63_lifted` case gives SciPy the same lift; with it, SciPy is strictly minimum phase too ([details](experiments/baselines/README.md#minimum-phase-parity-with-and-without-the-pd-lift)).

* **Explicit boundaries:** Strictly **1D offline** compilation (2D/3D McClellan transforms and real-time Julia callbacks are out of scope). `FilipRemez`, `ConvexAutocorr` (LP/KYP-SDP), and `ComplexSOCP` solve convex/minimax formulations, whereas mixed-phase policies (`mixed_tfs`, `apodizing`, `ArbitraryPhaseBlend`) are deterministic trade-offs certified *a posteriori*. `AutoPlanner` is a deterministic budget-guided selector, not a global optimal planner. `OracleBMOA` adapts Jiang et al. (2026) as an operational diagnostic interface, not a formal proof system. Full ceilings and acoustic limits: [`docs/architecture/limitations-and-risks.md`](docs/architecture/limitations-and-risks.md).
* **AI-assisted development disclosure:** Code and documentation were developed with AI coding agents under human engineering direction, bounded by automated `BigFloat(256)` oracles, continuous envelopes, `0 LSB` RTL/Rust checks, and verified primary literature. Automated oracles catch arithmetic and contract regressions; they do not replace independent external benchmarks or physical silicon measurements.

## Documentation Map

| Topic | Location |
| :--- | :--- |
| Architecture layers, 4 orthogonal axes & ADRs | [`docs/architecture/overview.md`](docs/architecture/overview.md) · [`docs/adr/0001`](docs/adr/0001-modular-ports-and-adapters-compiler-architecture.md) · [`0002`](docs/adr/0002-contract-first-dsp-coeff-manifest-v0-parity.md) · [`0003`](docs/adr/0003-convex-solvers-bigfloat-oracles-and-bmoa-metrology.md) |
| Contracts, 6 workflows, schemas & CLI vs. API | [`docs/architecture/contracts-and-interfaces.md`](docs/architecture/contracts-and-interfaces.md) · [`spec/README.md`](spec/README.md) |
| Invariants, solver budgets, limits & glossary | [`docs/architecture/variants-and-invariants.md`](docs/architecture/variants-and-invariants.md) · [`docs/architecture/limitations-and-risks.md`](docs/architecture/limitations-and-risks.md) · [`docs/architecture/glossary.md`](docs/architecture/glossary.md) |
| Literature review & synced bibliography (`157` entries, `112` DOIs) | [`docs/literature/literature-review.md`](docs/literature/literature-review.md) · [`docs/references/bibliography.md`](docs/references/bibliography.md) · [`docs/references/phasecraft.bib`](docs/references/phasecraft.bib) |
| CI gates, full regression tables, toolchains & recipes | [`docs/ci.md`](docs/ci.md) · [`docs/references/languages-and-toolchains.md`](docs/references/languages-and-toolchains.md) · [`examples/recipes/README.md`](examples/recipes/README.md) · [`examples/sdr/README.md`](examples/sdr/README.md) |
| External baselines & hardware-in-the-loop benches | [`experiments/baselines/README.md`](experiments/baselines/README.md) · [`experiments/esp32p4_hil/README.md`](experiments/esp32p4_hil/README.md) · [`experiments/fpga_bench/README.md`](experiments/fpga_bench/README.md) |

## Licensing, Dependencies & Citation

* **Permissive, zero-FFTW stack:** Built on MIT-licensed [`FFTL.jl`](https://github.com/JuliaMath/FFTL.jl) (`v0.3.5`, DOI [`10.5281/zenodo.24732026`](https://doi.org/10.5281/zenodo.24732026); Knopp, 2026), `Clarabel.jl` (`Apache-2.0`), and `HiGHS.jl` (`MIT`), with zero `FFTW`/`GPL` dependencies. Independent project with no affiliation with rePhase or Open Sound Meter (file-format interoperability only; details and full BibTeX in [`docs/references/languages-and-toolchains.md`](docs/references/languages-and-toolchains.md#4-interoperability-notes--citation)).
* **REUSE-compliant licensing (`reuse lint` in CI):** Compiler source (`src/`, `bin/`, `scripts/`, `test/`) under **MPL-2.0**; documentation, schemas, and recipes under **Apache-2.0**; generated RTL under **CERN-OHL-W-2.0** (configurable via `[export].spdx_license`). See [`LICENSING.md`](LICENSING.md), [`REUSE.toml`](REUSE.toml), [`LICENSES/`](LICENSES/), [`CLA.md`](CLA.md), and [`CONTRIBUTING.md`](CONTRIBUTING.md).
* **Citation:** Use GitHub's *"Cite this repository"* button or [`CITATION.cff`](CITATION.cff) (Salatiel Mangabeira Barbosa, `v0.1.0`).
