<!-- SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22 -->
<!-- SPDX-License-Identifier: Apache-2.0 -->

# PhaseCraft.jl

[![CI](https://github.com/SalatielBM22/PhaseCraft.jl/actions/workflows/ci.yml/badge.svg)](https://github.com/SalatielBM22/PhaseCraft.jl/actions/workflows/ci.yml)
![Julia 1.11+](https://img.shields.io/badge/Julia-1.11%2B-9558B2?logo=julia&logoColor=white)
[![License: MPL-2.0 / Apache-2.0](https://img.shields.io/badge/License-MPL--2.0%20%2F%20Apache--2.0-blue.svg)](LICENSING.md)
[![FFT: FFTL.jl (MIT)](https://img.shields.io/badge/FFT-FFTL.jl%20%28MIT%2C%20zero%20FFTW%29-2ea44f.svg)](https://github.com/JuliaMath/FFTL.jl)

**A filter designed in `Float64` is not the filter that runs.**

`PhaseCraft.jl` (`v0.1.0`, pre-release) is an offline, deterministic **post-quantization certification compiler** for 1D digital filters. Given a declarative TOML contract, it synthesizes fixed-point or extended-precision coefficients, **proves continuously over every $\omega \in [\omega_a, \omega_b]$** (not just on an FFT grid) that the **quantized** taps $h_Q$ still satisfy stopband and exact $L_1$ accumulator bounds, seals them in a dual-SHA-256 manifest, and emits bit-exact (`0 LSB`) code for `#![no_std]` Rust, IEEE Std 1800-2017 SystemVerilog, and Amaranth HDL. If any check fails, `ExportGate` blocks emission and writes zero bytes.

## Certified Core vs. Architectural Extensions

| Scope | Workflows / Modules | Verification & Emission Pipeline |
| :--- | :--- | :--- |
| **Certified Core** *(primary thesis)* | `FIR_SYNTHESIS` (FilipRemez Types I–IV, WLS-QR, Convex LP/KYP-SDP, Complex SOCP, HiGHS MILP/CSD), `MULTIRATE_FIR` (Half-Band, CIC+comp, IFIR/FRM, $\times 2\dots\times 32$ / $\div 2\dots\div 32$), `FRACTIONAL_DELAY` (Modified/Transposed Farrow), `ACOUSTIC_WORKBENCH` (FIR banks) | Full pipeline: Contract $\to$ Deterministic synthesis $\to$ **Continuous post-quantization bound (`ContinuousBounds.jl`) on $h_Q$** (single-stage FIR / half-band / IFIR / FRM / phase-policy) or composite `BigFloat(256)` cascade audit + exact `BigInt` $L_1$ accumulator bound + Schur–Cohn / BMOA $\to$ Fail-closed `ExportGate` $\to$ Manifest `v0.1.0` + `0 LSB` Rust / SystemVerilog / Amaranth |
| **Extensions** *(reuse contract)* | `IIR_SYNTHESIS` (polar SOS / Cytomic TPT SVF + `IIRFixedPointAudit`), `WARPED_FIR` (Bark/ERB $A_\lambda(z)$), analytical fractional-delay interpolators (`Thiran`, `WLS all-pass`, `O-MOMS5`), `PsychoacousticNoiseShaper` (PCM error-feedback only; 1-bit $\Sigma\Delta$/DSD out of scope), acoustic/room utilities | Same TOML front-end and dedicated `BigFloat(256)` / `Int128` verification, exported to Rust / JSON / WAV / LaTeX; outside the default FIR-RTL continuous-bound pipeline |

## Quick Start

Requires Julia 1.11+ (`--project=.`) and Python 3 (`jsonschema`, `numpy`). Optional toolchains (`rustc`, `verilator`, `iverilog`, `yosys`, `amaranth`) are audited via `--doctor` (set `JULIA_NUM_PRECOMPILE_TASKS=1` on low-RAM hosts; or run remotely without local Julia via [`.github/workflows/compile-filter.yml`](.github/workflows/compile-filter.yml)).

```bash
git clone https://github.com/SalatielBM22/PhaseCraft.jl.git && cd PhaseCraft.jl
julia --project=. -e 'using Pkg; Pkg.instantiate()'

# 1. Validate and compile an official recipe (SOCP low-delay FIR -> Q1.23 + Rust + SystemVerilog)
julia --project=. bin/phasecraft.jl --validate-recipe examples/recipes/low_delay_socp_lowpass.toml
julia --project=. bin/phasecraft.jl --recipe examples/recipes/low_delay_socp_lowpass.toml --out out_demo --no-plots

# 2. Independently verify the SHA-256 manifest, L1 accumulator bound, and emitted Rust
python3 scripts/verify_manifest_python.py out_demo/low_delay_socp_lowpass.manifest.json spec/dsp-coeff-manifest.schema.json
rustc --edition=2024 --crate-type=lib -D warnings -o out_demo/fir.rlib out_demo/low_delay_socp_lowpass_fir.rs
```

`out_demo/` contains the sealed `*.manifest.json`, companion `*_report.json` (with `continuous_post_quantization_bound` evaluated on `quantized_manifest_taps`), `#![no_std]` Rust (`*_fir.rs`), IEEE Std 1800-2017 SystemVerilog (`*_pkg.sv`, `*_fir.sv`), and `.mem`/`.coe` ROM images. Run `bin/phasecraft.jl --list-workflows` or `--doctor` to inspect all 6 canonical workflows and local toolchains.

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
| `low_delay_socp_lowpass.toml` | `Q1.23`, `N = 59` | Continuous stopband: `-52.48 dB` nominal / **`-52.35 dB` outward upper bound**; Yosys `xc7`: `59 DSP48E1`, `944 LUTs`, `1 024 FFs` |
| `half_band_decimator.toml` | `Q1.23`, exact half-band zeros | Continuous stopband: `-57.31 dB` nominal / **`-57.28 dB` outward upper bound**; Yosys `xc7`: `8 DSP48E1`, `91 LUTs`, `526 FFs` |
| `cic_compensation_ddc.toml` | `Q1.17`, `R = 8`, `N_cic = 4` | `0 LSB` parity (`iverilog`, Amaranth, `rustc`); Yosys `xc7`: `16 DSP48E1`, `132 LUTs`, `491 FFs` |
| `ExportGate` adversarial (`Q1.7` vs. `-60 dB`) | Intentionally coarse taps | **Blocked (`ProductionExportBlockedError`)**: `-27.87 dB` continuous upper bound, zero bytes emitted |
| Rust Double-Single (`f32+f32`, `-C opt-level=3`) | Dekker/Knuth/Joldes `no_std` | `-282.74 dB` RMS vs. `BigFloat(256)` (`145.45 dB` below `f32`, max error `7.60e-15`) |

## Validation Status & Known Boundaries

| Layer | Current Status (`v0.1.0`) | Scope & Honest Limit |
| :--- | :--- | :--- |
| **1. Internal & Cross-Tool Verification** | **Automated in CI** | `BigFloat(256)` oracles, `ContinuousBounds.jl` (Peano/Lipschitz + Higham $\gamma_{4N}$ + IEEE Std 754-2019 outward rounding), `0 LSB` RTL/Rust simulation, Yosys `xc7` cell inference, `146` synced references (`104` verified DOIs). |
| **2. External Baselines (`scipy.signal`)** | **Harness ready** ([`experiments/baselines/`](experiments/baselines/README.md)) | Reproducible `PhaseCraft.jl` vs. `scipy.signal` harness under the same `Q1.23` `ContinuousBounds` + Schur–Cohn ruler; full external tables pending Linux/WSL2 execution. |
| **3. Physical Silicon & Analog/Acoustic Bench** | **Planned / staged** ([`esp32p4_hil/`](experiments/esp32p4_hil/README.md), [`fpga_bench/`](experiments/fpga_bench/README.md)) | Strictly separated into 3 layers: (1) digital `0 LSB` + `mcycle` profiling on ESP32-P4 and P&R timing closure ($F_{\max}$/WNS via Vivado/`openXC7`), (2) analog loopback calibrated by $H(z) = 1$ bypass with GUM uncertainty, (3) acoustics as application demo only. |

* **Explicit boundaries:** Strictly **1D offline** compilation (2D/3D McClellan transforms and real-time Julia callbacks are out of scope). `FilipRemez`, `ConvexAutocorr` (LP/KYP-SDP), and `ComplexSOCP` solve convex/minimax formulations, whereas mixed-phase policies (`mixed_tfs`, `apodizing`, `ArbitraryPhaseBlend`) are deterministic trade-offs certified *a posteriori*. `AutoPlanner` is a deterministic budget-guided selector, not a global optimal planner. `OracleBMOA` adapts Jiang et al. (2026) as an operational diagnostic interface, not a formal proof system. Full ceilings and acoustic limits: [`docs/architecture/limitations-and-risks.md`](docs/architecture/limitations-and-risks.md).
* **AI-assisted development disclosure:** Code and documentation were developed with AI coding agents under human engineering direction, bounded by automated `BigFloat(256)` oracles, continuous envelopes, `0 LSB` RTL/Rust checks, and verified primary literature. Automated oracles catch arithmetic and contract regressions; they do not replace independent external benchmarks or physical silicon measurements.

## Documentation Map

| Topic | Location |
| :--- | :--- |
| Architecture layers, 4 orthogonal axes & ADRs | [`docs/architecture/overview.md`](docs/architecture/overview.md) · [`docs/adr/0001`](docs/adr/0001-modular-ports-and-adapters-compiler-architecture.md) · [`0002`](docs/adr/0002-contract-first-dsp-coeff-manifest-v0-parity.md) · [`0003`](docs/adr/0003-convex-solvers-bigfloat-oracles-and-bmoa-metrology.md) |
| Contracts, 6 canonical workflows, schemas & CLI vs. API | [`docs/architecture/contracts-and-interfaces.md`](docs/architecture/contracts-and-interfaces.md) · [`spec/README.md`](spec/README.md) |
| Invariants, solver budgets, limits & glossary | [`docs/architecture/variants-and-invariants.md`](docs/architecture/variants-and-invariants.md) · [`docs/architecture/limitations-and-risks.md`](docs/architecture/limitations-and-risks.md) · [`docs/architecture/glossary.md`](docs/architecture/glossary.md) |
| Literature review & synced bibliography (`146` entries, `104` DOIs) | [`docs/literature/literature-review.md`](docs/literature/literature-review.md) · [`docs/references/bibliography.md`](docs/references/bibliography.md) · [`docs/references/phasecraft.bib`](docs/references/phasecraft.bib) |
| CI gates, full regression tables, toolchains & recipes | [`docs/ci.md`](docs/ci.md) · [`docs/references/languages-and-toolchains.md`](docs/references/languages-and-toolchains.md) · [`examples/recipes/README.md`](examples/recipes/README.md) · [`examples/sdr/README.md`](examples/sdr/README.md) |
| External baselines & hardware-in-the-loop benches | [`experiments/baselines/README.md`](experiments/baselines/README.md) · [`experiments/esp32p4_hil/README.md`](experiments/esp32p4_hil/README.md) · [`experiments/fpga_bench/README.md`](experiments/fpga_bench/README.md) |

## Licensing, Dependencies & Citation

* **Permissive, zero-FFTW stack:** Built on MIT-licensed [`FFTL.jl`](https://github.com/JuliaMath/FFTL.jl) (`v0.3.5`, DOI [`10.5281/zenodo.24732026`](https://doi.org/10.5281/zenodo.24732026); Knopp, 2026), `Clarabel.jl` (`Apache-2.0`), and `HiGHS.jl` (`MIT`), with zero `FFTW`/`GPL` dependencies. Independent project with no affiliation with rePhase or Open Sound Meter (file-format interoperability only; details and full BibTeX in [`docs/references/languages-and-toolchains.md`](docs/references/languages-and-toolchains.md#4-interoperability-notes--citation)).
* **REUSE-compliant licensing:** Compiler source (`src/`, `bin/`, `scripts/`, `test/`) under **MPL-2.0**; documentation, schemas, and recipes under **Apache-2.0**; generated RTL under **CERN-OHL-W-2.0** (configurable via `[export].spdx_license`). See [`LICENSING.md`](LICENSING.md), [`REUSE.toml`](REUSE.toml), [`CLA.md`](CLA.md), and [`CONTRIBUTING.md`](CONTRIBUTING.md).
* **Citation:** Use GitHub's *"Cite this repository"* button or [`CITATION.cff`](CITATION.cff) (Salatiel Mangabeira Barbosa, `v0.1.0`).
