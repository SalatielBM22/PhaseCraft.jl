<!-- SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22 -->
<!-- SPDX-License-Identifier: Apache-2.0 -->

# Languages, Toolchains, and Verified Package Ecosystem

All dependencies of `PhaseCraft` are permissively licensed (`MIT`, `Apache-2.0`, `BSD-2/3-Clause`, `PSF`) with **zero `GPL`/`AGPL`** libraries.

## 1. Runtime & Verification Toolchains

| Toolchain | Version / Profile | Role | Notes |
| :--- | :--- | :--- | :--- |
| **Julia** | `1.11.4+` (`aarch64-linux-gnu` / `x86_64-linux-gnu`) | Offline FIR compiler, conic/MILP solvers, `BigFloat(256)` golden oracles, MOO/MCDM, `ManifestV0Exporter` | On Termux/Android glibc hosts, run via `JULIA_NUM_PRECOMPILE_TASKS=1` (unset `LD_PRELOAD`) to avoid Android LMKD OOM kills during parallel precompilation. |
| **Python 3** | `3.11+` (`jsonschema`, `amaranth`; `numpy` for the bench scripts) | Cross-language `dsp-coeff-manifest.schema.json` verification (`scripts/verify_manifest_python.py`), recipe schema validation, and Amaranth HDL codegen (`CodegenAmaranth.jl`) | Guarantees byte-for-byte SHA-256 parity (`ensure_ascii=True`) between the Julia exporter and Python / Amaranth readers of the manifest. **CI-enforced:** `amaranth` is installed in CI and the generated Amaranth FIR is simulated against the Julia `0 LSB` reference. |
| **Rust (`rustc`)** | Edition `2024` (MSRV $\ge 1.93$, `#![no_std]`, `#![forbid(unsafe_code)]`) | Drop-in fixed-point FIR/Farrow & coefficient crate generation (`CodegenRust.jl`) and Direct DDSP SOS / Cytomic SVF modules (`DiffIIRBiquads.export_sos_rust_const`) | Verified via `rustc --edition=2024 --crate-type=lib -D warnings` (tests and every CI recipe output) and `0 LSB` fixed-point harness parity against Julia `Int128`. |
| **SystemVerilog** | IEEE Std `1800-2017` (vendor-neutral, strict sync reset) | Drop-in `package` & pipelined FIR/Farrow RTL (`CodegenSystemVerilog.jl`, `:valid_ready` and `:axi4_stream`) plus `.mem`/`.coe` ROMs (`FPGARomExporters.jl`) | Zero vendor primitives (`DSP48E1`/`MULT18X18D`/`EHXPLLL`). **CI-enforced:** `verilator --lint-only -Wall` on every generated module (warnings fail the build) and Icarus Verilog simulation of the FIR against the manifest. |

## 2. Verified Julia Package Dependencies (`Project.toml`)

**Zero `FFTW` policy:** every FFT/RFFT/DHT runs on `FFTL.jl`. `FFTW`, `FFTW_jll` (GPL-2.0) and `MKL_jll` must not appear in `Project.toml` or `Manifest.toml`; CI blocks them. `DSP.jl` and `GenericFFT.jl` are not used because both pull `FFTW`: windows are closed-form Julia in `WindowCatalog.jl` (DPSS via `SymTridiagonal` + `eigen`) and the independent `>128-bit` FFT cross-check is `OracleBMOA.direct_bigfloat_dft`.

**Zero reverse-mode AD binaries:** Direct DDSP gradients are hand-derived exact VJPs on `FFTL` (`AdjointFFTL.jl`, checked against complex-step derivatives) or `ForwardDiff` duals. `Enzyme_jll` and `Zygote` are not installed. `DifferentiationInterface` (pulled in by `Optim`) names `Enzyme`/`Zygote` only as weak-dependency extension triggers, and the dependency-hygiene test in `test/test_direct_ddsp_fir_and_iir.jl` asserts that neither is ever resolved into `Manifest.toml`.

| Package | License | Role in `PhaseCraft` |
| :--- | :--- | :--- |
| `FFTL.jl` | `MIT` | Zero-allocation `Float64` RFFT/IRFFT/FFT/DHT (`threads=1`) and generic `BigFloat` FFT oracle |
| `DoubleFloats.jl` | `MIT` | 106-bit `Double64` intermediate precision for BMOA attribution and conditioning audits |
| `JuMP.jl` | `MPL-2.0` | Algebraic conic/LP/MILP modeling layer for `ConvexAutocorr`, `SparseAndFWL`, `ComplexSOCP` (low-delay and complex I/Q SOCP), and `FarrowAndSplines` |
| `Clarabel.jl` | `Apache-2.0` | Interior-point LP/SOCP/SDP solver (supports both `Float64` and `BigFloat` arithmetic) |
| `HiGHS.jl` | `MIT` | High-performance LP and MILP solver for the reweighted $L_1$ sparse LP (Candès, Wakin & Boyd, 2008; Baran, Wei & Oppenheim, 2010) and the Kodek (1980) FWL MILP |
| `AllocCheck.jl` | `MIT` | Static LLVM IR zero-allocation proof (`@check_allocs ignore_throw=false`) on hot kernels |
| `Optim.jl` | `MIT` | L-BFGS (`m = 15`) for the Direct DDSP proposals (`DiffFIRMultiPoint`, `DiffIIRBiquads`); `Fminbox` available for box constraints |
| `ForwardDiff.jl` | `MIT` | Pure-Julia forward-mode dual numbers for the exact SOS-cascade gradients in `DiffIIRBiquads` |
| `Sobol.jl` | `MIT` | Deterministic low-discrepancy Sobol QMC search (Sobol', 1967; Joe & Kuo, 2008) for `FIR_SYNTHESIS` (`sobol_qmc` / `sobol_refine`, paired with in-tree HSO hypervolume / IGD+) |
| `JSON3.jl` | `MIT` | Fast JSON parsing and emission |
| `JSONSchema.jl` | `MIT` | Draft 2020-12 JSON Schema validation directly inside Julia tests and exporters |
| `WAV.jl` | `MIT` | IEEE `Float32`/`Float64` and TPDF-dithered `PCM16`/`PCM24`/`PCM32` WAV artifact emission, mono or stereo (rePhase-compatible `RePhaseWriters.jl`) |
| `CairoMakie.jl` (weak dependency, `plots/` environment) | `MIT` | ABNT NBR 14724 figures in PDF, SVG and PNG (`ext/PhaseCraftCairoMakieExt.jl`); see `LICENSING.md` for the libraries it downloads |
| `SHA`, `TOML`, `LinearAlgebra`, `Statistics`, `Random`, `Printf`, `Dates`, `Test` | `MIT` (Julia stdlib) | Cryptographic SHA-256, TOML recipes, Householder QR / Cholesky / Eigen, testing |

## 3. Where the Output Goes

* **Audio and electroacoustics:** rePhase-compatible WAV / TXT / BIN / C header files (`RePhaseWriters.jl`, mono or stereo) and `#![no_std]` Rust modules for FIR filters and SOS / Cytomic SVF IIR cascades.
* **SDR and multirate chains:** Hogenauer CIC exact register widths, inverse-sinc compensation FIRs, half-band cascades, Modified / Transposed Farrow ASRC banks and IFIR / FRM filters, delivered as `spec/dsp-coeff-manifest.schema.json` manifests or `.mem` / `.coe` ROM images.
* **FPGA:** IEEE 1800-2017 SystemVerilog and Amaranth modules generated from a verified manifest and simulated bit-exact (`0 LSB`) against the Julia fixed-point reference; any external HDL generator or simulator can read the same manifest.

## 4. Interoperability Notes & Citation

* **[`FFTL.jl`](https://github.com/JuliaMath/FFTL.jl)** (Knopp & FFTL.jl contributors, 2026; concept DOI `10.5281/zenodo.24430374`, pinned `v0.3.5` `10.5281/zenodo.24732026`; Knopp, 2026, [arXiv:2612.00427](https://arxiv.org/abs/2612.00427) benchmarking `v0.2.0` `10.5281/zenodo.24430375`): every FFT in `PhaseCraft.jl` runs on `FFTL.jl`, with zero `FFTW`.
* **[Open Sound Meter](https://github.com/psmokotnin/osm)** (Pavel Smokotnin): third-party measurement tool whose exports `AcousticImporters.jl` parses (converting linear coherence $\lvert\gamma\rvert$ to $\gamma^2$ on import). Not a dependency.
* **rePhase:** `PhaseCraft.jl` is an independent project with no affiliation with or endorsement from the author of rePhase. References to rePhase denote export file-format interoperability (WAV, ASCII TXT, raw BIN, and C header layouts) only; it is not a dependency.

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
