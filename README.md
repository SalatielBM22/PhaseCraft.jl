<!-- SPDX-License-Identifier: Apache-2.0 -->

# ScientificFIRCompiler

ScientificFIRCompiler is an offline compiler for digital filters (FIR, multirate, sample-rate conversion and stable IIR cascades), written in Julia on top of [`FFTL.jl`](https://github.com/JuliaMath/FFTL.jl). You give it a specification or an acoustic measurement (REW, OpenSoundMeter, `.frd`, or a TOML recipe). It computes the coefficients, checks the *quantized* result against `BigFloat(256)` reference arithmetic, and writes files you can use directly: rePhase-compatible WAV/TXT, `#![no_std]` Rust crates, SystemVerilog and Amaranth modules, and SHA-256-hashed JSON manifests read by [`OpenStrata`](https://github.com/SalatielBM22/OpenStrata) and [`TesseraSyn`](https://github.com/SalatielBM22/TesseraSyn).

## How it works

1. **Describe the filter or import measurements.** A recipe names the workflow, the sample rate, the band edges and the hard limits (stopband attenuation, group delay, pre-ringing, true peak). Measurements come from REW, OpenSoundMeter or `.frd` files.
2. **Size and synthesize.** Filter lengths follow from the contract (`AutoPlanner`). The design method fits the problem: Filip's Remez, Householder-QR WLS / IRLS, convex autocorrelation LP / SOCP / SDP, low-delay SOCP, half-band, CIC compensation, Farrow ASRC, IFIR / FRM, or Direct DDSP (gradient fitting with exact derivatives).
3. **Quantize and re-check.** Quantizing coefficients creates a new filter, so every quantized realization is measured again on a dense grid, compared with `BigFloat(256)` oracles on quantized inputs, and rejected if it misses a limit.
4. **Export.** Audio (rePhase WAV / TXT / BIN / C header, mono or stereo), Rust, SystemVerilog, Amaranth, `.mem` / `.coe` ROMs, and the `v0.1.0` coefficient manifest.

## Quick start

Requires Julia 1.11 or newer. Python 3 with `jsonschema` is only needed for the cross-language manifest check.

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'

# What can it build?
julia --project=. bin/fir_compiler.jl --list-workflows

# Check a recipe against the schema without running it
julia --project=. bin/fir_compiler.jl --validate-recipe examples/recipes/openstrata_frm_narrowband.toml

# Loudspeaker EQ + Linkwitz-Riley crossover, exported for rePhase
julia --project=. bin/fir_compiler.jl --recipe examples/recipes/rephase_loudspeaker_lr24_lt.toml --out out/rephase

# SDR / FPGA: sharp lowpass by frequency-response masking -> manifest, Rust, SystemVerilog
julia --project=. bin/fir_compiler.jl --recipe examples/recipes/openstrata_frm_narrowband.toml --out out/frm

# Stable IIR: a parametric EQ fitted with Cytomic SVF sections -> no_std Rust module
julia --project=. bin/fir_compiler.jl --recipe examples/recipes/tesserasyn_cytomic_svf_iir.toml --out out/svf

# Full test suite, as CI runs it
julia --project=. -e 'using Pkg; Pkg.test(; julia_args=["--check-bounds=yes"])'
```

On memory-constrained machines (for example Termux on Android), set `JULIA_NUM_PRECOMPILE_TASKS=1` for the first precompilation.

## What it supports

### Workflows (`bin/fir_compiler.jl --recipe`)

| Workflow | Builds | Main outputs |
| :--- | :--- | :--- |
| `EQ_MOO` | Perceptual FIR EQ by constrained multi-objective search | WAV, CSV, JSON metrology, ABNT plots |
| `SPARSE_FPGA_MOO` | Sparse `Q1.17` FIR for FPGA (`PARALLEL` / `TDM`) | SystemVerilog, WAV, optional manifest + codegen |
| `PARAMETRIC_REPHASE` | rePhase-style workbench: PEQ, crossovers, allpass, Linkwitz transform | Manifest, rePhase WAV / TXT, codegen |
| `MULTIRATE_CIC_COMP` | Hogenauer CIC + inverse-sinc compensation FIR | Manifest, `.mem` / `.coe`, codegen |
| `MULTIRATE_HALF_BAND` | Vaidyanathan–Nguyen half-band with exact zero taps | Manifest, `.mem` / `.coe`, codegen |
| `FARROW_ASRC` | Modified / Transposed Farrow sample-rate converter | Manifest, `.mem` / `.coe`, codegen |
| `MULTIRATE_IFIR` | Interpolated FIR for narrow lowpass filters | Manifest, multiplier-savings report |
| `MULTIRATE_FRM` | Frequency-response masking for sharp transitions | Manifest, multiplier-savings report |
| `LOW_DELAY_SOCP` | Low-delay, almost-linear-phase FIR | Manifest, codegen, group-delay report |
| `FWL_CSD` | Multiplierless lowpass with canonic signed digits | Manifest, CSD / adder report, codegen |
| `DIFF_FIR_MULTIPOINT` | FIR correction fitted over several measurement positions | Manifest, rePhase WAV / TXT, codegen |
| `DIFF_IIR_BIQUADS` | Stable biquad / Cytomic SVF cascade fitted to an EQ curve | `no_std` Rust module, certification report |

### By problem

* **Acoustic and loudspeaker EQ:** perceptual FIR EQ by constrained multi-objective search (NSGA-II and others, with an MCDM winner); a rePhase-style workbench with 24 windows, parametric EQ, Linkwitz–Riley, Bessel and Horbach–Keele crossovers, allpass and Linkwitz transforms; linear, minimum, mixed, apodizing and arbitrary phase; multi-position room correction weighted by measurement coherence; partial correction of the measured excess phase (OpenSoundMeter / REW), limited to bins with enough coherence and to a group-delay ceiling.
* **Multirate and SDR:** half-band, CIC with compensation FIR, Modified / Transposed Farrow ASRC (below −140 dB imaging), IFIR and FRM for narrow transitions, low-delay almost-linear-phase FIR and complex I/Q FIR.
* **Fixed point and FPGA codegen:** any signed `Qm.n` format, CSD multiplierless coefficients, sparse FIR and exact accumulator widths. Rust 2024 `no_std`, IEEE 1800-2017 SystemVerilog, Amaranth and `.mem` / `.coe` ROMs share one bit-exact rounding and saturation model.
* **Direct differentiable fitting:** exact adjoints of FFT-based filter metrics (`AdjointFFTL.jl`), multi-position FIR correction with an augmented Lagrangian, and biquad / Cytomic SVF cascades that are stable for every parameter value. The optimizer only proposes coefficients; the same deterministic checks decide whether they are used.

The layer diagram is in [`docs/architecture/overview.md`](docs/architecture/overview.md); methods and references are in [`docs/literature/literature-review.md`](docs/literature/literature-review.md).

## AI-assisted development

This project is developed with generative AI coding assistants, which speed up implementation, refactoring and test writing. `FFTL.jl`, the FFT library underneath it, is built the same way: its README says it was written by a coding agent under the guidance of a domain expert.

The architecture, the choice of methods and literature, and the hardware contracts shared with OpenStrata and TesseraSyn are decided by hand. No coefficient or generated file depends on trusting the assistant. Everything passes checks that do not care how the code was written:

* independent `BigFloat(256)` oracles evaluated on quantized inputs;
* complex-step derivative tests for the hand-written adjoints;
* bit-exact simulation of the generated hardware (Icarus Verilog, Amaranth simulator);
* `verilator --lint-only -Wall` and `rustc -D warnings` on the generated code;
* a separate Python implementation of the manifest hashes, cross-checked in CI.

## Repository layout

* `src/` — the compiler, in layers: `core/`, `io/`, `solvers/`, `phase/`, `multirate/`, `quantize/`, `optimize/`, `verify/`, `export/`, `diff/`, `cli/`.
* `bin/fir_compiler.jl` — command-line entry point.
* `spec/` — JSON schemas for the coefficient manifest and for recipes.
* `examples/recipes/` — ready-to-run recipes for each kind of workflow.
* `test/` — unit, oracle, cross-language and RTL simulation tests.
* `scripts/` — Python manifest verifier and ABNT plot renderers.
* `docs/` — architecture, decision records, literature review and bibliography.

## License

Code (`src/`, `bin/`, `scripts/`, `test/`) is `MPL-2.0`. Documentation, schemas and recipes are `Apache-2.0` (see [`LICENSING.md`](LICENSING.md) and `REUSE.toml`). There is no GPL code and no FFTW dependency: every FFT runs on `FFTL.jl`.
