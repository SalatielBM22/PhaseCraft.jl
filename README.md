<!-- SPDX-License-Identifier: Apache-2.0 -->

# ScientificFIRCompiler

**Research-grade offline FIR filter, multirate/ASRC, and fixed-point VLSI manifest compiler in Julia (`1.11+`), engineered as the shared `>128-bit` mathematical oracle and coefficient compiler for [`OpenStrata`](https://github.com/SalatielBM22/OpenStrata) and [`TesseraSyn`](https://github.com/SalatielBM22/TesseraSyn).**

* **Stratified Licensing (`REUSE.toml`):** `MPL-2.0` (`src/`, `bin/`, `scripts/`, `test/`, `Project.toml`) + `Apache-2.0` (`spec/`, `docs/`, `examples/`, governance). **Zero `GPL`/`AGPL` code.**
* **Architectural Discipline:** Ports & Adapters modular tree (`150–400 LOC` target, `<= 500 LOC` hard ceiling per `.jl` file).
* **Contract Authority:** Byte-for-byte shared [`spec/dsp-coeff-manifest.schema.json`](spec/dsp-coeff-manifest.schema.json) (`v0.1.0`) verified against Python/Amaranth consumers with dual SHA-256 integrity (`payloadSha256`, `tapsBinarySha256`).

---

## Core Capabilities

1. **Linear-Phase & Complex FIR Solvers (`src/solvers/`):**
   * **Filip (2016) Improved Parks–McClellan / Remez** (`FilipRemez.jl`) with second-form barycentric Lagrange interpolation, Chebyshev colleague-matrix continuous extrema rootfinding, Clenshaw tap recovery, and automatic `BigFloat(256)` promotion when $\delta_s < 10^{-8}$.
   * **Householder-QR WLS & IRLS/PCLS** (`LinearWLS.jl`) — never forming normal equations $A^T A$.
   * **Parametric / rePhase Acoustic Workbench (`src/io/AcousticImporters.jl`, `WindowCatalog.jl`, `ParametricEQ.jl`, `CrossoversAndPhase.jl`, `ParametricWorkbench.jl`):** REW / OpenSoundMeter (with coherence-gated `OperatorC` support) / `.frd` importers + REW AutoEQ parser; full window catalog (closed-form rectangular/Bartlett/Hann/Hamming/Blackman/Tukey/Lanczos/cosine and Slepian DPSS, Kaiser, Dolph–Chebyshev, Blackman–Harris, Nuttall, ISO Flat-Top, Albrecht 2..11); Constant-Q / Proportional-Q / Constant-Shape / Raised-Cosine parametric EQ & shelving; arbitrary-order Butterworth, Linkwitz–Riley, Bessel–Thomson, Brickwall, Hermite-C2 complementary, and Horbach–Keele (AES 32nd Conf. 2007 off-axis directivity) crossovers; 1st/2nd-order allpass & crossover phase linearizers; and generalized Linkwitz Transform.
   * **Convex Autocorrelation Fejér–Riesz LP/SOCP/KYP-SDP** (`ConvexAutocorr.jl`) over `JuMP + Clarabel` with exact `D = r[0]/2` positive-real half-spectrum and intersample margin $R(\omega_k) \ge \epsilon > 0$.
   * **Sparse Reweighted-$L_1$ & FWL MILP** (`SparseAndFWL.jl`) over `JuMP + HiGHS` (with clean `Clarabel` LP/SOCP fallback) plus adaptive-restart FISTA for fast MOO inner loops.
   * **Low-Delay & Complex SOCP** (`ComplexSOCP.jl`, Wu–Gao–Teo 2013 / Karam–McClellan 1995): prescribed-group-delay real FIR and complex-coefficient I/Q FIR over $[-\pi, \pi]$ via `Clarabel` second-order cones.
   * **CSD Multiplierless FWL** (`src/quantize/CSDSearch.jl`): canonic signed digits, SPT-budgeted local search and `design_fwl_auto` (MILP up to 61 taps, CSD search above).
2. **Phase Engineering & Spectral Factorization (`src/phase/`):**
   * Strict separation of **Problem A** (Magnitude $\to$ intrinsic minimum phase via Kolmogorov FFT, purely real Bracewell DHT/DHCT, and structurally independent zero-FFT composite Simpson 1/3 quadrature), **Problem B** (same-length minimum-phase conversion via Pei–Lin 2006 and Mian–Nainer 1982 off-circle complex cepstrum, with **zero DC normalization**), and **Problem C** (Herrmann–Schüssler / Convex Autocorrelation + **Olivier–Barnard 2022 strictly PD Cholesky + Orchard–Willson 2003** waterfall-point refinement).
   * Root-free `BigFloat(256)` **Schur–Cohn** reflection-coefficient certification with an $O(N\log N)$ argument-principle fallback above 1024 taps (`certify_minphase_auto`, `SchurCohn.jl`), the zero-FFT `BigFloat(256)` periodic-trapezoid cepstral oracle (`kolmogorov_trapezoidal_minphase_oracle`), **Natural Phase / Operator C** (`OperatorC.jl`), and **Arbitrary / Prescribed Phase** (`ArbitraryPhase.jl`).
3. **Multirate & ASRC Synthesis (`src/multirate/`):**
   * **Vaidyanathan–Nguyen Half-Band** (exact Type-II prototype of length $2K = (N+1)/2$), **Hogenauer CIC** exact bit-growth $W_{\text{in}} + \lceil N\log_2(RM) \rceil$, and low-rate **inverse-sinc compensation FIR** (`HalfBandAndCIC.jl`) for `OpenStrata`.
   * **Vesma–Saramäki Modified & Transposed Farrow ASRC** ($\tilde{\mu} = \mu - 0.5$, Type-II/IV midpoint symmetry via `JuMP + Clarabel`, audited over `64–256` fractional phases to `< -140 dB` imaging) + **Unser B-Splines / O-MOMS** causal/anti-causal IIR prefilters (`FarrowAndSplines.jl`) for `TesseraSyn`.
   * **IFIR & FRM** narrow-transition filters (`IfirAndFrm.jl`, Neuvo–Dong–Mitra 1984 / Lim 1986) built on `FilipRemez`, with certified cascades and multiplier-savings reports. Order ceilings and automatic fallbacks are tabulated in `docs/literature/literature-review.md` (Section 10).
4. **Verification, BMOA & Fail-Closed Exporters (`src/verify/`, `src/export/`):**
   * `>128-bit` (`BigFloat(256)`) quantized-input $x_q$ oracle evaluation, **5 BMOA (`<B, M, O>`) stress families**, and static LLVM IR zero-allocation proofs (`AllocCheck.@check_allocs ignore_throw=false`).
   * Closed-loop `PlantValidation` + fail-closed `ExportGate` (rePhase WAV `f32`/`f64`/`PCM32`/`PCM24`/`PCM16` mono/stereo, TXT, BIN `f32`/`f64`/`int32`/`int16`, C header, plus manifest-backed SDR/multirate exports) and canonical **`ManifestV0Exporter`** (`spec/dsp-coeff-manifest.schema.json`, `ensure_ascii=True` dual SHA-256) with Verilog `.mem` / Xilinx `.coe` ROM emitters.
   * **Drop-In Polyglot Codegen (`CodegenRust.jl`, `CodegenSystemVerilog.jl`, `CodegenAmaranth.jl`):** Fail-closed emission of `#![no_std]` `#![forbid(unsafe_code)]` Rust Edition 2024 crates, vendor-neutral IEEE 1800-2017 SystemVerilog (`:valid_ready` & `:axi4_stream`, strict sync reset), and Amaranth HDL (`amaranth.lib.wiring.Component` with symmetry pre-adders & `verify_taps_hash()`) sharing exact `0 LSB` convergent rounding (`K == 0/1/>=2`) and explicit saturation (`SYMMETRIC_SATURATE` vs. `TWOS_COMPLEMENT_SATURATE`).
   * Constrained Multi-Objective Optimization (`Metaheuristics.jl` + Sobol QMC + `MCDM` Knee/TOPSIS/VIKOR/ASF + GUM uncertainty) and ABNT NBR 5891 / 14724 / IBGE reporting.
5. **Direct DDSP, deterministic and pure Julia (`src/diff/`):**
   * **`AdjointFFTL.jl`:** exact, allocation-free VJPs of `rfft`, smooth group delay and a log-sum-exp 4x true peak on `FFTL` workspaces, verified against complex-step derivatives ($< 10^{-11}$).
   * **`DiffFIRMultiPoint.jl`:** multi-position FIR correction (Spinorama / listening area / room) via L-BFGS + augmented Lagrangian, with coherence-gated ERB error, Schroeder/excursion gain ceilings, true-peak, group-delay and pre-ringing limits. A deterministic Kirkeby warm start is replaced only when the quantized proposal passes exact certification; `diff_fir_to_manifest_v0` emits the v0.1.0 manifest.
   * **`DiffIIRBiquads.jl`:** SOS cascades that are stable by construction (polar pole/zero or Cytomic TPT SVF), fitted with `ForwardDiff` + `Optim` in exact-frequency or expanded-circle ($\gamma > 1$) mode, certified against a `BigFloat(256)` DF-I oracle and `Q2.30` quantization, and exported as `#![no_std]` Rust constants.

---

## Quick Start

```bash
# Run full test suite (G1..G5, convex solvers, >128-bit oracles, Python manifest parity)
JULIA_NUM_PRECOMPILE_TASKS=1 julia --project=. -e 'using Pkg; Pkg.test()'

# Run declarative CLI recipe
julia --project=. bin/fir_compiler.jl --demo --out ./out_demo
julia --project=. bin/fir_compiler.jl --recipe examples/recipes/kz_sparse_fpga.toml --out ./out_kz
```

---

## Repository Layout

* `spec/` — Authoritative JSON Schemas (`dsp-coeff-manifest.schema.json`, `compiler-recipe.schema.json`).
* `docs/` — Architecture Decision Records (`adr/0001..0003`), system architecture, literature review, and bibliography.
* `src/` — Layered modular Julia compiler (`core/`, `solvers/`, `phase/`, `multirate/`, `quantize/`, `optimize/`, `verify/`, `export/`, `cli/`, `diff/`).
* `examples/recipes/` — Declarative TOML recipes (`kz_sparse_fpga.toml`, `kz_hires_sparse_fpga.toml`, `rephase_loudspeaker_lr24_lt.toml`, `openstrata_cic_comp_fir.toml` (`MULTIRATE_CIC_COMP`), `tesserasyn_farrow_asrc_140db.toml` (`FARROW_ASRC`)); `MULTIRATE_HALF_BAND` is also supported. Multirate and sparse workflows emit a manifest v0, `.mem`/`.coe` ROMs and the requested `codegen_targets`.
* `bin/` — Unified CLI entrypoint (`bin/fir_compiler.jl`).
* `scripts/` — Python cross-language manifest verifier (`verify_manifest_python.py`) and ABNT plot renderers.
* `test/` — Comprehensive unit, oracle, BMOA, multirate, and cross-language contract tests.
