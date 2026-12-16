<!-- SPDX-License-Identifier: Apache-2.0 -->

# `.github/` — Continuous Integration Verification Gates

* **License:** `Apache-2.0` (`REUSE.toml`).

[`workflows/ci.yml`](workflows/ci.yml) runs on every `push` and `pull_request`:

1. **`structure`:** enforces the `<= 500 LOC` ceiling across `src/**/*.jl`, requires an `SPDX-License-Identifier` header on every source, test, CLI, script and recipe file, parses `REUSE.toml`, rejects any `GPL`/`AGPL`-licensed repository file, and blocks `FFTW`, `FFTW_jll` (GPL-2.0) and `MKL_jll` in `Project.toml`/`Manifest.toml` (zero-FFTW policy: every FFT runs on `FFTL.jl`).
2. **`julia-python-rust`:**
   * Julia 1.11 `Pkg.test(; julia_args=["--check-bounds=yes"])`, including the WO-09 adversarial suite (Bessel HP causality, Horbach–Keele directivity crossover, even/odd-`N` windowed centering, metrics measured on quantized taps, and bit-exact Icarus Verilog simulation of symmetry-folded SystemVerilog against the `Int128` oracle) and the WO-07 `amaranth.sim.Simulator` 0-LSB check of the generated Amaranth components (mandatory when `CI` is set).
   * Python 3.12 `jsonschema` validation of the official recipes (`openstrata_cic_comp_fir`, `tesserasyn_farrow_asrc_140db`, `rephase_loudspeaker_lr24_lt`), CLI execution of each, and `scripts/verify_manifest_python.py` on the emitted manifests (JSON Schema 2020-12 plus byte-identical `payloadSha256` / `tapsBinarySha256`).
   * `verilator --lint-only -Wall` on every generated SystemVerilog package + FIR module (any warning fails the build).
   * `rustc --edition=2024 -D warnings` on every generated Rust drop-in.
   * Runner facts: `ubuntu-latest` is Ubuntu 26.04 (`iverilog 12.0`, `verilator 5.032`); `numpy` + `matplotlib` are required by `scripts/render_abnt_plots.py` in the ABNT plot tests; `amaranth` (BSD-2-Clause) by the Amaranth simulation.
