<!-- SPDX-License-Identifier: Apache-2.0 -->

# Continuous Integration (`.github/workflows/ci.yml`)

* **License:** `Apache-2.0` (`REUSE.toml`).

[`../.github/workflows/ci.yml`](../.github/workflows/ci.yml) runs on every `push` and `pull_request`:

1. **`structure`:** enforces the `<= 500 LOC` ceiling across `src/**/*.jl`, requires an `SPDX-License-Identifier` header on every source, test, CLI, script and recipe file, parses `REUSE.toml`, rejects any `GPL`/`AGPL`-licensed repository file, and blocks `FFTW`, `FFTW_jll` (GPL-2.0) and `MKL_jll` in `Project.toml`/`Manifest.toml` (zero-FFTW policy: every FFT runs on `FFTL.jl`).
2. **`julia-python-rust`:**
   * Julia 1.11 `Pkg.test(; julia_args=["--check-bounds=yes"])`. This includes the adversarial metrology and RTL bit-exact tests (Bessel HP causality, Horbach–Keele directivity crossover, even/odd-`N` windowed centering, metrics measured on quantized taps, and Icarus Verilog simulation of symmetry-folded SystemVerilog against the `Int128` oracle), the adversarial edge-case suite (`test/test_adversarial_edge_cases.jl`: non-finite fail-closed checks, DC-zero minimum-phase factorization, `Float32` Cytomic TPT SVF vs. DF-I conditioning at 25 Hz / 192 kHz, severe quantization fail-closed, extreme rates and even/odd `N`), the 12/12 workflow recipe coverage guard (`test/test_cli_workflows.jl`), and the Amaranth simulator 0-LSB check (`amaranth.sim.Simulator`) of the generated Amaranth components, which cannot be skipped when `CI` is set.
   * Python 3.12 `jsonschema` validation of every recipe under `examples/recipes/*.toml` (all 14 recipes covering all 12 workflows) against `spec/compiler-recipe.schema.json`.
   * CLI execution of all 11 fast/deterministic official recipes (`cic_compensation_ddc`, `half_band_decimator`, `farrow_asrc_140db`, `loudspeaker_lr24_linkwitz`, `pure_phase_and_magnitude_eq`, `ifir_narrowband_lowpass`, `frm_narrowband_lowpass`, `low_delay_socp_lowpass`, `csd_multiplierless_lowpass`, `multipoint_room_ddsp`, `cytomic_svf_peq_iir`), keeping only the 3 long multi-objective MOO recipes (`demo_harman_eq`, `kz_sparse_fpga`, `kz_hires_sparse_fpga`) out of the per-push CLI loop.
   * `scripts/verify_manifest_python.py` on every manifest emitted by the CLI recipes (`>= 10` manifests; `DIFF_IIR_BIQUADS` emits a JSON report + `no_std` Rust instead) and on the committed reference manifest [`examples/manifests/cic_compensation_ddc.manifest.json`](../examples/manifests/cic_compensation_ddc.manifest.json) (JSON Schema 2020-12 plus byte-identical `payloadSha256` / `tapsBinarySha256`).
   * `verilator --lint-only -Wall` on every generated SystemVerilog package + FIR module (any warning fails the build).
   * `rustc --edition=2024 -D warnings` on every generated Rust drop-in, including the `no_std` SOS / Cytomic SVF module.
   * Runner facts: `ubuntu-latest` is Ubuntu 26.04 (`iverilog 12.0`, `verilator 5.032`); `numpy` + `matplotlib` are required by `scripts/render_abnt_plots.py` in the ABNT plot tests; `amaranth` (BSD-2-Clause) by the Amaranth simulation.
