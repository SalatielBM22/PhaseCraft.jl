<!-- SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22 -->
<!-- SPDX-License-Identifier: Apache-2.0 -->

# Contributing

Every filter, resampler and coefficient manifest this compiler produces must be verifiable, and bit-exact across Julia, Python / Amaranth and the FPGA or host code that consumes it. The checklist below is how a change keeps that true.

## Before opening a pull request

1. **Ground the math.** Base new synthesis, multirate or factorization methods on published literature and add the reference to `docs/references/bibliography.md`, `phasecraft.bib` and `provenance.csv`. Point to a theorem, equation or section only if you opened the text; the list stays at 40 entries, so replace a weaker one. Check band edges, structural zeros and, for spectral factorization, strict positive definiteness ($R(\omega) \ge \epsilon > 0$). Prefer the permissively licensed solvers already in use (`JuMP`, `Clarabel`, `HiGHS`, `FFTL`, `DoubleFloats`, `Optim`, `ForwardDiff`).
2. **Keep the structure.** Put code in the matching `src/` layer (`core/`, `io/`, `solvers/`, `phase/`, `multirate/`, `quantize/`, `optimize/`, `verify/`, `export/`, `diff/`, `cli/`). Aim for 150–400 lines per `.jl` file; CI rejects anything over 500. No stubs or `TODO` placeholders.
3. **Change contracts first.** Edit `spec/dsp-coeff-manifest.schema.json` before the code that writes it, change it only by adding optional fields within `v0.1.0`, and make sure `scripts/verify_manifest_python.py` reproduces both SHA-256 hashes (`payloadSha256`, `tapsBinarySha256`).
4. **Measure what ships.** Re-measure every quantized tap vector on a dense grid ($8N$ to $16N$ points), check the $L_1$ accumulator bound (`minAccBitsL1Bound`), use explicit saturation (and TPDF dither where the output is audio), and keep hot evaluation kernels allocation-free (`AllocCheck.@check_allocs`).
5. **Compare against independent references.** Test `Float64` results against `BigFloat(256)` oracles on the exact quantized inputs $x_q$, cross-check methods that share no code (for example zero-FFT Simpson 1/3 against FFT / DHCT, or PD Cholesky + Orchard–Willson against Mian–Nainer), and use the BMOA stress families to attribute precision differences.
6. **Run the suite as CI does:** `julia --project=. -e 'using Pkg; Pkg.test(; julia_args=["--check-bounds=yes"])'`. To run one group of [`test/groups.toml`](test/groups.toml) while developing, add `test_args=["phase"]`; a new test file must be listed there.

AI coding assistants are welcome; the same checks apply to their output (see "AI-assisted development" in the README).

## Licensing and commits

* **Licenses (`REUSE.toml`):** `MPL-2.0` for `src/`, `bin/`, `scripts/`, `test/` and `Project.toml`; `Apache-2.0` for `spec/`, `docs/`, `examples/` and governance files. No `GPL` / `AGPL` code.
* **Contributor License Agreement (CLA):** All Pull Requests require accepting [`CLA.md`](CLA.md) via the PR template checkbox or an explicit PR comment.
* **Headers & commits:** Include `SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22` and `SPDX-License-Identifier` matching `REUSE.toml`. Use short imperative commit messages (`feat:`, `fix:`, `refactor:`, `docs:`, `test:`, `chore:`).
