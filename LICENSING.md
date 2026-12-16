<!-- SPDX-License-Identifier: Apache-2.0 -->

# ScientificFIRCompiler Stratified Licensing Policy (`LICENSING.md`)

`ScientificFIRCompiler` uses a **stratified open-source licensing model** compatible with both **`OpenStrata`** (`MPL-2.0` + `Apache-2.0` + `CERN-OHL-W-2.0`) and **`TesseraSyn`** (`GPL-3.0-or-later` + `Apache-2.0` + `CERN-OHL-S-2.0`), with **zero `GPL`/`AGPL` source code** in this repository.

---

## 1. License Allocation by Architectural Boundary

| License (SPDX Identifier) | Scope / Directories | Engineering Rationale | Canonical Text URL |
| :--- | :--- | :--- | :--- |
| **`MPL-2.0`** *(Primary Compiler, Solvers, Oracles & Verification Code)* | `src/`, `bin/`, `scripts/`, `test/`, `Project.toml` | File-level weak copyleft: modifications to FIR synthesis solvers, spectral factorization engines, multirate/Farrow builders, and verification suites remain reciprocally open under `MPL-2.0`, while remaining cleanly compatible with both `OpenStrata` (`MPL-2.0`/`Apache-2.0`) and `TesseraSyn` (`GPL-3.0-or-later`). | `https://www.mozilla.org/en-US/MPL/2.0/` |
| **`Apache-2.0`** *(Schemas, Documentation, Recipes & Governance)* | `spec/`, `docs/`, `examples/`, `README.md`, `LICENSING.md`, `CONTRIBUTING.md`, `REUSE.toml`, `.gitignore`, `.github/` | Permissive with explicit patent grant/retaliation: allows downstream hardware/software ecosystems (Amaranth HDL, Rust, Python, SystemVerilog) to consume `spec/dsp-coeff-manifest.schema.json` and architectural specs without friction. | `https://www.apache.org/licenses/LICENSE-2.0` |

---

## 2. SPDX File Header Convention

Every authored file committed to `ScientificFIRCompiler` MUST declare an SPDX header matching `REUSE.toml`:

* **Julia / Python source, CLI, scripts, tests (`MPL-2.0`):**
  `# SPDX-License-Identifier: MPL-2.0`
* **Markdown docs, schemas, TOML recipes, governance (`Apache-2.0`):**
  `<!-- SPDX-License-Identifier: Apache-2.0 -->` (or `# SPDX-License-Identifier: Apache-2.0` in TOML/YAML)

---

## 3. Dependency & Clean-Room Hygiene

* **Zero Strong-Copyleft (`GPL`/`AGPL`) Dependencies:** All Julia packages in `Project.toml` (`FFTL`, `JuMP`, `Clarabel`, `HiGHS`, `DoubleFloats`, `JSON3`, `JSONSchema`, `AllocCheck`, `Metaheuristics`, `Optim`, `ForwardDiff`, `Sobol`, `WAV`) and Python verification packages (`jsonschema`, `numpy`, `matplotlib`, `amaranth`) are permissively licensed (`MIT`, `Apache-2.0`, `BSD-2/3-Clause`, `PSF`). Zero `FFTW`: `FFTW`, `FFTW_jll` (GPL-2.0) and `MKL_jll` are banned from `Project.toml` and `Manifest.toml` (CI-enforced); `DSP.jl` and `GenericFFT.jl` are not used because they pull GPL-licensed `FFTW_jll`.
* **No Personal Copyright or DCO Sign-Off:** File metadata and `REUSE.toml` attribute contributions neutrally to `ScientificFIRCompiler Contributors`.
