<!-- SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22 -->
<!-- SPDX-License-Identifier: Apache-2.0 -->

# Licensing

`PhaseCraft.jl` contains no `GPL` or `AGPL` code. It uses two licenses, assigned per directory in `REUSE.toml`, with the full texts in [`LICENSES/`](LICENSES/). CI runs `reuse lint` (REUSE 3.3) on every push.

## 1. Which License Applies Where

| License (SPDX) | Applies to | Why | Text |
| :--- | :--- | :--- | :--- |
| **`MPL-2.0`** (code) | `src/`, `bin/`, `scripts/`, `test/`, `Project.toml`, `Manifest.toml` | File-level copyleft: changes to the solvers, factorization engines, multirate builders and verification code stay open, while the package can still be combined with permissive or `GPL` projects (MPL-2.0, section 3.3). | [`LICENSES/MPL-2.0.txt`](LICENSES/MPL-2.0.txt) |
| **`Apache-2.0`** (schemas, docs, recipes, governance) | `spec/`, `docs/`, `examples/`, `README.md`, `LICENSING.md`, `CLA.md`, `CONTRIBUTING.md`, `CITATION.cff`, `REUSE.toml`, `.gitignore`, `.github/` | Permissive with an explicit patent grant, so firmware, HDL and tools in any language can implement `spec/dsp-coeff-manifest.schema.json` and reuse the recipes freely. | [`LICENSES/Apache-2.0.txt`](LICENSES/Apache-2.0.txt) |

## 2. SPDX File Headers

Every authored file declares an SPDX header that matches `REUSE.toml`:

<!-- REUSE-IgnoreStart -->

* **Julia / Python / Shell source, CLI, scripts, tests (`MPL-2.0`):**
  `# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22`  
  `# SPDX-License-Identifier: MPL-2.0`
* **Markdown docs, schemas, TOML recipes, YAML / CFF, governance (`Apache-2.0`):**
  `<!-- SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22 -->`  
  `<!-- SPDX-License-Identifier: Apache-2.0 -->` (or `# SPDX-FileCopyrightText:` / `# SPDX-License-Identifier:` in TOML / YAML / CFF)

<!-- REUSE-IgnoreEnd -->

## 3. Dependencies

* **No strong-copyleft dependencies:** the Julia packages in `Project.toml` (`FFTL`, `JuMP`, `Clarabel`, `HiGHS`, `DoubleFloats`, `JSON3`, `JSONSchema`, `AllocCheck`, `Optim`, `ForwardDiff`, `Sobol`, `WAV`) and the Python verification packages (`jsonschema`, `numpy`, `matplotlib`, `amaranth`) are `MIT`, `Apache-2.0`, `BSD-2/3-Clause` or `PSF` licensed.
* **No FFTW:** `FFTW`, `FFTW_jll` (GPL-2.0) and `MKL_jll` are banned from `Project.toml` and `Manifest.toml`, and CI checks it. `DSP.jl` and `GenericFFT.jl` are not used because they pull GPL-licensed `FFTW_jll`.
* **OpenSoundMeter (`GPL-3.0`) is not a dependency:** `AcousticImporters.jl` only reads the text files it exports. Its docstrings describe the file format and cite the OpenSoundMeter source files that define it; no OpenSoundMeter code is copied or linked.
* **Copyright and Contributor License Agreement (CLA):** Copyright © 2026 `SalatielBM22` (declared in `REUSE.toml` and per-file `SPDX-FileCopyrightText` headers). External Pull Requests require acceptance of the Contributor License Agreement in [`CLA.md`](CLA.md).
