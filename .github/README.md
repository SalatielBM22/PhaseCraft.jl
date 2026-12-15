<!-- SPDX-License-Identifier: Apache-2.0 -->

# `.github/` — Continuous Integration Verification Gates

* **License:** `Apache-2.0` (`REUSE.toml`).

Automated CI workflows enforce `ScientificFIRCompiler`'s five engineering gates (`G1..G5`), file-size discipline, and cross-language contract parity with `OpenStrata` and `TesseraSyn`:

1. **`reuse-and-structure-ci.yml`:** Verifies `REUSE.toml` / SPDX compliance (`MPL-2.0` + `Apache-2.0`, zero `GPL`/`AGPL`), enforces the `<= 500 LOC` ceiling across all `src/**/*.jl` files, and checks byte-for-byte alignment of `spec/dsp-coeff-manifest.schema.json`.
2. **`julia-oracles-and-solvers-ci.yml`:** Executes `julia --project=. -e 'using Pkg; Pkg.test()'` covering `FilipRemez`, `ConvexAutocorr` (`JuMP + Clarabel`), `SparseAndFWL` (`JuMP + HiGHS`), `PhaseEngine` (Problems A/B/C + 256-bit Schur–Cohn + zero-FFT Simpson oracle), `HalfBandAndCIC`, `FarrowAndSplines`, `OracleBMOA` (5 BMOA families + `AllocCheck` `ignore_throw=false`), `PlantValidation`, `ExportGate`, and MOO/MCDM pipelines.
3. **`manifest-v0-cross-language-ci.yml`:** Synthesizes live `OpenStrata` (CIC inverse-sinc compensation FIR) and `TesseraSyn` (Vesma–Saramäki Modified Farrow ASRC) manifests in Julia and validates JSON Schema 2020-12 compliance plus byte-identical `payloadSha256` and `tapsBinarySha256` hashes via `scripts/verify_manifest_python.py`.
