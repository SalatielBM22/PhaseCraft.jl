<!-- SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22 -->
<!-- SPDX-License-Identifier: Apache-2.0 -->

## Summary

Describe the change, the mathematical or engineering motivation, and any affected workflows or schemas.

## Checklist

- [ ] **CLA:** I have read and agree to the PhaseCraft.jl Contributor License Agreement ([`CLA.md`](../CLA.md)).
- [ ] **Headers & License Hygiene:** Every new or edited authored file declares `SPDX-FileCopyrightText` and `SPDX-License-Identifier` matching `REUSE.toml`, with zero `GPL`/`AGPL` code and zero `FFTW`/`FFTW_jll`/`MKL_jll` dependencies.
- [ ] **Tests & Lint:** `julia --project=. -e 'using Pkg; Pkg.test(; julia_args=["--check-bounds=yes"])'`, `python3 scripts/lint_markdown_math.py`, and `python3 scripts/check_bib_sync.py` pass locally.
