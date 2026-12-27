<!-- SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22 -->
<!-- SPDX-License-Identifier: Apache-2.0 -->

# External Baseline Harness (`experiments/baselines/`)

Reproducible, *apples-to-apples* comparison harness evaluating **`PhaseCraft.jl`**, **`scipy.signal`** and **MATLAB** (Signal Processing and DSP System Toolbox) under the **exact same post-quantization metrological ruler**: `Q1.23` convergent round-half-to-even quantization, continuous-frequency Peano/Lipschitz envelopes (`ContinuousBounds.jl` with IEEE Std 754-2019 outward rounding), `minAccBitsL1Bound` bit-growth sizing, and `BigFloat(256)` Schur–Cohn certification.

## Canonical Benchmark Cases

| Case ID | Problem | Order $N$ | Band Spec | Dedicated Checks |
| :--- | :--- | ---: | :--- | :--- |
| `lpf_minimax_65` | Classical minimax LPF | 65 | $f_p = 0.20\thinspace f_s$, $f_s^{\text{stop}} = 0.26\thinspace f_s$ | Continuous stopband/passband bounds + median synthesis time |
| `lpf_minimax_65_designfilt` | Same as `lpf_minimax_65`, designed with `designfilt` instead of `firpm` | 65 | same bands | MATLAB only |
| `lpf_ls_65` | Least-squares LPF | 65 | same bands as `lpf_minimax_65` | WLS-QR vs. `firls` in both tools |
| `hpf_narrow_257` | Narrow audio HPF | 257 | `25 → 45 Hz @ 48 kHz` | `FilipRemez` precision ladder vs. `scipy.signal.remez` convergence |
| `hpf_narrow_1025` | Very narrow audio HPF | 1 025 | `25 → 45 Hz @ 48 kHz` | `FilipRemez` precision ladder vs. `scipy.signal.remez` convergence |
| `minphase_pd_63` | Minimum-phase LPF ($\ge 60\text{ dB}$) | 63 | $f_p = 0.20\thinspace f_s$, $f_s^{\text{stop}} = 0.28\thinspace f_s$ | `BigFloat(256)` Schur–Cohn (`status`, `max_k`), `max_zero_radius` + continuous bounds |
| `minphase_pd_63_lifted` | Same as `minphase_pd_63`, with the `-100 dB` PD lift also applied in SciPy | 63 | same bands | Same checks; compared against the `PhaseCraft.jl` result of `minphase_pd_63` |
| `minphase_pd_63_direct` | Minimum-phase minimax design without a linear-phase prototype (`firgr`) | 63 | same bands as `minphase_pd_63` | MATLAB only |
| `halfband_decim_31` | Half-band decimator | 31 | $f_p = 0.20\thinspace f_s$, $f_s^{\text{stop}} = 0.30\thinspace f_s$ | Exact post-quantization structural zeros + `minAccBitsL1Bound` |

No MATLAB result is published yet: the tables below cover `PhaseCraft.jl` and `scipy.signal` only, so the MATLAB-only cases and `lpf_ls_65` have no row.

## Measured Results ([run `51711458935`](https://github.com/SalatielBM22/PhaseCraft.jl/actions/runs/51711458935))

GitHub Actions `ubuntu-latest` (Linux x86_64), commit `4a2c376`: `PhaseCraft.jl v0.1.0` (Julia `1.11.9`) vs. `scipy.signal v1.18.1` (NumPy `2.5.5`, Python `3.12.16`). Both tap sets are `Q1.23` and audited by the same certifier. Stopband columns are nominal grid peak / continuous upper bound; passband ripple is the continuous upper bound. In the `_lifted` row, the `PhaseCraft.jl` columns repeat `minphase_pd_63`. Times cover floating-point synthesis only (no quantization, certification or manifest), in a warm process: one call is discarded, then the median of 7 (`lpf`, `halfband`), 5 (`minphase`) or 3 (`hpf`) calls is taken, with the same protocol for both tools. Raw data: [`comparison_compact.json`](results/comparison_compact.json).

| Case | `PhaseCraft.jl` stopband (dB) | `scipy.signal` stopband (dB) | Passband ripple PC / SciPy (dB) | Median time PC / SciPy (ms) | `minAcc` PC / SciPy | Structure | NumPy vs. `FFTL.jl` (dB) |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- | ---: |
| `lpf_minimax_65` | -68.05 / -67.94 | -68.02 / -67.91 | 0.0070 / 0.0070 | 6.39 / 0.14 | 48 / 48 | — | 8.10e-13 |
| `hpf_narrow_257` | -6.86 / -6.86 | -6.86 / -6.86 | 8.5090 / 8.5445 | 2 545.02 / 1.15 | 48 / 48 | PC used 128-bit Remez (8 iterations) | 3.55e-15 |
| `hpf_narrow_1025` | -13.98 / -13.97 | -13.98 / -13.97 | 3.5245 / 3.5409 | 181.24 / 24.20 | 49 / 49 | PC used 53-bit Remez (7 iterations) | 8.88e-15 |
| `minphase_pd_63` | -93.30 / -93.04 | -94.35 / -94.04 | 0.0033 / 0.0033 | 8.75 / 1.74 | 49 / 49 | PC `strictly_minimum_phase` (`max_k = 0.7692`); SciPy `non_minimum_phase` (`max_k = 1.7801`) | 4.56e-11 |
| `minphase_pd_63_lifted` | -93.30 / -93.04 | -93.29 / -93.03 | 0.0033 / 0.0033 | 8.75 / 2.85 | 49 / 49 | Both `strictly_minimum_phase` (`max_k` 0.7692 / 0.7691) | 4.56e-11 |
| `halfband_decim_31` | -57.37 / -57.34 | -57.33 / -57.30 | 0.0236 / 0.0237 | 1.13 / 0.09 | 48 / 48 | exact zeros: PC 14/14, SciPy 0/14 | 0.00 |

* **Narrow HPFs are limited by physics, not by either solver.** With a 20 Hz transition at 48 kHz, $\Delta f \cdot N / f_s$ is only 0.11 (`N = 257`) and 0.43 (`N = 1025`), far below the several units a deep stopband needs. Both tools therefore reach the same `-6.86` and `-13.98 dB`; neither result is a usable high-pass.
* **SciPy synthesizes faster in every case**, and its `minphase_pd_63` stopband is about 1 dB deeper. The `PhaseCraft.jl` differences are the post-quantization structure (strict minimum phase, exact half-band zeros) and the certificate.
* **Independent FFT check:** NumPy (`pocketfft`) and `FFTL.jl` agree on the nominal stopband peak within `4.556e-11 dB` over the 5 `PhaseCraft.jl` designs.

### Minimum-Phase Parity (With and Without the PD Lift)

`PhaseCraft.jl` factors the lifted spectrum $P(\omega) = |H_{\text{proto}}(\omega)|^2 + 10^{-10}$ (`pd_lift_db = -100.0`). The two SciPy cases separate the effect of that lift from the effect of the tool:

* **`minphase_pd_63` (no PD lift; default SciPy):** `minimum_phase(h_proto, half=False)` keeps the equiripple zeros at $|z| = 1$. `Q1.23` rounding pushes them out by only about 0.1%, which still breaks strict Schur–Cohn.
* **`minphase_pd_63_lifted`:** SciPy receives the same `-100 dB` lift on the prototype autocorrelation, then `minimum_phase(p, half=True)`.

| `Q1.23` taps | PD lift | Schur–Cohn | `max_k` | `max_zero_radius` | Stopband (dB) |
| :--- | :--- | :--- | ---: | ---: | ---: |
| `PhaseCraft.jl` | `-100 dB` | `strictly_minimum_phase` | 0.7692 | 0.997755 | -93.30 / -93.04 |
| SciPy `minphase_pd_63` | none | `non_minimum_phase` | 1.7801 | 1.001101 | -94.35 / -94.04 |
| SciPy `minphase_pd_63_lifted` | `-100 dB` | `strictly_minimum_phase` | 0.7691 | 0.997811 | -93.29 / -93.03 |

The structural difference in this case therefore comes from the lift, not from the factorization: with the same lift the two tools agree. These values come from the same CI run as the table above. `max_zero_radius` is the largest eigenvalue modulus of the `Float64` companion matrix, a diagnostic; the Schur–Cohn status is the verdict.

## Minimum-Phase Factorization Alternatives (ADR-0004)

[`run_minphase_factorization.jl`](run_minphase_factorization.jl) factors the same three Remez prototypes with zeros on the unit circle by zero extraction, by the Riccati equation (ordered generalized Schur form, with and without Newton refinement), by Bauer's method and by an SDP, and checks when the matrix $P$ of the KYP inequality carries the factor. The results and their reading are in [ADR-0004](../../docs/adr/0004-unit-circle-zero-extraction-for-minimum-phase.md); raw data: [`minphase_factorization.json`](results/minphase_factorization.json). The run takes about 1 minute and only prints the results; `--full` adds the $N = 61$ SDP (about 5 minutes) and writes the file. It is not part of CI.

## Certification Benchmark (600 Filters)

[`run_certification_benchmark.jl`](run_certification_benchmark.jl) asks how often a discrete grid misses the real stopband peak, and whether the continuous envelope ever does. It draws 600 deterministic designs (`MersenneTwister(20261222)`): 5 orders × 3 formats (`Q1.15`, `Q1.17`, `Q1.23`) × 5 families (Remez lowpass, Remez highpass, Kaiser/Albrecht windowed, half-band, minimum-phase PD) × 8 repetitions. For each quantized filter it compares:

* the peak over the in-band bins of an `8N`-point FFT (rounded up to a power of two) plus the exact band edges;
* the "true" peak: a 65 536-point grid ($\ge 128N$) plus golden-section search around its 3 largest local maxima and the exact band edges;
* `bound_fir_band_continuous` on a fixed `16N` grid, and `certify_fir_stopband_continuous` with its adaptive grid. The script asserts zero violations of either.

Measured on 2026-12-25 (UTC) at commit `92be06b`, Android/Termux aarch64, Julia `1.11.4`, single thread, not pinned, with all 8 cores (performance and efficiency) available to the scheduler, so the times are indicative. The `cpu` field of the JSON (`cortex-a55`) is Julia's host detection, not necessarily the core used. Slack is the upper bound minus the true peak, median / p95. Times are single runs per filter, median per order, and include FFT planning. Raw summary: [`certification_600_summary.json`](results/certification_600_summary.json).

| $N$ | Envelope violations | `8N` grid + edges below true peak | ... by > 0.1 dB | Worst miss (dB) | Slack, `16N` (dB) | Slack, adaptive (dB) | Time, `16N` (ms) | Time, adaptive (ms) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 31 | 0/120 | 80 | 13 | 0.62 | 3.24 / 17.25 | 0.061 / 0.288 | 0.50 | 1.82 |
| 63 | 0/120 | 101 | 10 | 0.38 | 3.40 / 14.87 | 0.156 / 0.392 | 0.78 | 2.18 |
| 127 | 0/120 | 108 | 6 | 0.13 | 4.08 / 19.46 | 0.247 / 0.394 | 1.27 | 4.92 |
| 255 | 0/120 | 106 | 12 | 0.15 | 3.42 / 18.46 | 0.212 / 0.374 | 2.53 | 9.88 |
| 511 | 0/120 | 112 | 8 | 0.26 | 2.81 / 17.38 | 0.200 / 0.399 | 4.74 | 18.35 |
| **All** | 0/600 | 507 | 49 | 0.62 | 3.40 / 17.46 | 0.188 / 0.388 | 1.30 | 4.88 |

How to read it:

* Even with the exact band edges added, the `8N` grid was low in **507/600** filters, 49 of them by more than 0.1 dB, with a worst case of 0.62 dB. Misses below `1e-6 dB` are treated as `Float64` noise and not counted.
* *Edge effect:* we report the edge-inclusive count because it is the stricter comparison and the less favorable one to us. The plain `8N` bins, without the band edges, are low in 542/600 (63 by more than 0.1 dB, worst case 2.78 dB), because the largest misses occur when a band edge falls between bins.
* The fixed `16N` envelope is sound but loose on deep stopbands. The adaptive grid, which `ExportGate` uses, is what makes the bound tight.
* The true peak is itself numerical, so zero violations is supporting evidence. The guarantee comes from the analytic bound.

## How to Run (Linux / WSL2)

```bash
# 1. Run PhaseCraft.jl baselines (writes results/phasecraft_baselines.json)
julia --project=. experiments/baselines/run_phasecraft_baselines.jl

# 2. Run scipy.signal baselines (requires numpy and scipy)
python3 experiments/baselines/run_scipy_baselines.py

# 3. Run the MATLAB baselines (Signal Processing Toolbox and DSP System Toolbox)
matlab -batch "cd experiments/baselines; run_matlab_baselines"

# 4. Audit the quantized Q1.23 taps of the other tools with the exact same PhaseCraft certifier (one file or more)
julia --project=. experiments/baselines/run_phasecraft_baselines.jl --audit-external \
  experiments/baselines/results/scipy_baselines.json experiments/baselines/results/matlab_baselines.json

# 5. Print the comparison table and cross-check the spectra with NumPy
python3 experiments/baselines/compare_baselines.py

# 6. Certification benchmark (no SciPy needed; a few minutes on a phone, writes
#    results/certification_600_summary.json)
julia --project=. experiments/baselines/run_certification_benchmark.jl

# 7. Factorization alternatives of ADR-0004 (writes results/minphase_factorization.json)
julia --project=. experiments/baselines/run_minphase_factorization.jl --full
```

Without a MATLAB license, open a pull request that changes the harness or start the `run-baselines` workflow by hand: MathWorks licenses the products for public repositories on GitHub Actions.

If `scipy` is absent in a constrained local environment (for example Termux on Android), `run_scipy_baselines.py` exits with code `2` and prints `pip install numpy scipy` without fabricating any output. Generated files under `results/` are git-ignored, except the published summaries `certification_600_summary.json`, `comparison_compact.json` and `minphase_factorization.json`; external comparison tables belong in publications only after executing both runners and `--audit-external` in a clean Linux/WSL2 environment with `scipy` (and optionally `DSP.jl`) installed.
