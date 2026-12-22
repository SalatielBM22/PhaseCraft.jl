<!-- SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22 -->
<!-- SPDX-License-Identifier: Apache-2.0 -->

# External Baseline Harness (`experiments/baselines/`)

Reproducible, *apples-to-apples* comparison harness evaluating both **`PhaseCraft.jl`** and **`scipy.signal`** under the **exact same post-quantization metrological ruler**: `Q1.23` convergent round-half-to-even quantization, continuous-frequency Peano/Lipschitz envelopes (`ContinuousBounds.jl` with IEEE Std 754-2019 outward rounding), `minAccBitsL1Bound` bit-growth sizing, and `BigFloat(256)` Schur–Cohn certification.

## Canonical Benchmark Cases

| Case ID | Problem | Order $N$ | Band Spec | Dedicated Checks |
| :--- | :--- | ---: | :--- | :--- |
| `lpf_minimax_65` | Classical minimax LPF | 65 | $f_p = 0.20\,f_s$, $f_s^{\text{stop}} = 0.26\,f_s$ | Continuous stopband/passband bounds + median synthesis time |
| `hpf_narrow_257` | Narrow audio HPF | 257 | `25 → 45 Hz @ 48 kHz` | `FilipRemez` precision ladder vs. `scipy.signal.remez` convergence |
| `hpf_narrow_1025` | Very narrow audio HPF | 1 025 | `25 → 45 Hz @ 48 kHz` | `FilipRemez` precision ladder vs. `scipy.signal.remez` convergence |
| `minphase_pd_63` | Minimum-phase LPF ($\ge 60\text{ dB}$) | 63 | $f_p = 0.20\,f_s$, $f_s^{\text{stop}} = 0.28\,f_s$ | `BigFloat(256)` Schur–Cohn (`status`, `max_k`) + continuous bounds |
| `halfband_decim_31` | Half-band decimator | 31 | $f_p = 0.20\,f_s$, $f_s^{\text{stop}} = 0.30\,f_s$ | Exact post-quantization structural zeros + `minAccBitsL1Bound` |

## Measured Results ([run `50939706641`](https://github.com/SalatielBM22/PhaseCraft.jl/actions/runs/50939706641))

GitHub Actions `ubuntu-latest` (Linux x86_64), commit `251a9ea`: `PhaseCraft.jl v0.1.0` (Julia `1.11.9`) vs. `scipy.signal v1.18.1` (NumPy `2.5.5`, Python `3.12.16`). Both tap sets are `Q1.23` and audited by the same certifier. Stopband columns are nominal grid peak / continuous upper bound; passband ripple is the continuous upper bound.

| Case | `PhaseCraft.jl` stopband (dB) | `scipy.signal` stopband (dB) | Passband ripple PC / SciPy (dB) | Median time PC / SciPy (ms) | `minAcc` PC / SciPy | Structure | NumPy vs. `FFTL.jl` (dB) |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- | ---: |
| `lpf_minimax_65` | -68.05 / -67.94 | -68.02 / -67.91 | 0.0070 / 0.0070 | 5.11 / 0.11 | 48 / 48 | — | 1.79e-12 |
| `hpf_narrow_257` | -6.86 / -6.86 | -6.86 / -6.86 | 8.5090 / 8.5445 | 2 114.32 / 0.98 | 48 / 48 | PC used 128-bit Remez (8 iterations) | 3.55e-15 |
| `hpf_narrow_1025` | -13.98 / -13.97 | -13.98 / -13.97 | 3.5245 / 3.5409 | 154.30 / 20.98 | 49 / 49 | PC used 53-bit Remez (7 iterations) | 8.88e-15 |
| `minphase_pd_63` | -93.30 / -93.04 | -94.35 / -94.04 | 0.0033 / 0.0033 | 6.83 / 1.41 | 49 / 49 | PC `strictly_minimum_phase` (`max_k = 0.7692`); SciPy `non_minimum_phase` (`max_k = 1.7801`) | 1.65e-11 |
| `halfband_decim_31` | -57.37 / -57.34 | -57.33 / -57.30 | 0.0236 / 0.0237 | 0.89 / 0.07 | 48 / 48 | exact zeros: PC 14/14, SciPy 0/14 | 0.00 |

* **Narrow HPFs are limited by physics, not by either solver.** With a 20 Hz transition at 48 kHz, $\Delta f \cdot N / f_s$ is only 0.11 (`N = 257`) and 0.43 (`N = 1025`), far below the several units a deep stopband needs. Both tools therefore reach the same `-6.86` and `-13.98 dB`; neither result is a usable high-pass.
* **SciPy synthesizes faster in every case**, and its `minphase_pd_63` stopband is about 1 dB deeper. The `PhaseCraft.jl` differences are the post-quantization structure (strict minimum phase, exact half-band zeros) and the certificate.
* **Independent FFT check:** NumPy (`pocketfft`) and `FFTL.jl` agree on the nominal stopband peak within `1.654e-11 dB` over all 5 cases.

## Certification Benchmark (600 Filters)

[`run_certification_benchmark.jl`](run_certification_benchmark.jl) asks how often a discrete grid misses the real stopband peak, and whether the continuous envelope ever does. It draws 600 deterministic designs (`MersenneTwister(20261222)`): 5 orders × 3 formats (`Q1.15`, `Q1.17`, `Q1.23`) × 5 families (Remez lowpass, Remez highpass, Kaiser/Albrecht windowed, half-band, minimum-phase PD) × 8 repetitions. For each quantized filter it compares:

* the peak over the in-band bins of an `8N`-point FFT (rounded up to a power of two);
* the "true" peak: a 65 536-point grid ($\ge 128N$) plus golden-section search around its 3 largest local maxima and the exact band edges;
* `bound_fir_band_continuous` on a fixed `16N` grid, and `certify_fir_stopband_continuous` with its adaptive grid. The script asserts zero violations of either.

Measured on 2026-12-22 (UTC), Android/Termux aarch64, Julia `1.11.4`, single thread confined by Android to the efficiency cores (`cortex-a55`), so the times are pessimistic: an earlier run with the performance cores available was about 4–5 times faster at every order, with identical dB results. Slack is the upper bound minus the true peak, median / p95. Times are single runs per filter, median per order, and include FFT planning.

| $N$ | Envelope violations | `8N` grid below true peak | ... by > 0.1 dB | Worst miss (dB) | Worst miss, grid + edges (dB) | Slack, `16N` (dB) | Slack, adaptive (dB) | Time, `16N` (ms) | Time, adaptive (ms) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 31 | 0/120 | 96 | 19 | 2.78 | 0.62 | 3.24 / 17.25 | 0.061 / 0.288 | 1.92 | 9.24 |
| 63 | 0/120 | 111 | 14 | 2.33 | 0.38 | 3.40 / 14.87 | 0.156 / 0.392 | 3.20 | 11.54 |
| 127 | 0/120 | 112 | 8 | 0.50 | 0.13 | 4.08 / 19.46 | 0.247 / 0.394 | 5.98 | 28.64 |
| 255 | 0/120 | 110 | 13 | 0.67 | 0.15 | 3.42 / 18.46 | 0.212 / 0.374 | 11.16 | 50.48 |
| 511 | 0/120 | 113 | 9 | 0.69 | 0.26 | 2.81 / 17.38 | 0.200 / 0.399 | 21.24 | 84.38 |
| **All** | 0/600 | 542 | 63 | 2.78 | 0.62 | 3.40 / 17.46 | 0.188 / 0.388 | 5.56 | 24.53 |

How to read it:

* The grid was low in 542 of 600 filters, but usually by little: the median miss is 0.011 dB. Misses below `1e-6 dB` are treated as `Float64` noise and not counted.
* The largest misses come from the band edge falling between bins. Adding the exact band edges to the grid still leaves 507 filters low, 49 of them by more than 0.1 dB, with a worst case of 0.62 dB.
* The fixed `16N` envelope is sound but loose on deep stopbands. The adaptive grid, which `ExportGate` uses, is what makes the bound tight.
* The true peak is itself numerical, so zero violations is supporting evidence. The guarantee comes from the analytic bound.

## How to Run (Linux / WSL2)

```bash
# 1. Run PhaseCraft.jl baselines (writes results/phasecraft_baselines.json)
julia --project=. experiments/baselines/run_phasecraft_baselines.jl

# 2. Run scipy.signal baselines (requires numpy and scipy)
python3 experiments/baselines/run_scipy_baselines.py

# 3. Audit SciPy's quantized Q1.23 taps with the exact same PhaseCraft certifier
julia --project=. experiments/baselines/run_phasecraft_baselines.jl \
  --audit-external experiments/baselines/results/scipy_baselines.json

# 4. Certification benchmark (no SciPy needed; a few minutes on a phone, writes
#    results/certification_600_summary.json)
julia --project=. experiments/baselines/run_certification_benchmark.jl
```

If `scipy` is absent in a constrained local environment (for example Termux on Android), `run_scipy_baselines.py` exits with code `2` and prints `pip install numpy scipy` without fabricating any output. Generated JSON artifacts under `results/` are git-ignored; external comparison tables belong in publications only after executing both runners and `--audit-external` in a clean Linux/WSL2 environment with `scipy` (and optionally `DSP.jl`) installed.
