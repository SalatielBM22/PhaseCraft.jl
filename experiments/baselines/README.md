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

## How to Run (Linux / WSL2)

```bash
# 1. Run PhaseCraft.jl baselines (writes results/phasecraft_baselines.json)
julia --project=. experiments/baselines/run_phasecraft_baselines.jl

# 2. Run scipy.signal baselines (requires numpy and scipy)
python3 experiments/baselines/run_scipy_baselines.py

# 3. Audit SciPy's quantized Q1.23 taps with the exact same PhaseCraft certifier
julia --project=. experiments/baselines/run_phasecraft_baselines.jl \
  --audit-external experiments/baselines/results/scipy_baselines.json
```

If `scipy` is absent in a constrained local environment (for example Termux on Android), `run_scipy_baselines.py` exits with code `2` and prints `pip install numpy scipy` without fabricating any output. Generated JSON artifacts under `results/` are git-ignored; external comparison tables belong in publications only after executing both runners and `--audit-external` in a clean Linux/WSL2 environment with `scipy` (and optionally `DSP.jl`) installed.
