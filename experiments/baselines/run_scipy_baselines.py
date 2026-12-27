#!/usr/bin/env python3
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
"""Reproducible scipy.signal baseline generator matching run_phasecraft_baselines.jl.

Produces Q1.23 (round-half-to-even) quantized tap vectors for apples-to-apples
certification by `run_phasecraft_baselines.jl --audit-external`.
"""

import json
import pathlib
import platform
import sys
import time
from statistics import median

try:
    import numpy as np
    import scipy
    import scipy.signal as sig
except ImportError as exc:
    sys.stderr.write(
        f"Missing dependency ({exc}). Install numpy and scipy in this environment:\n"
        "  pip install numpy scipy\n"
    )
    sys.exit(2)

OUT_PATH = pathlib.Path(__file__).resolve().parent / "results" / "scipy_baselines.json"
FRAC_BITS = 23
Q_MAX = (1 << 23) - 1
Q_MIN = -(1 << 23)


def quantize_q1_23(taps: np.ndarray) -> list[int]:
    scale = float(1 << FRAC_BITS)
    # Python round() implements IEEE-754 convergent round-half-to-even.
    return [max(Q_MIN, min(Q_MAX, int(round(float(x) * scale)))) for x in taps]


def median_ms(fn, warmup: int = 1, reps: int = 5) -> float:
    for _ in range(warmup):
        fn()
    ts = []
    for _ in range(reps):
        t0 = time.perf_counter_ns()
        fn()
        ts.append((time.perf_counter_ns() - t0) / 1e6)
    return float(median(ts))


def pack_case(name: str, taps: np.ndarray, t_ms: float, note: str = "") -> dict:
    return {
        "case": name,
        "n_taps": int(len(taps)),
        "synth_median_ms": t_ms,
        "taps_f64": [float(x) for x in taps],
        "taps_q1_23_int": quantize_q1_23(taps),
        "note": note,
    }


def main() -> None:
    cases = []

    # 1. Classical minimax LPF (N=65, fp=0.20*fs, fs_stop=0.26*fs)
    fn_lp = lambda: sig.remez(65, [0.0, 0.20, 0.26, 0.5], [1.0, 0.0], fs=1.0)
    cases.append(pack_case("lpf_minimax_65", fn_lp(), median_ms(fn_lp, reps=7), "scipy.signal.remez"))

    # 1b. Least-squares LPF, same bands
    fn_ls = lambda: sig.firls(65, [0.0, 0.20, 0.26, 0.5], [1.0, 1.0, 0.0, 0.0], fs=1.0)
    cases.append(pack_case("lpf_ls_65", fn_ls(), median_ms(fn_ls, reps=7), "scipy.signal.firls"))

    # 2. Narrow audio HPF (25 -> 45 Hz @ 48 kHz; N=257 and N=1025)
    for n in (257, 1025):
        fn_hp = lambda n=n: sig.remez(n, [0.0, 25.0, 45.0, 24000.0], [0.0, 1.0], fs=48000.0)
        try:
            taps_hp = fn_hp()
            t_hp = median_ms(fn_hp, reps=3)
            cases.append(pack_case(f"hpf_narrow_{n}", taps_hp, t_hp, "scipy.signal.remez"))
        except Exception as exc:
            cases.append({
                "case": f"hpf_narrow_{n}",
                "n_taps": n,
                "error": f"{type(exc).__name__}: {exc}",
                "note": "scipy.signal.remez failed to converge",
            })

    # 3. Minimum-phase LPF (N=63, 0.20/0.28, >= 60 dB stopband via half=False)
    fn_mp = lambda: sig.minimum_phase(
        sig.remez(63, [0.0, 0.20, 0.28, 0.5], [1.0, 0.0], weight=[1.0, 10.0], fs=1.0),
        half=False,
    )
    cases.append(pack_case(
        "minphase_pd_63", fn_mp(), median_ms(fn_mp, reps=5),
        "remez + minimum_phase(half=False); no PD lift; default SciPy",
    ))

    # 3b. Same prototype with PhaseCraft's -100 dB positive-definite lift: |H|^2 + 1e-10 on the autocorrelation
    def fn_mp_lifted() -> np.ndarray:
        h_proto = sig.remez(63, [0.0, 0.20, 0.28, 0.5], [1.0, 0.0], weight=[1.0, 10.0], fs=1.0)
        p = np.convolve(h_proto, h_proto[::-1])
        p[len(h_proto) - 1] += 10.0 ** (-100.0 / 10.0)
        return sig.minimum_phase(p, method="homomorphic", half=True)

    cases.append(pack_case(
        "minphase_pd_63_lifted", fn_mp_lifted(), median_ms(fn_mp_lifted, reps=5),
        "remez + -100 dB PD lift on the autocorrelation + minimum_phase(half=True)",
    ))

    # 4. Half-band decimator (N=31, fp=0.20*fs)
    fn_hb = lambda: sig.remez(31, [0.0, 0.20, 0.30, 0.5], [1.0, 0.0], fs=1.0)
    cases.append(pack_case("halfband_decim_31", fn_hb(), median_ms(fn_hb, reps=7), "scipy.signal.remez"))

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "tool": "scipy.signal",
        "version": scipy.__version__,
        "numpy_version": np.__version__,
        "python_version": platform.python_version(),
        "os": platform.system(),
        "arch": platform.machine(),
        "coeff_format": "Q1.23",
        "cases": cases,
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_PATH}")


if __name__ == "__main__":
    main()
