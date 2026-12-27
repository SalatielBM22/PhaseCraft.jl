#!/usr/bin/env python3
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
"""Side-by-side table of PhaseCraft.jl and every audited external tool.

Reads results/phasecraft_baselines.json and results/external_audit.json, checks the PhaseCraft spectra with NumPy, and
writes results/comparison_summary.md and results/comparison_compact.json.
"""
import json
import math
import pathlib
import platform

import numpy as np

RESULTS = pathlib.Path(__file__).resolve().parent / "results"
VARIANTS = ("_lifted", "_direct", "_designfilt")  # external-only cases, compared with the PhaseCraft case without the suffix


def numpy_stopband_db(taps_int, n_fft, w_lo, w_hi):
    """Stopband peak over the FFT bins strictly inside the band plus both edges, as ContinuousBounds.jl samples it."""
    h = np.asarray(taps_int, dtype=np.float64) / 2.0**23
    spec = np.abs(np.fft.rfft(h, n=n_fft))
    w = 2.0 * math.pi * np.arange(len(spec)) / n_fft
    inside = spec[(w > w_lo + 1e-14) & (w < w_hi - 1e-14)]
    edges = [abs(np.sum(h * np.exp(-1j * e * np.arange(len(h))))) for e in (w_lo, w_hi)]
    peak = max([*inside, *edges])
    return 20.0 * math.log10(peak) if peak > 1e-15 else -300.0


def structure(c):
    notes = []
    if "schur_cohn_status" in c:
        notes.append(f"`{c['schur_cohn_status']}` (`max_k` {c['schur_cohn_max_k']:.4f})")
    if "exact_structural_zeros" in c:
        notes.append(f"exact zeros {c['exact_structural_zeros']}/{c['expected_structural_zeros']}")
    if "remez_precision_bits" in c:
        notes.append(f"{c['remez_precision_bits']}-bit Remez")
    return "; ".join(notes) or "—"


def row(case, tool, c):
    if "stopband_upper_bound_db" not in c:
        return f"| `{case}` | {tool} | failed: {str(c.get('error', '?'))[:80].replace('|', '/')} | — | — | — | — |"
    return (f"| `{case}` | {tool} | {c['stopband_nominal_db']:.2f} / {c['stopband_upper_bound_db']:.2f} | "
            f"{c['passband_ripple_upper_db']:.4f} | {c['synth_median_ms']:.2f} | {c['min_acc_bits_l1_bound']} | {structure(c)} |")


def main():
    pc = json.loads((RESULTS / "phasecraft_baselines.json").read_text(encoding="utf-8"))
    tools = json.loads((RESULTS / "external_audit.json").read_text(encoding="utf-8"))["tools"]
    pc_cases = {c["case"]: c for c in pc["cases"]}
    ext = {t["source_tool"]: {c["case"]: c for c in t["cases"]} for t in tools}

    delta = {}
    for name, c in pc_cases.items():
        delta[name] = abs(numpy_stopband_db(c["taps_q1_23_int"], c["n_fft_cert"], *c["stopband_rad"]) - c["stopband_nominal_db"])
    assert max(delta.values()) < 1e-10, f"NumPy and FFTL.jl disagree: {delta}"

    versions = ", ".join([f"PhaseCraft.jl {pc['version']} (Julia {pc['julia_version']})"]
                         + [f"{t['source_tool']} {t['source_version']}" for t in tools])
    lines = [f"{platform.system()} {platform.machine()}: {versions}.", "",
             "| Case | Tool | Stopband peak / upper bound (dB) | Passband ripple (dB) | Time (ms) | `minAcc` | Structure |",
             "| :--- | :--- | ---: | ---: | ---: | ---: | :--- |"]
    compact = []
    for name in dict.fromkeys([*pc_cases, *(n for cases in ext.values() for n in cases)]):
        base = next((name.removesuffix(v) for v in VARIANTS if name.endswith(v)), name)
        entry = {"case": name}
        if name in pc_cases:
            lines.append(row(name, "PhaseCraft.jl", pc_cases[name]))
            entry["phasecraft"] = pc_cases[name]
            entry["numpy_rfft_delta_db"] = delta[name]
        else:
            entry["compare_with"] = base
        for tool, cases in ext.items():
            if name in cases:
                lines.append(row(name, tool, cases[name]))
                entry[tool] = cases[name]
        compact.append({k: ({a: b for a, b in v.items() if a != "taps_q1_23_int"} if isinstance(v, dict) else v)
                        for k, v in entry.items()})
    lines += ["", f"NumPy and `FFTL.jl` agree on the PhaseCraft stopband peaks within {max(delta.values()):.1e} dB.", ""]
    (RESULTS / "comparison_summary.md").write_text("\n".join(lines), encoding="utf-8")
    meta = {"os": platform.system(), "arch": platform.machine(), "julia": pc["julia_version"], "phasecraft": pc["version"],
            "tools": {t["source_tool"]: t["source_version"] for t in tools}, "numpy": np.__version__}
    (RESULTS / "comparison_compact.json").write_text(json.dumps({"meta": meta, "cases": compact}, indent=2) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
