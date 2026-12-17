#!/usr/bin/env python3
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
"""
Prepare an Icarus Verilog 12/13-compatible simulation copy of an unmodified
PhaseCraft.jl `*_fir.sv` module.

Icarus Verilog does not yet support IEEE 1800-2017 unpacked-array `localparam`
declarations (`COEFFS` and `BANK_ANTI`), whereas Vivado, Verilator, and Yosys
support them natively. This helper rewrites ONLY those two constant tables into
`initial`-loaded arrays inside a temporary build artifact while leaving the
original PhaseCraft-generated `*_fir.sv` completely untouched.
"""
from __future__ import annotations

import pathlib
import re
import sys

COEFFS_RE = re.compile(
    r"(?m)^    localparam logic signed \[COEFF_W-1:0\] COEFFS \[0:N_BANKS-1\]\[0:N_TAPS-1\] = '\{\n"
    r"(.*?)"
    r"\n    \};\n",
    re.DOTALL,
)
ANTI_RE = re.compile(
    r"(?m)^    localparam bit BANK_ANTI \[0:N_BANKS-1\] = '\{([^}]+)\};\n"
)


def rewrite_for_iverilog(src: str) -> str:
    m_c = COEFFS_RE.search(src)
    if not m_c:
        return src
    rows_raw = re.findall(r"'\{([^}]+)\}", m_c.group(1))
    if not rows_raw:
        raise ValueError("Could not parse COEFFS bank rows in FIR SV file")
    nb = len(rows_raw)
    assigns: list[str] = []
    nt = 0
    for b, row in enumerate(rows_raw):
        vals = [v.strip() for v in row.split(",") if v.strip()]
        nt = len(vals)
        for t, val in enumerate(vals):
            assigns.append(f"        COEFFS[{b}][{t}] = {val};")
    coeffs_repl = (
        f"    logic signed [COEFF_W-1:0] COEFFS [0:{nb - 1}][0:{nt - 1}];\n"
        f"    initial begin\n" + "\n".join(assigns) + "\n    end\n"
    )
    out = src[: m_c.start()] + coeffs_repl + src[m_c.end() :]

    m_a = ANTI_RE.search(out)
    if m_a:
        bits = [v.strip() for v in m_a.group(1).split(",") if v.strip()]
        a_assigns = [f"        BANK_ANTI[{b}] = {bit};" for b, bit in enumerate(bits)]
        anti_repl = (
            f"    bit BANK_ANTI [0:{len(bits) - 1}];\n"
            f"    initial begin\n" + "\n".join(a_assigns) + "\n    end\n"
        )
        out = out[: m_a.start()] + anti_repl + out[m_a.end() :]
    return out


def main() -> int:
    if len(sys.argv) != 3:
        print(f"Usage: {sys.argv[0]} <in_fir.sv> <out_sim_fir.sv>", file=sys.stderr)
        return 2
    src_path = pathlib.Path(sys.argv[1])
    dst_path = pathlib.Path(sys.argv[2])
    dst_path.parent.mkdir(parents=True, exist_ok=True)
    dst_path.write_text(rewrite_for_iverilog(src_path.read_text(encoding="utf-8")), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
