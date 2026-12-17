#!/usr/bin/env python3
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
"""
Real FPGA synthesis resource audit for PhaseCraft.jl generated `*_fir.sv` modules
targeting AMD/Xilinx 7-Series Artix-7 (`synth_xilinx -family xc7`) via Yosys.

Notes:
- Leaves the generated `*_fir.sv` completely untouched on disk.
- Stock Ubuntu `yosys` (without `yosys-slang`) does not parse IEEE 1800-2017
  unpacked 2D `localparam` array initializers (`COEFFS` / `BANK_ANTI`) or 2D
  unpacked register arrays (`prod_reg[b][t]`). This script lowers ONLY those
  constructs into semantically identical 1D arrays and combinational `case`
  functions in a temporary file before invoking:
    `yosys -p "read_verilog -sv ...; synth_xilinx -flatten -family xc7 -top <mod>; stat -json"`
- Reports real post-synthesis cell counts (`DSP48E1`, `LUT*`, `FD*`, `CARRY4`).
  Place-and-route F_max / WNS / WHS remain the responsibility of Vivado or openXC7.
"""
from __future__ import annotations

import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile

COEFFS_RE = re.compile(
    r"(?m)^    localparam logic signed \[COEFF_W-1:0\] COEFFS \[0:N_BANKS-1\]\[0:N_TAPS-1\] = '\{\n"
    r"(.*?)"
    r"\n    \};\n",
    re.DOTALL,
)
ANTI_RE = re.compile(
    r"(?m)^    localparam bit BANK_ANTI \[0:N_BANKS-1\] = '\{([^}]+)\};\n"
)
MOD_RE = re.compile(r"(?m)^module\s+([A-Za-z_][A-Za-z0-9_]*)\b")
COEFF_SEXT_RE = re.compile(
    r"\$signed\(\{\{\(PROD_W-COEFF_W\)\{COEFFS\[([^\]\[]+)\]\[([^\]\[]+)\]\[COEFF_W-1\]\}\},\s*COEFFS\[\1\]\[\2\]\}\)"
)


def lower_for_stock_yosys(src: str) -> str:
    out = src

    # 1. Replace COEFFS table with a sign-extended combinational function _pc_coeff_sext(b, t)
    m_c = COEFFS_RE.search(out)
    if m_c:
        rows_raw = re.findall(r"'\{([^}]+)\}", m_c.group(1))
        if not rows_raw:
            raise ValueError("Failed to parse COEFFS table in FIR SystemVerilog")
        cases_c: list[str] = []
        for b, row in enumerate(rows_raw):
            vals = [v.strip() for v in row.split(",") if v.strip()]
            for t, val in enumerate(vals):
                cases_c.append(f"            ({b} * N_TAPS + {t}): _pc_coeff_raw = {val};")
        fn_c = (
            "    function automatic logic signed [COEFF_W-1:0] _pc_coeff_raw(input int b, input int t);\n"
            "        case (b * N_TAPS + t)\n"
            + "\n".join(cases_c)
            + "\n            default: _pc_coeff_raw = '0;\n"
            "        endcase\n"
            "    endfunction\n"
            "    function automatic logic signed [PROD_W-1:0] _pc_coeff_sext(input int b, input int t);\n"
            "        logic signed [COEFF_W-1:0] tmp;\n"
            "        tmp = _pc_coeff_raw(b, t);\n"
            "        _pc_coeff_sext = $signed({{(PROD_W-COEFF_W){tmp[COEFF_W-1]}}, tmp});\n"
            "    endfunction\n"
        )
        out = out[: m_c.start()] + fn_c + out[m_c.end() :]
        out = COEFF_SEXT_RE.sub(r"_pc_coeff_sext(\1, \2)", out)
        out = re.sub(r"COEFFS\[([^\]\[]+)\]\[([^\]\[]+)\]", r"_pc_coeff_raw(\1, \2)", out)

    # 2. Replace BANK_ANTI table with a combinational function _pc_bank_anti(b)
    m_a = ANTI_RE.search(out)
    if m_a:
        bits = [v.strip() for v in m_a.group(1).split(",") if v.strip()]
        cases_a = [f"            {b}: _pc_bank_anti = {bit};" for b, bit in enumerate(bits)]
        fn_a = (
            "    function automatic logic _pc_bank_anti(input int b);\n"
            "        case (b)\n"
            + "\n".join(cases_a)
            + "\n            default: _pc_bank_anti = 1'b0;\n"
            "        endcase\n"
            "    endfunction\n"
        )
        out = out[: m_a.start()] + fn_a + out[m_a.end() :]
        out = re.sub(r"BANK_ANTI\[([^\]\[]+)\]", r"_pc_bank_anti(\1)", out)

    # 3. Flatten 2D unpacked prod_reg [0:N_BANKS-1][0:N_MULT-1] -> 1D [0:N_BANKS*N_MULT-1]
    out = out.replace(
        "logic signed [PROD_W-1:0]   prod_reg [0:N_BANKS-1][0:N_MULT-1];",
        "logic signed [PROD_W-1:0]   prod_reg [0:(N_BANKS*N_MULT)-1];",
    )
    out = re.sub(
        r"prod_reg\[([^\]\[]+)\]\[([^\]\[]+)\]",
        r"prod_reg[(\1)*N_MULT + (\2)]",
        out,
    )
    return out


def synthesize_one(sv_path: pathlib.Path) -> dict:
    src = sv_path.read_text(encoding="utf-8")
    m = MOD_RE.search(src)
    if not m:
        raise ValueError(f"No module declaration found in {sv_path}")
    mod_name = m.group(1)
    lowered = lower_for_stock_yosys(src)

    with tempfile.TemporaryDirectory() as td:
        tmp_sv = pathlib.Path(td) / sv_path.name
        stat_json = pathlib.Path(td) / "stat.json"
        tmp_sv.write_text(lowered, encoding="utf-8")
        yosys_cmd = (
            f"read_verilog -sv {tmp_sv}; "
            f"synth_xilinx -flatten -family xc7 -top {mod_name}; "
            f"tee -q -o {stat_json} stat -json"
        )
        proc = subprocess.run(
            ["yosys", "-q", "-p", yosys_cmd],
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0:
            raise RuntimeError(
                f"Yosys XC7 synthesis failed for {sv_path} ({mod_name}):\n{proc.stderr}\n{proc.stdout}"
            )
        stats = json.loads(stat_json.read_text(encoding="utf-8"))
        design = stats.get("design", {})
        cells = design.get("num_cells_by_type", {})

        dsp = int(cells.get("DSP48E1", 0))
        luts = sum(int(v) for k, v in cells.items() if k.startswith("LUT"))
        ffs = sum(int(v) for k, v in cells.items() if k.startswith("FD"))
        carries = int(cells.get("CARRY4", 0))
        total = int(design.get("num_cells", sum(cells.values())))
        if total <= 0:
            raise RuntimeError(f"Yosys synthesized 0 cells for {mod_name}")
        return {
            "file": sv_path.as_posix(),
            "module": mod_name,
            "total_cells": total,
            "DSP48E1": dsp,
            "LUTs": luts,
            "FFs": ffs,
            "CARRY4": carries,
            "cells_by_type": cells,
        }


def main() -> int:
    if len(sys.argv) < 2:
        print(f"Usage: {sys.argv[0]} <fir1.sv> [fir2.sv ...]", file=sys.stderr)
        return 2
    if shutil.which("yosys") is None:
        print("ERROR: 'yosys' executable not found in PATH.", file=sys.stderr)
        return 1

    results = []
    for arg in sys.argv[1:]:
        p = pathlib.Path(arg)
        if not p.is_file():
            print(f"ERROR: file not found: {p}", file=sys.stderr)
            return 2
        res = synthesize_one(p)
        results.append(res)
        print(
            f"YOSYS_XC7_PASS | {res['module']:30s} | DSP48E1={res['DSP48E1']:3d} | "
            f"LUTs={res['LUTs']:5d} | FFs={res['FFs']:5d} | CARRY4={res['CARRY4']:4d} | total={res['total_cells']}"
        )

    summary_path = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary_path:
        lines = [
            "## Yosys Artix-7 (`xc7`) Post-Synthesis Resource Audit",
            "",
            "| Module | `DSP48E1` | `LUT1–LUT6` | Flip-Flops (`FD*`) | `CARRY4` | Total Cells |",
            "| :--- | ---: | ---: | ---: | ---: | ---: |",
        ]
        for r in results:
            lines.append(
                f"| `{r['module']}` | {r['DSP48E1']} | {r['LUTs']} | {r['FFs']} | {r['CARRY4']} | {r['total_cells']} |"
            )
        lines += [
            "",
            "*Note: Post-synthesis resource audit via `yosys synth_xilinx -flatten -family xc7`. "
            "Place-and-route timing closure ($F_{\\max}$, WNS/WHS) requires Vivado or `openXC7` (`experiments/fpga_bench/rtl/Makefile`).*",
            "",
        ]
        with open(summary_path, "a", encoding="utf-8") as sf:
            sf.write("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
