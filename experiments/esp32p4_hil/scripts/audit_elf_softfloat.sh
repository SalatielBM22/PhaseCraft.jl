#!/usr/bin/env bash
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
#
# Post-build ELF audit for ESP32-P4 Phase 1 HIL firmware (RV32IMAFC):
#   1. Verify `.dma_bss` resides strictly below L2 cache backing SRAM (< 0x4FF80000)
#      and is aligned to 128-byte L2 cache lines.
#   2. Verify `_stack_start` <= 0x4FF80000.
#   3. Verify zero single-precision soft-float calls (`__mulsf3`, `__addsf3`, `__subsf3`)
#      inside `phasecraft_fir_ds32` (confirming hardware RV32IMAFC FPU execution).
set -euo pipefail

ELF="${1:-experiments/esp32p4_hil/firmware/target/riscv32imafc-unknown-none-elf/release/esp32p4-phasecraft-hil}"
if [ ! -f "$ELF" ]; then
  echo "ERROR: ELF not found at $ELF" >&2
  exit 1
fi

OBJDUMP="${OBJDUMP:-$(command -v llvm-objdump || command -v riscv32-esp-elf-objdump || command -v rust-objdump || true)}"
NM="${NM:-$(command -v llvm-nm || command -v riscv32-esp-elf-nm || command -v rust-nm || true)}"
if [ -z "$OBJDUMP" ] || [ -z "$NM" ]; then
  echo "ERROR: need llvm-objdump/llvm-nm (or riscv32-esp-elf-* / cargo-binutils)" >&2
  exit 1
fi

echo "=== 1. DMA & SRAM Boundary Check (< 0x4FF80000, 128 B alignment) ==="
python3 - "$ELF" "$NM" <<'PY'
import subprocess, sys
elf, nm = sys.argv[1], sys.argv[2]
out = subprocess.check_output([nm, "-n", elf], text=True)
dma_syms = []
stack_addr = None
for line in out.splitlines():
    parts = line.split()
    if len(parts) < 3:
        continue
    addr = int(parts[0], 16)
    name = parts[2]
    if "DMA_RESOURCES" in name:
        dma_syms.append((addr, name))
    if name == "_stack_start":
        stack_addr = addr

assert dma_syms, "DMA_RESOURCES symbol not found in ELF"
for addr, name in dma_syms:
    print(f"  {name} @ 0x{addr:08x}")
    assert 0x4FF40000 <= addr < 0x4FF50000, f"{name} outside RAM_DMA: 0x{addr:08x}"
    assert (addr % 128) == 0, f"{name} not 128-byte aligned: 0x{addr:08x}"

if stack_addr is not None:
    print(f"  _stack_start @ 0x{stack_addr:08x}")
    assert stack_addr <= 0x4FF80000, f"_stack_start crosses L2 cache SRAM: 0x{stack_addr:08x}"
print("DMA_AND_STACK_GATE=PASS")
PY

echo "=== 2. Hardware f32 FPU Audit (0 soft-float f32 in DS32 / f32 DSP routines) ==="
SF32_HITS=$("$OBJDUMP" -d --demangle "$ELF" | awk '
  /<.*(phasecraft_fir_ds32|process_sample_f32_baseline|handle_packet).*>/ { in_ds=1; fn=$0; next }
  /^[0-9a-f]+ <.*>:/ { in_ds=0 }
  in_ds && /(__addsf3|__subsf3|__mulsf3|__divsf3)/ { print fn " :: " $0 }
' || true)

if [ -n "$SF32_HITS" ]; then
  echo "FAIL: Single-precision soft-float calls found inside DS32 / f32 DSP routines:"
  echo "$SF32_HITS"
  exit 1
fi
echo "DS32_HW_FPU_GATE=PASS (0 __addsf3/__subsf3/__mulsf3/__divsf3 calls)"

echo "=== 3. Soft-f64 Comparator Symbol Summary (expected only for RustFirSoftF64 / PcmNoiseShaper) ==="
"$NM" "$ELF" | grep -E "__(add|sub|mul|div)df3" || echo "  (none)"
