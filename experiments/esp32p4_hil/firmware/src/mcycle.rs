// SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
// SPDX-License-Identifier: MPL-2.0

//! Rollover-safe 64-bit RISC-V `mcycle` reader for empirical cycle telemetry.
//!
//! IMPORTANT (Wilhelm et al., 2008): `mcycle` deltas measure empirical per-block
//! execution latency on silicon, NOT a formal static WCET proof.

#[cfg(target_arch = "riscv32")]
#[inline(always)]
pub fn read_mcycle() -> u64 {
    use core::arch::asm;
    let mut hi1: u32;
    let mut lo: u32;
    let mut hi2: u32;
    loop {
        unsafe {
            asm!(
                "fence",
                "csrr {hi1}, mcycleh",
                "csrr {lo}, mcycle",
                "csrr {hi2}, mcycleh",
                hi1 = out(reg) hi1,
                lo = out(reg) lo,
                hi2 = out(reg) hi2,
                options(nomem, nostack)
            );
        }
        if hi1 == hi2 {
            return ((hi1 as u64) << 32) | (lo as u64);
        }
    }
}

#[cfg(not(target_arch = "riscv32"))]
#[inline(always)]
pub fn read_mcycle() -> u64 {
    0
}
