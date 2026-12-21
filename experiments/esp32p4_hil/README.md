<!-- SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22 -->
<!-- SPDX-License-Identifier: Apache-2.0 -->

# ESP32-P4 Phase 1 Hardware-in-the-Loop (HIL) Verification Harness

Standalone, zero-heap bare-metal Rust (`#![no_std]`) harness validating unmodified `PhaseCraft.jl`-generated DSP crates directly on the **Waveshare ESP32-P4-WIFI6-POE-ETH** (`RV32IMAFC` 360 MHz, hardware `f32` FPU, **no** `f64` FPU, `IP101GRI` 100 Mbps RMII PHY via `babasha/esp-p4-eth` rev `80bd1fe2d0dd51209e709ee9207f54a842b4e0c0`).

## 1. Phase 1 vs. Planned Phase 2 Architecture

| Phase | Transport & Clocking | Stack | Verification Objective |
| :--- | :--- | :--- | :--- |
| **Phase 1 (this directory)** | Binary UDP (`PCH1`/`PCH2`, port `48000`, 48-sample / 1 ms blocks, unfragmented MTU) | Pure Rust `#![no_std]` + `babasha/esp-p4-eth` + `embassy-net` | Digital bit-exact parity (`0 LSB` fixed-point & PCM shaper), `DsF32` vs. `f32` / `soft-f64` accuracy against `BigFloat(256)`, and empirical `mcycle` latency |
| **Phase 2 (planned)** | IEEE 1588 PTP (`esp_ptp`) + AES67 / RAVENNA AoIP | ESP-IDF + AoIP host bridge (OpenSoundMeter / REW via **Digisynthetic AES67 VSC** or **RAVENNA VSC**; *note: Dante Virtual Soundcard (DVS) does not support AES67*) | Real-time continuous acoustic streaming and electroacoustic room/loudspeaker measurements |

## 2. Verified Kernels & Layered Error Budget

1. **`BypassFixed` (`mode = 0`):** zero-skew digital passthrough establishing transport integrity (`0` dropped/corrupted frames, `0 LSB` baseline before evaluating any DSP kernel).
2. **`RustFirFixed` (`mode = 1`):** unmodified `CodegenRust` (`Q1.23` 63-tap Vaidyanathan–Nguyen half-band FIR, convergent round-half-to-even + symmetric saturation) — requires **`0 LSB`** silicon parity.
3. **`RustFirF32` (`mode = 2`):** plain RV32IMAFC hardware `f32` baseline over identical quantized taps.
4. **`RustFirDs32` (`mode = 3`):** unmodified `CodegenRustDoubleSingle` (`f32 + f32`, ~48-bit significand using only the hardware `f32` FPU via Dekker `TwoProduct` + Joldes `AccurateDWPlusDW`) — measured against `BigFloat(256)` and contrasted in `mcycle` against `soft-f64`.
5. **`RustFirSoftF64` (`mode = 4`):** software-emulated IEEE `binary64` baseline on RV32IMAFC (`__adddf3` / `__muldf3`).
6. **`PcmNoiseShaper` (`mode = 5`):** unmodified `PsychoacousticNoiseShaper` (9th-order convex SOCP monic FIR error-feedback @ `48 kHz`, `:psychoacoustic_f` / `:terhardt_quiet` Terhardt 1979 threshold-in-quiet curve, `16`-bit PCM + 2-LSB `SplitMix64` TPDF dither) — requires **`0 LSB`** silicon parity with and without dither.

## 3. ESP32-P4 Silicon Invariants (Fail-Closed)

* **L2 cache SRAM boundary (`0x4FF80000`):** the upper 256 KB (`0x4FF80000..0x4FFC0000`) backs the L2 cache. [`firmware/memory.x`](firmware/memory.x) places `RAM_DMA` at `0x4FF40000` (`64 KB`) and `RAM` at `0x4FF50000` (`192 KB`, ending strictly at `0x4FF80000`).
* **128-byte aligned, non-`NOLOAD` `.dma_bss`:** `DMA_RESOURCES` in [`firmware/src/main.rs`](firmware/src/main.rs) lives in `#[link_section = ".dma_bss"]`, aligned to 128 B L2 cache lines and loaded zero-initialized on RAM boot.
* **Compiler optimization profile:** `[profile.dev] opt-level = 1` (never `0`, which overflows the 192 KB SRAM below `0x4FF80000`, and never `"s"`, which can perturb MDIO polling timing).
* **Empirical `mcycle` vs. formal WCET:** [`firmware/src/mcycle.rs`](firmware/src/mcycle.rs) reads `mcycleh`/`mcycle` with a rollover-safe `hi1 == hi2` loop. Reported `p50`/`p95`/`p99`/`max` deltas per 48-sample block (`360_000` cycles/ms budget @ 360 MHz) are **empirical on-silicon latency measurements**, never formal static WCET proofs. BMOA (`<B, M, O>`) numerical attribution remains strictly separate from cycle profiling.
* **Soft-float ELF audit:** [`scripts/audit_elf_softfloat.sh`](scripts/audit_elf_softfloat.sh) verifies zero `__addsf3`/`__subsf3`/`__mulsf3`/`__divsf3` calls inside DS32 and `f32` routines, restricting `__adddf3`/`__muldf3` soft-float symbols strictly to `RustFirSoftF64` / `PcmNoiseShaper`.

## 4. Exact Reproduction Commands

```bash
# 1. Host protocol unit tests (offline)
cargo test --manifest-path experiments/esp32p4_hil/protocol/Cargo.toml

# 2. Generate unmodified no_std Rust crates + BigFloat(256) reference bundle
julia --project=. experiments/esp32p4_hil/scripts/generate_hil_crates.jl

# 3. Offline loopback self-test of host framing & verifier (no hardware needed)
julia --project=. experiments/esp32p4_hil/host/run_hil_bench.jl --self-test

# 4. Cross-compile RV32IMAFC firmware (on workstation with rustup target installed)
rustup target add riscv32imafc-unknown-none-elf
cargo build --release --manifest-path experiments/esp32p4_hil/firmware/Cargo.toml

# 5. Audit ELF DMA/stack bounds and zero f32 soft-float in DS32
bash experiments/esp32p4_hil/scripts/audit_elf_softfloat.sh \
  experiments/esp32p4_hil/firmware/target/riscv32imafc-unknown-none-elf/release/esp32p4-phasecraft-hil

# 6. Flash to Waveshare ESP32-P4-ETH and execute Phase 1 bench suite
espflash flash --ram --no-stub --chip esp32p4 \
  experiments/esp32p4_hil/firmware/target/riscv32imafc-unknown-none-elf/release/esp32p4-phasecraft-hil
julia --project=. experiments/esp32p4_hil/host/run_hil_bench.jl \
  --host 192.168.10.2 --port 48000 \
  --bundle experiments/esp32p4_hil/generated/hil_reference_bundle.json \
  --out experiments/esp32p4_hil/measurements/phase1_esp32p4_hil.json
```

*Generated artifacts under `experiments/esp32p4_hil/generated/` and Cargo `target/` directories are git-ignored and regenerated deterministically via `generate_hil_crates.jl`.*
