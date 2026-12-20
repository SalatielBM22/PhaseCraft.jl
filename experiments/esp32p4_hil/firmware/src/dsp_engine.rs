// SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
// SPDX-License-Identifier: MPL-2.0

//! Zero-allocation, `#![no_std]`, safe Rust DSP block engine wrapping unmodified
//! `PhaseCraft.jl`-generated crates for ESP32-P4 Phase 1 HIL benchmarking.
//!
//! Runs four apples-to-apples FIR arithmetic realizations over identical quantized
//! taps plus the psychoacoustic PCM noise shaper:
//! - `BypassFixed` (0-skew digital loopback baseline)
//! - `RustFirFixed` (`CodegenRust`, Q1.23 exact 0-LSB convergent rounding)
//! - `RustFirF32` (plain RV32IMAFC hardware `f32` baseline)
//! - `RustFirDs32` (`CodegenRustDoubleSingle`, `f32+f32` ~48-bit on HW `f32` FPU)
//! - `RustFirSoftF64` (software-emulated `f64` comparator on RV32IMAFC)
//! - `PcmNoiseShaper` (`PsychoacousticNoiseShaper`, 16-bit + 2-LSB TPDF)

use core::hint::black_box;

use phasecraft_fir::{PhaseCraftHilFir, BANK_0_MAIN_F32, BANK_0_MAIN_F64};
use phasecraft_fir_ds32::{DsF32, PhaseCraftHilFirDs32, N_TAPS};
use phasecraft_hil_protocol::{
    parse_req_header, write_resp_header, HilMode, HilStatus, RespHeader, BLOCK_LEN,
    FLAG_DITHER_ENABLE, FLAG_RESET_BEFORE, REQ_HDR_LEN, RESP_HDR_LEN,
};
use phasecraft_pcm_shaper::PhaseCraftHilShaper;

const DEFAULT_SHAPER_SEED: u64 = 2026_1217;

pub struct HilDspEngine {
    fir_fixed: PhaseCraftHilFir,
    fir_ds32: PhaseCraftHilFirDs32,
    delay_f32: [f32; N_TAPS],
    delay_f64: [f64; N_TAPS],
    shaper: PhaseCraftHilShaper,
}

impl Default for HilDspEngine {
    fn default() -> Self {
        Self::new()
    }
}

impl HilDspEngine {
    pub const fn new() -> Self {
        Self {
            fir_fixed: PhaseCraftHilFir::new(),
            fir_ds32: PhaseCraftHilFirDs32::new(),
            delay_f32: [0.0_f32; N_TAPS],
            delay_f64: [0.0_f64; N_TAPS],
            shaper: PhaseCraftHilShaper::new(DEFAULT_SHAPER_SEED),
        }
    }

    pub fn reset_all(&mut self, seed: u64) {
        self.fir_fixed.reset();
        self.fir_ds32.reset();
        self.delay_f32.fill(0.0_f32);
        self.delay_f64.fill(0.0_f64);
        self.shaper = PhaseCraftHilShaper::new(if seed == 0 { DEFAULT_SHAPER_SEED } else { seed });
    }

    #[inline]
    fn process_sample_f32_baseline(&mut self, x: f32) -> f32 {
        let mut i = N_TAPS - 1;
        while i > 0 {
            self.delay_f32[i] = self.delay_f32[i - 1];
            i -= 1;
        }
        self.delay_f32[0] = x;
        let mut acc = 0.0_f32;
        for (&d, &c) in self.delay_f32.iter().zip(BANK_0_MAIN_F32.iter()) {
            acc += d * c;
        }
        acc
    }

    #[inline]
    fn process_sample_soft_f64(&mut self, x: f64) -> f64 {
        let mut i = N_TAPS - 1;
        while i > 0 {
            self.delay_f64[i] = self.delay_f64[i - 1];
            i -= 1;
        }
        self.delay_f64[0] = x;
        let mut acc = 0.0_f64;
        for (&d, &c) in self.delay_f64.iter().zip(BANK_0_MAIN_F64.iter()) {
            acc += d * c;
        }
        acc
    }

    /// Handle one complete UDP request datagram into `resp_buf`, returning total response bytes.
    pub fn handle_packet(
        &mut self,
        req: &[u8],
        resp_buf: &mut [u8],
        rx_frames: u32,
        rx_errors: u32,
        read_cycles: fn() -> u64,
    ) -> usize {
        let hdr = match parse_req_header(req) {
            Ok(h) => h,
            Err((seq, mode_raw, status)) => {
                write_resp_header(
                    resp_buf,
                    &RespHeader {
                        seq,
                        mode_raw,
                        status,
                        n_samples: 0,
                        mcycle_delta: 0,
                        rx_frames,
                        rx_errors,
                    },
                );
                return RESP_HDR_LEN;
            }
        };

        let n = hdr.n_samples as usize;
        let payload_in = &req[REQ_HDR_LEN..];
        let payload_out = &mut resp_buf[RESP_HDR_LEN..];

        if (hdr.flags & FLAG_RESET_BEFORE) != 0 || hdr.mode == HilMode::ResetState {
            self.reset_all(hdr.seed_lo as u64);
        }

        let cycles = match hdr.mode {
            HilMode::ResetState => 0,
            HilMode::BypassFixed => {
                let mut x_buf = [0i32; BLOCK_LEN];
                let mut y_buf = [0i32; BLOCK_LEN];
                decode_i32_slice(payload_in, &mut x_buf[..n]);
                let t0 = read_cycles();
                y_buf[..n].copy_from_slice(black_box(&x_buf[..n]));
                black_box(&y_buf[..n]);
                let t1 = read_cycles();
                encode_i32_slice(&y_buf[..n], payload_out);
                t1.wrapping_sub(t0)
            }
            HilMode::RustFirFixed => {
                let mut x_buf = [0i32; BLOCK_LEN];
                let mut y_buf = [0i32; BLOCK_LEN];
                decode_i32_slice(payload_in, &mut x_buf[..n]);
                let t0 = read_cycles();
                self.fir_fixed
                    .process_block_fixed(black_box(&x_buf[..n]), black_box(&mut y_buf[..n]));
                let t1 = read_cycles();
                encode_i32_slice(&y_buf[..n], payload_out);
                t1.wrapping_sub(t0)
            }
            HilMode::RustFirF32 => {
                let mut x_buf = [0.0_f32; BLOCK_LEN];
                let mut y_buf = [0.0_f32; BLOCK_LEN];
                decode_f32_slice(payload_in, &mut x_buf[..n]);
                let t0 = read_cycles();
                for i in 0..n {
                    y_buf[i] = self.process_sample_f32_baseline(black_box(x_buf[i]));
                }
                black_box(&y_buf[..n]);
                let t1 = read_cycles();
                encode_f32_slice(&y_buf[..n], payload_out);
                t1.wrapping_sub(t0)
            }
            HilMode::RustFirDs32 => {
                let mut x_buf = [DsF32::ZERO; BLOCK_LEN];
                let mut y_buf = [DsF32::ZERO; BLOCK_LEN];
                for i in 0..n {
                    let b = &payload_in[(4 * i)..(4 * i + 4)];
                    let v = f32::from_le_bytes([b[0], b[1], b[2], b[3]]);
                    x_buf[i] = DsF32::from_f32(v);
                }
                let t0 = read_cycles();
                self.fir_ds32
                    .process_block_ds(black_box(&x_buf[..n]), black_box(&mut y_buf[..n]));
                let t1 = read_cycles();
                for i in 0..n {
                    let off = 8 * i;
                    payload_out[off..(off + 4)].copy_from_slice(&y_buf[i].hi.to_le_bytes());
                    payload_out[(off + 4)..(off + 8)].copy_from_slice(&y_buf[i].lo.to_le_bytes());
                }
                t1.wrapping_sub(t0)
            }
            HilMode::RustFirSoftF64 => {
                let mut x_buf = [0.0_f64; BLOCK_LEN];
                let mut y_buf = [0.0_f64; BLOCK_LEN];
                decode_f64_slice(payload_in, &mut x_buf[..n]);
                let t0 = read_cycles();
                for i in 0..n {
                    y_buf[i] = self.process_sample_soft_f64(black_box(x_buf[i]));
                }
                black_box(&y_buf[..n]);
                let t1 = read_cycles();
                encode_f64_slice(&y_buf[..n], payload_out);
                t1.wrapping_sub(t0)
            }
            HilMode::PcmNoiseShaper => {
                let mut x_buf = [0.0_f64; BLOCK_LEN];
                let mut y_buf = [0i32; BLOCK_LEN];
                let dither = (hdr.flags & FLAG_DITHER_ENABLE) != 0;
                decode_f64_slice(payload_in, &mut x_buf[..n]);
                let t0 = read_cycles();
                self.shaper.process_block(
                    black_box(&x_buf[..n]),
                    black_box(&mut y_buf[..n]),
                    dither,
                );
                let t1 = read_cycles();
                encode_i32_slice(&y_buf[..n], payload_out);
                t1.wrapping_sub(t0)
            }
        };

        let out_bytes = n * hdr.mode.resp_sample_bytes();
        write_resp_header(
            resp_buf,
            &RespHeader {
                seq: hdr.seq,
                mode_raw: hdr.mode as u8,
                status: HilStatus::Ok,
                n_samples: hdr.n_samples,
                mcycle_delta: cycles,
                rx_frames,
                rx_errors,
            },
        );
        RESP_HDR_LEN + out_bytes
    }
}

#[inline]
fn decode_i32_slice(src: &[u8], dst: &mut [i32]) {
    for (i, slot) in dst.iter_mut().enumerate() {
        let o = 4 * i;
        *slot = i32::from_le_bytes([src[o], src[o + 1], src[o + 2], src[o + 3]]);
    }
}

#[inline]
fn encode_i32_slice(src: &[i32], dst: &mut [u8]) {
    for (i, &v) in src.iter().enumerate() {
        let o = 4 * i;
        dst[o..(o + 4)].copy_from_slice(&v.to_le_bytes());
    }
}

#[inline]
fn decode_f32_slice(src: &[u8], dst: &mut [f32]) {
    for (i, slot) in dst.iter_mut().enumerate() {
        let o = 4 * i;
        *slot = f32::from_le_bytes([src[o], src[o + 1], src[o + 2], src[o + 3]]);
    }
}

#[inline]
fn encode_f32_slice(src: &[f32], dst: &mut [u8]) {
    for (i, &v) in src.iter().enumerate() {
        let o = 4 * i;
        dst[o..(o + 4)].copy_from_slice(&v.to_le_bytes());
    }
}

#[inline]
fn decode_f64_slice(src: &[u8], dst: &mut [f64]) {
    for (i, slot) in dst.iter_mut().enumerate() {
        let o = 8 * i;
        *slot = f64::from_le_bytes([
            src[o],
            src[o + 1],
            src[o + 2],
            src[o + 3],
            src[o + 4],
            src[o + 5],
            src[o + 6],
            src[o + 7],
        ]);
    }
}

#[inline]
fn encode_f64_slice(src: &[f64], dst: &mut [u8]) {
    for (i, &v) in src.iter().enumerate() {
        let o = 8 * i;
        dst[o..(o + 8)].copy_from_slice(&v.to_le_bytes());
    }
}
