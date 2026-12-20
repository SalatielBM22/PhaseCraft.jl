// SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
// SPDX-License-Identifier: MPL-2.0
#![no_std]
#![forbid(unsafe_code)]

//! Contract-first binary UDP framing for Phase 1 ESP32-P4 HIL verification.
//!
//! Block size is fixed at 48 samples (1 ms @ 48 kHz) so every request and response
//! packet fits cleanly inside a single unfragmented Ethernet MTU (<= 416 bytes payload).

pub const REQ_MAGIC: u32 = 0x5043_4831; // "PCH1"
pub const RESP_MAGIC: u32 = 0x5043_4832; // "PCH2"
pub const HIL_UDP_PORT: u16 = 48_000;
pub const BLOCK_LEN: usize = 48;
pub const REQ_HDR_LEN: usize = 16;
pub const RESP_HDR_LEN: usize = 32;
pub const MAX_PACKET_LEN: usize = 512;

pub const FLAG_RESET_BEFORE: u8 = 1 << 0;
pub const FLAG_DITHER_ENABLE: u8 = 1 << 1;

#[repr(u8)]
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum HilMode {
    BypassFixed = 0,
    RustFirFixed = 1,
    RustFirF32 = 2,
    RustFirDs32 = 3,
    RustFirSoftF64 = 4,
    PcmNoiseShaper = 5,
    ResetState = 0xFF,
}

impl HilMode {
    #[inline]
    pub const fn from_u8(v: u8) -> Option<Self> {
        match v {
            0 => Some(Self::BypassFixed),
            1 => Some(Self::RustFirFixed),
            2 => Some(Self::RustFirF32),
            3 => Some(Self::RustFirDs32),
            4 => Some(Self::RustFirSoftF64),
            5 => Some(Self::PcmNoiseShaper),
            0xFF => Some(Self::ResetState),
            _ => None,
        }
    }

    #[inline]
    pub const fn req_sample_bytes(self) -> usize {
        match self {
            Self::BypassFixed | Self::RustFirFixed | Self::RustFirF32 | Self::RustFirDs32 => 4,
            Self::RustFirSoftF64 | Self::PcmNoiseShaper => 8,
            Self::ResetState => 0,
        }
    }

    #[inline]
    pub const fn resp_sample_bytes(self) -> usize {
        match self {
            Self::BypassFixed | Self::RustFirFixed | Self::RustFirF32 | Self::PcmNoiseShaper => 4,
            Self::RustFirDs32 | Self::RustFirSoftF64 => 8, // DsF32 returns (hi: f32, lo: f32)
            Self::ResetState => 0,
        }
    }
}

#[repr(u8)]
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum HilStatus {
    Ok = 0,
    BadMagic = 1,
    BadMode = 2,
    BadLen = 3,
}

#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub struct ReqHeader {
    pub seq: u32,
    pub mode: HilMode,
    pub flags: u8,
    pub n_samples: u16,
    pub seed_lo: u32,
}

#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub struct RespHeader {
    pub seq: u32,
    pub mode_raw: u8,
    pub status: HilStatus,
    pub n_samples: u16,
    pub mcycle_delta: u64,
    pub rx_frames: u32,
    pub rx_errors: u32,
}

#[inline]
fn read_u16_le(buf: &[u8], off: usize) -> u16 {
    u16::from_le_bytes([buf[off], buf[off + 1]])
}

#[inline]
fn read_u32_le(buf: &[u8], off: usize) -> u32 {
    u32::from_le_bytes([buf[off], buf[off + 1], buf[off + 2], buf[off + 3]])
}

pub fn parse_req_header(pkt: &[u8]) -> Result<ReqHeader, (u32, u8, HilStatus)> {
    if pkt.len() < REQ_HDR_LEN {
        return Err((0, 0, HilStatus::BadLen));
    }
    let magic = read_u32_le(pkt, 0);
    let seq = read_u32_le(pkt, 4);
    let mode_raw = pkt[8];
    if magic != REQ_MAGIC {
        return Err((seq, mode_raw, HilStatus::BadMagic));
    }
    let Some(mode) = HilMode::from_u8(mode_raw) else {
        return Err((seq, mode_raw, HilStatus::BadMode));
    };
    let flags = pkt[9];
    let n_samples = read_u16_le(pkt, 10);
    let seed_lo = read_u32_le(pkt, 12);

    let n = n_samples as usize;
    if (mode == HilMode::ResetState && n != 0)
        || (mode != HilMode::ResetState && (n == 0 || n > BLOCK_LEN))
    {
        return Err((seq, mode_raw, HilStatus::BadLen));
    }
    let expected = REQ_HDR_LEN + n * mode.req_sample_bytes();
    if pkt.len() != expected {
        return Err((seq, mode_raw, HilStatus::BadLen));
    }
    Ok(ReqHeader {
        seq,
        mode,
        flags,
        n_samples,
        seed_lo,
    })
}

pub fn write_resp_header(out: &mut [u8], hdr: &RespHeader) {
    out[0..4].copy_from_slice(&RESP_MAGIC.to_le_bytes());
    out[4..8].copy_from_slice(&hdr.seq.to_le_bytes());
    out[8] = hdr.mode_raw;
    out[9] = hdr.status as u8;
    out[10..12].copy_from_slice(&hdr.n_samples.to_le_bytes());
    out[12..16].copy_from_slice(&0u32.to_le_bytes());
    out[16..24].copy_from_slice(&hdr.mcycle_delta.to_le_bytes());
    out[24..28].copy_from_slice(&hdr.rx_frames.to_le_bytes());
    out[28..32].copy_from_slice(&hdr.rx_errors.to_le_bytes());
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrip_header_validation() {
        let mut pkt = [0u8; REQ_HDR_LEN + 4 * 4];
        pkt[0..4].copy_from_slice(&REQ_MAGIC.to_le_bytes());
        pkt[4..8].copy_from_slice(&42u32.to_le_bytes());
        pkt[8] = HilMode::RustFirDs32 as u8;
        pkt[9] = FLAG_RESET_BEFORE;
        pkt[10..12].copy_from_slice(&4u16.to_le_bytes());
        pkt[12..16].copy_from_slice(&99u32.to_le_bytes());
        let h = parse_req_header(&pkt).expect("valid header");
        assert_eq!(h.seq, 42);
        assert_eq!(h.mode, HilMode::RustFirDs32);
        assert_eq!(h.n_samples, 4);
        assert_eq!(h.seed_lo, 99);
    }

    #[test]
    fn rejects_bad_magic_and_len() {
        let bad = [0u8; REQ_HDR_LEN];
        assert_eq!(parse_req_header(&bad).unwrap_err().2, HilStatus::BadMagic);
    }
}
