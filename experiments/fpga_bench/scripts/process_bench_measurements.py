#!/usr/bin/env python3
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
"""
Hardware-in-the-Loop (HIL) & Acoustic Bench Measurement Processor for PhaseCraft.jl.

Target bench:
  - FPGA: Muse Lab AMD/Xilinx Colorlight i9+ (XC7A50T-FGG484)
  - Audio Front-End: PCM1808 (24-bit I2S ADC) + PCM5102A (24-bit I2S DAC)
  - Instruments: OpenSoundMeter (EAP M6s calibrated mic) & Minipa oscilloscope / generator

Standards implemented:
  - Independent >128-bit oracle (80-digit / ~265-bit Decimal) over quantized manifest taps
  - JCGM 100:2008 (GUM) Type A + Type B + covariance + Welch-Satterthwaite k = t_95(nu_eff)
  - IEEE Std 1057 3-parameter least-squares sine fit for raw oscilloscope CSV captures
  - ABNT NBR 5891:2014 single-pass half-to-even rounding, ABNT NBR 14724:2024 (3/3/2/2 cm),
    IBGE (1993) open-side tables, ISO 80000-1:2022 typography, Okabe-Ito CVD-safe palette.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import pathlib
import re
import struct
import tempfile
from dataclasses import dataclass
from decimal import Decimal, ROUND_HALF_EVEN, localcontext
from typing import Any

import numpy as np

_T95_TABLE: tuple[tuple[float, float], ...] = (
    (1.0, 12.7062), (2.0, 4.3027), (3.0, 3.1824), (4.0, 2.7764), (5.0, 2.5706),
    (6.0, 2.4469), (7.0, 2.3646), (8.0, 2.3060), (9.0, 2.2622), (10.0, 2.2281),
    (11.0, 2.2010), (12.0, 2.1788), (13.0, 2.1604), (14.0, 2.1448), (15.0, 2.1314),
    (16.0, 2.1199), (17.0, 2.1098), (18.0, 2.1009), (19.0, 2.0930), (20.0, 2.0860),
    (25.0, 2.0595), (30.0, 2.0423), (40.0, 2.0211), (60.0, 2.0003), (120.0, 1.9799),
)
_T95_INF = 1.95996

OKABE_ITO = {
    "blue": "#0072B2",
    "vermilion": "#D55E00",
    "green": "#009E73",
    "orange": "#E69F00",
    "purple": "#CC79A7",
    "sky": "#56B4E9",
    "black": "#000000",
}

ORACLE_DEC_DIGITS = 80  # ~265 bits (>128-bit oracle)


def round_nbr5891(value: float | Decimal | str, decimals: int) -> str:
    """Single-pass ABNT NBR 5891:2014 round-half-to-even (never chain-round)."""
    if isinstance(value, float) and not math.isfinite(value):
        return "---"
    d = value if isinstance(value, Decimal) else Decimal(str(value))
    q = Decimal("1") if decimals == 0 else Decimal("1." + "0" * decimals)
    r = d.quantize(q, rounding=ROUND_HALF_EVEN)
    if r == 0:
        r = Decimal("0").quantize(q)
    return format(r, "f")


def fmt_tex_num(value: float, decimals: int, pt_br: bool = True) -> str:
    if not math.isfinite(value):
        return "---"
    s = round_nbr5891(value, decimals)
    if pt_br:
        s = s.replace(".", ",")
    if s.startswith("-"):
        return r"\ensuremath{-}" + s[1:]
    return s


def fmt_unicode_num(value: float, decimals: int, pt_br: bool = True) -> str:
    if not math.isfinite(value):
        return "---"
    s = round_nbr5891(value, decimals)
    if pt_br:
        s = s.replace(".", ",")
    if s.startswith("-"):
        return "\u2212" + s[1:]
    return s


def fmt_val_unc_tex(val: float, unc: float, pt_br: bool = True) -> str:
    if not (math.isfinite(val) and math.isfinite(unc)):
        return "---"
    if unc <= 0.0:
        return f"{fmt_tex_num(val, 3, pt_br)} \\ensuremath{{\\pm}} {fmt_tex_num(0.0, 3, pt_br)}"
    exp = math.floor(math.log10(abs(unc)))
    decimals = min(max(0, 1 - exp), 5)
    return f"{fmt_tex_num(val, decimals, pt_br)} \\ensuremath{{\\pm}} {fmt_tex_num(unc, decimals, pt_br)}"


def tex_escape(text: str) -> str:
    rep = {
        "\\": r"\textbackslash{}", "{": r"\{", "}": r"\}", "_": r"\_",
        "%": r"\%", "$": r"\$", "&": r"\&", "#": r"\#",
        "^": r"\textasciicircum{}", "~": r"\textasciitilde{}",
    }
    return "".join(rep.get(c, c) for c in text)


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def student_t_95(nu: float) -> float:
    if not math.isfinite(nu) or nu >= 1e5:
        return _T95_INF
    if nu <= 1.0:
        return _T95_TABLE[0][1]
    if nu > _T95_TABLE[-1][0]:
        nu0, t0 = _T95_TABLE[-1]
        frac = (1.0 / nu) / (1.0 / nu0)
        return _T95_INF + frac * (t0 - _T95_INF)
    for (n0, t0), (n1, t1) in zip(_T95_TABLE[:-1], _T95_TABLE[1:]):
        if n0 <= nu <= n1:
            inv_frac = (1.0 / nu - 1.0 / n1) / (1.0 / n0 - 1.0 / n1)
            return t1 + inv_frac * (t0 - t1)
    return _T95_INF


def gum_combine_diff(
    dut_samples: np.ndarray,
    byp_samples: np.ndarray | None,
    u_b_dut: float,
    u_b_byp: float = 0.0,
    type_b_corr: float = 0.0,
    nu_b: float = float("inf"),
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    dut = np.atleast_2d(np.asarray(dut_samples, dtype=np.float64))
    n_dut = dut.shape[0]
    mean_dut = np.mean(dut, axis=0)
    u_a_dut = np.std(dut, axis=0, ddof=1) / math.sqrt(n_dut) if n_dut >= 2 else np.zeros_like(mean_dut)
    nu_a_dut = float(n_dut - 1) if n_dut >= 2 else float("inf")

    if byp_samples is not None:
        byp = np.atleast_2d(np.asarray(byp_samples, dtype=np.float64))
        n_byp = byp.shape[0]
        mean_byp = np.mean(byp, axis=0)
        u_a_byp = np.std(byp, axis=0, ddof=1) / math.sqrt(n_byp) if n_byp >= 2 else np.zeros_like(mean_byp)
        nu_a_byp = float(n_byp - 1) if n_byp >= 2 else float("inf")
        mean = mean_dut - mean_byp
        r = max(-1.0, min(1.0, float(type_b_corr)))
        u_b_net_sq = max(0.0, u_b_dut**2 + u_b_byp**2 - 2.0 * r * u_b_dut * u_b_byp)
    else:
        mean = mean_dut
        u_a_byp = np.zeros_like(mean_dut)
        nu_a_byp = float("inf")
        u_b_net_sq = max(0.0, u_b_dut**2)

    u_c = np.sqrt(u_a_dut**2 + u_a_byp**2 + u_b_net_sq)
    k_95 = np.empty_like(u_c)
    for i in range(u_c.size):
        uc = float(u_c[i])
        if uc <= 0.0:
            k_95[i] = _T95_INF
            continue
        denom = 0.0
        if u_a_dut[i] > 0.0 and math.isfinite(nu_a_dut):
            denom += (float(u_a_dut[i]) ** 4) / nu_a_dut
        if u_a_byp[i] > 0.0 and math.isfinite(nu_a_byp):
            denom += (float(u_a_byp[i]) ** 4) / nu_a_byp
        if u_b_net_sq > 0.0 and math.isfinite(nu_b):
            denom += (u_b_net_sq**2) / nu_b
        nu_eff = (uc**4) / denom if denom > 0.0 else float("inf")
        k_95[i] = student_t_95(nu_eff)

    return mean, u_c, k_95, k_95 * u_c


@dataclass(frozen=True)
class ManifestInfo:
    manifest_id: str
    topology: str
    fs_hz: float
    frac_bits: int
    int_bits: int
    taps_int: list[int]
    taps_q: np.ndarray
    payload_sha256: str
    taps_binary_sha256: str
    bank_id: str
    producer_version: str


def load_phasecraft_manifest(path: pathlib.Path, bank_index: int = 0) -> ManifestInfo:
    m = json.loads(path.read_text(encoding="utf-8"))
    payload = m["payload"]
    banks = payload["banks"]
    if not (0 <= bank_index < len(banks)):
        raise ValueError(f"bank_index {bank_index} out of range (manifest has {len(banks)} banks)")

    canon_payload = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("utf-8")
    calc_payload_sha = hashlib.sha256(canon_payload).hexdigest()
    expected_payload_sha = str(m["integrity"]["payloadSha256"])
    if calc_payload_sha != expected_payload_sha:
        raise ValueError(
            f"Manifest payloadSha256 mismatch: expected {expected_payload_sha}, computed {calc_payload_sha}"
        )

    hasher = hashlib.sha256()
    for b in banks:
        for t in b["tapsInt"]:
            hasher.update(struct.pack("<q", int(t)))
    calc_taps_sha = hasher.hexdigest()
    expected_taps_sha = m["integrity"]["tapsBinarySha256"]
    if calc_taps_sha != expected_taps_sha:
        raise ValueError(
            f"Manifest tapsBinarySha256 mismatch: expected {expected_taps_sha}, computed {calc_taps_sha}"
        )

    cf = payload["fixedPoint"]["coeffFormat"]
    frac_bits = int(cf["fracBits"])
    int_bits = int(cf["intBits"])
    clk = payload["clocking"]
    fs_in = float(clk["inputSampleRateHz"])
    fs_out = float(clk["outputSampleRateHz"])
    topo = str(payload["topology"])
    fs_filter = fs_out if (topo == "FIR_SYMMETRIC_FOLDED" and fs_in > fs_out) else fs_in

    taps_int = [int(v) for v in banks[bank_index]["tapsInt"]]
    taps_q = np.array(taps_int, dtype=np.float64) / (2.0**frac_bits)
    return ManifestInfo(
        manifest_id=str(m.get("manifestId", path.stem)),
        topology=topo,
        fs_hz=fs_filter,
        frac_bits=frac_bits,
        int_bits=int_bits,
        taps_int=taps_int,
        taps_q=taps_q,
        payload_sha256=str(m["integrity"]["payloadSha256"]),
        taps_binary_sha256=expected_taps_sha,
        bank_id=str(banks[bank_index]["bankId"]),
        producer_version=str(m["oracleProvenance"]["producerVersion"]),
    )


def _dec_pi() -> Decimal:
    def arctan_inv(inv_x: int) -> Decimal:
        x_sq = Decimal(inv_x * inv_x)
        term = Decimal(1) / Decimal(inv_x)
        total = term
        k = 1
        while True:
            term = -term / x_sq
            delta = term / Decimal(2 * k + 1)
            nxt = total + delta
            if nxt == total:
                break
            total = nxt
            k += 1
        return total

    return Decimal(4) * (Decimal(4) * arctan_inv(5) - arctan_inv(239))


def _dec_cos_sin(x: Decimal, two_pi: Decimal) -> tuple[Decimal, Decimal]:
    xr = x % two_pi
    half_pi = two_pi / Decimal(4)
    quad = int(xr // half_pi)
    u = xr - Decimal(quad) * half_pi
    u2 = u * u

    c_term = Decimal(1)
    c_sum = c_term
    k = 1
    while True:
        c_term = -c_term * u2 / Decimal((2 * k - 1) * (2 * k))
        nxt = c_sum + c_term
        if nxt == c_sum:
            break
        c_sum = nxt
        k += 1

    s_term = u
    s_sum = s_term
    k = 1
    while True:
        s_term = -s_term * u2 / Decimal((2 * k) * (2 * k + 1))
        nxt = s_sum + s_term
        if nxt == s_sum:
            break
        s_sum = nxt
        k += 1

    if quad == 0:
        return c_sum, s_sum
    if quad == 1:
        return -s_sum, c_sum
    if quad == 2:
        return -c_sum, -s_sum
    return s_sum, -c_sum


def eval_fir_oracle_265bit(
    taps_int: list[int],
    frac_bits: int,
    freqs_hz: np.ndarray,
    fs_hz: float,
    extra_latency_samples: float = 0.0,
) -> np.ndarray:
    with localcontext() as ctx:
        ctx.prec = ORACLE_DEC_DIGITS
        scale = Decimal(2) ** frac_bits
        h_dec = [Decimal(t) / scale for t in taps_int]
        two_pi = Decimal(2) * _dec_pi()
        fs_d = Decimal(str(fs_hz))
        lat_d = Decimal(str(extra_latency_samples))
        out = np.empty(len(freqs_hz), dtype=np.complex128)

        for idx, f_hz in enumerate(freqs_hz):
            w = two_pi * Decimal(str(float(f_hz))) / fs_d
            cw, sw = _dec_cos_sin(w, two_pi)
            re_acc = Decimal(0)
            im_acc = Decimal(0)
            cn = Decimal(1)
            sn = Decimal(0)
            for hn in h_dec:
                re_acc += hn * cn
                im_acc -= hn * sn
                cn_next = cn * cw - sn * sw
                sn_next = sn * cw + cn * sw
                cn, sn = cn_next, sn_next
            if lat_d != 0:
                cl, sl = _dec_cos_sin(w * lat_d, two_pi)
                re_rot = re_acc * cl + im_acc * sl
                im_rot = im_acc * cl - re_acc * sl
                re_acc, im_acc = re_rot, im_rot
            out[idx] = complex(float(re_acc), float(im_acc))
        return out


@dataclass
class TransferTrace:
    freqs_hz: np.ndarray
    H: np.ndarray
    coherence_msc: np.ndarray | None
    source_path: pathlib.Path
    source_kind: str


def _parse_float_flex(token: str) -> float | None:
    s = token.strip().strip('"').strip("'")
    if not s or s == "*" or s.lower() in ("nan", "inf", "-inf", "null"):
        return None
    if "," in s and "." not in s:
        s = s.replace(",", ".")
    try:
        v = float(s)
        return v if math.isfinite(v) else None
    except ValueError:
        return None


def parse_osm_file(path: pathlib.Path, coherence_quantity: str = "auto") -> TransferTrace:
    text = path.read_text(encoding="utf-8", errors="replace")
    is_osm = "open sound meter" in text[:500].lower() or "osm" in path.name.lower()
    is_linear_coh = (coherence_quantity == "linear") or (coherence_quantity == "auto" and is_osm)

    freqs: list[float] = []
    mags_db: list[float] = []
    phases_deg: list[float] = []
    cohs: list[float] = []
    has_coh = False

    for line in text.splitlines():
        s = line.strip()
        if not s or s.startswith(("#", ";", "//", "*")):
            continue
        if "\t" in s:
            parts = [p for p in s.split("\t") if p.strip()]
        elif ";" in s:
            parts = [p for p in s.split(";") if p.strip()]
        elif "," in s:
            parts = [p for p in s.split(",") if p.strip()]
        else:
            parts = s.split()
        if len(parts) < 2:
            continue
        f = _parse_float_flex(parts[0])
        m = _parse_float_flex(parts[1])
        if f is None or m is None or f <= 0.0:
            continue
        ph = _parse_float_flex(parts[2]) if len(parts) >= 3 else 0.0
        if ph is None:
            continue
        freqs.append(f)
        mags_db.append(m)
        phases_deg.append(ph)
        if len(parts) >= 4:
            c = _parse_float_flex(parts[3])
            if c is not None:
                has_coh = True
                if c > 1.0001:
                    c = c / 100.0
                c = max(0.0, min(1.0, c))
                cohs.append(c * c if is_linear_coh else c)
            else:
                cohs.append(0.0)
        else:
            cohs.append(1.0)

    if len(freqs) < 2:
        raise ValueError(f"OSM/FRD file '{path}' yielded fewer than 2 valid rows")

    f_arr = np.array(freqs, dtype=np.float64)
    order = np.argsort(f_arr)
    f_arr = f_arr[order]
    m_arr = np.array(mags_db, dtype=np.float64)[order]
    p_arr = np.array(phases_deg, dtype=np.float64)[order]
    H = (10.0 ** (m_arr / 20.0)) * np.exp(1j * np.deg2rad(p_arr))
    coh_arr = np.array(cohs, dtype=np.float64)[order] if has_coh else None
    return TransferTrace(f_arr, H, coh_arr, path, "osm_linear_squared" if is_linear_coh else "frd_msc")


def parse_sweep_csv(path: pathlib.Path) -> list[TransferTrace]:
    raw = path.read_text(encoding="utf-8-sig", errors="replace")
    delim = ";" if raw.splitlines()[0].count(";") >= raw.splitlines()[0].count(",") else ","
    reader = csv.DictReader(raw.splitlines(), delimiter=delim)
    if not reader.fieldnames:
        raise ValueError(f"Empty CSV header in {path}")
    cols = {c.strip().lower(): c for c in reader.fieldnames if c}

    def get_col(row: dict[str, str], *names: str) -> float | None:
        for nm in names:
            if nm in cols:
                return _parse_float_flex(row.get(cols[nm], ""))
        return None

    by_rep: dict[int, dict[float, complex]] = {}
    counts: dict[float, int] = {}
    for row in reader:
        f = get_col(row, "freq_hz", "frequency_hz", "freq", "f_hz")
        if f is None or f <= 0.0:
            continue
        gdb = get_col(row, "gain_db", "mag_db", "magnitude_db")
        if gdb is None:
            vin = get_col(row, "vin_vpp", "vin_vrms", "vin", "ch1_vpp")
            vout = get_col(row, "vout_vpp", "vout_vrms", "vout", "ch2_vpp")
            if vin is None or vout is None or vin <= 0.0 or vout <= 0.0:
                continue
            gdb = 20.0 * math.log10(vout / vin)
        ph = get_col(row, "phase_deg", "phase", "phi_deg")
        ph = 0.0 if ph is None else ph
        rep_raw = get_col(row, "repeat", "run", "rep")
        if rep_raw is not None:
            rep = int(round(rep_raw))
        else:
            counts[f] = counts.get(f, 0) + 1
            rep = counts[f]
        by_rep.setdefault(rep, {})[f] = (10.0 ** (gdb / 20.0)) * np.exp(1j * math.radians(ph))

    if not by_rep:
        raise ValueError(f"No valid frequency rows parsed from {path}")

    common_f = sorted(set.intersection(*(set(d.keys()) for d in by_rep.values())))
    if len(common_f) < 2:
        raise ValueError(f"Fewer than 2 common frequencies across repeats in {path}")
    f_arr = np.array(common_f, dtype=np.float64)
    return [
        TransferTrace(f_arr, np.array([by_rep[rep][f] for f in common_f], dtype=np.complex128), None, path, "minipa_sweep_csv")
        for rep in sorted(by_rep.keys())
    ]


def ieee1057_sine_fit_3param(t_s: np.ndarray, y: np.ndarray, freq_hz: float) -> tuple[float, float, float]:
    wt = 2.0 * math.pi * freq_hz * t_s
    D = np.column_stack((np.cos(wt), np.sin(wt), np.ones_like(wt)))
    coeff, *_ = np.linalg.lstsq(D, y, rcond=None)
    A, B = float(coeff[0]), float(coeff[1])
    R = math.hypot(A, B)
    phi = math.atan2(-B, A)
    res = float(np.sqrt(np.mean((y - D @ coeff) ** 2)))
    return R, phi, res


def parse_scope_waveform_index(index_csv: pathlib.Path) -> list[TransferTrace]:
    base = index_csv.parent
    raw = index_csv.read_text(encoding="utf-8-sig", errors="replace")
    delim = ";" if raw.splitlines()[0].count(";") >= raw.splitlines()[0].count(",") else ","
    reader = csv.DictReader(raw.splitlines(), delimiter=delim)
    by_rep: dict[int, dict[float, complex]] = {}

    for row in reader:
        f = _parse_float_flex(row.get("freq_hz", ""))
        rep_v = _parse_float_flex(row.get("repeat", "1"))
        wf_rel = (row.get("file") or "").strip()
        if f is None or f <= 0.0 or not wf_rel:
            continue
        rep = int(round(1 if rep_v is None else rep_v))
        wf_path = (base / wf_rel).resolve()
        ts, ch1, ch2 = [], [], []
        for ln in wf_path.read_text(encoding="utf-8-sig", errors="replace").splitlines():
            s = ln.strip()
            if not s or s.startswith(("#", ";")):
                continue
            parts = s.split(";") if ";" in s else s.split(",")
            if len(parts) < 3:
                continue
            tv = _parse_float_flex(parts[0])
            v1 = _parse_float_flex(parts[1])
            v2 = _parse_float_flex(parts[2])
            if tv is None or v1 is None or v2 is None:
                continue
            ts.append(tv); ch1.append(v1); ch2.append(v2)
        if len(ts) < 16:
            raise ValueError(f"Waveform '{wf_path}' has fewer than 16 valid samples")
        t_arr = np.array(ts, dtype=np.float64)
        r1, p1, _ = ieee1057_sine_fit_3param(t_arr, np.array(ch1, dtype=np.float64), f)
        r2, p2, _ = ieee1057_sine_fit_3param(t_arr, np.array(ch2, dtype=np.float64), f)
        if r1 <= 0.0:
            raise ValueError(f"Zero input amplitude on CH1 in '{wf_path}'")
        by_rep.setdefault(rep, {})[f] = (r2 / r1) * np.exp(1j * (p2 - p1))

    common_f = sorted(set.intersection(*(set(d.keys()) for d in by_rep.values())))
    f_arr = np.array(common_f, dtype=np.float64)
    return [
        TransferTrace(f_arr, np.array([by_rep[rep][f] for f in common_f], dtype=np.complex128), None, index_csv, "minipa_waveform_ieee1057")
        for rep in sorted(by_rep.keys())
    ]


def _interp_trace_to_grid(tr: TransferTrace, freqs_hz: np.ndarray) -> tuple[np.ndarray, np.ndarray | None]:
    if tr.freqs_hz.shape == freqs_hz.shape and np.allclose(tr.freqs_hz, freqs_hz, rtol=1e-9, atol=1e-9):
        return tr.H.copy(), (tr.coherence_msc.copy() if tr.coherence_msc is not None else None)
    lx_src = np.log(tr.freqs_hz)
    lx_dst = np.log(freqs_hz)
    mag_db = np.interp(lx_dst, lx_src, 20.0 * np.log10(np.maximum(np.abs(tr.H), 1e-12)))
    ph_u = np.unwrap(np.angle(tr.H))
    ph_i = np.interp(lx_dst, lx_src, ph_u)
    H_i = (10.0 ** (mag_db / 20.0)) * np.exp(1j * ph_i)
    coh_i = np.interp(lx_dst, lx_src, tr.coherence_msc) if tr.coherence_msc is not None else None
    return H_i, coh_i


def erb_weights(freqs_hz: np.ndarray) -> np.ndarray:
    erb = 24.7 * (4.37e-3 * freqs_hz + 1.0)
    w = 1.0 / erb
    return w / np.sum(w)


def compute_analysis(
    manifest: ManifestInfo,
    dut_traces: list[TransferTrace],
    byp_traces: list[TransferTrace] | None,
    mode: str,
    band_low_hz: float,
    band_high_hz: float,
    min_coherence: float,
    type_b_db: float,
    type_b_deg: float,
    type_b_corr: float,
    type_b_dof: float,
    wrapper_latency_samples: float,
) -> dict[str, Any]:
    f_lo_all = max(tr.freqs_hz[0] for tr in dut_traces)
    f_hi_all = min(tr.freqs_hz[-1] for tr in dut_traces)
    if byp_traces:
        f_lo_all = max(f_lo_all, max(tr.freqs_hz[0] for tr in byp_traces))
        f_hi_all = min(f_hi_all, min(tr.freqs_hz[-1] for tr in byp_traces))
    f_hi_all = min(f_hi_all, 0.499 * manifest.fs_hz)

    base_f = dut_traces[0].freqs_hz
    freqs = base_f[(base_f >= f_lo_all) & (base_f <= f_hi_all)]
    if freqs.size < 2:
        raise ValueError("Fewer than 2 overlapping frequency points across measurements")

    dut_H_list, dut_c_list = [], []
    for tr in dut_traces:
        Hi, ci = _interp_trace_to_grid(tr, freqs)
        dut_H_list.append(Hi)
        if ci is not None:
            dut_c_list.append(ci)
    dut_H = np.vstack(dut_H_list)

    byp_H = None
    byp_c_list = []
    if byp_traces:
        byp_H_list = []
        for tr in byp_traces:
            Hi, ci = _interp_trace_to_grid(tr, freqs)
            byp_H_list.append(Hi)
            if ci is not None:
                byp_c_list.append(ci)
        byp_H = np.vstack(byp_H_list)

    coh_min = np.ones_like(freqs)
    if dut_c_list:
        coh_min = np.minimum(coh_min, np.min(np.vstack(dut_c_list), axis=0))
    if byp_c_list:
        coh_min = np.minimum(coh_min, np.min(np.vstack(byp_c_list), axis=0))

    H_oracle = eval_fir_oracle_265bit(
        manifest.taps_int, manifest.frac_bits, freqs, manifest.fs_hz,
        extra_latency_samples=wrapper_latency_samples,
    )
    ora_mag_db = 20.0 * np.log10(np.maximum(np.abs(H_oracle), 1e-12))
    ora_ph_deg = np.rad2deg(np.angle(H_oracle))

    dut_mag_db = 20.0 * np.log10(np.maximum(np.abs(dut_H), 1e-12))
    byp_mag_db = 20.0 * np.log10(np.maximum(np.abs(byp_H), 1e-12)) if byp_H is not None else None

    u_b_mag = type_b_db / math.sqrt(3.0)
    u_b_ph = type_b_deg / math.sqrt(3.0)

    if mode == "electrical":
        meas_mag_db, u_c_mag, k_mag, U_mag = gum_combine_diff(
            dut_mag_db, byp_mag_db, u_b_mag, u_b_mag if byp_H is not None else 0.0,
            type_b_corr=type_b_corr, nu_b=type_b_dof,
        )
        if byp_H is not None:
            byp_unit = byp_H / np.maximum(np.abs(byp_H), 1e-12)
            byp_mean_unit = np.mean(byp_unit, axis=0)
            byp_mean_unit /= np.maximum(np.abs(byp_mean_unit), 1e-12)
            # Wrap-safe zero-centered bypass phase deviations so GUM propagates u_a(byp) and u_b(byp) (JCGM 100:2008).
            byp_ph_dev = np.rad2deg(np.angle(byp_unit * np.conj(byp_mean_unit)[None, :]))
            byp_ph_dev = byp_ph_dev - np.mean(byp_ph_dev, axis=0, keepdims=True)
            u_b_ph_byp = u_b_ph
        else:
            byp_mean_unit = np.ones_like(freqs, dtype=np.complex128)
            byp_ph_dev = None
            u_b_ph_byp = 0.0
        H_hw_reps = dut_H / byp_mean_unit[None, :]
        ph_err_reps = np.rad2deg(np.angle(H_hw_reps * np.conj(H_oracle)[None, :]))
        ph_err_mean, u_c_ph, k_ph, U_ph = gum_combine_diff(
            ph_err_reps, byp_ph_dev, u_b_ph, u_b_ph_byp,
            type_b_corr=type_b_corr if byp_H is not None else 0.0, nu_b=type_b_dof,
        )
        ref_mag_db = ora_mag_db
        meas_ph_deg = ((ora_ph_deg + ph_err_mean + 180.0) % 360.0) - 180.0
        mag_err_db = meas_mag_db - ref_mag_db
        byp_mean_db = np.mean(byp_mag_db, axis=0) if byp_mag_db is not None else np.zeros_like(freqs)
    else:
        if byp_H is None:
            raise ValueError("Acoustic closed-loop mode requires --bypass measurements of the raw transducer")
        meas_mag_db = np.mean(dut_mag_db, axis=0)
        byp_mean_db = np.mean(byp_mag_db, axis=0)
        # Propagate both DUT and bypass uncertainties for Y = (L_DUT - L_byp) - L_oracle (JCGM 100:2008).
        diff_mag_db, u_c_mag, k_mag, U_mag = gum_combine_diff(
            dut_mag_db, byp_mag_db, u_b_mag, u_b_mag,
            type_b_corr=type_b_corr, nu_b=type_b_dof,
        )
        ref_mag_db = byp_mean_db + ora_mag_db
        mag_err_db = diff_mag_db - ora_mag_db
        byp_unit = byp_H / np.maximum(np.abs(byp_H), 1e-12)
        byp_mean_unit = np.mean(byp_unit, axis=0)
        byp_mean_unit /= np.maximum(np.abs(byp_mean_unit), 1e-12)
        byp_ph_dev = np.rad2deg(np.angle(byp_unit * np.conj(byp_mean_unit)[None, :]))
        byp_ph_dev = byp_ph_dev - np.mean(byp_ph_dev, axis=0, keepdims=True)
        H_byp_mean = np.mean(byp_H, axis=0)
        H_pred = H_byp_mean * H_oracle
        ph_err_reps = np.rad2deg(np.angle(dut_H * np.conj(H_pred)[None, :]))
        ph_err_mean, u_c_ph, k_ph, U_ph = gum_combine_diff(
            ph_err_reps, byp_ph_dev, u_b_ph, u_b_ph,
            type_b_corr=type_b_corr, nu_b=type_b_dof,
        )
        meas_ph_deg = np.rad2deg(np.angle(np.mean(dut_H, axis=0)))
        ora_ph_deg = np.rad2deg(np.angle(H_pred))

    valid_coh = coh_min >= min_coherence
    in_band = (freqs >= band_low_hz) & (freqs <= band_high_hz) & valid_coh
    pass_mask = in_band & (ref_mag_db >= (np.max(ref_mag_db[in_band]) - 40.0 if np.any(in_band) else -40.0))
    stop_mask = (freqs >= band_low_hz) & (freqs <= 0.49 * manifest.fs_hz) & valid_coh & (ora_mag_db <= (np.max(ora_mag_db) - 40.0))

    if not np.any(pass_mask):
        pass_mask = (freqs >= band_low_hz) & (freqs <= band_high_hz)

    w_erb = erb_weights(freqs[pass_mask])
    mag_err_rms = float(np.sqrt(np.mean(mag_err_db[pass_mask] ** 2)))
    mag_err_erb_rms = float(np.sqrt(np.sum(w_erb * (mag_err_db[pass_mask] ** 2))))
    mag_err_max = float(np.max(np.abs(mag_err_db[pass_mask])))
    ph_err_rms = float(np.sqrt(np.mean(ph_err_mean[pass_mask] ** 2)))
    ph_err_max = float(np.max(np.abs(ph_err_mean[pass_mask])))

    U_mag_med = float(np.median(U_mag[pass_mask]))
    U_mag_max = float(np.max(U_mag[pass_mask]))
    k_mag_med = float(np.median(k_mag[pass_mask]))
    U_ph_med = float(np.median(U_ph[pass_mask]))

    sb_ora_db = float(-np.max(ora_mag_db[stop_mask]) + np.max(ora_mag_db)) if np.any(stop_mask) else float("nan")
    sb_hw_db = float(-np.max(meas_mag_db[stop_mask]) + np.max(meas_mag_db[pass_mask])) if np.any(stop_mask) else float("nan")

    ac_raw_erb_rms = float("nan")
    ac_eq_erb_rms = float("nan")
    if mode == "acoustic":
        byp_c = byp_mean_db[pass_mask] - float(np.sum(w_erb * byp_mean_db[pass_mask]))
        dut_c = meas_mag_db[pass_mask] - float(np.sum(w_erb * meas_mag_db[pass_mask]))
        ac_raw_erb_rms = float(np.sqrt(np.sum(w_erb * byp_c**2)))
        ac_eq_erb_rms = float(np.sqrt(np.sum(w_erb * dut_c**2)))

    return {
        "mode": mode,
        "freqs_hz": freqs,
        "ref_mag_db": ref_mag_db,
        "ora_mag_db": ora_mag_db,
        "byp_mag_db": byp_mean_db,
        "meas_mag_db": meas_mag_db,
        "mag_err_db": mag_err_db,
        "u_c_mag_db": u_c_mag,
        "k_mag": k_mag,
        "U_mag_db": U_mag,
        "ref_ph_deg": ora_ph_deg,
        "meas_ph_deg": meas_ph_deg,
        "ph_err_deg": ph_err_mean,
        "U_ph_deg": U_ph,
        "coherence_msc": coh_min,
        "pass_mask": pass_mask,
        "summary": {
            "n_dut_repeats": len(dut_traces),
            "n_bypass_repeats": len(byp_traces) if byp_traces else 0,
            "n_freq_total": int(freqs.size),
            "n_freq_passband": int(np.sum(pass_mask)),
            "band_low_hz": band_low_hz,
            "band_high_hz": band_high_hz,
            "min_coherence_msc": min_coherence,
            "mag_err_rms_db": mag_err_rms,
            "mag_err_erb_rms_db": mag_err_erb_rms,
            "mag_err_max_db": mag_err_max,
            "phase_err_rms_deg": ph_err_rms,
            "phase_err_max_deg": ph_err_max,
            "gum_U95_mag_median_db": U_mag_med,
            "gum_U95_mag_max_db": U_mag_max,
            "gum_k95_median": k_mag_med,
            "gum_U95_phase_median_deg": U_ph_med,
            "stopband_oracle_db": sb_ora_db if math.isfinite(sb_ora_db) else None,
            "stopband_hw_db": sb_hw_db if math.isfinite(sb_hw_db) else None,
            "acoustic_raw_erb_rms_db": ac_raw_erb_rms if math.isfinite(ac_raw_erb_rms) else None,
            "acoustic_eq_erb_rms_db": ac_eq_erb_rms if math.isfinite(ac_eq_erb_rms) else None,
        },
    }


def decimate_indices(freqs: np.ndarray, vals: np.ndarray, n_bins: int = 240) -> np.ndarray:
    if freqs.size <= 2 * n_bins:
        return np.arange(freqs.size)
    lf = np.log(np.maximum(freqs, 1e-6))
    lo, hi = float(lf[0]), float(lf[-1])
    span = max(hi - lo, 1e-30)
    keep = {0, int(freqs.size - 1)}
    bins = np.clip(((lf - lo) / span * n_bins).astype(int), 0, n_bins - 1)
    for b in range(n_bins):
        idx = np.flatnonzero(bins == b)
        if idx.size == 0:
            continue
        keep.add(int(idx[int(np.argmin(vals[idx]))]))
        keep.add(int(idx[int(np.argmax(vals[idx]))]))
    return np.array(sorted(keep), dtype=int)


def write_outputs(
    res: dict[str, Any],
    manifest: ManifestInfo,
    out_dir: pathlib.Path,
    stem: str,
    dut_paths: list[pathlib.Path],
    byp_paths: list[pathlib.Path],
    manifest_path: pathlib.Path,
    board_label: str,
    codec_label: str,
    instrument_label: str,
    render_mpl: bool = True,
) -> dict[str, str]:
    out_dir.mkdir(parents=True, exist_ok=True)
    s = res["summary"]
    is_ac = res["mode"] == "acoustic"

    json_path = out_dir / f"{stem}_bench_summary.json"
    payload = {
        "stem": stem,
        "mode": res["mode"],
        "hardware": {
            "fpga": board_label,
            "adc_dac": codec_label,
            "instruments": instrument_label,
        },
        "manifest": {
            "path": str(manifest_path),
            "manifestId": manifest.manifest_id,
            "topology": manifest.topology,
            "bankId": manifest.bank_id,
            "fs_hz": manifest.fs_hz,
            "n_taps": len(manifest.taps_int),
            "coeff_format": f"Q{manifest.int_bits}.{manifest.frac_bits}",
            "payloadSha256": manifest.payload_sha256,
            "tapsBinarySha256": manifest.taps_binary_sha256,
            "oracle_decimal_digits": ORACLE_DEC_DIGITS,
        },
        "input_files_sha256": {
            "manifest": sha256_file(manifest_path),
            "dut": {str(p.name): sha256_file(p) for p in dut_paths},
            "bypass": {str(p.name): sha256_file(p) for p in byp_paths},
        },
        "metrics": s,
    }
    json_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    dat_path = out_dir / f"{stem}_bench_bode.dat"
    f = res["freqs_hz"]
    idxs = decimate_indices(f, res["meas_mag_db"], n_bins=240)
    with dat_path.open("w", encoding="utf-8") as io:
        io.write("freq_hz ref_db meas_db byp_db err_db u95_db meas_hi_db meas_lo_db err_hi_db err_lo_db ph_err_deg coh\n")
        for k in idxs:
            m_db = float(np.clip(res["meas_mag_db"][k], -140.0, 40.0))
            r_db = float(np.clip(res["ref_mag_db"][k], -140.0, 40.0))
            b_db = float(np.clip(res["byp_mag_db"][k], -140.0, 40.0))
            e_db = float(np.clip(res["mag_err_db"][k], -40.0, 40.0))
            u_db = float(np.clip(res["U_mag_db"][k], 0.0, 20.0))
            pe = float(res["ph_err_deg"][k])
            co = float(res["coherence_msc"][k])
            io.write(
                f"{f[k]:.8g} {r_db:.5f} {m_db:.5f} {b_db:.5f} {e_db:.5f} {u_db:.5f} "
                f"{m_db + u_db:.5f} {m_db - u_db:.5f} {e_db + u_db:.5f} {e_db - u_db:.5f} {pe:.4f} {co:.4f}\n"
            )

    table_path = out_dir / f"{stem}_bench_table.tex"
    rows = [
        ("Plataforma FPGA", tex_escape(board_label)),
        ("Front-end ADC / DAC", tex_escape(codec_label)),
        ("Instrumentação", tex_escape(instrument_label)),
        ("Manifesto / Topologia", f"\\texttt{{{tex_escape(manifest.manifest_id)}}} (\\texttt{{{tex_escape(manifest.topology)}}})"),
        ("Comprimento / Formato", f"{len(manifest.taps_int)} taps (\\texttt{{Q{manifest.int_bits}.{manifest.frac_bits}}}, $f_s = {fmt_tex_num(manifest.fs_hz / 1000.0, 1)}$~kHz)"),
        ("Repetições (DUT / Bypass)", f"$n = {s['n_dut_repeats']}$ / $n = {s['n_bypass_repeats']}$ ($k_{{95}} = {fmt_tex_num(s['gum_k95_median'], 2)}$)"),
        ("Faixa avaliada ($\\gamma^2 \\ge " + fmt_tex_num(s["min_coherence_msc"], 2) + "$)",
         f"{fmt_tex_num(s['band_low_hz'], 0)}~Hz a {fmt_tex_num(s['band_high_hz'], 0)}~Hz ({s['n_freq_passband']} pontos)"),
        ("Erro RMS em magnitude (banda)", fmt_val_unc_tex(s["mag_err_rms_db"], s["gum_U95_mag_median_db"]) + "~dB"),
        ("Erro ERB-RMS em magnitude", fmt_val_unc_tex(s["mag_err_erb_rms_db"], s["gum_U95_mag_median_db"]) + "~dB"),
        ("Erro máximo em magnitude", fmt_val_unc_tex(s["mag_err_max_db"], s["gum_U95_mag_max_db"]) + "~dB"),
        ("Erro RMS em fase (módulo $360^\\circ$)", fmt_val_unc_tex(s["phase_err_rms_deg"], s["gum_U95_phase_median_deg"]) + "$^\\circ$"),
        ("SHA-256 canônico (prefixo)", f"\\texttt{{{manifest.payload_sha256[:12]}}}"),
    ]
    if s["stopband_oracle_db"] is not None and s["stopband_hw_db"] is not None:
        rows.insert(-1, (
            "Atenuação em rejeição (Oráculo / FPGA)",
            f"{fmt_tex_num(s['stopband_oracle_db'], 1)}~dB / {fmt_tex_num(s['stopband_hw_db'], 1)}~dB",
        ))
    if is_ac and s["acoustic_raw_erb_rms_db"] is not None:
        rows.insert(-1, (
            "Desvio acústico ERB-RMS (Bypass $\\to$ FPGA)",
            f"{fmt_tex_num(s['acoustic_raw_erb_rms_db'], 2)}~dB $\\to$ {fmt_tex_num(s['acoustic_eq_erb_rms_db'], 2)}~dB",
        ))

    cap_tbl = (
        f"Validação acústica em malha fechada na FPGA (\\texttt{{{tex_escape(stem)}}})."
        if is_ac else
        f"Validação experimental elétrica da função de transferência em FPGA versus oráculo de 265~bits (\\texttt{{{tex_escape(stem)}}})."
    )
    lbl = re.sub(r"[^a-z0-9_-]+", "_", stem.lower())
    with table_path.open("w", encoding="utf-8") as io:
        # REUSE-IgnoreStart
        io.write("% SPDX-License-Identifier: Apache-2.0\n")
        # REUSE-IgnoreEnd
        io.write("% Tabela conforme IBGE (1993), ABNT NBR 14724:2024, NBR 5891:2014 e JCGM 100:2008 (GUM)\n")
        io.write("\\begin{table}[htbp]\n\\centering\n")
        io.write(f"\\caption{{{cap_tbl}}}\\label{{tab:bench_{lbl}}}\n")
        io.write("\\begin{tabular}{ll}\n\\toprule\nParâmetro & Valor medido / certificado \\\\\n\\midrule\n")
        for k_str, v_str in rows:
            io.write(f"{k_str} & {v_str} \\\\\n")
        io.write("\\bottomrule\n\\end{tabular}\n\\par\\vspace{2pt}\n")
        io.write(
            "{\\footnotesize Fonte: Elaborado pelo autor (PhaseCraft.jl + medições de bancada; "
            "incerteza expandida $U_{95} = k \\cdot u_c$ via Welch--Satterthwaite; ABNT NBR 5891:2014).}\n"
        )
        io.write("\\end{table}\n")

    frag_path = out_dir / f"{stem}_bench_pgfplots.tex"
    stand_path = out_dir / f"{stem}_bench_standalone.tex"
    f_min_p = max(float(f[idxs[0]]), 1.0)
    f_max_p = max(float(f[idxs[-1]]), f_min_p * 1.1)
    cap_fig = (
        f"Resposta acústica medida em malha fechada (Bypass versus FPGA versus previsão) de \\texttt{{{tex_escape(stem)}}}."
        if is_ac else
        f"Função de transferência medida em FPGA (\\texttt{{{tex_escape(board_label)}}}) versus oráculo de 265~bits e erro residual com faixa GUM 95\\% (\\texttt{{{tex_escape(stem)}}})."
    )
    leg_ref = "Previsão (Bypass $\\times H_{\\mathrm{orac}}$)" if is_ac else "Oráculo 265~bits ($H_q$)"
    leg_meas = "Medido em FPGA (malha fechada)" if is_ac else "Medido na FPGA (de-embedded)"

    with frag_path.open("w", encoding="utf-8") as io:
        # REUSE-IgnoreStart
        io.write("% SPDX-License-Identifier: Apache-2.0\n")
        # REUSE-IgnoreEnd
        io.write("\\definecolor{pcBlue}{HTML}{0072B2}\n")
        io.write("\\definecolor{pcVermilion}{HTML}{D55E00}\n")
        io.write("\\definecolor{pcGreen}{HTML}{009E73}\n")
        io.write("\\definecolor{pcSky}{HTML}{56B4E9}\n")
        io.write("\\begin{figure}[htbp]\n\\centering\n")
        io.write(f"\\caption{{{cap_fig}}}\\label{{fig:bench_{lbl}}}\n")
        io.write("\\pgfplotsset{compat=1.18, /pgf/number format/use comma, tick label style={font=\\scriptsize}, label style={font=\\footnotesize}, title style={font=\\footnotesize\\bfseries}}\n")
        io.write("\\begin{tikzpicture}\n")
        io.write(
            f"\\begin{{axis}}[name=ax1, width=0.92\\linewidth, height=5.4cm, xmode=log, xmin={f_min_p:.4g}, xmax={f_max_p:.4g}, "
            "ylabel={Magnitude (dB)}, xticklabels={}, grid=both, major grid style={black!18}, minor grid style={black!8}, "
            "legend pos=south west, legend style={font=\\scriptsize, fill opacity=0.88}]\n"
        )
        if is_ac:
            io.write(f"  \\addplot[pcGreen, semithick, dotted, no markers] table[x=freq_hz, y=byp_db] {{{dat_path.name}}}; \\addlegendentry{{Transdutor sem EQ (Bypass)}}\n")
        io.write(f"  \\addplot[pcBlue, thick, no markers] table[x=freq_hz, y=ref_db] {{{dat_path.name}}}; \\addlegendentry{{{leg_ref}}}\n")
        io.write(f"  \\addplot[pcVermilion, thick, dashed, no markers] table[x=freq_hz, y=meas_db] {{{dat_path.name}}}; \\addlegendentry{{{leg_meas}}}\n")
        io.write(f"  \\addplot[pcSky!70, thin, densely dotted, no markers, forget plot] table[x=freq_hz, y=meas_hi_db] {{{dat_path.name}}};\n")
        io.write(f"  \\addplot[pcSky!70, thin, densely dotted, no markers, forget plot] table[x=freq_hz, y=meas_lo_db] {{{dat_path.name}}};\n")
        io.write("\\end{axis}\n")
        io.write(
            f"\\begin{{axis}}[at={{(ax1.below south west)}}, anchor=above north west, yshift=-0.2cm, "
            f"width=0.92\\linewidth, height=3.2cm, xmode=log, xmin={f_min_p:.4g}, xmax={f_max_p:.4g}, "
            "xlabel={Frequência (Hz)}, ylabel={Erro $\\Delta|H|$ (dB)}, grid=both, major grid style={black!18}, minor grid style={black!8}]\n"
        )
        io.write(f"  \\addplot[black!45, thin, no markers] coordinates {{({f_min_p:.4g},0) ({f_max_p:.4g},0)}};\n")
        io.write(f"  \\addplot[pcVermilion, thick, no markers] table[x=freq_hz, y=err_db] {{{dat_path.name}}};\n")
        io.write(f"  \\addplot[pcBlue!65, thin, dashed, no markers] table[x=freq_hz, y=err_hi_db] {{{dat_path.name}}};\n")
        io.write(f"  \\addplot[pcBlue!65, thin, dashed, no markers] table[x=freq_hz, y=err_lo_db] {{{dat_path.name}}};\n")
        io.write("\\end{axis}\n\\end{tikzpicture}\n\\par\\vspace{2pt}\n")
        io.write(
            "{\\footnotesize Fonte: Elaborado pelo autor (paleta Okabe--Ito; faixa tracejada = incerteza expandida GUM 95\\% "
            f"com $k_{{95}} = {fmt_tex_num(s['gum_k95_median'], 2)}$; ABNT NBR 14724:2024).}}\n"
        )
        io.write("\\end{figure}\n")

    with stand_path.open("w", encoding="utf-8") as io:
        # REUSE-IgnoreStart
        io.write("% SPDX-License-Identifier: Apache-2.0\n")
        # REUSE-IgnoreEnd
        io.write("\\documentclass[10pt,a4paper]{article}\n")
        io.write("\\usepackage{iftex}\n\\ifPDFTeX\n  \\usepackage[T1]{fontenc}\n  \\usepackage[utf8]{inputenc}\n")
        io.write("\\else\n  \\usepackage{fontspec}\n\\fi\n")
        io.write("\\usepackage[left=3.0cm,top=3.0cm,right=2.0cm,bottom=2.0cm]{geometry}\n")
        io.write("\\usepackage{amsmath,amssymb}\n\\usepackage{icomma}\n\\usepackage{booktabs,tikz,pgfplots,pgfplotstable}\n")
        io.write("\\pgfplotsset{compat=1.18}\n\\begin{document}\n")
        io.write(f"\\section*{{Relatório de Validação em Bancada (FPGA): \\texttt{{{tex_escape(stem)}}}}}\n")
        io.write(f"\\input{{{table_path.name}}}\n\\input{{{frag_path.name}}}\n\\end{{document}}\n")

    outputs = {
        "json": str(json_path),
        "dat": str(dat_path),
        "table_tex": str(table_path),
        "pgfplots_tex": str(frag_path),
        "standalone_tex": str(stand_path),
    }

    if render_mpl:
        try:
            import matplotlib as mpl
            mpl.use("Agg")
            import matplotlib.pyplot as plt
            from matplotlib.ticker import FuncFormatter

            width_in = 160.0 / 25.4
            mpl.rcParams.update({
                "figure.figsize": (width_in, width_in * 0.72),
                "figure.constrained_layout.use": True,
                "font.size": 9.5,
                "axes.titlesize": 9.5,
                "axes.labelsize": 9.0,
                "xtick.labelsize": 8.5,
                "ytick.labelsize": 8.5,
                "legend.fontsize": 8.0,
                "axes.spines.top": False,
                "axes.spines.right": False,
                "axes.grid": True,
                "grid.alpha": 0.28,
                "grid.linestyle": "--",
                "axes.unicode_minus": True,
                "pdf.fonttype": 42,
                "svg.fonttype": "none",
            })
            ptbr_fmt = FuncFormatter(lambda x, _: f"{x:g}".replace("-", "\u2212").replace(".", ","))

            fig, (ax1, ax2, ax3) = plt.subplots(
                3, 1, sharex=True, gridspec_kw={"height_ratios": [2.2, 1.0, 1.0]}
            )
            title_top = (
                f"Gráfico 1 – Validação acústica em malha fechada ({board_label} + {codec_label})"
                if is_ac else
                f"Gráfico 1 – Função de transferência em FPGA ({board_label}) vs. oráculo 265 bits"
            )
            fig.suptitle(title_top, fontsize=9.8, fontweight="bold")

            if is_ac:
                ax1.semilogx(f, res["byp_mag_db"], color=OKABE_ITO["green"], ls=":", lw=1.2, label="Sem EQ (Bypass)")
            ax1.semilogx(f, res["ref_mag_db"], color=OKABE_ITO["blue"], ls="-", lw=1.5,
                         label="Previsão (Bypass × H_orac)" if is_ac else "Oráculo 265 bits (H_q)")
            ax1.semilogx(f, res["meas_mag_db"], color=OKABE_ITO["vermilion"], ls="--", lw=1.4,
                         label="Medido na FPGA")
            ax1.fill_between(
                f, res["meas_mag_db"] - res["U_mag_db"], res["meas_mag_db"] + res["U_mag_db"],
                color=OKABE_ITO["sky"], alpha=0.28, label=f"Incerteza GUM 95% (k = {fmt_unicode_num(s['gum_k95_median'], 2)})"
            )
            ax1.set_ylabel("Magnitude (dB)")
            ax1.yaxis.set_major_formatter(ptbr_fmt)
            ax1.legend(loc="best", frameon=True, framealpha=0.88)

            ax2.axhline(0.0, color="#666666", lw=0.8)
            ax2.semilogx(f, res["mag_err_db"], color=OKABE_ITO["vermilion"], lw=1.3)
            ax2.fill_between(
                f, res["mag_err_db"] - res["U_mag_db"], res["mag_err_db"] + res["U_mag_db"],
                color=OKABE_ITO["sky"], alpha=0.25
            )
            ax2.set_ylabel("Erro mag. (dB)")
            ax2.yaxis.set_major_formatter(ptbr_fmt)

            ax3.axhline(0.0, color="#666666", lw=0.8)
            ax3.semilogx(f, res["ph_err_deg"], color=OKABE_ITO["purple"], lw=1.2)
            ax3.fill_between(
                f, res["ph_err_deg"] - res["U_ph_deg"], res["ph_err_deg"] + res["U_ph_deg"],
                color=OKABE_ITO["purple"], alpha=0.18
            )
            ax3.set_ylabel("Erro fase (°)")
            ax3.set_xlabel("Frequência (Hz)")
            ax3.yaxis.set_major_formatter(ptbr_fmt)
            ax3.xaxis.set_major_formatter(ptbr_fmt)
            ax3.set_xlim(f_min_p, f_max_p)

            fig.text(
                0.01, -0.02,
                f"Fonte: Elaborado pelo autor (PhaseCraft.jl; {instrument_label}; ABNT NBR 14724:2024 e JCGM 100:2008).",
                fontsize=7.8, ha="left", va="top",
            )
            pdf_path = out_dir / f"{stem}_bench_plot.pdf"
            svg_path = out_dir / f"{stem}_bench_plot.svg"
            fig.savefig(pdf_path, bbox_inches="tight")
            fig.savefig(svg_path, bbox_inches="tight")
            plt.close(fig)
            outputs["pdf"] = str(pdf_path)
            outputs["svg"] = str(svg_path)
        except ImportError:
            pass

    return outputs


def run_self_test() -> int:
    with tempfile.TemporaryDirectory(prefix="phasecraft_bench_selftest_") as td:
        root = pathlib.Path(td)
        fs = 48_000.0
        N = 31
        n = np.arange(N) - (N - 1) / 2.0
        h = np.sinc(0.4 * n) * 0.4 * np.hamming(N)
        h /= np.sum(h)
        frac = 23
        taps_int = [int(round(v * (2**frac))) for v in h]
        h_sha = hashlib.sha256(b"".join(struct.pack("<q", t) for t in taps_int)).hexdigest()
        payload_obj = {
            "topology": "FIR_SYMMETRIC_FOLDED",
            "clocking": {"inputSampleRateHz": 48000, "outputSampleRateHz": 48000},
            "fixedPoint": {"coeffFormat": {"intBits": 1, "fracBits": frac}},
            "banks": [{"bankId": "main", "tapsInt": taps_int}],
        }
        p_sha = hashlib.sha256(
            json.dumps(payload_obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("utf-8")
        ).hexdigest()
        man = {
            "manifestId": "selftest_lpf31_v0",
            "oracleProvenance": {"producerVersion": "PhaseCraft 0.1.0"},
            "integrity": {"payloadSha256": p_sha, "tapsBinarySha256": h_sha},
            "payload": payload_obj,
        }
        m_path = root / "selftest.manifest.json"
        m_path.write_text(json.dumps(man), encoding="utf-8")
        minfo = load_phasecraft_manifest(m_path)

        # Fail-closed tamper check on payloadSha256
        bad_man = json.loads(json.dumps(man))
        bad_man["integrity"]["payloadSha256"] = "0" * 64
        bad_path = root / "tampered.manifest.json"
        bad_path.write_text(json.dumps(bad_man), encoding="utf-8")
        try:
            load_phasecraft_manifest(bad_path)
            raise AssertionError("Expected payloadSha256 mismatch to fail closed")
        except ValueError as exc:
            assert "payloadSha256 mismatch" in str(exc)

        freqs = np.geomspace(20.0, 20_000.0, 120)
        H_ora = eval_fir_oracle_265bit(minfo.taps_int, minfo.frac_bits, freqs, fs)
        H_codec = (1.0 / (1.0 + 1j * (freqs / 42_000.0))) * np.exp(-1j * 2 * math.pi * freqs * 0.00065)
        rng = np.random.default_rng(2026)

        byp_files, dut_files = [], []
        for r in range(5):
            n_byp = 10.0 ** (rng.normal(0.0, 0.03, freqs.size) / 20.0) * np.exp(1j * np.deg2rad(rng.normal(0.0, 0.15, freqs.size)))
            n_dut = 10.0 ** (rng.normal(0.0, 0.03, freqs.size) / 20.0) * np.exp(1j * np.deg2rad(rng.normal(0.0, 0.15, freqs.size)))
            Hb = H_codec * n_byp
            Hd = H_codec * H_ora * n_dut
            for tag, Hx, lst in (("byp", Hb, byp_files), ("dut", Hd, dut_files)):
                p = root / f"osm_{tag}_{r + 1}.txt"
                lines = ["Created with Open Sound Meter", "Frequency\tMagnitude\tPhase\tCoherence"]
                for fk, hk in zip(freqs, Hx):
                    lines.append(f"{fk:.6f}\t{20*math.log10(max(abs(hk),1e-12)):.6f}\t{math.degrees(np.angle(hk)):.6f}\t0.9800")
                p.write_text("\n".join(lines) + "\n", encoding="utf-8")
                lst.append(p)

        res = compute_analysis(
            minfo,
            [parse_osm_file(p) for p in dut_files],
            [parse_osm_file(p) for p in byp_files],
            mode="electrical", band_low_hz=20.0, band_high_hz=8_000.0,
            min_coherence=0.80, type_b_db=0.10, type_b_deg=0.5,
            type_b_corr=0.0, type_b_dof=float("inf"), wrapper_latency_samples=0.0,
        )
        outs = write_outputs(
            res, minfo, root / "out", "selftest_xc7a50t", dut_files, byp_files, m_path,
            "Muse Lab Colorlight i9+ (XC7A50T-FGG484)", "PCM1808 + PCM5102A (24-bit I2S)",
            "OpenSoundMeter + Minipa", render_mpl=True,
        )

        t = np.linspace(0.0, 0.005, 2000, endpoint=False)
        y1 = 1.25 * np.cos(2 * math.pi * 1000.0 * t + math.radians(15.0)) + 0.08
        y2 = 0.625 * np.cos(2 * math.pi * 1000.0 * t + math.radians(-30.0)) - 0.04
        r1, p1, _ = ieee1057_sine_fit_3param(t, y1, 1000.0)
        r2, p2, _ = ieee1057_sine_fit_3param(t, y2, 1000.0)
        assert abs(20 * math.log10(r2 / r1) - (-6.0205999)) < 1e-6
        assert abs(math.degrees(p2 - p1) - (-45.0)) < 1e-6
        assert res["summary"]["mag_err_rms_db"] < 0.08
        assert res["summary"]["phase_err_rms_deg"] < 0.3
        tbl = pathlib.Path(outs["table_tex"]).read_text(encoding="utf-8")
        stand = pathlib.Path(outs["standalone_tex"]).read_text(encoding="utf-8")
        assert "left=3.0cm,top=3.0cm,right=2.0cm,bottom=2.0cm" in stand
        assert r"\usepackage{icomma}" in stand and r"\usepackage{fontspec}" in stand
        assert r"\end{document}" in stand
        assert "Fonte:" in tbl
        print("BENCH_SELFTEST_PASS", "rms_db=", round(res["summary"]["mag_err_rms_db"], 4), "files=", sorted(outs.keys()))
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="PhaseCraft.jl FPGA & Acoustic Bench Measurement Processor (GUM + ABNT)")
    ap.add_argument("--self-test", action="store_true", help="Run built-in synthetic metrology self-test")
    ap.add_argument("--manifest", type=pathlib.Path, help="PhaseCraft v0.1.0 .manifest.json file")
    ap.add_argument("--bank-index", type=int, default=0, help="0-based coefficient bank index in manifest (default: 0)")
    ap.add_argument("--mode", choices=("electrical", "acoustic"), default="electrical")
    ap.add_argument("--input-type", choices=("osm", "sweep_csv", "scope_waveforms"), default="osm")
    ap.add_argument("--dut", nargs="+", type=pathlib.Path, help="Filter-active measurement file(s)")
    ap.add_argument("--bypass", nargs="*", type=pathlib.Path, default=[], help="Bypass/loopback file(s)")
    ap.add_argument("--osm-coherence", choices=("auto", "linear", "msc"), default="auto")
    ap.add_argument("--band-low-hz", type=float, default=20.0)
    ap.add_argument("--band-high-hz", type=float, default=20_000.0)
    ap.add_argument("--min-coherence", type=float, default=0.80)
    ap.add_argument("--type-b-db", type=float, default=0.15)
    ap.add_argument("--type-b-deg", type=float, default=1.0)
    ap.add_argument("--type-b-corr", type=float, default=0.0)
    ap.add_argument("--type-b-dof", type=float, default=float("inf"))
    ap.add_argument("--wrapper-latency-samples", type=float, default=0.0)
    ap.add_argument("--board", default="Muse Lab Colorlight i9+ (XC7A50T-FGG484)")
    ap.add_argument("--codec", default="PCM1808 (ADC) + PCM5102A (DAC), 24-bit I2S")
    ap.add_argument("--instruments", default="OpenSoundMeter (EAP M6s) / Minipa")
    ap.add_argument("--stem", default="fpga_bench")
    ap.add_argument("--out", type=pathlib.Path, default=pathlib.Path("out_bench"))
    ap.add_argument("--no-mpl", action="store_true", help="Skip Matplotlib PDF/SVG generation")
    args = ap.parse_args(argv)

    if args.self_test:
        return run_self_test()
    if not args.manifest or not args.dut:
        ap.error("--manifest and --dut are required unless --self-test is passed")

    minfo = load_phasecraft_manifest(args.manifest, bank_index=args.bank_index)

    def load_group(paths: list[pathlib.Path]) -> list[TransferTrace]:
        out: list[TransferTrace] = []
        for p in paths:
            if args.input_type == "osm":
                out.append(parse_osm_file(p, coherence_quantity=args.osm_coherence))
            elif args.input_type == "sweep_csv":
                out.extend(parse_sweep_csv(p))
            else:
                out.extend(parse_scope_waveform_index(p))
        return out

    dut_traces = load_group(args.dut)
    byp_traces = load_group(args.bypass) if args.bypass else None

    res = compute_analysis(
        minfo, dut_traces, byp_traces,
        mode=args.mode, band_low_hz=args.band_low_hz, band_high_hz=args.band_high_hz,
        min_coherence=args.min_coherence, type_b_db=args.type_b_db, type_b_deg=args.type_b_deg,
        type_b_corr=args.type_b_corr, type_b_dof=args.type_b_dof,
        wrapper_latency_samples=args.wrapper_latency_samples,
    )
    outs = write_outputs(
        res, minfo, args.out, args.stem, args.dut, args.bypass, args.manifest,
        args.board, args.codec, args.instruments, render_mpl=not args.no_mpl,
    )
    print(json.dumps({"summary": res["summary"], "outputs": outs}, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
