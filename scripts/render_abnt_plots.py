#!/usr/bin/env python3
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
"""
Render ABNT NBR 14724:2024 publication-grade vector plots (PDF, SVG, 300 DPI PNG)
from PhaseCraft JSON plot bundle across all filter workflows:
  - Fig 1: Bode (Magnitude, Unwrapped Phase, Group Delay in ms & samples)
  - Fig 2: Impulse Response h[n] & Hilbert Analytic ETC
  - Fig 3: Pareto Multi-Objective Front (when present)
  - Fig 4: Unit Step Response s[n] (dual sample/time axis, +-2% settling band)
  - Fig 5: Pole-Zero Diagram in z-plane (Chebyshev colleague roots for symmetric FIRs)
"""

import json
import os
import sys
import textwrap
import numpy as np
from numpy.polynomial import chebyshev as cheb
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

OI = {
    "blue": "#0072B2",
    "orange": "#E69F00",
    "green": "#009E73",
    "vermilion": "#D55E00",
    "purple": "#CC79A7",
    "sky": "#56B4E9",
    "black": "#000000",
    "gray": "#7F7F7F",
}

ABNT_WIDTH_IN = 160.0 / 25.4  # 160 mm ABNT A4 text width

PHASE_LABELS_PT = {
    "PHASE_LINEAR": "Fase Linear",
    "PHASE_MINIMUM_KOLMOGOROV": "Fase Mínima (Kolmogorov)",
    "PHASE_MINIMUM_DHCT": "Fase Mínima (DHCT)",
    "PHASE_MIXED_KIRKEBY": "Fase Mista (Kirkeby)",
    "PHASE_APODIZING": "Fase Apodizing",
}


def phase_label_pt(raw):
    return PHASE_LABELS_PT.get(str(raw), str(raw))


def configure_rc():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Liberation Sans", "Arial"],
        "font.size": 8.5,
        "axes.titlesize": 8.8,
        "axes.labelsize": 8.5,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "legend.fontsize": 7.4,
        "axes.linewidth": 0.75,
        "grid.linewidth": 0.45,
        "grid.alpha": 0.35,
        "lines.linewidth": 1.35,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "axes.unicode_minus": True,
    })


def fmt_ptbr(x, digits=1):
    if not np.isfinite(x):
        return "---"
    if abs(x) < 0.5 * (10.0 ** (-digits)):
        x = 0.0
    s = f"{x:.{digits}f}".replace(".", ",")
    if s.startswith("-"):
        s = "\u2212" + s[1:]
    return s


def ptbr_formatter(digits=1):
    return FuncFormatter(lambda val, pos: fmt_ptbr(val, digits))


def freq_formatter():
    def _fmt(val, pos):
        if val >= 1000.0:
            kv = val / 1000.0
            if abs(kv - round(kv)) < 1e-6:
                return f"{int(round(kv))} k"
            return fmt_ptbr(kv, 1) + " k"
        return f"{int(round(val))}"
    return FuncFormatter(_fmt)


def despine(ax, right=True):
    ax.spines["top"].set_visible(False)
    if right:
        ax.spines["right"].set_visible(False)


def save_all(fig, out_dir, stem):
    os.makedirs(out_dir, exist_ok=True)
    paths = {}
    for ext in ("pdf", "svg", "png"):
        p = os.path.join(out_dir, f"{stem}.{ext}")
        kwargs = {"dpi": 300} if ext == "png" else {}
        fig.savefig(p, **kwargs)
        paths[ext] = p
    plt.close(fig)
    return paths


def render_bode(data, out_dir, prefix):
    bode = data["bode"]
    fs_hz = float(data["fs_hz"])
    f = np.asarray(bode["freqs_hz"], dtype=float)
    f_lo = max(20.0, float(np.min(f[f > 0])) if np.any(f > 0) else 20.0)
    f_hi = min(20000.0, 0.495 * fs_hz)
    if f_lo >= f_hi:
        f_lo, f_hi = max(1.0, 0.001 * fs_hz), 0.495 * fs_hz
    mask = (f >= f_lo) & (f <= f_hi)
    if np.sum(mask) < 2:
        mask = f > 0.0
    f = f[mask]
    meas = np.asarray(bode["measured_db"], dtype=float)[mask]
    targ = np.asarray(bode["target_db"], dtype=float)[mask]
    filt = np.asarray(bode["filter_mag_db"], dtype=float)[mask]
    res = np.asarray(bode["equalized_db"], dtype=float)[mask]
    phase = np.asarray(bode["phase_rad"], dtype=float)[mask]
    gd_ms = np.asarray(bode["group_delay_ms"], dtype=float)[mask]

    fig, axes = plt.subplots(
        3, 1,
        figsize=(ABNT_WIDTH_IN, 6.8),
        sharex=True,
        gridspec_kw={"height_ratios": [1.55, 1.0, 1.0], "hspace": 0.16},
    )
    fig.subplots_adjust(left=0.11, right=0.87, top=0.89, bottom=0.11)

    ax = axes[0]
    direct_eq = (np.max(np.abs(meas)) < 1e-9) and (np.max(np.abs(res - filt)) < 1e-9)
    has_targ = np.max(np.abs(targ)) > 1e-9 or not direct_eq
    if direct_eq and has_targ:
        ax.semilogx(f, targ, color=OI["black"], linestyle=":", linewidth=1.35, label="Curva alvo")
        ax.semilogx(f, filt, color=OI["blue"], linewidth=1.6, label="Filtro realizado")
        n_leg_cols = 2
    elif direct_eq:
        ax.semilogx(f, filt, color=OI["blue"], linewidth=1.6, label="Magnitude realizada |H(f)|")
        n_leg_cols = 1
    else:
        ax.semilogx(f, meas, color=OI["gray"], linestyle="--", linewidth=1.1, label="Medida original")
        ax.semilogx(f, targ, color=OI["black"], linestyle=":", linewidth=1.25, label="Curva alvo")
        ax.semilogx(f, filt, color=OI["orange"], linewidth=1.25, label="Filtro FIR (EQ)")
        ax.semilogx(f, res, color=OI["blue"], linewidth=1.6, label="Resposta equalizada")
        n_leg_cols = 4
    ax.set_ylabel("Magnitude (dB)")
    ax.yaxis.set_major_formatter(ptbr_formatter(0))
    ax.grid(True, which="both", linestyle="-", alpha=0.28)
    despine(ax)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=n_leg_cols, frameon=False, handlelength=2.0)

    ax = axes[1]
    ax.semilogx(f, phase, color=OI["green"], linewidth=1.35)
    ax.set_ylabel("Fase (rad)")
    ax.yaxis.set_major_formatter(ptbr_formatter(1))
    ax.grid(True, which="both", linestyle="-", alpha=0.28)
    despine(ax)

    ax = axes[2]
    ax.semilogx(f, gd_ms, color=OI["vermilion"], linewidth=1.35)
    gd_fin = gd_ms[np.isfinite(gd_ms)]
    if gd_fin.size > 0:
        gd_min, gd_max = float(np.min(gd_fin)), float(np.max(gd_fin))
        if (gd_max - gd_min) < 0.05:
            gd_mid = 0.5 * (gd_min + gd_max)
            gd_pad = max(0.5, 0.25 * abs(gd_mid))
            ax.set_ylim(max(0.0, gd_mid - gd_pad) if gd_mid >= 0 else gd_mid - gd_pad, gd_mid + gd_pad)
    ax.set_ylabel("Atraso de grupo (ms)")
    ax.set_xlabel("Frequência (Hz)")
    ax.yaxis.set_major_formatter(ptbr_formatter(2))
    ax.set_xlim(f_lo, f_hi)
    std_ticks = [t for t in [20, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000] if f_lo <= t <= f_hi]
    if len(std_ticks) >= 4:
        ax.set_xticks(std_ticks)
    ax.xaxis.set_major_formatter(freq_formatter())
    ax.grid(True, which="both", linestyle="-", alpha=0.28)
    despine(ax, right=False)
    ax2 = ax.twinx()
    y0, y1 = ax.get_ylim()
    ax2.set_ylim(y0 * fs_hz / 1000.0, y1 * fs_hz / 1000.0)
    ax2.set_ylabel("Atraso (amostras)", color=OI["black"])
    ax2.yaxis.set_major_formatter(ptbr_formatter(0))
    ax2.spines["top"].set_visible(False)

    w_info = data["winner_summary"]
    unit_lbl = "seções" if w_info.get("is_iir") else "taps"
    fig.suptitle(
        f"Figura 1 \u2014 Diagrama de Bode: {phase_label_pt(w_info['phase_class'])} (N = {w_info['n_taps']} {unit_lbl})",
        x=0.5, y=0.975, fontsize=8.8, fontweight="bold", ha="center",
    )
    bode_src = data.get(
        "bode_source",
        f"Fonte: Elaborado pelo autor (PhaseCraft.jl, FFTL.jl, fs = {fmt_ptbr(fs_hz/1000.0, 1)} kHz).",
    )
    fig.text(
        0.5, 0.012,
        textwrap.fill(bode_src, width=96),
        ha="center", va="bottom", fontsize=7.3, color="#333333",
    )
    return save_all(fig, out_dir, f"{prefix}_fig1_bode_abnt")


def render_impulse_etc(data, out_dir, prefix):
    imp = data["impulse"]
    t_ms = np.asarray(imp["time_ms"], dtype=float)
    h = np.asarray(imp["taps"], dtype=float)
    h_db = np.asarray(imp["taps_log_db"], dtype=float)
    etc_db = np.asarray(imp["etc_db"], dtype=float)
    peak_t = float(imp["peak_time_ms"])
    pre_db = float(imp["preringing_db"])
    pre_lim = imp.get("preringing_limit_db", -18.0)

    fig, axes = plt.subplots(
        2, 1,
        figsize=(ABNT_WIDTH_IN, 5.2),
        sharex=True,
        gridspec_kw={"height_ratios": [1.0, 1.25], "hspace": 0.16},
    )
    fig.subplots_adjust(left=0.12, right=0.96, top=0.88, bottom=0.13)

    ax = axes[0]
    ax.axhline(0.0, color="#999999", linewidth=0.6)
    if len(h) <= 64:
        ml, sl, _ = ax.stem(t_ms, h, linefmt=OI["blue"], markerfmt="o", basefmt=" ")
        plt.setp(sl, linewidth=1.2)
        plt.setp(ml, markersize=3.5, color=OI["blue"], label="Resposta ao impulso h[n]")
    else:
        ax.plot(t_ms, h, color=OI["blue"], linewidth=1.25, label="Resposta ao impulso h[n]")
    ax.axvline(peak_t, color=OI["vermilion"], linestyle="--", linewidth=0.9, label=f"Pico principal ({fmt_ptbr(peak_t, 2)} ms)")
    ax.set_ylabel("Amplitude (linear)")
    ax.yaxis.set_major_formatter(ptbr_formatter(2))
    ax.grid(True, linestyle="-", alpha=0.28)
    despine(ax)
    ax.legend(loc="upper right", frameon=False)

    ax = axes[1]
    ax.plot(t_ms, h_db, color=OI["sky"], linewidth=0.95, alpha=0.85, label="20 log\u2081\u2080(|h[n]| / m\u00e1x|h|)")
    ax.plot(t_ms, etc_db, color=OI["blue"], linewidth=1.5, label="ETC (envelope anal\u00edtico de Hilbert)")
    if pre_lim is not None and np.isfinite(float(pre_lim)):
        ax.axhline(float(pre_lim), color=OI["vermilion"], linestyle=":", linewidth=1.1, label=f"Limite pr\u00e9-ringing ({fmt_ptbr(float(pre_lim), 1)} dB)")
    ax.axvline(peak_t, color=OI["vermilion"], linestyle="--", linewidth=0.85, alpha=0.7)
    ax.set_ylim(-110.0, 5.0)
    ax.set_ylabel("N\u00edvel relativo (dB)")
    ax.set_xlabel("Tempo (ms)")
    ax.yaxis.set_major_formatter(ptbr_formatter(0))
    ax.xaxis.set_major_formatter(ptbr_formatter(1))
    ax.grid(True, linestyle="-", alpha=0.28)
    despine(ax)
    ax.legend(loc="upper right", frameon=False, ncol=1)

    ax.text(
        0.02, 0.08,
        f"Pr\u00e9-ringing medido: {fmt_ptbr(pre_db, 1)} dB",
        transform=ax.transAxes,
        fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#CCCCCC", alpha=0.9),
    )

    w_info = data["winner_summary"]
    fig.suptitle(
        f"Figura 2 \u2014 Resposta ao impulso e ETC de Hilbert: {phase_label_pt(w_info['phase_class'])}",
        x=0.5, y=0.965, fontsize=8.8, fontweight="bold", ha="center",
    )
    fig.text(
        0.5, 0.015,
        "Fonte: Elaborado pelo autor (PhaseCraft.jl, transformada anal\u00edtica via FFTL.jl).",
        ha="center", va="bottom", fontsize=7.3, color="#333333",
    )
    return save_all(fig, out_dir, f"{prefix}_fig2_impulse_etc_abnt")


def render_pareto(data, out_dir, prefix):
    par = data.get("pareto")
    if not par or len(par.get("pareto_f1", [])) == 0:
        return None
    dom_f1 = np.asarray(par["dominated_f1"], dtype=float)
    dom_f2 = np.asarray(par["dominated_f2"], dtype=float)
    nd_f1 = np.asarray(par["pareto_f1"], dtype=float)
    nd_f2 = np.asarray(par["pareto_f2"], dtype=float)
    nd_n = np.asarray(par["pareto_n_taps"], dtype=float)
    win_f1 = float(par["winner_f1"])
    win_f2 = float(par["winner_f2"])
    win_n = int(par["winner_n_taps"])
    hv = float(par.get("hypervolume", 0.0))

    fig, ax = plt.subplots(figsize=(ABNT_WIDTH_IN, 4.35))
    fig.subplots_adjust(left=0.12, right=0.84, top=0.87, bottom=0.18)

    if len(dom_f1) > 0:
        ax.scatter(
            dom_f1, dom_f2,
            c="#B8B8B8", s=24, alpha=0.65, edgecolors="none",
            label="Candidatos dominados (vi\u00e1veis)", zorder=2,
        )

    order = np.argsort(nd_f1)
    ax.plot(nd_f1[order], nd_f2[order], color=OI["blue"], linewidth=1.0, alpha=0.55, zorder=3)
    sc = ax.scatter(
        nd_f1, nd_f2,
        c=nd_n, cmap="viridis", s=48, edgecolors="#222222", linewidths=0.5,
        label="Fronteira de Pareto (n\u00e3o-dominados)", zorder=4,
    )
    cbar = fig.colorbar(sc, ax=ax, pad=0.025, fraction=0.045)
    cbar.set_label("Comprimento N (taps)")
    cbar.ax.yaxis.set_major_formatter(ptbr_formatter(0))

    ax.scatter(
        [win_f1], [win_f2],
        marker="*", s=190, c=OI["vermilion"], edgecolors="#000000", linewidths=0.7,
        label=f"Vencedor MCDM (N = {win_n})", zorder=6,
    )

    ax.annotate(
        "Sentido de otimiza\u00e7\u00e3o\n(\u2190 menor erro, \u2193 menor atraso)",
        xy=(0.98, 0.72), xycoords="axes fraction",
        xytext=(0.98, 0.72), textcoords="axes fraction",
        ha="right", va="top", fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#F8F9FA", edgecolor="#CCCCCC"),
    )

    ax.set_xlabel("Erro perceptual ponderado em grade ERB (dB)")
    ax.set_ylabel("Atraso de grupo m\u00e1ximo em banda (ms)")
    ax.xaxis.set_major_formatter(ptbr_formatter(2))
    ax.yaxis.set_major_formatter(ptbr_formatter(2))
    ax.grid(True, linestyle="-", alpha=0.28)
    despine(ax)
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#DDDDDD")

    hv_suffix = f" (HV = {fmt_ptbr(hv, 2)})" if hv > 0.0 else ""
    fig.suptitle(
        f"Figura 3 \u2014 Fronteira de Pareto multiobjetivo e sele\u00e7\u00e3o MCDM{hv_suffix}",
        x=0.48, y=0.955, fontsize=8.8, fontweight="bold", ha="center",
    )
    par_src = data.get(
        "pareto_source",
        f"Fonte: Elaborado pelo autor (PhaseCraft.jl, {data.get('algorithm', 'MOO')}, seed {data.get('seed', 'n/a')}).",
    )
    par_src_wrapped = textwrap.fill(par_src, width=88)
    if "\n" in par_src_wrapped:
        fig.subplots_adjust(left=0.12, right=0.84, top=0.87, bottom=0.21)
    fig.text(
        0.48, 0.012,
        par_src_wrapped,
        ha="center", va="bottom", fontsize=7.3, color="#333333",
    )
    return save_all(fig, out_dir, f"{prefix}_fig3_pareto_abnt")


def render_step_response(data, out_dir, prefix):
    imp = data["impulse"]
    fs_hz = float(data["fs_hz"])
    h = np.asarray(imp["taps"], dtype=float)
    step_sec = data.get("step")
    if step_sec and "values" in step_sec:
        s = np.asarray(step_sec["values"], dtype=float)
    else:
        s = np.cumsum(h)
    n = np.arange(len(s))
    s_final = float(s[-1]) if len(s) > 0 else 0.0
    s_peak = float(np.max(s)) if len(s) > 0 else 0.0
    s_min = float(np.min(s)) if len(s) > 0 else 0.0
    peak_idx = int(np.argmax(s)) if len(s) > 0 else 0
    min_idx = int(np.argmin(s)) if len(s) > 0 else 0

    fig, ax = plt.subplots(figsize=(ABNT_WIDTH_IN, 4.15))
    fig.subplots_adjust(left=0.115, right=0.965, top=0.76, bottom=0.185)

    if len(s) <= 128:
        ax.step(n, s, where="post", color=OI["blue"], lw=1.6, label="Resposta ao degrau s[n] = \u03a3 h[k]")
        if len(s) <= 80:
            ax.scatter(n, s, s=16, color=OI["blue"], zorder=4)
    else:
        ax.plot(n, s, color=OI["blue"], lw=1.45, label="Resposta ao degrau s[n] = \u03a3 h[k]")

    ax.axhline(0.0, color="#999999", lw=0.65)
    ax.axhline(s_final, color=OI["green"], lw=1.15, ls="--",
               label=f"Regime permanente s\u221e = {fmt_ptbr(s_final, 4)}")
    if abs(s_final) > 1e-6:
        band = 0.02 * abs(s_final)
        ax.axhspan(s_final - band, s_final + band, color=OI["green"], alpha=0.14, label="Faixa de acomoda\u00e7\u00e3o \u00b12%")
        overshoot_pct = 100.0 * (s_peak - s_final) / abs(s_final)
        pk_lbl = f"Pico m\u00e1x.: {fmt_ptbr(s_peak, 4)} (overshoot {fmt_ptbr(overshoot_pct, 1)}%)"
    else:
        pk_lbl = f"Pico m\u00e1x.: {fmt_ptbr(s_peak, 4)}"

    ax.scatter([peak_idx], [s_peak], color=OI["vermilion"], s=38, zorder=5, label=pk_lbl)
    if s_min < -0.02 * max(abs(s_peak), abs(s_final), 1e-6):
        ax.scatter([min_idx], [s_min], color=OI["orange"], s=30, zorder=5,
                   label=f"M\u00ednimo (pr\u00e9-overshoot): {fmt_ptbr(s_min, 4)}")

    span = max(s_peak - s_min, 1e-3)
    ax.set_ylim(s_min - 0.14 * span, s_peak + 0.24 * span)
    ax.set_xlabel("\u00cdndice da amostra n")
    ax.set_ylabel("Amplitude s[n]")
    ax.yaxis.set_major_formatter(ptbr_formatter(2))
    ax.grid(True, linestyle="-", alpha=0.28)
    despine(ax)
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#DDDDDD", fontsize=7.1)

    ax_top = ax.twiny()
    x0, x1 = ax.get_xlim()
    ax_top.set_xlim(x0 / fs_hz * 1000.0, x1 / fs_hz * 1000.0)
    ax_top.set_xlabel("Tempo (ms)", fontsize=8.2, color="#444444", labelpad=5)
    ax_top.spines["right"].set_visible(False)
    ax_top.tick_params(labelsize=7.8, colors="#444444")
    ax_top.xaxis.set_major_formatter(ptbr_formatter(2))

    w_info = data["winner_summary"]
    fig.suptitle(
        f"Figura 4 \u2014 Resposta ao degrau unit\u00e1rio: {phase_label_pt(w_info['phase_class'])} (N = {w_info['n_taps']}, fs = {fmt_ptbr(fs_hz/1000.0, 1)} kHz)",
        x=0.5, y=0.965, fontsize=8.7, fontweight="bold", ha="center",
    )
    src = (
        f"Fonte: Elaborado pelo autor (PhaseCraft.jl; s\u221e = {fmt_ptbr(s_final, 4)}; "
        f"pico = {fmt_ptbr(s_peak, 4)}; m\u00edn = {fmt_ptbr(s_min, 4)})."
    )
    fig.text(0.5, 0.015, textwrap.fill(src, width=96), ha="center", va="bottom", fontsize=7.2, color="#333333")
    return save_all(fig, out_dir, f"{prefix}_fig4_step_response_abnt")


def _compute_fir_zeros_safely(h):
    """Compute FIR zeros using Chebyshev colleague matrix for symmetric Type-I/II filters (up to N=513)
    and companion eigenvalues for general filters (up to N=257), guarding against Chen & Parks (1986) breakdown."""
    nz = np.flatnonzero(np.abs(h) > 1e-15 * max(float(np.max(np.abs(h))), 1e-30))
    if nz.size < 2:
        return np.array([], dtype=np.complex128), 0, "trivial"
    ht = h[nz[0] : nz[-1] + 1]
    Nt = len(ht)
    n_poles = Nt - 1
    pk = float(np.max(np.abs(ht)))
    is_even_sym = (Nt % 2 == 1) and (float(np.max(np.abs(ht - ht[::-1]))) <= 1e-10 * pk)
    if is_even_sym and Nt <= 513:
        M = (Nt - 1) // 2
        c = np.empty(M + 1, dtype=np.float64)
        c[0] = ht[M]
        c[1:] = 2.0 * ht[M - 1 :: -1]
        x_roots = cheb.chebroots(c)
        zs = []
        for x in x_roots:
            s = np.sqrt(x * x - 1.0 + 0j)
            z1, z2 = x + s, x - s
            zb = z1 if abs(z1) >= abs(z2) else z2
            zs.append(zb)
            zs.append(1.0 / zb)
        return np.asarray(zs, dtype=np.complex128), n_poles, "chebyshev_colleague"
    if Nt <= 257:
        return np.roots(ht), n_poles, "companion_matrix"
    return np.array([], dtype=np.complex128), n_poles, "skipped_high_order_chen_parks"


def render_pole_zero(data, out_dir, prefix):
    pz = data.get("pole_zero")
    h = np.asarray(data["impulse"]["taps"], dtype=float)
    w_info = data["winner_summary"]

    if pz and ("zeros_real" in pz) and len(pz["zeros_real"]) > 0:
        zeros = np.asarray(pz["zeros_real"], dtype=float) + 1j * np.asarray(pz["zeros_imag"], dtype=float)
        poles = np.asarray(pz.get("poles_real", []), dtype=float) + 1j * np.asarray(pz.get("poles_imag", []), dtype=float)
        n_poles_origin = int(pz.get("n_poles_origin", 0))
        policy = str(pz.get("roots_policy", "provided"))
        mp_status = str(pz.get("minphase_status", "n/a"))
    else:
        zeros, n_poles_origin, policy = _compute_fir_zeros_safely(h)
        poles = np.array([], dtype=np.complex128)
        mp_status = str((pz or {}).get("minphase_status", "n/a"))

    radii = np.abs(zeros) if len(zeros) > 0 else np.array([])
    tol_uc = 1e-5
    inside = radii < (1.0 - tol_uc) if len(zeros) > 0 else np.array([], dtype=bool)
    on_uc = (np.abs(radii - 1.0) <= tol_uc) if len(zeros) > 0 else np.array([], dtype=bool)
    outside = radii > (1.0 + tol_uc) if len(zeros) > 0 else np.array([], dtype=bool)

    fig, ax = plt.subplots(figsize=(ABNT_WIDTH_IN, 4.35))
    fig.subplots_adjust(left=0.09, right=0.61, top=0.85, bottom=0.165)

    th = np.linspace(0.0, 2.0 * np.pi, 400)
    ax.plot(np.cos(th), np.sin(th), color="#555555", lw=1.1, ls="--", label="C\u00edrculo unit\u00e1rio |z| = 1")
    ax.axhline(0.0, color="#CCCCCC", lw=0.75)
    ax.axvline(0.0, color="#CCCCCC", lw=0.75)

    n_zeros = len(zeros)
    if n_zeros > 0:
        sz = 18 if n_zeros > 80 else 48
        lw = 0.85 if n_zeros > 80 else 1.45
        if np.any(inside):
            ax.scatter(zeros[inside].real, zeros[inside].imag, facecolors="none", edgecolors=OI["blue"],
                       s=sz, linewidths=lw, zorder=4, label=f"Zeros |z| < 1 ({int(np.sum(inside))})")
        if np.any(on_uc):
            ax.scatter(zeros[on_uc].real, zeros[on_uc].imag, facecolors="none", edgecolors=OI["green"],
                       s=sz + 4, linewidths=lw + 0.15, zorder=5, label=f"Zeros |z| = 1 ({int(np.sum(on_uc))})")
        if np.any(outside):
            ax.scatter(zeros[outside].real, zeros[outside].imag, facecolors="none", edgecolors=OI["vermilion"],
                       s=sz, linewidths=lw, zorder=5, label=f"Zeros |z| > 1 ({int(np.sum(outside))})")
    elif policy == "skipped_high_order_chen_parks":
        ax.text(
            0.5, 0.16,
            f"Ra\u00edzes omitidas (N = {len(h)} > limite de condicionamento;\nChen & Parks, 1986; certifica\u00e7\u00e3o: {mp_status})",
            transform=ax.transAxes, ha="center", va="bottom", fontsize=7.2,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#CCCCCC", alpha=0.92),
        )

    if len(poles) > 0:
        ax.scatter(poles.real, poles.imag, marker="x", s=70, linewidths=1.7, color=OI["orange"], zorder=6,
                   label=f"Polos IIR ({len(poles)}, m\u00e1x |p| = {fmt_ptbr(float(np.max(np.abs(poles))), 4)})")
    if n_poles_origin > 0:
        ax.scatter([0.0], [0.0], marker="x", s=95, linewidths=2.0, color=OI["orange"], zorder=6,
                   label=f"Polos em z = 0 (mult. {n_poles_origin})")
        ax.annotate(f"\u00d7{n_poles_origin}", xy=(0.0, 0.0), xytext=(0.07, 0.07),
                    fontsize=8.4, fontweight="bold", color=OI["vermilion"])

    max_r = max(
        1.18,
        float(np.percentile(radii, 98)) * 1.12 if len(radii) > 0 else 1.18,
        float(np.max(np.abs(poles))) * 1.15 if len(poles) > 0 else 1.18,
    )
    lim = min(max_r, 2.2)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("Parte Real Re(z)")
    ax.set_ylabel("Parte Imagin\u00e1ria Im(z)")
    ax.xaxis.set_major_formatter(ptbr_formatter(1))
    ax.yaxis.set_major_formatter(ptbr_formatter(1))
    ax.grid(True, linestyle=":", alpha=0.45)
    despine(ax)
    ax.legend(bbox_to_anchor=(1.03, 1.0), loc="upper left", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#CCCCCC")

    total_p = len(poles) + n_poles_origin
    title = (
        f"Figura 5 \u2014 Diagrama de polos e zeros no plano z: {phase_label_pt(w_info['phase_class'])} "
        f"({n_zeros} zeros, {total_p} polos)"
    )
    fig.suptitle(textwrap.fill(title, width=78), x=0.5, y=0.975, fontsize=8.6, fontweight="bold", ha="center")
    max_z_str = fmt_ptbr(float(np.max(radii)), 4) if len(radii) > 0 else "---"
    src = (
        f"Fonte: Elaborado pelo autor (PhaseCraft.jl; m\u00e9todo: {policy}; "
        f"m\u00e1x |z| = {max_z_str}; fase m\u00ednima: {mp_status})."
    )
    fig.text(0.5, 0.015, textwrap.fill(src, width=96), ha="center", va="bottom", fontsize=7.1, color="#333333")
    return save_all(fig, out_dir, f"{prefix}_fig5_pole_zero_abnt")


def main():
    if len(sys.argv) != 4:
        print("Usage: render_abnt_plots.py <plot_data.json> <out_dir> <prefix>", file=sys.stderr)
        sys.exit(2)
    json_path, out_dir, prefix = sys.argv[1], sys.argv[2], sys.argv[3]
    configure_rc()
    with open(json_path, "r", encoding="utf-8") as f:
        data = json.load(f)
    out = {
        "bode": render_bode(data, out_dir, prefix),
        "impulse_etc": render_impulse_etc(data, out_dir, prefix),
        "pareto": render_pareto(data, out_dir, prefix),
        "step_response": render_step_response(data, out_dir, prefix),
        "pole_zero": render_pole_zero(data, out_dir, prefix),
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
