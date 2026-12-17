#!/usr/bin/env python3
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
"""
Render ABNT NBR 14724:2024 publication-grade vector plots (PDF, SVG, 300 DPI PNG)
from PhaseCraft JSON plot bundle.
- Width: 160 mm (ABNT A4 text width)
- Palette: Okabe-Ito (discrete) + viridis (continuous)
- Locale: pt-BR decimal comma + Unicode minus (U+2212)
- Layout: Title above, Fonte: below, despined axes, zero text overlap.
"""

import json
import os
import sys
import textwrap
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

# Okabe-Ito colorblind-safe palette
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

ABNT_WIDTH_IN = 160.0 / 25.4  # 6.2992 inches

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
        "axes.titlesize": 9.0,
        "axes.labelsize": 8.5,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "legend.fontsize": 7.5,
        "axes.linewidth": 0.75,
        "grid.linewidth": 0.45,
        "grid.alpha": 0.35,
        "lines.linewidth": 1.35,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "axes.unicode_minus": True,
    })


def fmt_ptbr(x, digits=1):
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
        if val >= 1000:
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
    f = np.asarray(bode["freqs_hz"], dtype=float)
    mask = (f >= 20.0) & (f <= 20000.0)
    f = f[mask]
    meas = np.asarray(bode["measured_db"], dtype=float)[mask]
    targ = np.asarray(bode["target_db"], dtype=float)[mask]
    filt = np.asarray(bode["filter_mag_db"], dtype=float)[mask]
    res = np.asarray(bode["equalized_db"], dtype=float)[mask]
    phase = np.asarray(bode["phase_rad"], dtype=float)[mask]
    gd_ms = np.asarray(bode["group_delay_ms"], dtype=float)[mask]
    fs_hz = float(data["fs_hz"])

    fig, axes = plt.subplots(
        3, 1,
        figsize=(ABNT_WIDTH_IN, 6.8),
        sharex=True,
        gridspec_kw={"height_ratios": [1.55, 1.0, 1.0], "hspace": 0.16},
    )
    fig.subplots_adjust(left=0.11, right=0.87, top=0.89, bottom=0.10)

    # Panel 1: Magnitude
    ax = axes[0]
    direct_eq = (np.max(np.abs(meas)) < 1e-9) and (np.max(np.abs(res - filt)) < 1e-9)
    if direct_eq:
        ax.semilogx(f, targ, color=OI["black"], linestyle=":", linewidth=1.35, label="Curva alvo")
        ax.semilogx(f, filt, color=OI["blue"], linewidth=1.6, label="Filtro FIR realizado (EQ)")
        n_leg_cols = 2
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

    # Panel 2: Unwrapped Phase
    ax = axes[1]
    ax.semilogx(f, phase, color=OI["green"], linewidth=1.35)
    ax.set_ylabel("Fase (rad)")
    ax.yaxis.set_major_formatter(ptbr_formatter(1))
    ax.grid(True, which="both", linestyle="-", alpha=0.28)
    despine(ax)

    # Panel 3: Group Delay (ms + secondary samples axis)
    ax = axes[2]
    ax.semilogx(f, gd_ms, color=OI["vermilion"], linewidth=1.35)
    gd_min, gd_max = float(np.nanmin(gd_ms)), float(np.nanmax(gd_ms))
    if (gd_max - gd_min) < 0.05:
        gd_mid = 0.5 * (gd_min + gd_max)
        gd_pad = max(0.5, 0.25 * abs(gd_mid))
        ax.set_ylim(max(0.0, gd_mid - gd_pad), gd_mid + gd_pad)
    ax.set_ylabel("Atraso de grupo (ms)")
    ax.set_xlabel("Frequência (Hz)")
    ax.yaxis.set_major_formatter(ptbr_formatter(2))
    ax.set_xlim(20.0, 20000.0)
    ax.set_xticks([20, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000])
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
    fig.suptitle(
        f"Figura 1 \u2014 Diagrama de Bode: {phase_label_pt(w_info['phase_class'])} (N = {w_info['n_taps']} taps)",
        x=0.5, y=0.975, fontsize=8.8, fontweight="bold", ha="center",
    )
    bode_src = data.get(
        "bode_source",
        f"Fonte: Elaborado pelo autor (PhaseCraft, FFTL.jl + Metaheuristics.jl, fs = {fmt_ptbr(fs_hz/1000.0, 1)} kHz).",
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
    pre_lim = float(imp["preringing_limit_db"])

    fig, axes = plt.subplots(
        2, 1,
        figsize=(ABNT_WIDTH_IN, 5.2),
        sharex=True,
        gridspec_kw={"height_ratios": [1.0, 1.25], "hspace": 0.16},
    )
    fig.subplots_adjust(left=0.12, right=0.96, top=0.88, bottom=0.13)

    # Panel 1: Linear impulse
    ax = axes[0]
    ax.axhline(0.0, color="#999999", linewidth=0.6)
    ax.plot(t_ms, h, color=OI["blue"], linewidth=1.25, label="Resposta ao impulso h[n]")
    ax.axvline(peak_t, color=OI["vermilion"], linestyle="--", linewidth=0.9, label=f"Pico principal ({fmt_ptbr(peak_t, 2)} ms)")
    ax.set_ylabel("Amplitude (linear)")
    ax.yaxis.set_major_formatter(ptbr_formatter(2))
    ax.grid(True, linestyle="-", alpha=0.28)
    despine(ax)
    ax.legend(loc="upper right", frameon=False)

    # Panel 2: Log impulse + Hilbert ETC
    ax = axes[1]
    ax.plot(t_ms, h_db, color=OI["sky"], linewidth=0.95, alpha=0.85, label="20 log\u2081\u2080(|h[n]| / m\u00e1x|h|)")
    ax.plot(t_ms, etc_db, color=OI["blue"], linewidth=1.5, label="ETC (envelope anal\u00edtico de Hilbert)")
    ax.axhline(pre_lim, color=OI["vermilion"], linestyle=":", linewidth=1.1, label=f"Limite pr\u00e9-ringing ({fmt_ptbr(pre_lim, 1)} dB)")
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
        "Fonte: Elaborado pelo autor (PhaseCraft, transformada anal\u00edtica via FFTL.jl).",
        ha="center", va="bottom", fontsize=7.5, color="#333333",
    )
    return save_all(fig, out_dir, f"{prefix}_fig2_impulse_etc_abnt")


def render_pareto(data, out_dir, prefix):
    par = data["pareto"]
    dom_f1 = np.asarray(par["dominated_f1"], dtype=float)
    dom_f2 = np.asarray(par["dominated_f2"], dtype=float)
    nd_f1 = np.asarray(par["pareto_f1"], dtype=float)
    nd_f2 = np.asarray(par["pareto_f2"], dtype=float)
    nd_n = np.asarray(par["pareto_n_taps"], dtype=float)
    win_f1 = float(par["winner_f1"])
    win_f2 = float(par["winner_f2"])
    win_n = int(par["winner_n_taps"])
    hv = float(par["hypervolume"])

    fig, ax = plt.subplots(figsize=(ABNT_WIDTH_IN, 4.35))
    fig.subplots_adjust(left=0.12, right=0.84, top=0.87, bottom=0.17)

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
        f"Fonte: Elaborado pelo autor (PhaseCraft, Metaheuristics.jl {data['algorithm']}, seed {data['seed']}).",
    )
    par_src_wrapped = textwrap.fill(par_src, width=88)
    if "\n" in par_src_wrapped:
        fig.subplots_adjust(left=0.12, right=0.84, top=0.87, bottom=0.20)
    fig.text(
        0.48, 0.012,
        par_src_wrapped,
        ha="center", va="bottom", fontsize=7.3, color="#333333",
    )
    return save_all(fig, out_dir, f"{prefix}_fig3_pareto_abnt")


def main():
    if len(sys.argv) != 4:
        print("Usage: render_abnt_plots.py <plot_data.json> <out_dir> <prefix>", file=sys.stderr)
        sys.exit(2)
    json_path, out_dir, prefix = sys.argv[1], sys.argv[2], sys.argv[3]
    configure_rc()
    with open(json_path, "r", encoding="utf-8") as f:
        data = json.load(f)
    p1 = render_bode(data, out_dir, prefix)
    p2 = render_impulse_etc(data, out_dir, prefix)
    p3 = render_pareto(data, out_dir, prefix)
    print(json.dumps({"bode": p1, "impulse_etc": p2, "pareto": p3}, indent=2))


if __name__ == "__main__":
    main()
