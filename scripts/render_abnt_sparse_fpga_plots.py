#!/usr/bin/env python3
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
"""
ABNT NBR 14724:2024 + IBGE publication-grade vector plot renderer for
Sparse Convex FPGA FIR Compiler (6 figures: Magnitude x Phase, Group Delay,
Impulse & ETC, Step Response, Pole-Zero Diagram, Pareto FPGA Front).
"""

import json
import os
import sys
import textwrap
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, LogLocator

# Okabe-Ito colorblind-safe palette
OI = {
    "blue": "#0072B2",
    "orange": "#E69F00",
    "vermillion": "#D55E00",
    "green": "#009E73",
    "purple": "#CC79A7",
    "sky": "#56B4E9",
    "gray": "#6E6E6E",
    "black": "#1A1A1A",
}

ABNT_WIDTH_IN = 160.0 / 25.4  # 160 mm A4 text width


def fmt_pt(x, decimals=1):
    if abs(x) < 0.5 * (10.0 ** (-decimals)):
        x = 0.0
    s = f"{x:.{decimals}f}".replace(".", ",").replace("-", "\u2212")
    return s


def fmt_freq_pt(x, _pos):
    if x >= 1000.0:
        v = x / 1000.0
        if abs(v - round(v)) < 1e-6:
            return f"{int(round(v))} k"
        return f"{v:.1f} k".replace(".", ",")
    if abs(x - round(x)) < 1e-6:
        return f"{int(round(x))}"
    return f"{x:.0f}"


def style_axes(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.8)
    ax.spines["bottom"].set_linewidth(0.8)
    ax.grid(True, which="major", linestyle=":", linewidth=0.55, color="#BDBDBD", alpha=0.85)
    ax.tick_params(direction="out", length=3.5, width=0.8, labelsize=8.5)


def setup_rc():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Liberation Sans", "Arial"],
        "font.size": 8.8,
        "axes.titlesize": 9.0,
        "axes.labelsize": 8.8,
        "legend.fontsize": 7.6,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "axes.unicode_minus": True,
    })


def save_all(fig, out_dir, stem):
    paths = {}
    for ext in ("pdf", "svg", "png"):
        p = os.path.join(out_dir, f"{stem}.{ext}")
        kwargs = {"dpi": 300} if ext == "png" else {}
        fig.savefig(p, **kwargs)
        paths[ext] = p
    plt.close(fig)
    return paths


def add_abnt_header_footer(fig, title, source):
    t_wrapped = textwrap.fill(title, width=78)
    s_wrapped = textwrap.fill(source, width=98)
    fig.suptitle(t_wrapped, x=0.02, y=0.985, ha="left", va="top", fontsize=8.8, fontweight="bold", color=OI["black"])
    fig.text(0.02, 0.012, s_wrapped, ha="left", va="bottom", fontsize=7.1, style="italic", color="#444444")


def plot_fig1_mag_phase(data, out_dir, prefix):
    freqs = np.array(data["freqs_hz"])
    mask = (freqs >= 20.0) & (freqs <= 20000.0)
    f = freqs[mask]
    meas = np.array(data["meas_aligned_db"])[mask]
    targ = np.array(data["targ_db"])[mask]
    filt = np.array(data["filt_mag_db"])[mask]
    corr = np.array(data["corr_aligned_db"])[mask]
    phase = np.array(data["phase_unwrapped_deg"])[mask]

    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(ABNT_WIDTH_IN, 5.1), sharex=True,
        gridspec_kw={"height_ratios": [1.45, 1.0], "hspace": 0.14}
    )
    fig.subplots_adjust(left=0.105, right=0.97, top=0.87, bottom=0.145)

    ax1.semilogx(f, meas, color=OI["gray"], lw=1.15, ls="--", label="Medida (KZ EDX Pro)")
    ax1.semilogx(f, targ, color=OI["black"], lw=1.35, ls=":", label="Alvo (Harman IE 2019)")
    ax1.semilogx(f, filt, color=OI["orange"], lw=1.25, alpha=0.9, label="Filtro FIR Esparso (Q1.17)")
    ax1.semilogx(f, corr, color=OI["blue"], lw=1.75, label="Resposta Corrigida")
    ax1.set_ylabel("Magnitude (dB)")
    ax1.yaxis.set_major_formatter(FuncFormatter(lambda y, _: fmt_pt(y, 0)))
    style_axes(ax1)
    ax1.legend(loc="lower left", ncol=2, frameon=True, framealpha=0.92, edgecolor="#CCCCCC")

    ax2.semilogx(f, phase, color=OI["vermillion"], lw=1.55, label="Fase desenrolada (Q1.17)")
    ax2.axhline(0.0, color="#888888", lw=0.7, ls="--")
    ax2.set_ylabel("Fase (graus)")
    ax2.set_xlabel("Frequência (Hz)")
    ax2.set_xlim(20.0, 20000.0)
    ax2.xaxis.set_major_locator(LogLocator(base=10.0, subs=(1.0, 2.0, 5.0)))
    ax2.xaxis.set_major_formatter(FuncFormatter(fmt_freq_pt))
    ax2.yaxis.set_major_formatter(FuncFormatter(lambda y, _: fmt_pt(y, 0)))
    style_axes(ax2)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92, edgecolor="#CCCCCC")

    m = data["summary"]
    title = (
        f"Figura 1 — Resposta em magnitude e fase do filtro FIR esparso "
        f"(N = {m['n_eff']}, K = {m['n_active']} taps ativos, Q1.17)"
    )
    source = (
        f"Fonte: Elaborado pelo autor via PhaseCraft (FFTL.jl + Reweighted-L1 FISTA + Sobol QMC; "
        f"fs = 48 kHz; ERB RMS = {fmt_pt(m['erb_rms_db'], 2)} dB)."
    )
    add_abnt_header_footer(fig, title, source)
    return save_all(fig, out_dir, f"{prefix}_fig1_mag_phase_abnt")


def plot_fig2_group_delay(data, out_dir, prefix):
    freqs = np.array(data["freqs_hz"])
    mask = (freqs >= 20.0) & (freqs <= 20000.0)
    f = freqs[mask]
    gd_ms = np.array(data["gd_ms"])[mask]
    fs = float(data["fs_hz"])
    m = data["summary"]

    fig, ax = plt.subplots(figsize=(ABNT_WIDTH_IN, 3.8))
    fig.subplots_adjust(left=0.11, right=0.885, top=0.835, bottom=0.185)

    ax.semilogx(f, gd_ms, color=OI["green"], lw=1.75, label="Atraso de grupo τg(f)")
    ax.axhline(m["mean_gd_ms"], color=OI["blue"], lw=1.1, ls="--",
               label=f"Média na banda: {fmt_pt(m['mean_gd_ms'], 3)} ms ({fmt_pt(m['mean_gd_ms']*fs/1000.0, 2)} amostras)")
    ax.axhline(m["max_gd_ms"], color=OI["vermillion"], lw=1.0, ls=":",
               label=f"Máximo |τg|: {fmt_pt(m['max_gd_ms'], 3)} ms ({fmt_pt(m['max_gd_ms']*fs/1000.0, 2)} amostras)")

    ax.set_xlim(20.0, 20000.0)
    ax.set_xlabel("Frequência (Hz)")
    ax.set_ylabel("Atraso de grupo (ms)")
    ax.xaxis.set_major_locator(LogLocator(base=10.0, subs=(1.0, 2.0, 5.0)))
    ax.xaxis.set_major_formatter(FuncFormatter(fmt_freq_pt))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: fmt_pt(y, 2)))
    style_axes(ax)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, edgecolor="#CCCCCC")

    ax_r = ax.twinx()
    ymin, ymax = ax.get_ylim()
    ax_r.set_ylim(ymin * fs / 1000.0, ymax * fs / 1000.0)
    ax_r.set_ylabel("Atraso de grupo (amostras)", color="#444444")
    ax_r.spines["top"].set_visible(False)
    ax_r.spines["right"].set_linewidth(0.8)
    ax_r.tick_params(direction="out", length=3.5, width=0.8, labelsize=8.5, colors="#444444")
    ax_r.yaxis.set_major_formatter(FuncFormatter(lambda y, _: fmt_pt(y, 1)))

    title = "Figura 2 — Atraso de grupo na banda audível (20 Hz–20 kHz) — fase mínima esparsa"
    source = (
        f"Fonte: Elaborado pelo autor via PhaseCraft "
        f"(fs = 48 kHz; N = {m['n_eff']}; máx |τg| = {fmt_pt(m['max_gd_ms'], 3)} ms)."
    )
    add_abnt_header_footer(fig, title, source)
    return save_all(fig, out_dir, f"{prefix}_fig2_group_delay_abnt")


def plot_fig3_impulse_etc(data, out_dir, prefix):
    h = np.array(data["taps_q17"])
    active = set(data["active_indices"])
    etc_db = np.array(data["etc_db"])
    n = np.arange(len(h))
    peak = max(np.max(np.abs(h)), 1e-15)
    h_db = 20.0 * np.log10(np.maximum(np.abs(h) / peak, 1e-6))
    m = data["summary"]

    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(ABNT_WIDTH_IN, 5.1), sharex=True,
        gridspec_kw={"height_ratios": [1.1, 1.1], "hspace": 0.16}
    )
    fig.subplots_adjust(left=0.11, right=0.97, top=0.87, bottom=0.145)

    act_idx = np.array([i for i in n if i in active], dtype=int)
    zero_idx = np.array([i for i in n if i not in active], dtype=int)

    if len(zero_idx) > 0:
        ax1.scatter(zero_idx, np.zeros_like(zero_idx, dtype=float), s=(10 if len(h) > 80 else 24), color="#A8A8A8",
                    marker="x", zorder=3, label=f"Taps podados nulos ({len(zero_idx)})")
    markerline, stemlines, _ = ax1.stem(act_idx, h[act_idx], linefmt=OI["blue"], markerfmt="o", basefmt=" ")
    plt.setp(stemlines, linewidth=1.35)
    plt.setp(markerline, markersize=(2.5 if len(h) > 80 else 4.5), color=OI["blue"], label=f"Taps ativos Q1.17 ({len(act_idx)})")
    ax1.axhline(0.0, color="#666666", lw=0.7)
    ax1.set_ylabel("Amplitude h[n]")
    ax1.yaxis.set_major_formatter(FuncFormatter(lambda y, _: fmt_pt(y, 2)))
    style_axes(ax1)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92, edgecolor="#CCCCCC")

    ax2.plot(n, h_db, color=OI["sky"], lw=1.2, marker=".", markersize=4, label="20 log10(|h[n]| / máx|h|)")
    ax2.plot(n, etc_db, color=OI["vermillion"], lw=1.6, label="ETC analítica (envelope de Hilbert)")
    ax2.set_ylim(-95.0, 5.0)
    ax2.set_ylabel("Nível relativo (dB)")
    ax2.set_xlabel("Índice da amostra n")
    ax2.yaxis.set_major_formatter(FuncFormatter(lambda y, _: fmt_pt(y, 0)))
    style_axes(ax2)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92, edgecolor="#CCCCCC")

    title = (
        f"Figura 3 — Resposta ao impulso esparsa (linear e logarítmica/ETC) — "
        f"redução de {fmt_pt(m['mac_reduction_pct'], 1)}% em MAC/s"
    )
    source = (
        f"Fonte: Elaborado pelo autor via PhaseCraft "
        f"(K = {m['n_active']} ativos de N_nom = {m['n_nominal']}; {fmt_pt(m['mmacs_per_sec'], 3)} MMAC/s @ 48 kHz)."
    )
    add_abnt_header_footer(fig, title, source)
    return save_all(fig, out_dir, f"{prefix}_fig3_impulse_etc_abnt")


def plot_fig4_step_response(data, out_dir, prefix):
    h = np.array(data["taps_q17"])
    fs = float(data["fs_hz"])
    s = np.cumsum(h)
    n = np.arange(len(s))
    s_final = float(s[-1])
    s_peak = float(np.max(s))
    s_min = float(np.min(s))
    overshoot_pct = 100.0 * (s_peak - s_final) / max(abs(s_final), 1e-12)

    fig, ax = plt.subplots(figsize=(ABNT_WIDTH_IN, 4.0))
    fig.subplots_adjust(left=0.11, right=0.97, top=0.77, bottom=0.175)

    ax.step(n, s, where="post", color=OI["blue"], lw=1.75, label="Resposta ao degrau s[n] = Σ h[k]")
    if len(n) <= 80:
        ax.scatter(n, s, s=18, color=OI["blue"], zorder=4)
    ax.axhline(s_final, color=OI["green"], lw=1.2, ls="--",
               label=f"Regime permanente s∞ = {fmt_pt(s_final, 4)}")
    band = 0.02 * abs(s_final)
    ax.axhspan(s_final - band, s_final + band, color=OI["green"], alpha=0.12, label="Faixa de acomodação ±2%")

    peak_idx = int(np.argmax(s))
    ax.scatter([peak_idx], [s_peak], color=OI["vermillion"], s=44, zorder=5,
               label=f"Pico máximo: {fmt_pt(s_peak, 4)} (overshoot {fmt_pt(overshoot_pct, 1)}%)")

    ax.set_ylim(min(0.07, s_min - 0.02), s_peak + 0.04)
    ax.set_xlabel("Índice da amostra n")
    ax.set_ylabel("Amplitude s[n]")
    ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: fmt_pt(y, 2)))
    style_axes(ax)
    ax.legend(loc="upper right", frameon=True, framealpha=0.93, edgecolor="#CCCCCC")

    ax_top = ax.twiny()
    xmin, xmax = ax.get_xlim()
    ax_top.set_xlim(xmin / fs * 1000.0, xmax / fs * 1000.0)
    ax_top.set_xlabel("Tempo (ms)", fontsize=8.3, color="#444444", labelpad=5)
    ax_top.spines["right"].set_visible(False)
    ax_top.tick_params(labelsize=8.0, colors="#444444")
    ax_top.xaxis.set_major_formatter(FuncFormatter(lambda x, _: fmt_pt(x, 2)))

    m = data["summary"]
    title = f"Figura 4 — Resposta ao degrau unitário do filtro FIR esparso (N = {m['n_eff']}, fs = 48 kHz)"
    source = (
        f"Fonte: Elaborado pelo autor via PhaseCraft "
        f"(s∞ = {fmt_pt(s_final, 4)}; pico = {fmt_pt(s_peak, 4)}; mín = {fmt_pt(s_min, 4)})."
    )
    add_abnt_header_footer(fig, title, source)
    return save_all(fig, out_dir, f"{prefix}_fig4_step_response_abnt")


def plot_fig5_pole_zero(data, out_dir, prefix):
    zr = np.array(data["zeros_real"])
    zi = np.array(data["zeros_imag"])
    n_poles = int(data["n_poles_origin"])
    n_zeros = len(zr)
    radii = np.hypot(zr, zi) if n_zeros > 0 else np.array([])
    inside = radii < (1.0 - 1e-6)
    outside = ~inside
    m = data["summary"]

    fig, ax = plt.subplots(figsize=(ABNT_WIDTH_IN, 4.4))
    fig.subplots_adjust(left=0.09, right=0.63, top=0.85, bottom=0.16)

    th = np.linspace(0.0, 2.0 * np.pi, 400)
    ax.plot(np.cos(th), np.sin(th), color="#555555", lw=1.1, ls="--", label="Círculo unitário |z| = 1")
    ax.axhline(0.0, color="#CCCCCC", lw=0.75)
    ax.axvline(0.0, color="#CCCCCC", lw=0.75)

    if np.any(inside):
        ax.scatter(zr[inside], zi[inside], facecolors="none", edgecolors=OI["blue"],
                   s=(16 if n_zeros > 80 else 52), linewidths=(0.9 if n_zeros > 80 else 1.5), zorder=4,
                   label=f"Zeros internos |z| < 1 ({int(np.sum(inside))})")
    if np.any(outside):
        ax.scatter(zr[outside], zi[outside], facecolors="none", edgecolors=OI["vermillion"],
                   s=(18 if n_zeros > 80 else 56), linewidths=(1.0 if n_zeros > 80 else 1.6), zorder=5,
                   label=f"Zeros externos |z| ≥ 1 ({int(np.sum(outside))})")

    ax.scatter([0.0], [0.0], marker="x", s=95, linewidths=2.0, color=OI["orange"], zorder=6,
               label=f"Polos em z = 0 (mult. {n_poles})")
    ax.annotate(
        f"×{n_poles}",
        xy=(0.0, 0.0), xytext=(0.08, 0.08),
        fontsize=8.5, fontweight="bold", color=OI["vermillion"],
    )

    lim = max(1.18, float(np.max(radii)) * 1.12 if n_zeros > 0 else 1.18)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("Parte Real Re(z)")
    ax.set_ylabel("Parte Imaginária Im(z)")
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: fmt_pt(x, 1)))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: fmt_pt(y, 1)))
    style_axes(ax)
    ax.legend(bbox_to_anchor=(1.03, 1.0), loc="upper left", frameon=True, framealpha=0.94, edgecolor="#CCCCCC")

    title = (
        f"Figura 5 — Diagrama de polos e zeros no plano z "
        f"({n_zeros} zeros finitos e {n_poles} polos na origem)"
    )
    source = (
        f"Fonte: Elaborado pelo autor via PhaseCraft "
        f"(máx |z| = {fmt_pt(m['max_zero_radius'], 4)}; Schur-Cohn 256-bit: {m['schur_status']})."
    )
    add_abnt_header_footer(fig, title, source)
    return save_all(fig, out_dir, f"{prefix}_fig5_pole_zero_abnt")


def plot_fig6_pareto_fpga(data, out_dir, prefix):
    all_F = np.array(data["all_F"])
    pareto_F = np.array(data["pareto_F"])
    win_F = np.array(data["winner_F"])
    m = data["summary"]

    fig, ax = plt.subplots(figsize=(ABNT_WIDTH_IN, 4.35))
    fig.subplots_adjust(left=0.11, right=0.86, top=0.84, bottom=0.185)

    ax.scatter(all_F[:, 0], all_F[:, 1], s=20, color="#BDBDBD", alpha=0.55,
               edgecolors="none", label="População avaliada (dominados)", zorder=2)

    sc = ax.scatter(
        pareto_F[:, 0], pareto_F[:, 1],
        c=pareto_F[:, 2], cmap="viridis",
        s=32 + 1.8 * pareto_F[:, 3],
        edgecolors="#222222", linewidths=0.6, alpha=0.95, zorder=4,
        label="Fronteira de Pareto (tamanho ∝ N_eff)"
    )
    cbar = fig.colorbar(sc, ax=ax, pad=0.02, aspect=22)
    cbar.set_label("Utilização FPGA (MMAC/s @ 48 kHz)", fontsize=8.3)
    cbar.ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: fmt_pt(y, 2)))

    ax.scatter([win_F[0]], [win_F[1]], marker="*", s=220, color=OI["vermillion"],
               edgecolors="#111111", linewidths=0.8, zorder=6,
               label=f"Vencedor MCDM ({fmt_pt(win_F[2], 3)} MMAC/s, N = {int(win_F[3])})")

    ax.annotate(
        "Sentido ótimo\n(↓ erro, ↓ atraso)",
        xy=(0.24, 0.16), xycoords="axes fraction",
        xytext=(0.48, 0.28), textcoords="axes fraction",
        arrowprops=dict(arrowstyle="->", color=OI["black"], lw=1.1),
        fontsize=7.9, color=OI["black"],
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CCCCCC", alpha=0.88),
    )

    ax.set_xlabel("Erro Perceptual ERB RMS (dB)  [↓]")
    ax.set_ylabel("Atraso de Grupo Máximo (ms)  [↓]")
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: fmt_pt(x, 2)))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: fmt_pt(y, 2)))
    style_axes(ax)
    ax.legend(loc="upper right", frameon=True, framealpha=0.93, edgecolor="#CCCCCC")

    title = "Figura 6 — Fronteira de Pareto multiobjetivo: erro perceptual × atraso de grupo × MAC/s FPGA"
    source = (
        f"Fonte: Elaborado pelo autor via PhaseCraft (Sobol QMC determinístico + busca por coordenadas; "
        f"HV = {fmt_pt(m['hypervolume'], 2)}; consenso MCDM: Knee/TOPSIS/VIKOR/ASF)."
    )
    add_abnt_header_footer(fig, title, source)
    return save_all(fig, out_dir, f"{prefix}_fig6_pareto_fpga_abnt")


def main():
    if len(sys.argv) < 4:
        print("Usage: render_abnt_sparse_fpga_plots.py <payload.json> <out_dir> <prefix>", file=sys.stderr)
        sys.exit(1)
    payload_path, out_dir, prefix = sys.argv[1], sys.argv[2], sys.argv[3]
    os.makedirs(out_dir, exist_ok=True)
    with open(payload_path, "r", encoding="utf-8") as f:
        data = json.load(f)

    setup_rc()
    out = {
        "fig1_mag_phase": plot_fig1_mag_phase(data, out_dir, prefix),
        "fig2_group_delay": plot_fig2_group_delay(data, out_dir, prefix),
        "fig3_impulse_etc": plot_fig3_impulse_etc(data, out_dir, prefix),
        "fig4_step_response": plot_fig4_step_response(data, out_dir, prefix),
        "fig5_pole_zero": plot_fig5_pole_zero(data, out_dir, prefix),
        "fig6_pareto_fpga": plot_fig6_pareto_fpga(data, out_dir, prefix),
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
