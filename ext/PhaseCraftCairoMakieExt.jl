# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Draws the ABNT NBR 14724:2024 figures of `PhaseCraft.PlotsABNT` with CairoMakie. One unit = 1 pt, so the text sizes
# below are the printed ones when the 160 mm wide figure is placed at 100 %.
module PhaseCraftCairoMakieExt

using CairoMakie
using PhaseCraft.MetrologyExport: fmt_ptbr
import PhaseCraft.PlotsABNT: render_abnt_figures, render_abnt_sheet

const MM = 72 / 25.4
const WIDTH = 160MM
# Okabe & Ito (2008), always paired with a line style or marker so the figures survive grayscale printing
const BLUE, ORANGE, GREEN, VERMILION, PURPLE, SKY = "#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9"
const GRAY = "#7F7F7F"
const WAY_STYLES = ((ORANGE, :dash), (GREEN, :dashdot), (PURPLE, :dot), (SKY, :dashdotdot))

pt(x, digits) = isfinite(x) ? fmt_ptbr(x, digits; unicode_minus=true) : "—"

"""Tick labels in pt-BR with the fewest decimals that keep every tick exact."""
function pt_ticks(values)
    span = maximum(values) - minimum(values)
    digits = something(findfirst(d -> all(v -> abs(v - round(v; digits=d)) <= 1e-4 * span, values), 0:8), 9) - 1
    return [pt(v, digits) for v in values]
end

function frequency_label(f)
    scale, unit = f >= 1e6 ? (1e6, " M") : f >= 1e3 ? (1e3, " k") : (1.0, "")
    v = f / scale
    return pt(v, isinteger(v) ? 0 : 1) * unit
end

"""1-2-5 ticks on a logarithmic frequency axis; decades only when the axis spans more than four of them."""
function frequency_ticks(lo, hi)
    steps = log10(hi / lo) > 4 ? (1.0,) : (1.0, 2.0, 5.0)
    ticks = [s * 10.0^e for e in floor(Int, log10(lo)):ceil(Int, log10(hi)) for s in steps]
    filter!(t -> lo * (1 - 1e-9) <= t <= hi * (1 + 1e-9), ticks)
    return ticks
end

theme() = Theme(
    fontsize=9, figure_padding=(4, 10, 4, 4), rowgap=6, colgap=10,
    Axis=(
        topspinevisible=false, rightspinevisible=false, spinewidth=0.7, xtickwidth=0.7, ytickwidth=0.7, xticksize=3, yticksize=3,
        xgridcolor=(:black, 0.13), ygridcolor=(:black, 0.13), xgridwidth=0.5, ygridwidth=0.5,
        xlabelsize=9, ylabelsize=9, xticklabelsize=8, yticklabelsize=8, xlabelpadding=2, ylabelpadding=3,
        xtickformat=pt_ticks, ytickformat=pt_ticks,
    ),
    Lines=(linewidth=1.3,), HLines=(linewidth=0.9,), VLines=(linewidth=0.9,),
    Legend=(framevisible=false, labelsize=8, patchsize=(20, 8), rowgap=1, colgap=12, padding=(0, 0, 0, 0), orientation=:horizontal),
)

"""Second axis over `parent` that only shows the same range in another unit (`value * factor`)."""
function twin_axis(slot, parent, limits, factor, label; side::Symbol)
    lims = limits .* factor
    ax = side === :right ? Axis(slot; yaxisposition=:right, ylabel=label, rightspinevisible=true, leftspinevisible=false) :
        Axis(slot; xaxisposition=:top, xlabel=label, topspinevisible=true, bottomspinevisible=false)
    hidespines!(ax, side === :right ? :b : :l)
    if side === :right
        hidexdecorations!(ax); hideydecorations!(ax; label=false, ticks=false, ticklabels=false)
        ylims!(ax, lims...); ylims!(parent, limits...)
    else
        hideydecorations!(ax); hidexdecorations!(ax; label=false, ticks=false, ticklabels=false)
        xlims!(ax, lims...); xlims!(parent, limits...)
    end
    return ax
end

"""Legend above the axis, outside the data area, so it can never cover a curve."""
legend_row!(slot, ax; nbanks=1) = Legend(slot, ax; nbanks=nbanks, tellwidth=false, tellheight=true)

"""Collapse the legend row of a layout whose axis has nothing to tell apart."""
rowgap_free!(g) = (rowsize!(g, 1, Fixed(0)); rowgap!(g, 1, 0))

function padded(lo, hi; pad=0.06, min_span=1e-9)
    span = max(hi - lo, min_span)
    mid = (lo + hi) / 2
    return (mid - span * (0.5 + pad), mid + span * (0.5 + pad))
end

"""Magnitude limits: nulls deeper than 140 dB below the peak are cut instead of flattening the whole curve."""
function magnitude_limits(curves...)
    hi = maximum(c -> maximum(filter(isfinite, c)), curves)
    lo = minimum(c -> minimum(filter(isfinite, c)), curves)
    return padded(max(lo, hi - 140.0), hi; min_span=6.0)
end

function align_ylabels!(axes...)
    foreach(reset_limits!, axes)
    space = maximum(tight_yticklabel_spacing!, axes)
    foreach(ax -> (ax.yticklabelspace = space), axes)
    return nothing
end

curve(freq, name) = (i = findfirst(c -> c["label"] == name, freq["curves"]); i === nothing ? nothing : freq["curves"][i]["mag_db"])

function draw_bode!(g, b)
    freq, fs = b["freq"], b["fs_hz"]
    keep = freq["freqs_hz"] .>= max(20.0, freq["freqs_hz"][2])
    count(keep) < 2 && (keep = freq["freqs_hz"] .> 0.0)
    f = freq["freqs_hz"][keep]
    mag, phase, delay = freq["mag_db"][keep], freq["phase_rad"][keep], freq["group_delay_ms"][keep]
    x = (xscale=log10, xticks=frequency_ticks(f[1], f[end]), xtickformat=v -> frequency_label.(v), limits=((f[1], f[end]), nothing))
    hidden = (; x..., xticklabelsvisible=false)

    ax1 = Axis(g[2, 1]; ylabel="Magnitude (dB)", hidden...)
    main_label, others = isempty(freq["curves"]) ? "|H(f)|" : "Filtro realizado", Vector{Float64}[]
    ways = 0
    for c in freq["curves"]
        v = c["mag_db"][keep]
        push!(others, v)
        label, color, style = c["label"] == "measured" ? ("Resposta medida", GRAY, :dash) :
            c["label"] == "target" ? ("Curva alvo", :black, :dot) :
            c["label"] == "corrected" ? ("Resposta corrigida", ORANGE, :dashdot) :
            c["label"] == "acoustic_sum" ? ("Soma acústica (com atrasos)", :black, :solid) :
            (ways += 1; ("Via: " * c["label"], WAY_STYLES[mod1(ways, length(WAY_STYLES))]...))
        lines!(ax1, f, v; label, color, linestyle=style)
    end
    lines!(ax1, f, mag; color=BLUE, label=ways > 0 ? "Soma elétrica" : main_label, linewidth=1.5)
    ylims!(ax1, magnitude_limits(mag, others...)...)
    isempty(others) ? rowgap_free!(g) : legend_row!(g[1, 1], ax1; nbanks=length(others) > 3 ? 2 : 1)

    ax2 = Axis(g[3, 1]; ylabel="Fase (rad)", hidden...)
    lines!(ax2, f, phase; color=GREEN)

    # Group delay has no meaning at spectral nulls: it is drawn down to -60 dB and scaled by the part above -40 dB
    ax3 = Axis(g[4, 1]; ylabel="Atraso de grupo (ms)", xlabel="Frequência (Hz)", x...)
    peak = maximum(mag)
    lines!(ax3, f, [m >= peak - 60.0 ? d : NaN for (m, d) in zip(mag, delay)]; color=VERMILION)
    lo, hi = extrema(delay[mag .>= peak - 40.0])
    limits = padded(lo, hi; pad=0.12, min_span=max(0.2 * max(abs(lo), abs(hi)), 2000.0 / fs))
    right = twin_axis(g[4, 1], ax3, limits, fs / 1000.0, "(amostras)"; side=:right)
    linkxaxes!(ax1, ax2, ax3)
    right.xscale = identity
    align_ylabels!(ax1, ax2, ax3)
    rowsize!(g, 2, Auto(1.5))
    return "atraso de grupo omitido onde |H| < −60 dB do pico"
end

function draw_frequency_response!(g, b)
    freq, fs = b["freq"], b["fs_hz"]
    f, mag, target = freq["freqs_hz"] ./ 1000.0, freq["mag_db"], curve(freq, "target")
    limits, peak = (0.0, fs / 2000.0), maximum(mag)
    ax = Axis(g[2, 1]; ylabel="Magnitude (dB)")
    lines!(ax, f, mag; color=BLUE, label="|H(f)|")
    ylims!(ax, magnitude_limits(mag)...)
    note, bottom = "", ax
    if target !== nothing
        result = something(curve(freq, "corrected"), mag)
        band = freq["band_hz"][1] .<= freq["freqs_hz"] .<= freq["band_hz"][2]
        err = result[band] .- target[band]
        bottom = Axis(g[3, 1]; ylabel="Erro ao alvo (dB)")
        hlines!(bottom, [0.0]; color=GRAY, linestyle=:dash)
        lines!(bottom, f[band], err; color=VERMILION)
        note = "erro máximo em banda = $(pt(maximum(abs, err), 2)) dB"
    elseif minimum(mag) < peak - 20.0
        # Passband detail: scaled by the central 90 % of the points above -3 dB, so the transition does not hide the ripple
        hlines!(ax, [peak - 3.0]; color=GRAY, linestyle=:dash, label="−3 dB do pico")
        legend_row!(g[1, 1], ax)
        pass = sort(mag[mag .>= peak - 3.0])
        lo, hi = pass[max(1, ceil(Int, 0.05 * length(pass)))], pass[max(1, ceil(Int, 0.95 * length(pass)))]
        bottom = Axis(g[3, 1]; ylabel="Banda passante (dB)")
        lines!(bottom, f, [m >= peak - 6.0 ? m : NaN for m in mag]; color=BLUE)
        ylims!(bottom, padded(lo, max(hi, peak); pad=0.25, min_span=1e-3)...)
    end
    target === nothing && bottom !== ax || rowgap_free!(g)
    bottom.xlabel = "Frequência (kHz)"
    bottom === ax || (ax.xticklabelsvisible = false; linkxaxes!(ax, bottom); align_ylabels!(ax, bottom); rowsize!(g, 2, Auto(1.5)); xlims!(bottom, limits...))
    top = twin_axis(g[2, 1], ax, limits, 2000.0 / fs, "Frequência normalizada ω/π"; side=:top)
    top.xticks = 0:0.1:1
    return note
end

"""Samples up to the last one within 120 dB of the peak: sampled recursive tails are cut, FIR are shown whole."""
function visible_window(b)
    etc = b["time"]["etc_db"]
    b["sparsity"] !== nothing && length(b["sparsity"]["coeffs"]) == length(etc) && return 1:length(etc)
    h = abs.(b["time"]["impulse"])
    last_visible = something(findlast(>=(1e-6 * maximum(h)), h), length(h))
    return 1:min(length(etc), max(last_visible, 8))
end

function draw_impulse!(g, b)
    t = b["time"]
    w = visible_window(b)
    ms, h, peak = t["time_ms"][w], t["impulse"][w], t["peak_index"]
    level = [20.0 * log10(max(abs(v) / abs(t["impulse"][peak]), 1e-9)) for v in h]
    ax1 = Axis(g[2, 1]; ylabel="Amplitude h[n]", xticklabelsvisible=false)
    hlines!(ax1, [0.0]; color=GRAY, linewidth=0.6)
    if length(h) <= 64
        linesegments!(ax1, repeat(ms; inner=2), vec(permutedims([zeros(length(h)) h])); color=BLUE, linewidth=1.1)
        scatter!(ax1, ms, h; color=BLUE, markersize=5, label="h[n]")
    else
        lines!(ax1, ms, h; color=BLUE, label="h[n]", linewidth=1.0)
    end
    vlines!(ax1, [t["time_ms"][peak]]; color=VERMILION, linestyle=:dash, label="Pico: n₀ = $(peak - 1) ($(pt(t["time_ms"][peak], 3)) ms)")
    legend_row!(g[1, 1], ax1)
    ax2 = Axis(g[4, 1]; ylabel="Nível (dB re pico)", xlabel="Tempo (ms)")
    level_label = rich("20 log", subscript("10"), "(|h[n]|/máx|h|)")
    length(h) <= 64 ? scatter!(ax2, ms, level; color=SKY, markersize=5, label=level_label) : lines!(ax2, ms, level; color=SKY, linewidth=0.8, label=level_label)
    lines!(ax2, ms, t["etc_db"][w]; color=BLUE, linewidth=1.3, linestyle=length(h) <= 64 ? :dash : :solid, label="ETC (envoltória de Hilbert)")
    limit = t["preringing_limit_db"]
    limit === nothing || hlines!(ax2, [limit]; color=VERMILION, linestyle=:dot, label="Limite de pré-ringing ($(pt(limit, 1)) dB)")
    ylims!(ax2, -125.0, 5.0)
    legend_row!(g[3, 1], ax2)
    linkxaxes!(ax1, ax2)
    align_ylabels!(ax1, ax2)
    return t["preringing_db"] > -120.0 ? "pré-ringing medido = $(pt(t["preringing_db"], 1)) dB" : "sem pré-ringing mensurável"
end

function draw_step!(g, b)
    s, fs = b["time"]["step"][visible_window(b)], b["fs_hz"]
    n, final = 0:(length(s) - 1), b["time"]["step"][end]
    lo, hi = extrema(s)
    ax = Axis(g[2, 1]; xlabel="Índice da amostra n", ylabel="Amplitude s[n]")
    if abs(final) > 1e-6
        hspan!(ax, sort([0.98final, 1.02final])...; color=(GREEN, 0.15), label="Faixa de ±2 %")
        settled = something(findlast(v -> abs(v - final) > 0.02 * abs(final), s), 0)
        note = "acomodação a ±2 % em n = $(settled) ($(pt(1000.0 * settled / fs, 3)) ms); sobressinal = $(pt(100.0 * max((final > 0 ? hi : -lo) / abs(final) - 1.0, 0.0), 1)) %"
    else
        note = "ganho em corrente contínua nulo"
    end
    hlines!(ax, [final]; color=GREEN, linestyle=:dash, label="Regime permanente = $(pt(final, 4))")
    length(s) <= 128 ? stairs!(ax, n, s; step=:post, color=BLUE, linewidth=1.3, label="s[n]") : lines!(ax, n, s; color=BLUE, label="s[n]")
    top_index = argmax(abs.(s))
    scatter!(ax, [top_index - 1], [s[top_index]]; color=VERMILION, marker=:diamond, markersize=8, label="Pico = $(pt(s[top_index], 4))")
    ylims!(ax, padded(min(lo, 0.0), max(hi, 0.0); pad=0.08)...)
    legend_row!(g[1, 1], ax)
    twin_axis(g[2, 1], ax, (-0.02 * length(s), 1.02 * length(s)), 1000.0 / fs, "Tempo (ms)"; side=:top)
    return note
end

function draw_pole_zero!(g, b)
    pz = b["pole_zero"]
    zr, zi = pz["zeros"]["re"], pz["zeros"]["im"]
    pr, pi_, pm = pz["poles"]["re"], pz["poles"]["im"], pz["poles"]["multiplicity"]
    radius = hypot.(zr, zi)
    lim = clamp(1.1 * maximum(vcat(radius, hypot.(pr, pi_)); init=1.0), 1.2, 2.0)
    small = length(zr) > 80
    axis = (xlabel="Re(z)", ylabel="Im(z)", aspect=DataAspect())
    function plane!(ax)
        lines!(ax, [Point2f(cos(a), sin(a)) for a in range(0, 2π; length=721)]; color=GRAY, linestyle=:dash, linewidth=0.9, label="|z| = 1")
        for (sel, color, marker, name) in ((radius .< 1 - 1e-6, BLUE, :circle, "|z| < 1"), (abs.(radius .- 1) .<= 1e-6, GREEN, :utriangle, "|z| = 1"),
                (radius .> 1 + 1e-6, PURPLE, :rect, "|z| > 1"))
            any(sel) && scatter!(ax, zr[sel], zi[sel]; marker, color=:transparent, strokecolor=color, strokewidth=small ? 0.7 : 1.2,
                markersize=small ? 4 : 7, label="Zeros $(name): $(sum(pz["zeros"]["multiplicity"][sel]))")
        end
        isempty(pr) || scatter!(ax, pr, pi_; marker=:xcross, color=VERMILION, markersize=7, label="Polos: $(sum(pm))")
        for k in findall(>(1), pm)
            text!(ax, pr[k], pi_[k]; text="×$(pm[k])", offset=(4, 3), fontsize=8, color=VERMILION)
        end
        return ax
    end
    ax = plane!(Axis(g[1, 1]; axis..., limits=(-lim, lim, -lim, lim)))
    side = g[1, 2] = GridLayout()
    Legend(side[1, 1], ax; orientation=:vertical, tellheight=true, halign=:left)
    rowsize!(g, 1, Relative(1)) # the plane takes the free height instead of the height of the legend
    colsize!(g, 1, Aspect(1, 1.0))

    # Audio-band IIR poles crowd around z = 1, where the full plane cannot separate them
    near = [(x, y) for (x, y) in Iterators.flatten((zip(pr, pi_), zip(zr, zi))) if y >= 0.0 && hypot(x - 1.0, y) <= 0.15]
    if maximum(hypot.(pr, pi_); init=0.0) > 0.0 && length(near) > 2
        (x0, x1), (y0, y1) = extrema(first, near), extrema(last, near)
        cx, cy, half = (x0 + x1) / 2, (y0 + y1) / 2, 0.6 * max(x1 - x0, y1 - y0, 1e-6)
        plane!(Axis(side[2, 1]; axis..., title="Detalhe perto de z = 1 (Im ≥ 0)", titlesize=8, titlefont=:regular,
            xticks=WilkinsonTicks(3), limits=(cx - half, cx + half, cy - half, cy + half)))
    end
    outside = sum(pz["zeros"]["multiplicity"][radius .> lim])
    status = get(Dict("strictly_minimum_phase" => "fase mínima", "minimum" => "fase mínima",
        "non_minimum_phase" => "fase não mínima", "argument_principle_minphase" => "fase mínima", "leading_zero" => "fase não mínima (h[0] = 0)", "unstable" => "instável"), pz["minphase_status"], replace(pz["minphase_status"], '_' => ' '))
    return "máx |z| dos zeros = $(isempty(radius) ? "—" : pt(maximum(radius), 4)); $(status)" *
        (outside > 0 ? "; $(outside) zeros fora da janela" : "")
end

function draw_sparsity!(g, b)
    sp = b["sparsity"]
    h, active = sp["coeffs"], sp["active_indices"]
    N, K = length(h), length(active)
    null = setdiff(0:(N - 1), active)
    ms = clamp(360 / N, 1.8, 5.5)
    ax1 = Axis(g[2, 1]; xlabel="Índice do coeficiente n", ylabel="Coeficiente h[n]")
    linesegments!(ax1, repeat(Float64.(active); inner=2), vec(permutedims([zeros(K) h[active .+ 1]])); color=BLUE, linewidth=clamp(250 / N, 0.4, 1.2))
    scatter!(ax1, active, h[active .+ 1]; color=BLUE, markersize=ms, label="Ativos: K = $(K)" => (; markersize=5))
    isempty(null) || scatter!(ax1, null, zeros(length(null)); color=VERMILION, marker=:xcross, markersize=ms + 0.8, label="Nulos: N − K = $(N - K)" => (; markersize=6))
    xlims!(ax1, -0.02N - 0.5, 1.02N - 0.5)
    legend_row!(g[1, 1], ax1)

    # Compressibility: what the design would lose if only its k largest coefficients were kept
    mags = sort(abs.(h[active .+ 1]); rev=true)
    energy = reverse(cumsum(reverse(mags .^ 2)))
    ax2 = Axis(g[4, 1]; xlabel="Coeficientes mantidos k (maiores primeiro)", ylabel="Nível (dB)")
    lines!(ax2, 1:K, 20.0 .* log10.(mags ./ mags[1]); color=BLUE, label=rich("|h|", subscript("(k)"), " / máx|h|"))
    K > 1 && lines!(ax2, 1:(K - 1), 10.0 .* log10.(energy[2:end] ./ energy[1]); color=ORANGE, linestyle=:dash, label="Energia descartada ao manter k")
    K < N && vspan!(ax2, K, N; color=(VERMILION, 0.10), label="Coeficientes nulos")
    xlims!(ax2, 0, N + 0.5)
    legend_row!(g[3, 1], ax2)
    align_ylabels!(ax1, ax2)
    folded = sp["symmetry"] == "none" ? "" : " com dobra simétrica"
    return "$(sp["multiplies_per_sample"]) multiplicações por amostra$(folded); maior sequência de nulos = $(sp["longest_zero_run"])"
end

function draw_pareto!(g, b)
    p = b["pareto"]
    ax = Axis(g[2, 1]; xlabel="Erro perceptual em grade ERB (dB), menor é melhor (←)", ylabel="Atraso de grupo máximo (ms), menor é melhor (↓)")
    isempty(p["dominated_f1"]) || scatter!(ax, p["dominated_f1"], p["dominated_f2"]; color=("#8C8C8C", 0.45), markersize=5, label="Dominados viáveis")
    lo, hi = extrema(p["pareto_size"])
    sc = scatter!(ax, p["pareto_f1"], p["pareto_f2"]; color=p["pareto_size"], colormap=:viridis, colorrange=(lo, max(hi, lo + 1)),
        markersize=8, strokewidth=0.5, label="Frente de Pareto")
    scatter!(ax, [p["winner_f1"]], [p["winner_f2"]]; marker=:star5, color=VERMILION, markersize=15, strokewidth=0.6, label="Escolhido por MCDM ($(last(split(p["size_label"]))) = $(p["winner_size"]))")
    legend_row!(g[1, 1], ax)
    Colorbar(g[2, 2], sc; label=p["size_label"], tickformat=pt_ticks, ticklabelsize=8, labelsize=9, width=8)
    return "hipervolume = $(pt(p["hypervolume"], 2))"
end

"""Height (mm), file stem, caption and drawing function of each figure, in the order they are numbered."""
function figure_plan(b)
    who = "$(b["label"]), $(b["size"]) $(b["size_unit"])"
    plan = Any[
        (:bode, 165, "bode", "Diagrama de Bode: $who", draw_bode!),
        (:freq, 110, "frequency_response", "Resposta em frequência: $who", draw_frequency_response!),
        (:impulse, 118, "impulse_etc", "Resposta ao impulso e ETC: $who", draw_impulse!),
        (:step, 88, "step_response", "Resposta ao degrau unitário: $who", draw_step!),
    ]
    b["pole_zero"] === nothing || push!(plan, (:pz, 102, "pole_zero", "Polos e zeros no plano z: $who", draw_pole_zero!))
    sp = b["sparsity"]
    if sp !== nothing && !isempty(sp["active_indices"])
        K, N = length(sp["active_indices"]), length(sp["coeffs"])
        push!(plan, (:sparsity, 122, "sparsity",
            "Esparsidade dos coeficientes: $(b["label"]), K = $K ativos de N = $N ($(pt(100.0 * sp["zero_ratio"], 1)) % nulos)", draw_sparsity!))
    end
    b["pareto"] === nothing || push!(plan, (:pareto, 100, "pareto", "Frente de Pareto e escolha multicritério (MCDM)", draw_pareto!))
    return plan
end

"""Join each value to its unit and to its symbol with no-break spaces, so a line never ends between them."""
no_break(s) = replace(s, r"(\d) (?=dB|ms|kHz|%)" => SubstitutionString("\\1\u00a0"), " = " => "\u00a0=\u00a0")

origin_text(b) = join(filter(!isempty, ["PhaseCraft.jl", b["algorithm"], "fs = $(pt(b["fs_hz"] / 1000.0, 1)) kHz"]), ", ")

function render_abnt_sheet(b::Dict{String, Any}, path::String, title::String)
    plan = figure_plan(b)
    columns = ([], []) # each panel goes to the shorter column, in the order the figures are numbered
    filled(c) = sum(p -> p[2], c; init=0)
    foreach(p -> push!(argmin(filled, columns), p), plan)
    with_theme(theme()) do
        fig = Figure()
        Label(fig[1, 1:2], no_break(title); font=:bold, fontsize=11, tellwidth=false)
        for (j, column) in enumerate(columns)
            side = fig[2, j] = GridLayout(; valign=:top, width=WIDTH)
            for (i, (_, height, _, caption, draw!)) in enumerate(column)
                letter = 'a' + findfirst(p -> p[4] == caption, plan) - 1
                body = side[2i, 1] = GridLayout(; height=height * MM)
                note = draw!(body, b)
                Label(side[2i - 1, 1], no_break("$letter) $(first(split(caption, ":")))" * (isempty(note) ? "" : " ($note)"));
                    font=:bold, fontsize=9, word_wrap=true, tellwidth=false)
            end
        end
        Label(fig[3, 1:2], no_break("Fonte: Elaborado pelo autor ($(origin_text(b)))."); fontsize=8, tellwidth=false)
        resize_to_layout!(fig)
        save(path, fig; px_per_unit=1.5)
    end
    return path
end

function render_abnt_figures(b::Dict{String, Any}, out_dir::String, prefix::String)
    files = Dict{Symbol, NamedTuple{(:pdf, :svg, :png), NTuple{3, String}}}()
    origin = origin_text(b)
    with_theme(theme()) do
        for (i, (key, height, stem, title, draw!)) in enumerate(figure_plan(b))
            fig = Figure(; size=(WIDTH, height * MM))
            body = fig[2, 1] = GridLayout()
            note = draw!(body, b)
            # ABNT NBR 14724:2024: identification above the illustration, source below it
            Label(fig[1, 1], no_break("Figura $i – $title"); font=:bold, fontsize=9.5, word_wrap=true, tellwidth=false)
            Label(fig[3, 1], no_break("Fonte: Elaborado pelo autor ($origin$(isempty(note) ? "" : "; " * note)).");
                fontsize=8, word_wrap=true, tellwidth=false)
            base = joinpath(out_dir, "$(prefix)_fig$(i)_$(stem)_abnt")
            paths = (pdf=base * ".pdf", svg=base * ".svg", png=base * ".png")
            save(paths.pdf, fig; pt_per_unit=1)
            save(paths.svg, fig; pt_per_unit=1)
            save(paths.png, fig; px_per_unit=300 / 72)
            files[key] = paths
        end
    end
    return files
end

end # module PhaseCraftCairoMakieExt
