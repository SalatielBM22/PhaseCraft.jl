# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# PGFPlots data-table generation (.dat) and publication-ready LaTeX figure fragments (included by LatexExport).

function _sanitize_dat(v::Float64, fallback::Float64=0.0)::Float64
    return isfinite(v) ? v : fallback
end

function _inband_gd_limits(ds::RealizationDataset)::Tuple{Float64, Float64}
    f, m, gd = ds.freq.freqs_hz, ds.freq.mag_db, ds.freq.group_delay_ms
    m_peak = maximum((v for v in m if isfinite(v)); init=0.0)
    m_thresh = m_peak - 40.0
    vals = Float64[
        gd[k] for k in eachindex(f)
        if ds.band_low_hz <= f[k] <= ds.band_high_hz && isfinite(gd[k]) && isfinite(m[k]) && m[k] >= m_thresh
    ]
    if isempty(vals)
        vals = Float64[gd[k] for k in eachindex(f) if ds.band_low_hz <= f[k] <= ds.band_high_hz && isfinite(gd[k])]
    end
    isempty(vals) && return (-1.0, 1.0)
    gmin, gmax = minimum(vals), maximum(vals)
    span = max(gmax - gmin, 0.1 * max(abs(gmax), abs(gmin), 1.0), 0.2)
    pad = 0.15 * span
    return (round(gmin - pad; digits=3), round(gmax + pad; digits=3))
end

function _write_bode_dat(path::AbstractString, ds::RealizationDataset; n_bins::Int=240)::Tuple{Float64, Float64}
    f = ds.freq.freqs_hz
    m = ds.freq.mag_db
    ph = ds.freq.phase_wrapped_rad .* (180.0 / π)
    gd = ds.freq.group_delay_ms
    m_thresh = maximum((v for v in m if isfinite(v)); init=0.0) - 40.0
    gd_pass = Float64[(isfinite(m[k]) && m[k] >= m_thresh && isfinite(gd[k])) ? gd[k] : 0.0 for k in eachindex(gd)]

    # Preserve both magnitude extrema (notches/peaks) and active-band group-delay extrema on a unified log grid
    f_lo = max(ds.band_low_hz * 0.5, minimum(x -> x > 0.0 ? x : Inf, f))
    f_hi = min(0.5 * ds.fs_hz, f[end])
    f_m, _ = decimate_log_minmax(f, m; n_bins=n_bins, f_min=f_lo, f_max=f_hi)
    f_g, _ = decimate_log_minmax(f, gd_pass; n_bins=max(60, n_bins ÷ 3), f_min=f_lo, f_max=f_hi)
    keep_f = sort!(unique!(vcat(f_m, f_g)))

    idxs = Int[]
    sizehint!(idxs, length(keep_f))
    for fq in keep_f
        k = searchsortedfirst(f, fq)
        k = clamp(k, 1, length(f))
        if isempty(idxs) || idxs[end] != k
            push!(idxs, k)
        end
    end
    isempty(idxs) && (idxs = collect(2:min(length(f), 512)))

    open(path, "w") do io
        println(io, "freq_hz mag_db phase_deg gd_ms")
        for k in idxs
            @printf(io, "%.8g %.6f %.6f %.6f\n",
                _sanitize_dat(f[k], 1.0),
                clamp(_sanitize_dat(m[k], -180.0), -180.0, 60.0),
                _sanitize_dat(ph[k], 0.0),
                clamp(_sanitize_dat(gd[k], 0.0), -1e4, 1e4),
            )
        end
    end
    return (max(f[idxs[1]], 1e-3), max(f[idxs[end]], f[idxs[1]] * 1.1))
end

function _write_impulse_dat(path::AbstractString, ds::RealizationDataset; max_points::Int=512)::Tuple{Float64, Float64}
    t = ds.time.time_ms
    h = ds.time.impulse
    st = ds.time.step_response
    etc = ds.time.etc_db
    N = length(h)
    lo, hi = if N <= max_points
        (1, N)
    else
        half = max_points ÷ 2
        a = clamp(ds.time.peak_index - half, 1, N - max_points + 1)
        (a, a + max_points - 1)
    end
    open(path, "w") do io
        println(io, "time_ms impulse step etc_db")
        for i in lo:hi
            @printf(io, "%.6f %.8g %.8g %.4f\n",
                _sanitize_dat(t[i], 0.0),
                _sanitize_dat(h[i], 0.0),
                _sanitize_dat(st[i], 0.0),
                clamp(_sanitize_dat(etc[i], -180.0), -180.0, 6.0),
            )
        end
    end
    return (t[lo], max(t[hi], t[lo] + 1e-3))
end

function _write_pz_dat(path::AbstractString, ds::RealizationDataset)::Tuple{Union{Nothing, String}, Float64}
    zs = ds.pz.zeros
    ps = ds.pz.poles
    if isempty(zs) && isempty(ps)
        return (nothing, 1.25)
    end
    max_r = 1.0
    open(path, "w") do io
        println(io, "re im kind")
        for z in zs
            (isfinite(real(z)) && isfinite(imag(z))) || continue
            @printf(io, "%.8g %.8g zero\n", real(z), imag(z))
            max_r = max(max_r, abs(z))
        end
        for p in ps
            (isfinite(real(p)) && isfinite(imag(p))) || continue
            @printf(io, "%.8g %.8g pole\n", real(p), imag(p))
            max_r = max(max_r, abs(p))
        end
    end
    r_lim = min(max(1.25, 1.12 * max_r), 2.5)
    return (String(path), r_lim)
end

function _write_multiway_dat(path::AbstractString, mw_res; n_bins::Int=220)::Tuple{String, Vector{String}, Tuple{Float64, Float64}}
    sa = mw_res.sum_audit
    f = sa.freqs_hz
    f_lo = max(mw_res.spec.band_low_hz * 0.5, minimum(x -> x > 0.0 ? x : Inf, f))
    f_hi = min(0.5 * mw_res.spec.fs_hz, f[end])
    f_keep, _ = decimate_log_minmax(f, sa.sum_mag_db; n_bins=n_bins, f_min=f_lo, f_max=f_hi)
    idxs = Int[]
    for fq in f_keep
        k = clamp(searchsortedfirst(f, fq), 1, length(f))
        (isempty(idxs) || idxs[end] != k) && push!(idxs, k)
    end
    isempty(idxs) && (idxs = collect(2:min(length(f), 256)))
    n_ways = length(mw_res.ways)
    way_cols = ["way_$i" for i in 1:n_ways]
    open(path, "w") do io
        println(io, "freq_hz ", join(way_cols, " "), " sum_db")
        for k in idxs
            @printf(io, "%.8g", _sanitize_dat(f[k], 1.0))
            for w in mw_res.ways
                m_w = w.analysis.freq.mag_db[clamp(k, 1, length(w.analysis.freq.mag_db))]
                @printf(io, " %.4f", clamp(_sanitize_dat(m_w, -120.0), -120.0, 40.0))
            end
            @printf(io, " %.4f\n", clamp(_sanitize_dat(sa.sum_mag_db[k], -120.0), -120.0, 40.0))
        end
    end
    return (String(path), String[w.spec.name for w in mw_res.ways], (max(f[idxs[1]], 1e-3), max(f[idxs[end]], f[idxs[1]] * 1.1)))
end

function _write_pgfplots_fragment(
    path::AbstractString,
    ds::RealizationDataset,
    bode_file::AbstractString,
    imp_file::AbstractString,
    pz_file::Union{Nothing, AbstractString},
    f_bounds::Tuple{Float64, Float64},
    t_bounds::Tuple{Float64, Float64},
    pz_lim::Float64,
    style::Symbol;
    multiway_file::Union{Nothing, AbstractString}=nothing,
    multiway_names::Vector{String}=String[],
)
    pt = style === :abnt_ptbr
    num_fmt = pt ? "/pgf/number format/use comma," : ""
    lbl_freq = pt ? "Frequência (Hz)" : "Frequency [Hz]"
    lbl_mag = pt ? "Magnitude (dB)" : "Magnitude [dB]"
    lbl_phase = pt ? "Fase (\$^\\circ\$)" : "Phase [deg]"
    lbl_gd = pt ? "Atraso de grupo (ms)" : "Group delay [ms]"
    lbl_time = pt ? "Tempo (ms)" : "Time [ms]"
    lbl_imp = pt ? "Impulso \$h[n]\$" : "Impulse \$h[n]\$"
    lbl_etc = pt ? "ETC (dB)" : "ETC [dB]"
    lbl_re = "\$\\operatorname{Re}\\{z\\}\$"
    lbl_im = "\$\\operatorname{Im}\\{z\\}\$"
    gd_bounds = _inband_gd_limits(ds)
    t_a = pt ? "(a) Magnitude Bode" : "(a) Bode Magnitude"
    t_b = pt ? "(b) Fase e atraso de grupo" : "(b) Phase and Group Delay"
    t_c = pt ? "(c) Resposta ao impulso e ETC" : "(c) Impulse Response and ETC"
    t_d = pt ? "(d) Plano-\$z\$ (polos e zeros)" : "(d) \$z\$-Plane Poles and Zeros"
    cap = pt ?
        "Caracterização espectral e temporal de \\texttt{$(_tex_escape(ds.name))} (\$f_s = $(_fmt_num(ds.fs_hz / 1000.0, 1, style))\$~kHz)." :
        "Spectral and time-domain characterization of \\texttt{$(_tex_escape(ds.name))} (\$f_s = $(_fmt_num(ds.fs_hz / 1000.0, 1, style))\$~kHz)."
    src_line = pt ?
        "{\\footnotesize Fonte: Elaborado com PhaseCraft.jl v$(LATEX_PHASECRAFT_VERSION) (paleta Okabe--Ito, 2008; arredondamento ABNT NBR 5891:2014).}" :
        "{\\footnotesize Source: Generated by PhaseCraft.jl v$(LATEX_PHASECRAFT_VERSION) (Okabe--Ito, 2008, colorblind-safe palette).}"
    panel_w = pz_file === nothing ? "0.86\\linewidth" : "0.45\\linewidth"

    open(path, "w") do io
        println(io, "% Auto-generated by PhaseCraft.jl v$(LATEX_PHASECRAFT_VERSION) (LatexPgfplots, style=$(style))")
        println(io, "\\definecolor{pcBlue}{HTML}{0072B2}")
        println(io, "\\definecolor{pcOrange}{HTML}{E69F00}")
        println(io, "\\definecolor{pcGreen}{HTML}{009E73}")
        println(io, "\\definecolor{pcVermilion}{HTML}{D55E00}")
        println(io, "\\begin{figure}[htbp]")
        println(io, "\\centering")
        pt && println(io, "\\caption{$(cap)}\\label{fig:$(_tex_label(ds.name))}")
        println(io, "\\pgfplotsset{compat=1.18, $(num_fmt) tick label style={font=\\scriptsize}, label style={font=\\footnotesize}, title style={font=\\footnotesize\\bfseries}}")

        # Panel (a): Bode Magnitude (or multi-way overlay + acoustic sum)
        println(io, "\\begin{minipage}[t]{$(panel_w)}\\centering")
        println(io, "\\begin{tikzpicture}")
        if multiway_file !== nothing && !isempty(multiway_names)
            println(io, "\\begin{axis}[width=\\linewidth, height=4.4cm, xmode=log, xmin=$(round(f_bounds[1]; sigdigits=4)), xmax=$(round(f_bounds[2]; sigdigits=4)), ymin=-48, ymax=12, xlabel={$(lbl_freq)}, ylabel={$(lbl_mag)}, title={$(t_a)}, grid=both, major grid style={black!18}, minor grid style={black!8}, legend pos=south west, legend style={font=\\tiny, fill opacity=0.85}]")
            way_colors = ("pcBlue", "pcOrange", "pcGreen", "pcVermilion")
            for (i, wn) in enumerate(multiway_names)
                col = way_colors[mod1(i, length(way_colors))]
                println(io, "  \\addplot[$(col), semithick, no markers] table[x=freq_hz, y=way_$(i)] {$(multiway_file)}; \\addlegendentry{$(_tex_escape(wn))}")
            end
            println(io, "  \\addplot[black, thick, dashed, no markers] table[x=freq_hz, y=sum_db] {$(multiway_file)}; \\addlegendentry{$(pt ? "Soma" : "Sum")}")
            println(io, "\\end{axis}")
        else
            println(io, "\\begin{axis}[width=\\linewidth, height=4.4cm, xmode=log, xmin=$(round(f_bounds[1]; sigdigits=4)), xmax=$(round(f_bounds[2]; sigdigits=4)), xlabel={$(lbl_freq)}, ylabel={$(lbl_mag)}, title={$(t_a)}, grid=both, major grid style={black!18}, minor grid style={black!8}]")
            println(io, "  \\addplot[pcBlue, thick, no markers] table[x=freq_hz, y=mag_db] {$(bode_file)};")
            println(io, "\\end{axis}")
        end
        println(io, "\\end{tikzpicture}")
        println(io, "\\end{minipage}")
        println(io, pz_file === nothing ? "\\\\[4pt]" : "\\hfill")

        # Panel (b): Wrapped Phase (left) + Group Delay (right)
        println(io, "\\begin{minipage}[t]{$(panel_w)}\\centering")
        println(io, "\\begin{tikzpicture}")
        println(io, "\\begin{axis}[width=\\linewidth, height=4.4cm, xmode=log, xmin=$(round(f_bounds[1]; sigdigits=4)), xmax=$(round(f_bounds[2]; sigdigits=4)), axis y line*=left, xlabel={$(lbl_freq)}, ylabel={$(lbl_phase)}, ylabel style={pcBlue}, ymin=-185, ymax=185, title={$(t_b)}, grid=major, major grid style={black!15}]")
        println(io, "  \\addplot[pcBlue, semithick, no markers] table[x=freq_hz, y=phase_deg] {$(bode_file)};")
        println(io, "\\end{axis}")
        println(io, "\\begin{axis}[width=\\linewidth, height=4.4cm, xmode=log, xmin=$(round(f_bounds[1]; sigdigits=4)), xmax=$(round(f_bounds[2]; sigdigits=4)), axis y line*=right, axis x line=none, ylabel={$(lbl_gd)}, ylabel style={pcVermilion}, ymin=$(gd_bounds[1]), ymax=$(gd_bounds[2])]")
        println(io, "  \\addplot[pcVermilion, thick, dashed, no markers] table[x=freq_hz, y=gd_ms] {$(bode_file)};")
        println(io, "\\end{axis}")
        println(io, "\\end{tikzpicture}")
        println(io, "\\end{minipage}\\\\[6pt]")

        # Panel (c): Impulse (left) + ETC dB (right)
        println(io, "\\begin{minipage}[t]{$(panel_w)}\\centering")
        println(io, "\\begin{tikzpicture}")
        println(io, "\\begin{axis}[width=\\linewidth, height=4.4cm, xmin=$(round(t_bounds[1]; digits=4)), xmax=$(round(t_bounds[2]; digits=4)), axis y line*=left, xlabel={$(lbl_time)}, ylabel={$(lbl_imp)}, ylabel style={pcBlue}, title={$(t_c)}, grid=major, major grid style={black!15}]")
        println(io, "  \\addplot[pcBlue, thick, no markers] table[x=time_ms, y=impulse] {$(imp_file)};")
        println(io, "\\end{axis}")
        println(io, "\\begin{axis}[width=\\linewidth, height=4.4cm, xmin=$(round(t_bounds[1]; digits=4)), xmax=$(round(t_bounds[2]; digits=4)), axis y line*=right, axis x line=none, ylabel={$(lbl_etc)}, ylabel style={pcGreen}, ymin=-140, ymax=5]")
        println(io, "  \\addplot[pcGreen, semithick, densely dotted, no markers] table[x=time_ms, y=etc_db] {$(imp_file)};")
        println(io, "\\end{axis}")
        println(io, "\\end{tikzpicture}")
        println(io, "\\end{minipage}")

        # Panel (d): z-Plane Poles and Zeros (when pz_file is present)
        if pz_file !== nothing
            rl = round(pz_lim; digits=3)
            println(io, "\\hfill")
            println(io, "\\begin{minipage}[t]{$(panel_w)}\\centering")
            println(io, "\\begin{tikzpicture}")
            println(io, "\\begin{axis}[width=\\linewidth, height=4.4cm, axis equal image, xmin=-$(rl), xmax=$(rl), ymin=-$(rl), ymax=$(rl), xlabel={$(lbl_re)}, ylabel={$(lbl_im)}, title={$(t_d)}, grid=major, major grid style={black!15}]")
            println(io, "  \\draw[black!55, dashed] (axis cs:0,0) circle[radius=1];")
            println(io, "  \\addplot[only marks, scatter, scatter src=explicit symbolic, scatter/classes={zero={mark=o,draw=pcBlue,thick,mark size=2.1pt},pole={mark=x,draw=pcVermilion,thick,mark size=2.6pt}}] table[x=re, y=im, meta=kind] {$(pz_file)};")
            println(io, "\\end{axis}")
            println(io, "\\end{tikzpicture}")
            println(io, "\\end{minipage}")
        end

        println(io, "")
        !pt && println(io, "\\caption{$(cap)}\\label{fig:$(_tex_label(ds.name))}")
        println(io, "\\par\\vspace{2pt}$(src_line)")
        println(io, "\\end{figure}")
    end
    return String(path)
end

function _write_standalone_tex(
    path::AbstractString,
    ds::RealizationDataset,
    metrics_base::AbstractString,
    datasheet_base::AbstractString,
    model_eq_base::AbstractString,
    fragment_base::AbstractString,
    style::Symbol,
)
    pt = style === :abnt_ptbr
    title_str = pt ? "Relatório Técnico de Realização de Filtro Digital" : "Digital Filter Realization Technical Report"
    sec_model = pt ? "Modelo Matemático da Realização" : "Realization Transfer-Function Model"
    sec_figs = pt ? "Caracterização Espectral e Temporal" : "Spectral and Time-Domain Characterization"
    margin_spec = pt ? "left=3.0cm,top=3.0cm,right=2.0cm,bottom=2.0cm" : "margin=1.8cm"

    open(path, "w") do io
        println(io, "% Auto-generated by PhaseCraft.jl v$(LATEX_PHASECRAFT_VERSION) (standalone LaTeX report)")
        println(io, "\\documentclass[10pt,a4paper]{article}")
        println(io, "\\usepackage{iftex}")
        println(io, "\\ifPDFTeX")
        println(io, "  \\usepackage[T1]{fontenc}")
        println(io, "  \\usepackage[utf8]{inputenc}")
        println(io, "\\else")
        println(io, "  \\usepackage{fontspec}")
        println(io, "\\fi")
        println(io, "\\usepackage[$(margin_spec)]{geometry}")
        println(io, "\\usepackage{amsmath,amssymb}")
        if pt
            println(io, "\\usepackage{icomma}")
            println(io, "% Optional with TeX Live / Overleaf (babel-portuges): \\usepackage[brazil]{babel}")
        end
        println(io, "\\usepackage{booktabs}")
        println(io, "\\usepackage{tikz}")
        println(io, "\\usepackage{pgfplots}")
        println(io, "\\usepackage{pgfplotstable}")
        println(io, "\\pgfplotsset{compat=1.18}")
        println(io, "\\input{$(metrics_base)}")
        println(io, "\\begin{document}")
        println(io, "\\section*{$(title_str): \\texttt{$(_tex_escape(ds.name))}}")
        println(io, "\\input{$(datasheet_base)}")
        println(io, "\\subsection*{$(sec_model)}")
        println(io, "\\input{$(model_eq_base)}")
        println(io, "\\subsection*{$(sec_figs)}")
        println(io, "\\input{$(fragment_base)}")
        println(io, "\\end{document}")
    end
    return String(path)
end
