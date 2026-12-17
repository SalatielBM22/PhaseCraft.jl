# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module PlotsABNT

using JSON3
using ..Spec
using ..SpectralFFTL
using ..Synthesis
using ..OptimizationMOO

export generate_abnt_plots

"""
    generate_abnt_plots(spec, moo, out_dir; prefix=spec.name) -> NamedTuple

Export spectral, impulse/ETC, and Pareto front data from `FFTL.jl` + `Metaheuristics.jl`
and invoke the reproducible ABNT NBR 14724:2024 vector renderer (`PDF`, `SVG`, and `300 DPI PNG`
at 160 mm A4 width with Okabe-Ito palette and `pt-BR` decimal comma).
"""
function generate_abnt_plots(
    spec::FIRDesignSpec,
    moo::MOOResult,
    out_dir::AbstractString;
    prefix::AbstractString=spec.name,
)
    mkpath(out_dir)
    c = spec.constraints
    w = moo.winner
    n_fft = max(4096, next_pow2(4 * c.n_max))
    ws = SpectralWorkspace(n_fft)

    freqs = Float64[(k - 1) * c.fs_hz / n_fft for k in 1:(ws.n_rfft)]
    meas_db = makima_interp(spec.measured.freqs_hz, spec.measured.mag_db, freqs)
    targ_db = makima_interp(spec.target.freqs_hz, spec.target.mag_db, freqs)

    H = Vector{ComplexF64}(undef, ws.n_rfft)
    eval_freq_response!(H, ws, w.taps_q)
    filt_db = Float64[20.0 * log10(max(abs(H[k]), 1e-12)) for k in 1:(ws.n_rfft)]

    band_idx = findall(f -> c.band_low_hz <= f <= c.band_high_hz, freqs)
    erb_w = compute_erb_weights(freqs, c.band_low_hz, c.band_high_hz)
    w_sum = sum(erb_w[k] for k in band_idx)
    off = w_sum > 0.0 ? sum(erb_w[k] * ((meas_db[k] + filt_db[k]) - targ_db[k]) for k in band_idx) / w_sum : 0.0
    eq_db = Float64[meas_db[k] + filt_db[k] - off for k in 1:(ws.n_rfft)]

    phase_rad = Vector{Float64}(undef, ws.n_rfft)
    unwrap_phase!(phase_rad, H)
    gd_samp = Vector{Float64}(undef, ws.n_rfft)
    group_delay_samples!(gd_samp, ws, w.taps_q)
    gd_ms = Float64[(g / c.fs_hz) * 1000.0 for g in gd_samp]

    N = length(w.taps_q)
    t_ms = Float64[(i - 1) / c.fs_hz * 1000.0 for i in 1:N]
    peak_val, peak_idx = findmax(abs.(w.taps_q))
    peak_val = max(peak_val, 1e-12)
    taps_log_db = Float64[20.0 * log10(max(abs(v) / peak_val, 1e-7)) for v in w.taps_q]

    analytic = Vector{ComplexF64}(undef, ws.n_fft)
    hilbert_analytic!(analytic, ws, w.taps_q)
    etc_env = Float64[abs(analytic[i]) for i in 1:N]
    etc_pk = max(maximum(etc_env), 1e-12)
    etc_db = Float64[20.0 * log10(max(v / etc_pk, 1e-7)) for v in etc_env]

    pareto_set = Set(moo.pareto_indices)
    dom_f1 = Float64[]
    dom_f2 = Float64[]
    for i in 1:size(moo.all_F, 1)
        if moo.feasible_mask[i] && !(i in pareto_set)
            push!(dom_f1, moo.all_F[i, 1])
            push!(dom_f2, moo.all_F[i, 2])
        end
    end
    nd_f1 = Float64[moo.pareto_F[i, 1] for i in 1:size(moo.pareto_F, 1)]
    nd_f2 = Float64[moo.pareto_F[i, 2] for i in 1:size(moo.pareto_F, 1)]
    nd_n = Int[cand.n_taps for cand in moo.pareto_candidates]

    bundle = Dict(
        "fs_hz" => c.fs_hz,
        "algorithm" => string(moo.algorithm),
        "seed" => string(moo.seed),
        "winner_summary" => Dict(
            "phase_class" => string(w.phase_class),
            "n_taps" => w.n_taps,
            "erb_rms_err_db" => w.erb_rms_err_db,
            "max_gd_ms" => w.max_gd_ms,
        ),
        "bode" => Dict(
            "freqs_hz" => freqs,
            "measured_db" => meas_db,
            "target_db" => targ_db,
            "filter_mag_db" => filt_db,
            "equalized_db" => eq_db,
            "phase_rad" => phase_rad,
            "group_delay_ms" => gd_ms,
        ),
        "impulse" => Dict(
            "time_ms" => t_ms,
            "taps" => w.taps_q,
            "taps_log_db" => taps_log_db,
            "etc_db" => etc_db,
            "peak_time_ms" => t_ms[peak_idx],
            "preringing_db" => w.preringing_db,
            "preringing_limit_db" => c.max_preringing_db,
        ),
        "pareto" => Dict(
            "dominated_f1" => dom_f1,
            "dominated_f2" => dom_f2,
            "pareto_f1" => nd_f1,
            "pareto_f2" => nd_f2,
            "pareto_n_taps" => nd_n,
            "winner_f1" => w.objectives[1],
            "winner_f2" => w.objectives[2],
            "winner_n_taps" => w.n_taps,
            "hypervolume" => moo.hypervolume,
        ),
    )

    json_path = joinpath(out_dir, "$(prefix)_plot_data.json")
    open(json_path, "w") do io
        JSON3.write(io, bundle)
    end

    script_path = normpath(joinpath(@__DIR__, "..", "..", "scripts", "render_abnt_plots.py"))
    cmd = `python3 $script_path $json_path $out_dir $prefix`
    out_str = read(cmd, String)
    rendered = JSON3.read(out_str)

    return (
        plot_data_json=json_path,
        bode_pdf=String(rendered["bode"]["pdf"]),
        bode_svg=String(rendered["bode"]["svg"]),
        bode_png=String(rendered["bode"]["png"]),
        impulse_pdf=String(rendered["impulse_etc"]["pdf"]),
        impulse_svg=String(rendered["impulse_etc"]["svg"]),
        impulse_png=String(rendered["impulse_etc"]["png"]),
        pareto_pdf=String(rendered["pareto"]["pdf"]),
        pareto_svg=String(rendered["pareto"]["svg"]),
        pareto_png=String(rendered["pareto"]["png"]),
    )
end

end # module PlotsABNT
