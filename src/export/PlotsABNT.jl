# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module PlotsABNT

using JSON3
using ..Spec
using ..SpectralFFTL
using ..Synthesis
using ..PhaseEngine: certify_minphase_auto
using ..OptimizationMOO
using ..RealizationAnalysis: RealizationDataset, analyze_realization, analyze_sos_realization
using ..WarpedFIR: WFIRDesignResult, eval_wfir_time_domain

export generate_abnt_plots,
    generate_abnt_plots_from_dataset,
    generate_abnt_plots_from_recipe_result

function _invoke_abnt_renderer(bundle::Dict{String, Any}, out_dir::AbstractString, prefix::AbstractString)
    mkpath(out_dir)
    json_path = joinpath(out_dir, "$(prefix)_plot_data.json")
    open(json_path, "w") do io
        JSON3.write(io, bundle)
    end
    script_path = normpath(joinpath(@__DIR__, "..", "..", "scripts", "render_abnt_plots.py"))
    rendered = JSON3.read(read(`python3 $script_path $json_path $out_dir $prefix`, String))
    par = rendered["pareto"]
    has_par = par !== nothing
    return (
        plot_data_json=json_path,
        bode_pdf=String(rendered["bode"]["pdf"]),
        bode_svg=String(rendered["bode"]["svg"]),
        bode_png=String(rendered["bode"]["png"]),
        impulse_pdf=String(rendered["impulse_etc"]["pdf"]),
        impulse_svg=String(rendered["impulse_etc"]["svg"]),
        impulse_png=String(rendered["impulse_etc"]["png"]),
        step_pdf=String(rendered["step_response"]["pdf"]),
        step_svg=String(rendered["step_response"]["svg"]),
        step_png=String(rendered["step_response"]["png"]),
        pz_pdf=String(rendered["pole_zero"]["pdf"]),
        pz_svg=String(rendered["pole_zero"]["svg"]),
        pz_png=String(rendered["pole_zero"]["png"]),
        pareto_pdf=has_par ? String(par["pdf"]) : nothing,
        pareto_svg=has_par ? String(par["svg"]) : nothing,
        pareto_png=has_par ? String(par["png"]) : nothing,
    )
end

function _pz_dict_from_realization(ds::RealizationDataset, is_iir::Bool)
    zr = Float64[real(z) for z in ds.pz.zeros]
    zi = Float64[imag(z) for z in ds.pz.zeros]
    pr = is_iir ? Float64[real(p) for p in ds.pz.poles] : Float64[]
    pi_v = is_iir ? Float64[imag(p) for p in ds.pz.poles] : Float64[]
    n_orig = is_iir ? 0 : max(length(ds.time.impulse) - 1, 0)
    return Dict{String, Any}(
        "zeros_real" => zr,
        "zeros_imag" => zi,
        "poles_real" => pr,
        "poles_imag" => pi_v,
        "n_poles_origin" => n_orig,
        "roots_policy" => string(ds.pz.roots_policy),
        "minphase_status" => string(ds.pz.minphase_status),
    )
end

"""
    generate_abnt_plots(spec, moo, out_dir; prefix=spec.name) -> NamedTuple

Export Bode (magnitude, phase, group delay), Impulse & Hilbert ETC, Pareto front,
Unit Step response, and Pole-Zero diagram in ABNT NBR 14724:2024 `PDF`, `SVG`, and `300 DPI PNG`.
"""
function generate_abnt_plots(
    spec::FIRDesignSpec,
    moo::MOOResult,
    out_dir::AbstractString;
    prefix::AbstractString=spec.name,
)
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

    mp_cert = certify_minphase_auto(w.taps_q)
    step_vals = cumsum(w.taps_q)

    pareto_set = Set(moo.pareto_indices)
    dom_f1 = Float64[]; dom_f2 = Float64[]
    for i in 1:size(moo.all_F, 1)
        if moo.feasible_mask[i] && !(i in pareto_set)
            push!(dom_f1, moo.all_F[i, 1]); push!(dom_f2, moo.all_F[i, 2])
        end
    end
    nd_f1 = Float64[moo.pareto_F[i, 1] for i in 1:size(moo.pareto_F, 1)]
    nd_f2 = Float64[moo.pareto_F[i, 2] for i in 1:size(moo.pareto_F, 1)]
    nd_n = Int[cand.n_taps for cand in moo.pareto_candidates]

    bundle = Dict{String, Any}(
        "fs_hz" => c.fs_hz,
        "algorithm" => string(moo.algorithm),
        "seed" => string(moo.seed),
        "winner_summary" => Dict(
            "phase_class" => string(w.phase_class),
            "n_taps" => w.n_taps,
            "erb_rms_err_db" => w.erb_rms_err_db,
            "max_gd_ms" => w.max_gd_ms,
            "is_iir" => false,
        ),
        "bode" => Dict(
            "freqs_hz" => freqs, "measured_db" => meas_db, "target_db" => targ_db,
            "filter_mag_db" => filt_db, "equalized_db" => eq_db,
            "phase_rad" => phase_rad, "group_delay_ms" => gd_ms,
        ),
        "impulse" => Dict(
            "time_ms" => t_ms, "taps" => w.taps_q, "taps_log_db" => taps_log_db,
            "etc_db" => etc_db, "peak_time_ms" => t_ms[peak_idx],
            "preringing_db" => w.preringing_db, "preringing_limit_db" => c.max_preringing_db,
        ),
        "step" => Dict("values" => step_vals),
        "pole_zero" => Dict("minphase_status" => string(mp_cert.status)),
        "pareto" => Dict(
            "dominated_f1" => dom_f1, "dominated_f2" => dom_f2,
            "pareto_f1" => nd_f1, "pareto_f2" => nd_f2, "pareto_n_taps" => nd_n,
            "winner_f1" => w.objectives[1], "winner_f2" => w.objectives[2],
            "winner_n_taps" => w.n_taps, "hypervolume" => moo.hypervolume,
        ),
    )
    return _invoke_abnt_renderer(bundle, out_dir, prefix)
end

"""
    generate_abnt_plots_from_dataset(ds::RealizationDataset, out_dir, prefix; phase_class=ds.topology, is_iir=false, pareto=nothing)

Render Bode, Impulse & ETC, Unit Step response, Pole-Zero diagram (and optional Pareto front)
for any `RealizationDataset` produced by `RealizationAnalysis`.
"""
function generate_abnt_plots_from_dataset(
    ds::RealizationDataset,
    out_dir::AbstractString,
    prefix::AbstractString;
    phase_class::AbstractString=ds.topology,
    is_iir::Bool=false,
    pareto::Union{Nothing, Dict{String, Any}}=nothing,
    algorithm::AbstractString="PhaseCraft",
)
    h = ds.time.impulse
    pk_val = max(maximum(abs, h), 1e-12)
    h_log = Float64[20.0 * log10(max(abs(v) / pk_val, 1e-7)) for v in h]
    targ_db = ds.freq.target_mag_db === nothing ? zeros(Float64, length(ds.freq.freqs_hz)) : ds.freq.target_mag_db
    bundle = Dict{String, Any}(
        "fs_hz" => ds.fs_hz,
        "algorithm" => String(algorithm),
        "seed" => "deterministic",
        "bode_source" => "Fonte: Elaborado pelo autor (PhaseCraft.jl, FFTL.jl, $(ds.topology), fs = $(replace(string(round(ds.fs_hz / 1000.0; digits=1)), '.' => ',')) kHz).",
        "winner_summary" => Dict(
            "phase_class" => String(phase_class),
            "n_taps" => ds.n_taps_or_sections,
            "erb_rms_err_db" => 0.0,
            "max_gd_ms" => maximum(abs, ds.freq.group_delay_ms),
            "is_iir" => is_iir,
        ),
        "bode" => Dict(
            "freqs_hz" => ds.freq.freqs_hz,
            "measured_db" => zeros(Float64, length(ds.freq.freqs_hz)),
            "target_db" => targ_db,
            "filter_mag_db" => ds.freq.mag_db,
            "equalized_db" => ds.freq.mag_db,
            "phase_rad" => ds.freq.phase_unwrapped_rad,
            "group_delay_ms" => ds.freq.group_delay_ms,
        ),
        "impulse" => Dict(
            "time_ms" => ds.time.time_ms,
            "taps" => h,
            "taps_log_db" => h_log,
            "etc_db" => ds.time.etc_db,
            "peak_time_ms" => ds.time.time_ms[ds.time.peak_index],
            "preringing_db" => ds.time.preringing_db,
            "preringing_limit_db" => nothing,
        ),
        "step" => Dict("values" => ds.time.step_response),
        "pole_zero" => _pz_dict_from_realization(ds, is_iir),
    )
    if pareto !== nothing
        bundle["pareto"] = pareto
    end
    return _invoke_abnt_renderer(bundle, out_dir, prefix)
end

"""
    generate_abnt_plots_from_recipe_result(res, out_dir, stem) -> NamedTuple

Universal ABNT plot emitter (Bode, Impulse & ETC, Unit Step, Pole-Zero, and Pareto when applicable)
for any of the 6 canonical `PhaseCraft.jl` CLI workflows.
"""
function generate_abnt_plots_from_recipe_result(res, out_dir::AbstractString, stem::AbstractString)
    wf = hasproperty(res, :workflow) ? String(res.workflow) : "FIR_SYNTHESIS"
    if hasproperty(res, :plots) && res.plots !== nothing
        return res.plots
    end
    if wf == "IIR_SYNTHESIS"
        ds = analyze_sos_realization(res.certification.sections_q, res.certification.gain_q, res.result.fs_hz;
            svf=res.result.svf, name=stem)
        return generate_abnt_plots_from_dataset(ds, out_dir, stem; phase_class=ds.topology, is_iir=true, algorithm=wf)
    elseif wf == "WARPED_FIR"
        fs = res.result.fs_hz
        n_imp = max(256, 8 * length(res.certification.weights_q))
        imp = zeros(Float64, n_imp); imp[1] = 1.0
        h_eff = eval_wfir_time_domain(res.certification.weights_q, res.certification.lambda_q, imp)
        ds = analyze_realization(h_eff, fs; name=stem, topology="WARPED_FIR")
        return generate_abnt_plots_from_dataset(ds, out_dir, stem; phase_class="WARPED_FIR", is_iir=false, algorithm=wf)
    elseif hasproperty(res, :moo) && hasproperty(res.moo.winner, :sparse)
        w = res.moo.winner
        h_q = Float64.(w.sparse.taps_q17)
        ds = analyze_realization(h_q, res.spec.constraints.fs_hz; name=stem, topology="SPARSE_FIR_Q17",
            band_low_hz=res.spec.constraints.band_low_hz, band_high_hz=res.spec.constraints.band_high_hz)
        par_set = Set(res.moo.pareto_indices)
        dom1 = Float64[]; dom2 = Float64[]
        for i in 1:size(res.moo.all_F, 1)
            if res.moo.feasible_mask[i] && !(i in par_set)
                push!(dom1, res.moo.all_F[i, 1]); push!(dom2, res.moo.all_F[i, 2])
            end
        end
        par = Dict{String, Any}(
            "dominated_f1" => dom1, "dominated_f2" => dom2,
            "pareto_f1" => Float64[res.moo.pareto_F[i, 1] for i in 1:size(res.moo.pareto_F, 1)],
            "pareto_f2" => Float64[res.moo.pareto_F[i, 2] for i in 1:size(res.moo.pareto_F, 1)],
            "pareto_n_taps" => Int[c.sparse.n_taps_effective for c in res.moo.pareto_candidates],
            "winner_f1" => w.objectives[1], "winner_f2" => w.objectives[2],
            "winner_n_taps" => w.sparse.n_taps_effective, "hypervolume" => res.moo.hypervolume,
        )
        return generate_abnt_plots_from_dataset(ds, out_dir, stem; phase_class="SPARSE_FIR_Q17", pareto=par, algorithm=wf)
    end

    # Generic manifest-backed or sampled-IR workflow (FIR_SYNTHESIS, MULTIRATE_FIR, FRACTIONAL_DELAY, ACOUSTIC_WORKBENCH, IIR_SYNTHESIS, WARPED_FIR)
    manifest = if hasproperty(res, :manifest) && res.manifest !== nothing
        res.manifest
    elseif hasproperty(res, :manifest_path) && res.manifest_path !== nothing && isfile(String(res.manifest_path))
        JSON3.read(read(String(res.manifest_path), String), Dict{String, Any})
    elseif hasproperty(res, :sampled_ir) && res.sampled_ir !== nothing
        fs_s = hasproperty(res, :fs_hz) ? Float64(res.fs_hz) :
            (hasproperty(res, :design) && hasproperty(res.design, :fs_hz) ? Float64(res.design.fs_hz) : 48_000.0)
        topo_s = hasproperty(res, :method) ? uppercase(String(res.method)) : wf
        ds_s = analyze_realization(Float64.(res.sampled_ir), fs_s; name=stem, topology=topo_s)
        return generate_abnt_plots_from_dataset(ds_s, out_dir, stem; phase_class=topo_s, is_iir=false, algorithm=wf)
    else
        throw(ArgumentError("Cannot extract filter realization for ABNT plots from workflow '$wf'"))
    end
    p = manifest["payload"]
    cf = p["fixedPoint"]["coeffFormat"]
    scale = ldexp(1.0, Int(cf["fracBits"]))
    taps_q = Float64[Float64(v) / scale for v in p["banks"][1]["tapsInt"]]
    clk = p["clocking"]
    fs_in = Float64(clk["inputSampleRateHz"]); fs_out = Float64(clk["outputSampleRateHz"])
    topo = String(p["topology"])
    fs_f = (topo == "FIR_SYMMETRIC_FOLDED" && fs_in > fs_out) ? fs_out : fs_in
    ds = analyze_realization(taps_q, fs_f; name=stem, topology=topo)
    return generate_abnt_plots_from_dataset(ds, out_dir, stem; phase_class=topo, is_iir=false, algorithm=wf)
end

end # module PlotsABNT
