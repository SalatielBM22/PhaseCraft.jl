# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Figure data for any realized filter. Drawing lives in `ext/PhaseCraftCairoMakieExt.jl` (loaded by `using CairoMakie`).
module PlotsABNT

using JSON3
using ..Spec
using ..SpectralFFTL: next_pow2
using ..Synthesis: compute_erb_weights, makima_interp
using ..OptimizationMOO: MOOResult
using ..SparseConvexFIR: SparseFIRMOOResult
using ..RealizationAnalysis: RealizationDataset, analyze_realization, analyze_sos_realization, etc_envelope, group_multiplicity
using ..RealizedDatasets: manifest_prototype, sampled_ir_dataset, warped_fir_dataset

export generate_abnt_plots,
    generate_abnt_plots_from_dataset,
    generate_abnt_plots_from_recipe_result,
    require_plot_renderer

"""
    render_abnt_figures(bundle, out_dir, prefix) -> Dict{Symbol, NamedTuple{(:pdf, :svg, :png)}}

Draw every figure `bundle` has data for. The only method is in the `PhaseCraftCairoMakieExt` package extension.
"""
function render_abnt_figures end

"""
    render_abnt_sheet(bundle, path, title) -> path

Draw the same figures as `render_abnt_figures` as the panels of one PNG. The only method is in the package extension.
"""
function render_abnt_sheet end

"""Throw before any synthesis starts when figures were requested but CairoMakie is not loaded."""
function require_plot_renderer()
    isempty(methods(render_abnt_figures)) && throw(ArgumentError(
        "ABNT plots need CairoMakie: run `julia --project=plots -e 'using Pkg; Pkg.instantiate()'` once, then use " *
        "`julia --project=plots` (in your own session, load it with `using CairoMakie`). To compile without figures pass " *
        "`--no-plots` / `render_plots=false` and leave \"plots\" out of [export].targets."
    ))
    return nothing
end

const _LABELS_PT = Dict(
    "PHASE_LINEAR" => "fase linear",
    "PHASE_MINIMUM_KOLMOGOROV" => "fase mínima (Kolmogorov)",
    "PHASE_MINIMUM_DHCT" => "fase mínima (DHCT)",
    "PHASE_MIXED_KIRKEBY" => "fase mista (Kirkeby)",
    "PHASE_APODIZING" => "fase apodizada",
    "FIR_SYMMETRIC_FOLDED" => "FIR simétrico",
    "FIR_TRANSPOSED" => "FIR transposto",
    "FIR_POLYPHASE" => "FIR polifásico",
    "FIR_MULTISTAGE" => "cascata FIR multiestágio",
    "FIR_HALF_BAND" => "FIR de meia banda",
    "FARROW_MODIFIED" => "Farrow modificado (sub-filtro C₀)",
    "FARROW_TRANSPOSED" => "Farrow transposto (sub-filtro C₀)",
    "SPARSE_FIR" => "FIR esparso",
    "WARPED_FIR" => "FIR com warping",
    "IIR_SOS_CASCADE" => "IIR em seções de segunda ordem",
    "IIR_CYTOMIC_SVF" => "IIR SVF (Cytomic TPT)",
    "THIRAN_ALLPASS" => "passa-tudo de Thiran",
    "WLS_ALLPASS" => "passa-tudo WLS",
    "OMOMS5" => "núcleo O-MOMS5",
)

const _FIGURES = (:bode, :freq, :impulse, :step, :pz, :sparsity, :pareto)

function _pole_zero_dict(ds::RealizationDataset)
    isempty(ds.pz.zeros) && isempty(ds.pz.poles) && return nothing
    pts(z) = Dict{String, Any}(
        "re" => Float64[real(v) for (v, _) in group_multiplicity(z)],
        "im" => Float64[imag(v) for (v, _) in group_multiplicity(z)],
        "multiplicity" => Int[m for (_, m) in group_multiplicity(z)],
    )
    return Dict{String, Any}("zeros" => pts(ds.pz.zeros), "poles" => pts(ds.pz.poles),
        "roots_policy" => string(ds.pz.roots_policy), "minphase_status" => string(ds.pz.minphase_status))
end

function _sparsity_dict(ds::RealizationDataset)
    sp = ds.sparsity
    sp === nothing && return nothing
    return Dict{String, Any}("coeffs" => sp.coeffs, "active_indices" => findall(sp.active) .- 1, "zero_ratio" => sp.zero_ratio,
        "longest_zero_run" => sp.longest_zero_run, "symmetry" => string(sp.symmetry), "multiplies_per_sample" => sp.multiplies_per_sample)
end

function _pareto_dict(moo)
    sparse = moo isa SparseFIRMOOResult
    front = Set(moo.pareto_indices)
    dominated = [i for i in axes(moo.all_F, 1) if moo.feasible_mask[i] && !(i in front)]
    size_of(c) = sparse ? c.sparse.n_active_taps : c.n_taps
    return Dict{String, Any}(
        "dominated_f1" => moo.all_F[dominated, 1], "dominated_f2" => moo.all_F[dominated, 2],
        "pareto_f1" => moo.pareto_F[:, 1], "pareto_f2" => moo.pareto_F[:, 2], "pareto_size" => Int[size_of(c) for c in moo.pareto_candidates],
        "size_label" => sparse ? "Coeficientes ativos K" : "Comprimento N",
        "winner_f1" => moo.winner.objectives[1], "winner_f2" => moo.winner.objectives[2], "winner_size" => size_of(moo.winner),
        "hypervolume" => moo.hypervolume,
    )
end

"""
    generate_abnt_plots(spec, moo, out_dir; prefix=spec.name) -> NamedTuple

Figures of a multi-objective FIR result, dense (`MOOResult`) or sparse (`SparseFIRMOOResult`): the winner's
response against the measured and target curves, plus the Pareto front. See `generate_abnt_plots_from_dataset`.
"""
function generate_abnt_plots(spec::FIRDesignSpec, moo::Union{MOOResult, SparseFIRMOOResult}, out_dir::AbstractString; prefix::AbstractString=spec.name,
                             sheet_title::Union{Nothing, String}=nothing)
    c, w = spec.constraints, moo.winner
    sparse = moo isa SparseFIRMOOResult
    ds = analyze_realization(sparse ? w.sparse.taps_q : w.taps_q, c.fs_hz; name=prefix, topology=sparse ? "SPARSE_FIR" : "FIR",
        n_fft=max(8192, next_pow2(4 * c.n_max)), band_low_hz=c.band_low_hz, band_high_hz=c.band_high_hz)
    f = ds.freq.freqs_hz
    measured = makima_interp(spec.measured.freqs_hz, spec.measured.mag_db, f)
    target = makima_interp(spec.target.freqs_hz, spec.target.mag_db, f)
    # ERB-weighted level alignment: only the shape of the corrected response is compared with the target
    erb = compute_erb_weights(f, c.band_low_hz, c.band_high_hz)
    band = findall(v -> c.band_low_hz <= v <= c.band_high_hz, f)
    corrected = measured .+ ds.freq.mag_db
    corrected .-= sum(erb[band] .* (corrected[band] .- target[band])) / sum(erb[band])
    return generate_abnt_plots_from_dataset(ds, out_dir, prefix; phase_class=sparse ? ds.topology : string(w.phase_class),
        curves=["measured" => measured, "target" => target, "corrected" => corrected], preringing_limit_db=c.max_preringing_db,
        pareto=_pareto_dict(moo), algorithm="$(moo.algorithm), semente $(moo.seed)", sheet_title=sheet_title)
end

"""
    generate_abnt_plots_from_dataset(ds, out_dir, prefix; phase_class=ds.topology, curves=[], preringing_limit_db=nothing,
                                     pareto=nothing, algorithm="", sheet_title=nothing) -> NamedTuple

Render, as `PDF`, `SVG` and 300 DPI `PNG` at the ABNT NBR 14724:2024 text width (160 mm), every figure that applies to `ds`:
Bode diagram, frequency response, impulse response with Hilbert ETC, step response, pole-zero diagram, coefficient sparsity
(any FIR, whatever its solver, format or target) and Pareto front. A figure without data is `nothing` in the result and the
remaining ones are numbered consecutively. The plotted data is saved as `<prefix>_plot_data.json`.
With a `sheet_title`, the same figures become the panels of the single image `<prefix>.png`.

`curves` adds `label => mag_db` pairs on `ds.freq.freqs_hz` to the Bode diagram; the labels `"measured"`, `"target"`,
`"corrected"` and `"acoustic_sum"` have their own style, and a target also adds the in-band error to the frequency response.
"""
function generate_abnt_plots_from_dataset(
    ds::RealizationDataset, out_dir::AbstractString, prefix::AbstractString;
    phase_class::AbstractString=ds.topology, curves::AbstractVector=Pair{String, Vector{Float64}}[],
    preringing_limit_db::Union{Nothing, Real}=nothing, pareto::Union{Nothing, Dict{String, Any}}=nothing, algorithm::AbstractString="",
    sheet_title::Union{Nothing, String}=nothing,
)
    require_plot_renderer()
    if ds.freq.target_mag_db !== nothing && !any(p -> first(p) == "target", curves)
        curves = vcat(curves, ["target" => ds.freq.target_mag_db])
    end
    is_iir = startswith(ds.topology, "IIR")
    bundle = Dict{String, Any}(
        "fs_hz" => ds.fs_hz, "algorithm" => algorithm, "label" => get(_LABELS_PT, phase_class, replace(phase_class, '_' => ' ')),
        "size" => ds.sparsity === nothing ? ds.n_taps_or_sections : length(ds.sparsity.coeffs), "size_unit" => is_iir ? "seções" : ds.sparsity === nothing ? "amostras" : "coeficientes",
        "freq" => Dict{String, Any}(
            "freqs_hz" => ds.freq.freqs_hz, "mag_db" => ds.freq.mag_db, "phase_rad" => ds.freq.phase_unwrapped_rad,
            "group_delay_ms" => ds.freq.group_delay_ms, "band_hz" => [ds.band_low_hz, ds.band_high_hz],
            "curves" => [Dict{String, Any}("label" => String(l), "mag_db" => collect(Float64, v)) for (l, v) in curves],
        ),
        "time" => Dict{String, Any}(
            "time_ms" => ds.time.time_ms, "impulse" => ds.time.impulse, "step" => ds.time.step_response, "etc_db" => etc_envelope(ds.time.etc_db),
            "peak_index" => ds.time.peak_index, "preringing_db" => ds.time.preringing_db, "preringing_limit_db" => preringing_limit_db,
        ),
        "pole_zero" => _pole_zero_dict(ds), "sparsity" => _sparsity_dict(ds), "pareto" => pareto,
    )
    mkpath(out_dir)
    json_path = joinpath(out_dir, "$(prefix)_plot_data.json")
    write(json_path, JSON3.write(bundle))
    sheet_title === nothing || return (; plot_data_json=json_path, sheet_png=render_abnt_sheet(bundle, joinpath(out_dir, "$prefix.png"), sheet_title))
    files = render_abnt_figures(bundle, String(out_dir), String(prefix))
    paths = [Symbol(fig, :_, ext) => (haskey(files, fig) ? files[fig][ext] : nothing) for fig in _FIGURES for ext in (:pdf, :svg, :png)]
    return (; plot_data_json=json_path, paths...)
end

"""
    generate_abnt_plots_from_recipe_result(res, out_dir, stem; sheet_title=nothing) -> NamedTuple

Figures for the result of any of the 6 canonical CLI workflows (see `generate_abnt_plots_from_dataset`).
"""
function generate_abnt_plots_from_recipe_result(res, out_dir::AbstractString, stem::AbstractString; sheet_title::Union{Nothing, String}=nothing)
    wf = hasproperty(res, :workflow) ? String(res.workflow) : "FIR_SYNTHESIS"
    if sheet_title === nothing && hasproperty(res, :plots) && res.plots !== nothing
        return res.plots
    elseif wf == "IIR_SYNTHESIS"
        ds = analyze_sos_realization(res.certification.sections_q, res.certification.gain_q, res.result.fs_hz; svf=res.result.svf, name=stem)
        return generate_abnt_plots_from_dataset(ds, out_dir, stem; sheet_title)
    elseif wf == "WARPED_FIR"
        return generate_abnt_plots_from_dataset(warped_fir_dataset(res.result, res.certification, stem), out_dir, stem; sheet_title)
    elseif hasproperty(res, :moo)
        return generate_abnt_plots(res.spec, res.moo, out_dir; prefix=stem, sheet_title)
    elseif hasproperty(res, :sampled_ir) && res.sampled_ir !== nothing
        return generate_abnt_plots_from_dataset(sampled_ir_dataset(res, wf, stem), out_dir, stem; sheet_title)
    end

    manifest = if hasproperty(res, :manifest) && res.manifest !== nothing
        res.manifest
    elseif hasproperty(res, :manifest_path) && res.manifest_path !== nothing && isfile(String(res.manifest_path))
        JSON3.read(read(String(res.manifest_path), String), Dict{String, Any})
    else
        throw(ArgumentError("Cannot extract filter realization for ABNT plots from workflow '$wf'"))
    end
    ways = hasproperty(res, :result) && hasproperty(res.result, :ways) ? res.result.ways : nothing
    proto = manifest_prototype(manifest; ways=ways)
    n_fft = ways === nothing ? 0 : 2 * (length(ways[1].analysis.freq.freqs_hz) - 1)
    ds = analyze_realization(proto.taps, proto.fs_hz; name=stem, topology=proto.topology, n_fft=n_fft,
        coeffs=proto.topology == "FIR_MULTISTAGE" ? nothing : proto.taps) # the taps of the cascade are not stored coefficients
    curves = ways === nothing ? Pair{String, Vector{Float64}}[] : [w.spec.name => w.analysis.freq.mag_db for w in ways]
    if ways !== nothing && any(w -> w.spec.acoustic_delay_ms != 0.0, ways)
        push!(curves, "acoustic_sum" => res.result.sum_audit.sum_mag_db) # the taps alone leave out the driver delays
    end
    return generate_abnt_plots_from_dataset(ds, out_dir, stem; curves, sheet_title)
end

end # module PlotsABNT
