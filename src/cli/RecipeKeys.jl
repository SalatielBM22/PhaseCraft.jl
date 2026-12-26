# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Included by RecipeRunner: which recipe options each design route reads. Everything else is refused: an option that
# is silently ignored lets a recipe promise what the filter does not do.

const RECIPE_BLOCKS = ("specification", "design", "quantization", "export")

_keys(; specification="", design="", quantization="", exports="") = Dict{String, Set{String}}(
    b => Set(split(k)) for (b, k) in zip(RECIPE_BLOCKS, (
        "fs_hz " * specification, "seed " * design, "output_quantizer " * quantization,
        "targets spdx_license latex_style project_scope " * exports)))

const _EDGES = "passband_edge stopband_edge "
const _LOWPASS = _EDGES * "min_stopband_atten_db max_passband_ripple_db "
const _BAND = "band_low_hz band_high_hz "
const _CURVE = _BAND * "target "
const _TIME_LIMITS = "max_group_delay_ms max_preringing_db max_true_peak_dbtp "
const _GAIN_LIMITS = "max_boost_db max_cut_db "
const _SEARCH_SPEC = _CURVE * _TIME_LIMITS * _GAIN_LIMITS * "align_band_hz max_erb_rms_error_db min_stopband_atten_db measurement.file measurement.phase_unit"
const _SEARCH = "method n_min n_max pop_size f_calls_limit mcdm_weights eq_policy "
const _DIRECT = "method n_taps allow_large_order "
const _FORMATS = "coeff_format input_format output_format"
const _FPGA = "fabric_clock_hz silicon_families "

# Route => options it reads. A subtable name alone stands for all of its options.
const RECIPE_ROUTES = Dict{Symbol, Dict{String, Set{String}}}(
    :sobol => _keys(specification=_SEARCH_SPEC, design=_SEARCH * "phase_classes n_objectives spectral_backend memetic_polish",
        quantization="coeff_format sparsity.mode", exports="fabric_clock_hz rust_layout"),
    :sparse => _keys(specification=_SEARCH_SPEC, design=_SEARCH, quantization="coeff_format sparsity",
        exports="fabric_clock_hz rust_layout rtl_architecture module_name"),
    :phase_policy => _keys(
        specification=_LOWPASS * _CURVE * _GAIN_LIMITS * "phase target_delay_samples parametric_eq preamp_db align_band_hz " *
                      "measurement.file measurement.phase_unit",
        design=_DIRECT * "eq_policy", quantization="coeff_format", exports=_FPGA * "rust_layout"),
    :adjoint_grad => _keys(
        specification=_CURVE * _TIME_LIMITS * _GAIN_LIMITS * "schroeder_hz max_modal_boost_db excursion_hpf_hz " *
                      "measurement.files measurement.weights measurement.synthetic_positions measurement.min_coherence",
        design=_DIRECT * "phase_mode n_fft n_outer iterations spatial_variance_weight peak_anchor_index",
        quantization="coeff_format", exports="rust_layout"),
    :convex_socp => _keys(specification=_LOWPASS * "target_delay_samples", design=_DIRECT * "pb_weight sb_weight",
        quantization=_FORMATS, exports=_FPGA * "rust_layout"),
    :milp => _keys(specification=_LOWPASS, design=_DIRECT * "pb_weight sb_weight time_limit_s",
        quantization=_FORMATS, exports=_FPGA * "rust_layout"),
    :csd_local_search => _keys(specification=_LOWPASS, design=_DIRECT * "pb_weight sb_weight max_spt",
        quantization=_FORMATS, exports=_FPGA * "rust_layout"),
    :convex_autocorr => _keys(specification=_LOWPASS, design=_DIRECT * "intersample_eps",
        quantization=_FORMATS, exports=_FPGA * "rust_layout"),
    :wls_qr => _keys(specification=_LOWPASS, design=_DIRECT * "pb_weight sb_weight irls_iters lp",
        quantization=_FORMATS, exports=_FPGA * "rust_layout"),
    :iir => _keys(
        specification=_CURVE * _GAIN_LIMITS * "max_erb_rms_error_db parametric_eq preamp_db rew_filters_file measurement.file",
        design="method n_grid parametrization n_sections minimum_phase r_max phase_weight iterations n_starts",
        quantization="coeff_format fixed_point_state_audit"),
    :cic_comp => _keys(specification=_EDGES * "min_stopband_atten_db output_sample_rate_hz cic",
        design="topology n_taps pb_weight sb_weight",
        quantization=_FORMATS, exports=_FPGA * "rust_layout"),
    :half_band => _keys(specification="passband_edge min_stopband_atten_db max_passband_ripple_db output_sample_rate_hz",
        design="topology n_taps", quantization=_FORMATS, exports=_FPGA * "rust_layout"),
    :narrowband => _keys(specification=_LOWPASS, design="topology delta_p delta_s interpolation_factor",
        quantization=_FORMATS, exports=_FPGA * "rust_layout"),
    :rational_sinc => _keys(specification="output_sample_rate_hz interp_factor decim_factor min_stopband_atten_db",
        design="topology window.kind transition_ratio taps_per_phase", quantization=_FORMATS, exports=_FPGA * "rust_layout"),
    :multistage => _keys(specification="direction rate_factor min_stopband_atten_db", design="topology",
        quantization="coeff_format", exports="rust_layout"),
    :farrow => _keys(specification="output_sample_rate_hz passband_edge max_imaging_db",
        design="method n_taps farrow_degree farrow_n_images", quantization=_FORMATS, exports=_FPGA * "rust_layout"),
    :lagrange_farrow => _keys(specification="output_sample_rate_hz passband_edge", design="method farrow_degree farrow_n_images",
        quantization=_FORMATS, exports=_FPGA * "rust_layout"),
    :allpass => _keys(specification="target_delay_samples passband_edge", design="method order"),
    :omoms5 => _keys(design="method"),
    :warped => _keys(specification=_CURVE * _GAIN_LIMITS * "max_erb_rms_error_db parametric_eq preamp_db measurement.file",
        design="n_taps lambda phase_mode use_wls_qr n_grid", quantization="coeff_format lambda_format"),
    :workbench => _keys(
        specification=_BAND * "preamp_db rew_filters_file target_sample_rates_hz max_group_delay_ms max_induced_gd_ms " *
                      "parametric_eq parametric_phase crossovers allpass_sections linkwitz_transforms " *
                      "measurement.file measurement.min_coherence measurement.max_phase_std_deg " *
                      join("measurement." .* ("ir_channel", "ir_gate_left_ms", "ir_gate_right_ms", "coherence_transition",
                          "coherence_model", "coherence_n_averages", "excess_phase_bulk_delay_ms", "excess_phase_alpha",
                          "excess_phase_fdw_cycles"), " "),
        design="method n_taps auto_taps auto_fft f_res_hz window", quantization="coeff_format", exports="rust_layout"),
    :multiway => _keys(specification=_BAND * "multiway_crossover max_sum_ripple_db",
        design="method n_taps n_fft phase_mode window.kind window.beta window.alpha", quantization="coeff_format",
        exports="rust_layout"),
)

# Route => options without which there is nothing to design
const _LOWPASS_NEEDS = ("specification.passband_edge", "specification.stopband_edge", "design.n_taps")
const _REQUIRED = Dict{Symbol, Tuple{Vararg{String}}}(
    :convex_socp => (_LOWPASS_NEEDS..., "specification.target_delay_samples"),
    :milp => _LOWPASS_NEEDS, :csd_local_search => _LOWPASS_NEEDS, :convex_autocorr => _LOWPASS_NEEDS, :wls_qr => _LOWPASS_NEEDS,
    :cic_comp => (_LOWPASS_NEEDS..., "specification.cic"),
    :half_band => ("specification.passband_edge", "design.n_taps"),
    :narrowband => ("specification.passband_edge", "specification.stopband_edge", "design.delta_p", "design.delta_s"),
    :rational_sinc => ("specification.output_sample_rate_hz",),
    :farrow => ("specification.passband_edge", "specification.output_sample_rate_hz", "design.n_taps", "design.farrow_degree"),
)

# Coefficient format of the routes that do not use Q1.23 when the recipe gives none, and of the searches that judge it
const _DEFAULT_COEFF = Dict(:sobol => "Q1.23", :sparse => "Q1.23", :milp => "Q1.15", :csd_local_search => "Q1.15",
    :cic_comp => "Q2.16", :half_band => "Q1.17", :farrow => "Q5.23", :lagrange_farrow => "Q5.23", :workbench => "Q4.20")

const _METHODS = Dict(
    "FIR_SYNTHESIS" => ("auto", "sobol_qmc", "sobol_refine", "adjoint_grad", "convex_socp", "convex_lp", "kyp_sdp", "wls_qr",
        "remez", "milp", "csd_local_search"),
    "IIR_SYNTHESIS" => ("auto", "adjoint_grad"),
    "FRACTIONAL_DELAY" => ("modified_farrow", "transposed_farrow", "lagrange_farrow", "thiran_allpass", "wls_allpass", "omoms5"),
    "ACOUSTIC_WORKBENCH" => ("auto", "windowed", "iterative_wls_irls", "minphase_kolmogorov", "minphase_dhct"),
)

# Options of [specification.phase] that only some policies read
const PHASE_POLICIES = ("linear", "minimum", "maximum", "natural", "mixed_tfs", "apodizing", "low_delay")
const _PHASE_OPTIONS = Dict("minimum" => ("pd_lift_db",), "maximum" => ("pd_lift_db",), "natural" => ("pd_lift_db",),
    "mixed_tfs" => ("tfs_transition_hz", "blend_alpha"), "apodizing" => ("apodizing_rolloff",))

function _recipe_route(workflow::String, d::AbstractDict, method::String)::Symbol
    spec, des = d["specification"], d["design"]
    if workflow == "MULTIRATE_FIR"
        topo = String(_req(des, "topology", "design"))
        return topo in ("auto", "ifir", "frm") ? :narrowband : Symbol(topo)
    elseif workflow == "FRACTIONAL_DELAY"
        return method in ("modified_farrow", "transposed_farrow") ? :farrow : endswith(method, "allpass") ? :allpass : Symbol(method)
    elseif workflow == "ACOUSTIC_WORKBENCH"
        return haskey(spec, "multiway_crossover") ? :multiway : :workbench
    elseif workflow != "FIR_SYNTHESIS"
        return workflow == "IIR_SYNTHESIS" ? :iir : :warped
    end
    haskey(spec, "phase") && return :phase_policy
    dense = get(_block(d["quantization"], "sparsity"), "mode", "none") == "none"
    method in ("sobol_qmc", "sobol_refine") && return dense ? :sobol : :sparse
    method in ("convex_lp", "kyp_sdp") && return :convex_autocorr
    method == "remez" && throw(ArgumentError("[design].method = \"remez\" needs [specification.phase]"))
    return Symbol(method)
end

function _check_required_options(d::AbstractDict, route::Symbol, label::AbstractString)
    missed = String["[$b].$k" for (b, k) in split.(get(_REQUIRED, route, ()), ".") if !haskey(d[b], k)]
    route === :adjoint_grad && !any(k -> haskey(_block(d["specification"], "measurement"), k), ("files", "synthetic_positions")) &&
        push!(missed, "[specification.measurement].files")
    isempty(missed) || throw(ArgumentError("$label needs $(join(missed, ", "))"))
end

function _refuse_unused_options(d::AbstractDict, route::Symbol, label::AbstractString)
    used = get(RECIPE_ROUTES, route, nothing)
    used === nothing && throw(ArgumentError("Unsupported design: $label ($route)"))
    unused = String[]
    for b in RECIPE_BLOCKS, (k, v) in d[b]
        k in used[b] && continue
        if v isa AbstractDict && any(startswith("$k."), used[b])
            append!(unused, ("[$b.$k].$s" for s in keys(v) if !("$k.$s" in used[b])))
        else
            push!(unused, "[$b].$k")
        end
    end
    isempty(unused) || throw(ArgumentError("$label does not use $(join(sort!(unused), ", ")). " *
        "Remove what does not apply, or choose another method in [design]"))
end
