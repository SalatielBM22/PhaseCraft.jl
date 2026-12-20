# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module RecipeRunner

using JSON3
using LinearAlgebra
using Printf
using Random
using Statistics
using TOML
using WAV
using ..Spec
using ..SpectralFFTL
using ..Synthesis
using ..MCDM
using ..OptimizationMOO
using ..SparseConvexFIR
using ..MetrologyExport
using ..PlotsABNT
using ..Contracts: CodegenTargetFormat, CODEGEN_RUST_COEFFS, CODEGEN_RUST_FIR, CODEGEN_RUST_FIR_DS32,
    CODEGEN_SV_PKG, CODEGEN_SV_FIR, CODEGEN_AMARANTH_COEFFS, CODEGEN_AMARANTH_FIR,
    REPHASE_WAV_F32, REPHASE_WAV_F64, REPHASE_TXT_ASCII
using ..AcousticImporters: load_measurement_auto, load_wav_measurement, load_rew_filters
using ..ParametricEQ: EQGainAlgorithm, EQ_CONSTANT_Q, EQ_PROPORTIONAL_Q, EQ_CONSTANT_SHAPE, EQ_RAISED_COSINE,
    EQBandKind, BAND_PEAKING, BAND_LOW_SHELF, BAND_HIGH_SHELF, BAND_NOTCH, BAND_TILT, ParametricEQBand
using ..ParametricPhaseEQ: PhaseBandKind, PHASE_BELL, PHASE_SHELF, GROUP_DELAY_BELL, ParametricPhaseBand
using ..CrossoversAndPhase: CrossoverSpec, AllpassSection, LinkwitzTransformSpec
using ..ParametricWorkbench: WorkbenchSpec, compile_parametric_workbench, workbench_to_manifest_v0
using ..AutoPlanner: AutoPlanConfig, estimate_auto_f_res, plan_filter_dimensions, compile_multirate_set
using ..ManifestV0Exporter: write_manifest_v0
using ..CodegenCommon: validate_spdx_license, sanitize_snake_ident
using ..ExportGate: export_codegen_bundle, export_rephase_bundle
using ..GlobalExporter: canonicalize_export_targets, check_export_capabilities, export_global_targets

export load_recipe_dict,
    parse_recipe_codegen_config,
    build_spec_from_recipe,
    emit_manifest_v0_bundle,
    estimate_dsp_slices,
    CANONICAL_WORKFLOWS,
    LEGACY_WORKFLOW_ALIASES,
    normalize_recipe,
    validate_solver_feasibility,
    list_workflows,
    validate_recipe,
    run_recipe

include("RecipeNormalizer.jl")
include("MultirateRecipeHandlers.jl")
include("InterpolatorRecipeHandlers.jl")
include("AdvancedRecipeHandlers.jl")
include("ExtendedRecipeHandlers.jl")
include("PhasePolicyHandler.jl")

"""
    load_recipe_dict(path::AbstractString) -> Dict{String, Any}

Load a declarative TOML or JSON compiler recipe conforming to `spec/compiler-recipe.schema.json`.
"""
function load_recipe_dict(path::AbstractString)::Dict{String, Any}
    isfile(path) || throw(ArgumentError("Recipe file not found: $path"))
    if endswith(lowercase(path), ".json")
        return JSON3.read(read(path, String), Dict{String, Any})
    else
        return TOML.parsefile(path)
    end
end

"""
    build_spec_from_recipe(recipe::AbstractDict, base_dir::AbstractString) -> FIRDesignSpec

Construct a validated `FIRDesignSpec` from a declarative recipe, applying optional phase-unit
conversion (`deg` -> `rad`) and level alignment over `align_band_hz`.
"""
function build_spec_from_recipe(
    recipe::AbstractDict,
    base_dir::AbstractString,
)::FIRDesignSpec
    # Map Q1.17 / Q1.15 recipe quantization to Q1.23 for Spec HardConstraints while sparse solver uses Q1.17
    d = Dict{String, Any}(String(k) => v for (k, v) in recipe)
    if haskey(d, "constraints") && d["constraints"] isa AbstractDict
        c_copy = Dict{String, Any}(String(k) => v for (k, v) in d["constraints"])
        q = uppercase(String(get(c_copy, "quantization", "Q1.23")))
        if q in ("Q1.15", "Q1.17")
            c_copy["quantization"] = "Q1.23"
        end
        d["constraints"] = c_copy
    end

    spec = Spec._build_spec_from_dict(d, base_dir)

    # Optional phase unit conversion (deg -> rad) for measured CSV files
    meas = spec.measured
    if lowercase(String(get(recipe, "measured_phase_unit", "rad"))) == "deg" && meas.phase_rad !== nothing
        meas = FrequencyResponse(meas.freqs_hz, meas.mag_db, meas.phase_rad .* (π / 180.0))
    end

    # Optional level alignment of target curve over align_band_hz = [f_lo, f_hi]
    targ = spec.target
    if haskey(recipe, "align_band_hz")
        ab = recipe["align_band_hz"]
        length(ab) == 2 || throw(ArgumentError("align_band_hz must have 2 elements [f_lo, f_hi]"))
        f_ref = exp.(range(log(Float64(ab[1])), log(Float64(ab[2])); length=128))
        m_ref = makima_interp(meas.freqs_hz, meas.mag_db, f_ref)
        t_ref = makima_interp(targ.freqs_hz, targ.mag_db, f_ref)
        off_db = mean(t_ref .- m_ref)
        targ = FrequencyResponse(targ.freqs_hz, targ.mag_db .- off_db, targ.phase_rad)
    end

    return FIRDesignSpec(
        spec.name,
        meas,
        targ,
        spec.constraints,
        spec.eq_policy,
        spec.phase_classes,
        spec.seed,
    )
end

"""
    parse_recipe_codegen_config(recipe::AbstractDict) -> (targets::Vector{CodegenTargetFormat}, spdx_license::String)

Parse optional additive `fpga_export.codegen_targets` and `fpga_export.codegen_spdx_license`
fields from a declarative TOML/JSON recipe (`spec/compiler-recipe.schema.json`).
"""
function parse_recipe_codegen_config(recipe::AbstractDict)::Tuple{Vector{CodegenTargetFormat}, String}
    fpga_cfg = get(recipe, "fpga_export", Dict{String, Any}())
    spdx = validate_spdx_license(String(get(fpga_cfg, "codegen_spdx_license", "MPL-2.0")))
    raw_targets = get(fpga_cfg, "codegen_targets", String[])
    target_map = Dict{String, CodegenTargetFormat}(
        "RUST_COEFFS" => CODEGEN_RUST_COEFFS,
        "RUST_FIR" => CODEGEN_RUST_FIR,
        "RUST_FIR_DS32" => CODEGEN_RUST_FIR_DS32,
        "SV_PKG" => CODEGEN_SV_PKG,
        "SV_FIR" => CODEGEN_SV_FIR,
        "AMARANTH_COEFFS" => CODEGEN_AMARANTH_COEFFS,
        "AMARANTH_FIR" => CODEGEN_AMARANTH_FIR,
    )
    targets = CodegenTargetFormat[]
    for raw in raw_targets
        k = uppercase(String(raw))
        haskey(target_map, k) || throw(ArgumentError("Unsupported codegen_targets entry '$raw'"))
        push!(targets, target_map[k])
    end
    return targets, spdx
end

function _run_sparse_fpga_recipe(
    recipe::AbstractDict,
    spec::FIRDesignSpec,
    out_dir::AbstractString;
    render_plots::Bool=true,
)
    mkpath(out_dir)
    opt = get(recipe, "optimizer", Dict{String, Any}())
    sol_d = get(recipe, "solver", Dict{String, Any}())
    alg = Symbol(uppercase(String(get(opt, "algorithm", get(sol_d, "algorithm", "SOBOL_QMC")))))
    pop_size = Int(get(opt, "pop_size", get(sol_d, "pop_size", 36)))
    f_calls_limit = Int(get(opt, "f_calls_limit", get(sol_d, "f_calls_limit", 360)))
    w_raw = get(opt, "mcdm_weights", [0.30, 0.30, 0.25, 0.15])
    mcdm_weights = Float64[Float64(v) for v in w_raw]

    moo = run_sparse_fpga_moo(
        spec;
        algorithm=alg,
        pop_size=pop_size,
        f_calls_limit=f_calls_limit,
        seed=spec.seed,
        mcdm_weights=mcdm_weights,
    )
    w = moo.winner
    sp = w.sparse
    pz = compute_fir_zeros_and_poles(sp.taps_q17)

    n_fft_bf = next_pow2(max(sp.n_taps_effective, 256))
    ws_bf = SpectralWorkspace(n_fft_bf)
    padded = zeros(Float64, n_fft_bf)
    padded[1:length(sp.taps_q17)] .= sp.taps_q17
    H_f64_bf = eval_freq_response!(Vector{ComplexF64}(undef, ws_bf.n_rfft), ws_bf, sp.taps_q17)
    H_bf = bigfloat_fft_oracle(padded; bits=256)
    H_ref = ComplexF64.(H_bf[1:(ws_bf.n_rfft)])
    bf_rel_err = norm(H_f64_bf .- H_ref) / max(norm(H_ref), 1e-30)

    fpga_cfg = get(recipe, "fpga_export", Dict{String, Any}())
    exp_cfg = get(recipe, "export", Dict{String, Any}())
    arch = uppercase(String(get(exp_cfg, "fpga_arch", get(fpga_cfg, "architecture", "PARALLEL"))))
    mod_name = String(get(exp_cfg, "module_name", get(fpga_cfg, "module_name", "$(spec.name)_fir")))
    legacy_alias = get(recipe, "legacy_alias", nothing)
    exp_targets = String.(get(exp_cfg, "targets", String[]))
    want_sv = legacy_alias == "SPARSE_FPGA_MOO" || ("systemverilog" in lowercase.(exp_targets))
    sv_path = ""
    if want_sv
        sv_path = joinpath(out_dir, "$(mod_name).sv")
        arch == "TDM" ? export_fpga_sv_sparse_fir_tdm(sp, sv_path; module_name=mod_name) :
            export_fpga_sv_sparse_fir(sp, sv_path; module_name=mod_name)
    end

    stem = spec.name
    fs = spec.constraints.fs_hz
    wav_f64 = joinpath(out_dir, "$(stem)_f64.wav")
    wavwrite(reshape(sp.taps_q17, :, 1), wav_f64; Fs=Int(round(fs)), nbits=64, compression=WAVE_FORMAT_IEEE_FLOAT)
    wav_f32 = ""
    if Bool(get(fpga_cfg, "emit_wav_f32", true))
        wav_f32 = joinpath(out_dir, "$(stem)_f32.wav")
        wavwrite(reshape(Float32.(sp.taps_q17), :, 1), wav_f32; Fs=Int(round(fs)), nbits=32, compression=WAVE_FORMAT_IEEE_FLOAT)
    end

    coeff_csv = joinpath(out_dir, "$(stem)_coefficients.csv")
    open(coeff_csv, "w") do io
        println(io, "tap_index,h_f64,h_q17,q17_int,active_fpga_mac")
        for i in 1:sp.n_taps_effective
            act = sp.q17_ints[i] != Int32(0) ? 1 : 0
            @printf(io, "%d,%.15e,%.15e,%d,%d\n", i - 1, sp.taps_f64[i], sp.taps_q17[i], sp.q17_ints[i], act)
        end
    end

    summary = Dict{String, Any}(
        "name" => stem, "workflow" => "FIR_SYNTHESIS", "canonical_workflow" => "FIR_SYNTHESIS",
        "legacy_alias" => legacy_alias, "solver_method" => "sobol_qmc",
        "sparsity_mode" => String(get(get(recipe, "representation", Dict{String, Any}())["sparsity"], "mode", "threshold_reopt")),
        "architecture" => arch, "fs_hz" => fs, "seed" => Int(spec.seed), "feasible" => w.feasible,
        "erb_rms_db" => abnt_round(w.erb_rms_err_db, 4), "max_gd_ms" => abnt_round(w.max_gd_ms, 4),
        "true_peak_dbtp" => abnt_round(w.true_peak_dbtp, 3), "n_nominal" => sp.n_taps_nominal,
        "n_eff" => sp.n_taps_effective, "n_active" => sp.n_active_taps,
        "mac_reduction_pct" => abnt_round(sp.mac_reduction_pct, 2),
        "acc_bits_required" => sp.acc_bits_required, "bigfloat_rel_err" => bf_rel_err,
        "schur_status" => String(pz.schur_status), "hypervolume" => abnt_round(moo.hypervolume, 4),
    )
    json_path = joinpath(out_dir, "$(stem)_metrology.json")
    open(io -> JSON3.pretty(io, summary), json_path, "w")
    tgts, spdx = parse_recipe_codegen_config(recipe)
    need_mf = Bool(get(fpga_cfg, "emit_manifest_v0", false)) || !isempty(tgts) || !isempty(exp_targets)
    mf = need_mf ? _emit_sparse_manifest(recipe, sp, w, fs, out_dir, tgts, spdx) : nothing
    ret = (
        workflow="FIR_SYNTHESIS", canonical_workflow="FIR_SYNTHESIS", legacy_alias=legacy_alias,
        spec=spec, moo=moo, pole_zero=pz, bigfloat_rel_err=bf_rel_err, sv_path=sv_path,
        wav_f64=wav_f64, wav_f32=wav_f32, coeff_csv=coeff_csv, json_path=json_path, summary=summary,
        manifest=mf === nothing ? nothing : mf.manifest,
        manifest_path=mf === nothing ? nothing : mf.manifest_path,
        codegen=mf === nothing ? nothing : mf.codegen,
    )
    gx = mf === nothing ? nothing : _apply_global_export(recipe, ret, out_dir; stem=stem, ir_class=:fir_single,
        spdx=spdx, fs_hz=fs, manifest=mf.manifest, recipe_result=ret)
    return merge(ret, (global_exports=gx,))
end

# Recipe `parametric_eq` array -> ParametricEQBand (shared by PARAMETRIC_WORKBENCH and DIFF_IIR_BIQUADS)
function _parse_eq_bands(recipe::AbstractDict)::Vector{ParametricEQBand}
    kind_map = Dict("peaking" => BAND_PEAKING, "low_shelf" => BAND_LOW_SHELF, "high_shelf" => BAND_HIGH_SHELF, "notch" => BAND_NOTCH, "tilt" => BAND_TILT)
    alg_map = Dict("constant_q" => EQ_CONSTANT_Q, "proportional_q" => EQ_PROPORTIONAL_Q, "constant_shape" => EQ_CONSTANT_SHAPE, "raised_cosine" => EQ_RAISED_COSINE)
    return ParametricEQBand[
        ParametricEQBand(
            kind_map[lowercase(String(b["kind"]))], b["fc_hz"], b["gain_db"], get(b, "q", 1.0 / sqrt(2.0));
            algorithm=alg_map[lowercase(String(get(b, "algorithm", "constant_q")))],
            phase_mode=Symbol(lowercase(String(get(b, "phase_mode", "minimum")))),
            enabled=Bool(get(b, "enabled", true)),
        ) for b in get(recipe, "parametric_eq", Any[])
    ]
end

# Recipe `parametric_phase` array -> ParametricPhaseBand (pure-phase EQ, |H| == 1)
function _parse_phase_bands(recipe::AbstractDict)::Vector{ParametricPhaseBand}
    kind_map = Dict("phase_bell" => PHASE_BELL, "phase_shelf" => PHASE_SHELF, "group_delay_bell" => GROUP_DELAY_BELL)
    return ParametricPhaseBand[
        ParametricPhaseBand(
            kind_map[lowercase(String(b["kind"]))], b["fc_hz"];
            phase_deg=get(b, "phase_deg", 0.0),
            delay_ms=get(b, "delay_ms", 0.0),
            q=get(b, "q", 1.0 / sqrt(2.0)),
            shape=Symbol(lowercase(String(get(b, "shape", "raised_cosine")))),
            enabled=Bool(get(b, "enabled", true)),
        ) for b in get(recipe, "parametric_phase", Any[])
    ]
end

function _run_parametric_workbench_recipe(
    recipe::AbstractDict,
    base_dir::AbstractString,
    out_dir::AbstractString,
)
    mkpath(out_dir)
    name = String(get(recipe, "name", "rephase_workbench"))
    c_dict = get(recipe, "constraints", Dict{String, Any}())
    fs_hz = Float64(get(c_dict, "fs_hz", 48_000.0))
    n_taps = Int(get(recipe, "n_taps", 1025))
    ph_d = get(recipe, "phase", nothing)
    ph_pol = ph_d isa AbstractDict ? lowercase(String(get(ph_d, "policy", ""))) : ""
    raw_sm = lowercase(String(get(recipe, "synthesis_method", "windowed")))
    synth_m = if !haskey(recipe, "synthesis_method") && ph_pol in ("minimum", "natural")
        :minphase_kolmogorov
    else
        Symbol(raw_sm)
    end
    win_cfg = get(recipe, "window", Dict{String, Any}())
    win_kind = Symbol(lowercase(String(get(win_cfg, "kind", "albrecht_6"))))

    meas_f = get(recipe, "measurement_file", nothing)
    meas = if meas_f !== nothing && !isempty(String(meas_f))
        mp = isabspath(String(meas_f)) ? String(meas_f) : joinpath(base_dir, String(meas_f))
        if endswith(lowercase(mp), ".wav")
            load_wav_measurement(mp; channel=Int(get(recipe, "ir_channel", 1)),
                gate_left_ms=get(recipe, "ir_gate_left_ms", nothing),
                gate_right_ms=get(recipe, "ir_gate_right_ms", nothing)).record
        else
            load_measurement_auto(mp)
        end
    else
        nothing
    end
    rew_f = get(recipe, "rew_filters_file", nothing)
    rew_bank = (rew_f !== nothing && !isempty(String(rew_f))) ?
        load_rew_filters(isabspath(String(rew_f)) ? String(rew_f) : joinpath(base_dir, String(rew_f))) : nothing

    eq_bands = _parse_eq_bands(recipe)
    phase_bands = _parse_phase_bands(recipe)
    xos = CrossoverSpec[
        CrossoverSpec(
            Symbol(lowercase(String(x["family"]))), Symbol(lowercase(String(x["pass_type"]))),
            Int(x["order"]), x["fc_hz"];
            fc_high_hz=get(x, "fc_high_hz", nothing),
            phase_mode=Symbol(lowercase(String(get(x, "phase_mode", "linear")))),
            hk_ratio=get(x, "hk_ratio", 1.5), hk_atten_db=get(x, "hk_atten_db", -6.0),
        ) for x in get(recipe, "crossovers", Any[])
    ]
    aps = AllpassSection[
        AllpassSection(Int(a["order"]), a["fc_hz"]; q=get(a, "q", 1.0 / sqrt(2.0)), invert_phase=Bool(get(a, "invert_phase", false)))
        for a in get(recipe, "allpass_sections", Any[])
    ]
    lts = LinkwitzTransformSpec[
        LinkwitzTransformSpec(
            l["f0_hz"], l["q0"], l["fp_hz"], l["qp"];
            phase_mode=Symbol(lowercase(String(get(l, "phase_mode", "minimum")))),
            max_boost_db=Float64(get(l, "max_boost_db", 18.0)),
            clamp_boost=Bool(get(l, "clamp_boost", false)),
        ) for l in get(recipe, "linkwitz_transforms", Any[])
    ]

    wb_kw = (; fs_hz=fs_hz, synthesis_method=synth_m, window_kind=win_kind,
        window_beta=Float64(get(win_cfg, "beta", 6.5)),
        window_atten_db=Float64(get(win_cfg, "atten_db", 70.0)),
        window_alpha=Float64(get(win_cfg, "alpha", 0.5)),
        window_nw=Float64(get(win_cfg, "nw", 3.0)),
        preamp_db=Float64(get(recipe, "preamp_db", 0.0)),
        measurement=meas, rew_filters=rew_bank, eq_bands=eq_bands, phase_bands=phase_bands,
        crossovers=xos, linkwitz_transforms=lts, allpass_sections=aps,
        min_coherence=Float64(get(recipe, "min_coherence", 0.80)),
        coherence_transition=Float64(get(recipe, "coherence_transition", 0.10)),
        coherence_model=Symbol(lowercase(String(get(recipe, "coherence_model", "raised_cosine")))),
        coherence_n_averages=Int(get(recipe, "coherence_n_averages", 16)),
        max_phase_std_deg=Float64(get(recipe, "max_phase_std_deg", 10.0)),
        max_induced_gd_ms=get(recipe, "max_induced_gd_ms", nothing),
        excess_phase_bulk_delay_ms=get(recipe, "excess_phase_bulk_delay_ms", nothing),
        excess_phase_alpha=Float64(get(recipe, "excess_phase_alpha", 0.75)),
        excess_phase_fdw_cycles=get(recipe, "excess_phase_fdw_cycles", 6.0),
        band_low_hz=Float64(get(c_dict, "band_low_hz", 20.0)),
        band_high_hz=get(c_dict, "band_high_hz", nothing),
        seed=UInt64(get(recipe, "seed", 20260401)),
    )
    wb = WorkbenchSpec(name; wb_kw..., n_taps=n_taps)
    # Contract-driven sizing is opt-in: recipes without these keys compile exactly as before
    gd_ms = get(c_dict, "max_group_delay_ms", nothing)
    ap = AutoPlanConfig(; f_res_hz=get(recipe, "f_res_hz", nothing), max_group_delay_ms=gd_ms)
    plan = nothing
    if Bool(get(recipe, "auto_taps", false)) || Bool(get(recipe, "auto_fft", false))
        f_res = ap.f_res_hz === nothing ? estimate_auto_f_res(wb; config=ap) : ap.f_res_hz
        plan = plan_filter_dimensions(fs_hz; f_res_hz=f_res, window_kind=win_kind, window_beta=wb.window_beta,
            phase_mode=synth_m in (:minphase_kolmogorov, :minphase_dhct) ? :minimum : :linear, max_group_delay_ms=gd_ms, config=ap)
        wb = WorkbenchSpec(name; wb_kw...,
            n_taps=Bool(get(recipe, "auto_taps", false)) ? plan.recommended_n_taps : n_taps,
            n_fft=Bool(get(recipe, "auto_fft", false)) ? plan.recommended_n_fft : 0,
            synthesis_method=plan.escalate_to_minphase ? :minphase_kolmogorov : synth_m)
    end
    res = compile_parametric_workbench(wb)
    scope = uppercase(String(get(recipe, "projectScope", "SHARED")))
    tgts, spdx = parse_recipe_codegen_config(recipe)
    function emit(r, stem)
        m = workbench_to_manifest_v0(r; manifest_id="$(stem)_v0", project_scope=scope)
        p = write_manifest_v0(joinpath(out_dir, "$(stem).manifest.json"), m)
        rp = export_rephase_bundle(m, out_dir, stem; formats=(REPHASE_WAV_F32, REPHASE_WAV_F64, REPHASE_TXT_ASCII))
        cg = isempty(tgts) ? nothing : export_codegen_bundle(m, out_dir, stem; targets=tgts, spdx_license=spdx)
        return (manifest=m, manifest_path=p, rephase=rp, codegen=cg)
    end
    main = emit(res, name)
    rates = get(recipe, "target_sample_rates_hz", nothing)
    rate_set = rates === nothing ? nothing : map(compile_multirate_set(wb, Float64.(rates); auto_plan=ap)) do e
        merge((fs_hz=e.fs_hz, plan=e.plan, result=e.result), emit(e.result, "$(name)_$(round(Int, e.fs_hz))hz"))
    end
    ret = (workflow="ACOUSTIC_WORKBENCH", canonical_workflow="ACOUSTIC_WORKBENCH",
        legacy_alias=get(recipe, "legacy_alias", nothing), ways=1,
        phase_policy=isempty(ph_pol) ? nothing : ph_pol,
        result=res, manifest=main.manifest, manifest_path=main.manifest_path,
        rephase=main.rephase, codegen=main.codegen, auto_plan=plan, rate_set=rate_set)
    gx = _apply_global_export(recipe, ret, out_dir; stem=name, ir_class=:fir_single, spdx=spdx,
        fs_hz=fs_hz, manifest=main.manifest, recipe_result=ret)
    return merge(ret, (global_exports=gx,))
end

"""
    run_recipe(recipe_path::AbstractString, out_dir::AbstractString; render_plots=true)

Execute a declarative TOML/JSON recipe (`spec/compiler-recipe.schema.json`) normalized onto the
6 canonical domain-contract workflows (preserving full backward compatibility for all 13 legacy aliases).
"""
function run_recipe(
    recipe_path::AbstractString,
    out_dir::AbstractString;
    render_plots::Bool=true,
)
    recipe = normalize_recipe(load_recipe_dict(recipe_path))
    workflow = String(recipe["canonical_workflow"])
    base_dir = dirname(abspath(recipe_path))
    tgts, spdx = parse_recipe_codegen_config(recipe)

    if workflow == "ACOUSTIC_WORKBENCH"
        if haskey(recipe, "multiway_crossover") || Int(get(recipe["spec"], "ways", 1)) >= 2
            return _run_multiway_recipe(recipe, base_dir, out_dir, tgts, spdx)
        end
        return _run_parametric_workbench_recipe(recipe, base_dir, out_dir)
    elseif haskey(_MULTIRATE_HANDLERS, workflow)
        return _MULTIRATE_HANDLERS[workflow](recipe, base_dir, out_dir, tgts, spdx)
    elseif haskey(_ADVANCED_HANDLERS, workflow)
        return _ADVANCED_HANDLERS[workflow](recipe, base_dir, out_dir, tgts, spdx)
    elseif haskey(_EXTENDED_HANDLERS, workflow)
        return _EXTENDED_HANDLERS[workflow](recipe, base_dir, out_dir, tgts, spdx)
    end

    # FIR_SYNTHESIS orthogonal dispatch by [phase] × solver.resolved_method × representation.sparsity.mode
    sm = String(recipe["solver"]["resolved_method"])
    sp_mode = lowercase(String(recipe["representation"]["sparsity"]["mode"]))
    if haskey(recipe, "phase") && sm != "adjoint_grad" && !(sm in ("milp", "csd_local_search"))
        return _run_phase_policy_fir_recipe(recipe, base_dir, out_dir, tgts, spdx)
    elseif sm == "adjoint_grad"
        return _run_diff_fir_recipe(recipe, base_dir, out_dir, tgts, spdx)
    elseif sm == "convex_socp"
        return _run_low_delay_recipe(recipe, base_dir, out_dir, tgts, spdx)
    elseif sm in ("milp", "csd_local_search")
        return _run_fwl_csd_recipe(recipe, base_dir, out_dir, tgts, spdx)
    end

    spec = build_spec_from_recipe(recipe, base_dir)
    if sp_mode != "none" || get(recipe, "legacy_alias", nothing) == "SPARSE_FPGA_MOO"
        return _run_sparse_fpga_recipe(recipe, spec, out_dir; render_plots=render_plots)
    end

    opt = get(recipe, "optimizer", Dict{String, Any}())
    alg = Symbol(uppercase(String(get(opt, "algorithm", get(recipe["solver"], "algorithm", "SOBOL_QMC")))))
    pop = Int(get(opt, "pop_size", get(recipe["solver"], "pop_size", 40)))
    evals = Int(get(opt, "f_calls_limit", get(recipe["solver"], "f_calls_limit", 320)))
    n_obj = Int(get(opt, "n_objectives", 3))
    moo = run_moo_compiler(
        spec; algorithm=alg, pop_size=pop, f_calls_limit=evals, n_objectives=n_obj, seed=spec.seed,
        spectral_backend=Symbol(lowercase(String(get(opt, "spectral_backend", "threads")))),
    )
    polish = nothing
    if Bool(get(recipe, "memetic_polish", false))
        polish = polish_pareto_winner(moo.winner, spec)
        polish.accepted && (moo = MOOResult((f == :winner ? polish.candidate : getfield(moo, f) for f in fieldnames(MOOResult))...))
    end
    n_fft_bf = next_pow2(max(length(moo.winner.taps_q), 256))
    ws_bf = SpectralWorkspace(n_fft_bf)
    padded = zeros(Float64, n_fft_bf)
    padded[1:length(moo.winner.taps_q)] .= moo.winner.taps_q
    H_f64 = eval_freq_response!(Vector{ComplexF64}(undef, ws_bf.n_rfft), ws_bf, moo.winner.taps_q)
    H_bf = bigfloat_fft_oracle(padded; bits=256)
    H_ref = ComplexF64.(H_bf[1:(ws_bf.n_rfft)])
    bf_rel_err = norm(H_f64 .- H_ref) / max(norm(H_ref), 1e-30)
    exports = export_all_artifacts(spec, moo, out_dir; stem=spec.name, bigfloat_rel_err=bf_rel_err)
    plots = render_plots ? generate_abnt_plots(spec, moo, out_dir; prefix=spec.name) : nothing
    return (workflow="FIR_SYNTHESIS", canonical_workflow="FIR_SYNTHESIS",
        legacy_alias=get(recipe, "legacy_alias", nothing), spec=spec, moo=moo, polish=polish,
        bigfloat_rel_err=bf_rel_err, exports=exports, plots=plots)
end

end # module RecipeRunner
