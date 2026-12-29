# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Included by RecipeRunner: FIR_SYNTHESIS (QMC, sparse FIR, low-delay SOCP, FWL/CSD,
# multipoint adjoint_grad) and IIR_SYNTHESIS (polar SOS / Cytomic TPT SVF + FP limit-cycle audit).

using ..ComplexSOCP: design_low_delay_fir_socp
using ..ConvexAutocorr: design_convex_minphase_fir
using ..CSDSearch: CSDFWLResult, design_fwl_auto
using ..SparseAndFWL: FWLMILPResult
using ..DiffFIRMultiPoint: SpatialObservation, DiffFIRContract, optimize_fir_multipoint_ddsp, diff_fir_to_manifest_v0
using ..DiffIIRBiquads: fit_sos_ddsp, certify_sos, export_sos_rust_const
using ..ParametricEQ: from_rew_filter_bank
using ..IIRFixedPointAudit: IIRFixedPointAuditResult, audit_iir_fixed_point

const _DIFF_FIR_KEYS = (:min_coherence, :schroeder_hz, :max_modal_boost_db, :spatial_variance_weight, :max_boost_db,
    :max_cut_db, :peak_anchor_index, :excursion_hpf_hz,
    :band_low_hz, :band_high_hz, :max_group_delay_ms, :max_preringing_db, :max_true_peak_dbtp)

const _RESPONSE_LIMITS = ("max_erb_rms_error_db", "max_group_delay_ms", "max_preringing_db", "max_true_peak_dbtp")

# Nothing is written when no candidate meets the recipe: a filter outside its specification is not a deliverable.
function _assert_design_limits(w, names)
    w.feasible && return nothing
    broken = ["$n (missed by $(abnt_round(g, 3)))" for (n, g) in zip(names, w.constraints) if g > 0.0]
    throw(ArgumentError("No design meets the recipe limits. Closest candidate fails: $(join(broken, ", ")). Relax these limits, " *
        "raise [design].n_max or increase the search budget ([design].f_calls_limit)"))
end

# The search measures attenuation from the mean passband gain, so that gain sets the absolute limit of the gate.
# Returns the certificate as a report entry; `nothing` when the band reaches Nyquist and leaves no stopband.
function _certify_search_stopband(h_q::Vector{Float64}, c, label)
    w_stop = 2π * stopband_start_hz(c) / c.fs_hz
    w_stop < π || return nothing
    ws = SpectralWorkspace(1 << 16)
    H = eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, h_q)
    gain = mean(20.0 * log10(max(abs(H[k]), 1e-12)) for k in eachindex(H)
        if c.band_low_hz <= (k - 1) * c.fs_hz / ws.n_fft <= c.band_high_hz)
    # The fine grid leaves almost no margin, so only a filter that really misses the limit is refused
    cb = certify_taps_continuous_stopband(h_q, [(w_stop, Float64(π))]; label=label,
        target_stopband_db=gain - c.min_stopband_atten_db, fail_closed=true, n_fft=1 << 18)
    return merge(_continuous_bound_report_dict(cb; certified_on="quantized_taps", gain=exp10(gain / 20.0)), Dict("mean_passband_gain_db" => gain))
end

function _emit_sparse_manifest(recipe::AbstractDict, sp, w, fs_hz::Float64, out_dir::AbstractString, targets, spdx, q_io)
    taps_int = sp.coeffs_int
    sym = taps_int == reverse(taps_int) ? "EVEN_SYMMETRIC" : "NONE"
    sc = certify_minphase_auto(sp.taps_q; bits=256)
    fs = round(Int, fs_hz)
    return emit_manifest_v0_bundle(
        recipe, out_dir, String(recipe["name"]); topology=sym == "NONE" ? "FIR_TRANSPOSED" : "FIR_SYMMETRIC_FOLDED",
        synthesis="SPARSE_REWEIGHTED_L1", fs_in=fs, fs_out=fs,
        q_in=q_io, q_coeff=sp.coeff_format, q_out=q_io,
        banks=[ManifestBankSpec("sparse_main", sym, taps_int)],
        ripple_db=w.max_band_err_db, atten_db=max(0.0, w.stopband_atten_db),
        schur_ref=sc.status == :strictly_minimum_phase ? sc.max_reflection_coeff : nothing,
        targets=targets, spdx=spdx,
    )
end

function _run_sparse_fir_recipe(recipe::AbstractDict, spec::FIRDesignSpec, out_dir::AbstractString; render_plots::Bool=true)
    rdes, rqnt, rexp = _block(recipe, "design"), _block(recipe, "quantization"), _block(recipe, "export")
    sparsity = rqnt["sparsity"]
    # FLOAT32, FLOAT64 and DS32 become integers before the search, so the filter that is judged is the one in every file
    q_coeff = _manifest_coeff_format(String(rqnt["coeff_format"]))
    q_io = haskey(rqnt, "input_format") ? _parse_qformat(String(rqnt["input_format"])) : default_sample_format(q_coeff)
    min_zeros = Float64(get(sparsity, "min_zeros", 0.0))
    threshold_db = haskey(sparsity, "threshold_db") ? Float64(sparsity["threshold_db"]) : nothing
    alg = Symbol(uppercase(rdes["resolved_method"]))
    pop_size = Int(get(rdes, "pop_size", 36))
    f_calls_limit = Int(get(rdes, "f_calls_limit", 360))
    mcdm_weights = Float64[Float64(v) for v in get(rdes, "mcdm_weights", [0.30, 0.30, 0.25, 0.15])]

    moo = run_sparse_fir_moo(spec; algorithm=alg, pop_size=pop_size, f_calls_limit=f_calls_limit,
        seed=spec.seed, mcdm_weights=mcdm_weights, coeff_format=q_coeff, min_zeros=min_zeros, threshold_db=threshold_db)
    w = moo.winner
    sp = w.sparse
    _assert_design_limits(w, (_RESPONSE_LIMITS..., "minimum length", "[quantization.sparsity].min_zeros", "min_stopband_atten_db"))
    cb = _certify_search_stopband(sp.taps_q, spec.constraints, "sparse FIR $(spec.name)")
    pz = compute_fir_zeros_and_poles(sp.taps_q)

    n_fft_bf = next_pow2(max(sp.n_taps_effective, 256))
    ws_bf = SpectralWorkspace(n_fft_bf)
    padded = zeros(Float64, n_fft_bf)
    padded[1:length(sp.taps_q)] .= sp.taps_q
    H_f64_bf = eval_freq_response!(Vector{ComplexF64}(undef, ws_bf.n_rfft), ws_bf, sp.taps_q)
    H_ref = ComplexF64.(bigfloat_fft_oracle(padded; bits=256)[1:(ws_bf.n_rfft)])
    bf_rel_err = norm(H_f64_bf .- H_ref) / max(norm(H_ref), 1e-30)

    arch = uppercase(String(get(rexp, "rtl_architecture", "PARALLEL")))
    mod_name = String(get(rexp, "module_name", sanitize_snake_ident("$(spec.name)_fir")))
    exp_targets = lowercase.(String.(get(rexp, "targets", String[])))
    fs = spec.constraints.fs_hz
    # The sparse emitter below writes the only RTL; the generic exporters would add a dense one under the same name
    generic = merge(recipe, Dict("export" => merge(rexp, Dict("targets" => filter(!=("systemverilog"), exp_targets)))))
    tgts, spdx = parse_recipe_codegen_config(generic)
    mf = !isempty(exp_targets) || haskey(rqnt, "output_quantizer") ? _emit_sparse_manifest(generic, sp, w, fs, out_dir, tgts, spdx, q_io) : nothing # its export gate runs first
    mkpath(out_dir)
    sv_path = ""
    if "systemverilog" in exp_targets
        sv_path = joinpath(out_dir, "$(mod_name).sv")
        arch == "TDM" ? export_sv_sparse_fir_tdm(sp, sv_path; module_name=mod_name, sample_format=q_io) :
            export_sv_sparse_fir(sp, sv_path; module_name=mod_name, sample_format=q_io)
    end

    stem = spec.name
    wav_f64 = only(write_impulse_file([sp.taps_q], fs, IMPULSE_WAV_F64, out_dir, stem))
    wav_f32 = "wav" in exp_targets ? only(write_impulse_file([sp.taps_q], fs, IMPULSE_WAV_F32, out_dir, stem)) : ""

    coeff_csv = joinpath(out_dir, "$(stem)_coefficients.csv")
    open(coeff_csv, "w") do io
        println(io, "tap_index,h_design,h_quantized,coeff_int,active")
        for i in 1:sp.n_taps_effective
            @printf(io, "%d,%.15e,%.15e,%d,%d\n", i - 1, sp.taps_f64[i], sp.taps_q[i], sp.coeffs_int[i], sp.coeffs_int[i] != 0 ? 1 : 0)
        end
    end

    summary = Dict{String, Any}(
        "name" => stem, "workflow" => "FIR_SYNTHESIS",
        "solver_method" => lowercase(String(alg)), "sparsity_mode" => String(sparsity["mode"]),
        "coeff_format" => String(rqnt["coeff_format"]), "manifest_coeff_format" => "Q$(q_coeff.int_bits).$(q_coeff.frac_bits)",
        "sample_format" => "Q$(q_io.int_bits).$(q_io.frac_bits)", "zero_fraction" => abnt_round(sp.zero_fraction, 4),
        "rtl_architecture" => isempty(sv_path) ? nothing : arch, "fs_hz" => fs, "seed" => Int(spec.seed), "feasible" => w.feasible,
        "erb_rms_db" => abnt_round(w.erb_rms_err_db, 4), "max_gd_ms" => abnt_round(w.max_gd_ms, 4),
        "true_peak_dbtp" => abnt_round(w.true_peak_dbtp, 3), "n_nominal" => sp.n_taps_nominal,
        "n_eff" => sp.n_taps_effective, "n_active" => sp.n_active_taps,
        "mac_reduction_pct" => abnt_round(sp.mac_reduction_pct, 2),
        "acc_bits_required" => compute_l1_acc_bits(q_io.total_bits, sum(abs ∘ big, sp.coeffs_int)), "bigfloat_rel_err" => bf_rel_err,
        "schur_status" => String(pz.schur_status), "hypervolume" => abnt_round(moo.hypervolume, 4),
        "continuous_post_quantization_bound" => cb,
    )
    json_path = _write_json(joinpath(out_dir, "$(stem)_metrology.json"), summary)
    ret = (
        workflow="FIR_SYNTHESIS",
        spec=spec, moo=moo, pole_zero=pz, bigfloat_rel_err=bf_rel_err, sv_path=sv_path,
        wav_f64=wav_f64, wav_f32=wav_f32, coeff_csv=coeff_csv, json_path=json_path, summary=summary,
        manifest=mf === nothing ? nothing : mf.manifest,
        manifest_path=mf === nothing ? nothing : mf.manifest_path,
        codegen=mf === nothing ? nothing : mf.codegen,
    )
    gx = mf === nothing ? nothing : _apply_global_export(generic, ret, out_dir; stem=stem, ir_class=:fir_single,
        spdx=spdx, fs_hz=fs, manifest=mf.manifest, recipe_result=ret)
    isempty(sv_path) || (gx = merge(something(gx, Dict{Symbol, Vector{String}}()), Dict(:systemverilog => [sv_path])))
    return merge(ret, (global_exports=gx,))
end

function _run_fir_moo_recipe(recipe::AbstractDict, spec::FIRDesignSpec, out_dir::AbstractString; render_plots::Bool=true)
    rdes, rqnt, rexp = _block(recipe, "design"), _block(recipe, "quantization"), _block(recipe, "export")
    render_plots && require_plot_renderer()
    alg = Symbol(uppercase(rdes["resolved_method"]))
    pop = Int(get(rdes, "pop_size", 40))
    evals = Int(get(rdes, "f_calls_limit", 320))
    n_obj = Int(get(rdes, "n_objectives", 3))
    moo = run_moo_compiler(
        spec; algorithm=alg, pop_size=pop, f_calls_limit=evals, n_objectives=n_obj, seed=spec.seed,
        spectral_backend=Symbol(lowercase(String(get(rdes, "spectral_backend", "threads")))),
        mcdm_weights=haskey(rdes, "mcdm_weights") ? Float64.(rdes["mcdm_weights"]) : nothing,
    )
    polish = nothing
    if Bool(get(rdes, "memetic_polish", false))
        polish = polish_pareto_winner(moo.winner, spec)
        polish.accepted && (moo = MOOResult((f == :winner ? polish.candidate : getfield(moo, f) for f in fieldnames(MOOResult))...))
    end
    _assert_design_limits(moo.winner, (_RESPONSE_LIMITS..., "min_stopband_atten_db"))
    cb = _certify_search_stopband(moo.winner.taps_q, spec.constraints, "quantized FIR $(spec.name)")
    n_fft_bf = next_pow2(max(length(moo.winner.taps_q), 256))
    ws_bf = SpectralWorkspace(n_fft_bf)
    padded = zeros(Float64, n_fft_bf)
    padded[1:length(moo.winner.taps_q)] .= moo.winner.taps_q
    H_f64 = eval_freq_response!(Vector{ComplexF64}(undef, ws_bf.n_rfft), ws_bf, moo.winner.taps_q)
    H_ref = ComplexF64.(bigfloat_fft_oracle(padded; bits=256)[1:(ws_bf.n_rfft)])
    bf_rel_err = norm(H_f64 .- H_ref) / max(norm(H_ref), 1e-30)
    raw_targets = get(rexp, "targets", String[])
    oq_cfg = get(rqnt, "output_quantizer", nothing)
    mf = nothing
    tgts, spdx = parse_recipe_codegen_config(recipe)
    if !isempty(raw_targets) || oq_cfg !== nothing # the manifest goes first: its export gate can still refuse the filter
        q_coeff = _manifest_coeff_format(String(rqnt["coeff_format"]))
        q_io = default_sample_format(q_coeff)
        taps_int = quantize_taps_to_int64(moo.winner.taps_q, q_coeff; saturate=true)
        sym = taps_int == reverse(taps_int) ? "EVEN_SYMMETRIC" : "NONE"
        # FLOAT32 and FLOAT64 taps are rounded again for the manifest: certify the integers that are delivered
        cb = _certify_search_stopband(_dequantize(taps_int, q_coeff), spec.constraints, "manifest of $(spec.name)")
        sc = certify_minphase_auto(_dequantize(taps_int, q_coeff); bits=256)
        fs_i = round(Int, spec.constraints.fs_hz)
        mf = emit_manifest_v0_bundle(
            recipe, out_dir, spec.name;
            topology=sym == "NONE" ? "FIR_TRANSPOSED" : "FIR_SYMMETRIC_FOLDED",
            synthesis="HOUSEHOLDER_QR_WLS", fs_in=fs_i, fs_out=fs_i,
            q_in=q_io, q_coeff=q_coeff, q_out=q_io,
            banks=[ManifestBankSpec("search_main", sym, taps_int)],
            ripple_db=moo.winner.max_band_err_db, atten_db=max(0.0, moo.winner.stopband_atten_db),
            schur_ref=sc.status == :strictly_minimum_phase ? sc.max_reflection_coeff : nothing,
            targets=tgts, spdx=spdx,
        )
    end
    exports = export_all_artifacts(spec, moo, out_dir; stem=spec.name, bigfloat_rel_err=bf_rel_err, continuous_bound=cb)
    plots = render_plots ? generate_abnt_plots(spec, moo, out_dir; prefix=spec.name) : nothing
    ret = (workflow="FIR_SYNTHESIS",
        spec=spec, moo=moo, polish=polish, bigfloat_rel_err=bf_rel_err, exports=exports, plots=plots)
    if mf !== nothing
        ret_m = merge(ret, (manifest=mf.manifest, manifest_path=mf.manifest_path, codegen=mf.codegen))
        gx = _apply_global_export(recipe, ret_m, out_dir; stem=spec.name, ir_class=:fir_single, spdx=spdx,
            fs_hz=spec.constraints.fs_hz, manifest=mf.manifest, sampled_ir=moo.winner.taps_q, recipe_result=ret_m)
        return merge(ret_m, (global_exports=gx,))
    end
    return merge(ret, (manifest=nothing, manifest_path=nothing, codegen=nothing, global_exports=nothing))
end

function _run_low_delay_recipe(recipe, base_dir, out_dir, targets, spdx)
    rspec, rdes, rqnt = _block(recipe, "specification"), _block(recipe, "design"), _block(recipe, "quantization")
    wp, ws = _edges(recipe)
    N = Int(_req(rdes, "n_taps", "design"))
    d = Float64(_req(rspec, "target_delay_samples", "specification"))
    r = design_low_delay_fir_socp(N, (wp, ws), d; pb_weight=Float64(get(rdes, "pb_weight", 1.0)), sb_weight=Float64(get(rdes, "sb_weight", 1.0)))
    q = _parse_qformat(get(rqnt, "coeff_format", "Q1.23"))
    taps_int = quantize_taps_to_int64(r.taps, q)
    h = _dequantize(taps_int, q)
    H(w, g) = sum(g(n) * h[n] * cis(-w * (n - 1)) for n in eachindex(h))
    gd_err = maximum(w -> abs(real(H(w, n -> n - 1) / H(w, _ -> 1)) - d), range(0.0, wp; length=256))
    rep = Dict{String, Any}("solver_method" => "convex_socp", "target_delay_samples" => d,
        "linear_phase_delay_samples" => (N - 1) / 2,
        "quantized_max_group_delay_err_samples" => gd_err, "design_max_group_delay_err_samples" => r.max_gd_err_samples,
        "design_max_phase_err_rad" => r.max_phase_err_rad, "socp_delta" => r.delta, "solver_status" => r.solver_status)
    return merge(_emit_lowpass(recipe, out_dir, targets, spdx, "FIR_SYNTHESIS", taps_int, q, wp, ws;
        synthesis="COMPLEX_SOCP_LOW_DELAY", report=rep), (design=r, solver_method="convex_socp"))
end

function _run_convex_autocorr_recipe(recipe, out_dir, targets, spdx, sm::String)
    rspec, rdes, rqnt = _block(recipe, "specification"), _block(recipe, "design"), _block(recipe, "quantization")
    wp, ws = _edges(recipe)
    n_taps = Int(_req(rdes, "n_taps", "design"))
    q = _parse_qformat(String(get(rqnt, "coeff_format", "Q1.23")))
    form = sm == "kyp_sdp" ? :kyp_sdp : :lp
    res = design_convex_minphase_fir(n_taps, wp, ws; formulation=form,
        # +-r is 2r peak to peak. The solver touches its limit on a grid; the 2 % leave room between the points and for rounding
        passband_ripple_db=0.49 * Float64(get(rspec, "max_passband_ripple_db", 0.5)),
        intersample_eps=Float64(get(rdes, "intersample_eps", form === :kyp_sdp ? 1e-7 : 1e-8)))
    taps_int = quantize_taps_to_int64(res.taps, q)
    sc = certify_minphase_auto(_dequantize(taps_int, q); bits=256)
    sr = sc.status == :strictly_minimum_phase ? sc.max_reflection_coeff : nothing
    rep = Dict{String, Any}("solver_method" => sm, "formulation" => String(form),
        "solver_status" => res.autocorr.status, "min_power_spectrum" => res.autocorr.min_spectrum_grid,
        "schur_cohn_status" => String(sc.status), "schur_cohn_max_k" => sr)
    return merge(_emit_lowpass(recipe, out_dir, targets, spdx, "FIR_SYNTHESIS", taps_int, q, wp, ws;
        synthesis="CONVEX_AUTOCORR_PD_CHOLESKY_OW", schur_ref=sr, report=rep), (design=res, solver_method=sm))
end

function _run_wls_qr_recipe(recipe, out_dir, targets, spdx)
    rspec, rdes, rqnt = _block(recipe, "specification"), _block(recipe, "design"), _block(recipe, "quantization")
    wp, ws = _edges(recipe)
    n_taps = Int(_req(rdes, "n_taps", "design"))
    fs = Float64(_fs_in(recipe))
    q = _parse_qformat(String(get(rqnt, "coeff_format", "Q1.23")))
    n_grid = max(16 * n_taps, 512)
    f_pb = collect(range(0.0, wp * fs / (2π); length=max(32, n_grid ÷ 2)))
    f_sb = collect(range(ws * fs / (2π), 0.5 * fs; length=max(32, n_grid ÷ 2)))
    freqs = vcat(f_pb, f_sb)
    des = vcat(ones(length(f_pb)), zeros(length(f_sb)))
    wts = vcat(fill(Float64(get(rdes, "pb_weight", 1.0)), length(f_pb)), fill(Float64(get(rdes, "sb_weight", 1.0)), length(f_sb)))
    irls_it = Int(get(rdes, "irls_iters", 0))
    lp_val = Float64(get(rdes, "lp", 4.0))
    h = synthesize_linear_wls_qr(freqs, des, wts, fs, n_taps; irls_iters=irls_it, lp=lp_val)
    taps_int = quantize_taps_to_int64(h, q)
    rep = Dict{String, Any}("solver_method" => "wls_qr", "irls_iters" => irls_it, "lp" => lp_val)
    return merge(_emit_lowpass(recipe, out_dir, targets, spdx, "FIR_SYNTHESIS", taps_int, q, wp, ws;
        synthesis="HOUSEHOLDER_QR_WLS", report=rep), (design=h, solver_method="wls_qr"))
end

function _run_fwl_csd_recipe(recipe, base_dir, out_dir, targets, spdx)
    rdes, rqnt = _block(recipe, "design"), _block(recipe, "quantization")
    wp, ws = _edges(recipe)
    q = _parse_qformat(get(rqnt, "coeff_format", "Q1.15"))
    tl = Float64(get(rdes, "time_limit_s", 60.0))
    sm = String(get(rdes, "resolved_method", "csd_local_search"))
    n_taps = Int(_req(rdes, "n_taps", "design"))
    max_spt_arg = sm == "milp" ? nothing : Int(get(rdes, "max_spt", 3))
    r = design_fwl_auto(n_taps, wp, ws, q;
        milp_max_taps=(sm == "milp" ? max(n_taps, 81) : 81),
        max_spt=max_spt_arg,
        pb_weight=Float64(get(rdes, "pb_weight", 1.0)), sb_weight=Float64(get(rdes, "sb_weight", 1.0)),
        time_limit_sec=tl)
    if r isa FWLMILPResult
        rep = Dict{String, Any}("solver_method" => sm, "time_limit_s" => tl,
            "solver_used" => String(r.solver_used), "termination_status" => r.termination_status,
            "fallback_used" => r.fallback_used,
            "fallback_method" => r.fallback_used ? get(rdes, "fallback_method", "convex_lp+csd_local_search") : nothing,
            "minimax_error" => r.minimax_error, "realized_pb_err" => r.realized_pb_err, "realized_sb_err" => r.realized_sb_err)
        return merge(_emit_lowpass(recipe, out_dir, targets, spdx, "FIR_SYNTHESIS", r.taps_int, q, wp, ws;
            synthesis="FWL_MILP", quantization_method="FWL_MILP_OPTIMAL", report=rep), (design=r, solver_method=sm))
    end
    r isa CSDFWLResult || throw(ArgumentError("Unexpected FWL solver result type: $(typeof(r))"))
    rep = Dict{String, Any}("solver_method" => sm, "solver_used" => "convex_lp+csd_local_search",
        "max_spt" => r.max_spt, "total_spt_terms" => r.total_spt_terms,
        "adders_estimate" => r.adders_estimate, "scale_alpha" => r.scale_alpha,
        "csd_stopband_atten_db_rel_alpha" => r.stopband_atten_db,
        "direct_rounding_stopband_atten_db" => r.direct_stopband_atten_db, "gain_db_vs_direct" => r.gain_db_vs_direct,
        "csd_digits_lsb_first" => [Int.(d) for d in r.csd_digits])
    return merge(_emit_lowpass(recipe, out_dir, targets, spdx, "FIR_SYNTHESIS", r.taps_int, q, wp, ws; synthesis="FWL_MILP",
        quantization_method="CSD_MCM_EXACT", report=rep, gain=r.scale_alpha), (design=r, solver_method=sm))
end

function _synthetic_positions(n::Int)
    f = exp.(range(log(20.0), log(20_000.0); length=480))
    bell(x, f0, g, Q) = g / (1 + (Q * (x / f0 - f0 / x))^2)
    base = [bell(x, 60.0, 8.0, 4.0) + bell(x, 2500.0, -4.0, 1.2) for x in f]
    return [SpatialObservation("synthetic_p$k", copy(f), base .+ 0.8 .* sin.(log.(f) .* 3.1 .+ k) .+
        (k == 3 ? [bell(x, 120.0, -20.0, 8.0) for x in f] : 0.0), nothing,
        [k == 3 && abs(log(x / 120.0)) < 0.15 ? 0.25 : 0.95 for x in f], 1.0) for k in 1:n]
end

function _observations(recipe, base_dir)
    rspec = _block(recipe, "specification")
    mea = _block(rspec, "measurement")
    files = get(mea, "files", Any[])
    isempty(files) && return _synthetic_positions(Int(_req(mea, "synthetic_positions", "specification.measurement")))
    w = Float64.(get(mea, "weights", ones(length(files))))
    length(w) == length(files) || throw(ArgumentError("[specification.measurement] weights must match files"))
    return map(enumerate(files)) do (i, p)
        m = load_measurement_auto(_resolve(base_dir, p))
        SpatialObservation(splitext(basename(String(p)))[1], m.response.freqs_hz, m.response.mag_db, m.response.phase_rad,
            m.coherence, w[i])
    end
end

function _run_diff_fir_recipe(recipe, base_dir, out_dir, targets, spdx)
    rspec, rdes, rqnt, rexp = _block(recipe, "specification"), _block(recipe, "design"), _block(recipe, "quantization"), _block(recipe, "export")
    name = String(recipe["name"])
    fs = Float64(_req(rspec, "fs_hz", "specification"))
    tf = exp.(range(log(20.0), log(0.49 * fs); length=512))
    given = merge(rspec, rdes, _block(rspec, "measurement"))
    kw = Dict{Symbol, Any}(k => given[String(k)] for k in _DIFF_FIR_KEYS if haskey(given, String(k)))
    contract = DiffFIRContract(; fs_hz=fs, n_taps=Int(get(rdes, "n_taps", 511)), n_fft=Int(get(rdes, "n_fft", 8192)),
        observations=_observations(recipe, base_dir), target_freqs_hz=tf, target_mag_db=_target_db(recipe, base_dir, tf),
        quantization=Spec.parse_quantization_mode(String(get(rqnt, "coeff_format", "Q1.23"))),
        seed=UInt64(get(rdes, "seed", 20260401)), kw...)
    res = optimize_fir_multipoint_ddsp(contract; phase=Symbol(lowercase(String(get(rdes, "phase_mode", "minimum")))),
        n_outer=Int(get(rdes, "n_outer", 4)), iterations=Int(get(rdes, "iterations", 150)))
    sel = res.accepted ? res.opt : res.warm
    sel.feasible || throw(ArgumentError("No design meets the recipe limits: $(join(res.diagnostics, "; ")). Relax the [specification] or raise [design].n_taps"))
    q_coeff = _parse_qformat(String(get(rqnt, "coeff_format", "Q1.23")))
    q_io = default_sample_format(q_coeff)
    m = diff_fir_to_manifest_v0(res; manifest_id="$(name)_v0", input_format=q_io, output_format=q_io,
        coeff_format=q_coeff, project_scope=uppercase(String(get(rexp, "project_scope", "SHARED"))))
    assert_export_allowed(m) # fail-closed schema/SHA-256/L1 gate before disk write
    mkpath(out_dir)
    mpath = write_manifest_v0(joinpath(out_dir, "$(name).manifest.json"), m)
    rp = export_impulse_bundle(m, out_dir, name; formats=(IMPULSE_WAV_F32, IMPULSE_WAV_F64, IMPULSE_TXT_ASCII))
    cg = isempty(targets) ? nothing : export_codegen_bundle(m, out_dir, name; targets=targets, spdx_license=spdx)
    cert(x) = Dict{String, Any}(String(f) => getfield(x, f) for f in fieldnames(typeof(x)) if f != :taps_q)
    rep = Dict{String, Any}("workflow" => "FIR_SYNTHESIS",
        "solver_method" => "adjoint_grad", "phase" => String(res.phase),
        "accepted" => res.accepted, "warm_start" => cert(res.warm), "proposal" => cert(res.opt),
        "diagnostics" => res.diagnostics, "lambdas" => res.lambdas,
        "plant_validation_status" => string(res.plant.status), "observations" => [o.id for o in contract.observations])
    rpath = _write_json(joinpath(out_dir, "$(name)_report.json"), rep)
    ret = (workflow="FIR_SYNTHESIS", solver_method="adjoint_grad",
        result=res, manifest=m, manifest_path=mpath, impulse=rp, codegen=cg, report_path=rpath)
    gx = _apply_global_export(recipe, ret, out_dir; stem=name, ir_class=:fir_single, spdx=spdx,
        fs_hz=fs, manifest=m, recipe_result=ret)
    return merge(ret, (global_exports=gx,))
end

function _maybe_run_iir_fp_audit(recipe::AbstractDict, res, fs::Float64)::Union{Nothing, IIRFixedPointAuditResult}
    rqnt = _block(recipe, "quantization")
    cfg = get(rqnt, "fixed_point_state_audit", nothing)
    (cfg === nothing || cfg === false) && return nothing
    (cfg isa AbstractDict && !Bool(get(cfg, "enabled", true))) && return nothing
    d = cfg isa AbstractDict ? cfg : Dict{String, Any}()
    return audit_iir_fixed_point(
        res.sections, res.gain, fs;
        q_state=_parse_qformat(String(get(d, "q_state", "Q1.23"))),
        q_coeff=_parse_qformat(String(get(d, "q_coeff", "Q2.30"))),
        requant=Symbol(lowercase(String(get(d, "requant", "round_half_to_even")))),
        overflow=Symbol(lowercase(String(get(d, "overflow", "symmetric_saturate")))),
        error_feedback=Symbol(lowercase(String(get(d, "error_feedback", "second_order_exact")))),
        bits=256,
    )
end

function _iir_fp_audit_dict(a::IIRFixedPointAuditResult)::Dict{String, Any}
    return Dict{String, Any}(
        "q_state" => "Q$(a.q_state.int_bits).$(a.q_state.frac_bits)",
        "q_coeff" => "Q$(a.q_coeff.int_bits).$(a.q_coeff.frac_bits)",
        "requant" => String(a.requant), "overflow" => String(a.overflow),
        "error_feedback" => String(a.error_feedback),
        "zero_input_tail_peak_lsb" => a.zero_input_tail_peak_lsb,
        "zero_input_limit_cycle_free" => a.zero_input_limit_cycle_free,
        "overload_recovery_tail_peak_lsb" => a.overload_recovery_tail_peak_lsb,
        "overflow_limit_cycle_free" => a.overflow_limit_cycle_free,
        "tone_sqnr_db" => a.tone_sqnr_db, "tone_sqnr_no_ef_db" => a.tone_sqnr_no_ef_db,
        "ef_noise_reduction_db" => a.ef_noise_reduction_db,
        "tone_spurious_sfdr_db" => a.tone_spurious_sfdr_db, "oracle_bits" => a.oracle_bits,
    )
end

function _iir_target(recipe, base_dir, f)
    rspec = _block(recipe, "specification")
    rew = get(rspec, "rew_filters_file", nothing)
    bands = rew !== nothing && !isempty(String(rew)) ? from_rew_filter_bank(load_rew_filters(_resolve(base_dir, rew))) :
        _parse_eq_bands(rspec)
    if !isempty(bands)
        H = eval_eq_bank_response(bands, f; preamp_db=Float64(get(rspec, "preamp_db", 0.0)))
        return 20 .* log10.(abs.(H)), angle.(H)
    end
    mf = get(_block(rspec, "measurement"), "file", nothing)
    mf === nothing && throw(ArgumentError("IIR_SYNTHESIS needs [specification] rew_filters_file, parametric_eq or measurement.file"))
    m = load_measurement_auto(_resolve(base_dir, mf)).response
    e = _target_db(recipe, base_dir, f) .- makima_interp(m.freqs_hz, m.mag_db, f)
    return clamp.(e .- sum(e) / length(e), Float64(get(rspec, "max_cut_db", -12.0)), Float64(get(rspec, "max_boost_db", 6.0))), nothing
end

function _run_diff_iir_recipe(recipe, base_dir, out_dir, targets, spdx)
    rspec, rdes = _block(recipe, "specification"), _block(recipe, "design")
    name = String(recipe["name"])
    fs = Float64(_req(rspec, "fs_hz", "specification"))
    lo, hi = Float64(get(rspec, "band_low_hz", 20.0)), min(Float64(get(rspec, "band_high_hz", 20_000.0)), 0.45 * fs)
    f = exp.(range(log(lo), log(hi); length=Int(get(rdes, "n_grid", 512))))
    T, phi = _iir_target(recipe, base_dir, f)
    pw = Float64(get(rdes, "phase_weight", 0.0))
    res = fit_sos_ddsp(f, T, fs; target_phase_rad=pw > 0 ? phi : nothing, band_low_hz=lo, band_high_hz=hi,
        parametrization=Symbol(lowercase(String(get(rdes, "parametrization", "pole_zero_polar")))),
        n_sections=Int(get(rdes, "n_sections", 4)), minimum_phase=Bool(get(rdes, "minimum_phase", true)),
        r_max=Float64(get(rdes, "r_max", 0.998)), phase_weight=pw, iterations=Int(get(rdes, "iterations", 800)),
        n_starts=Int(get(rdes, "n_starts", 3)), seed=UInt64(get(rdes, "seed", 20260401)))
    cert = certify_sos(res, f, T; band_low_hz=lo, band_high_hz=hi)
    cert.pole_margin_ok || throw(ArgumentError("Fitted cascade pole radius $(cert.max_pole_radius) > r_max $(res.r_max)"))
    max_err = Float64(get(rspec, "max_erb_rms_error_db", Inf))
    cert.erb_err_q_db <= max_err || throw(ArgumentError("Q2.30 ERB error $(cert.erb_err_q_db) dB > max_erb_rms_error_db $max_err"))
    fp_aud = _maybe_run_iir_fp_audit(recipe, res, fs)
    mkpath(out_dir)
    rs = export_sos_rust_const(res, joinpath(out_dir, sanitize_snake_ident(name; prefix="sos_") * ".rs");
        module_name=name, spdx_license=spdx)
    secs(v) = [Dict{String, Any}(String(k) => getfield(s, k) for k in fieldnames(typeof(s))) for s in v]
    rep = Dict{String, Any}("workflow" => "IIR_SYNTHESIS",
        "parametrization" => String(res.parametrization), "fs_hz" => fs, "gain" => res.gain,
        "sections" => secs(res.sections), "cytomic_svf" => secs(res.svf), "fit_err_db" => res.fit_err_db,
        "erb_err_db" => cert.erb_err_db, "erb_err_q2_30_db" => cert.erb_err_q_db,
        "max_pole_radius" => cert.max_pole_radius, "max_pole_radius_q" => cert.max_pole_radius_q, "r_max" => res.r_max,
        "oracle_bits" => cert.oracle_bits, "rel_l2_f64_vs_bigfloat" => cert.rel_l2_f64,
        "rel_l2_f32_vs_bigfloat" => cert.rel_l2_f32, "denormal_free_f32" => cert.denormal_free_f32,
        "q2_30_sections" => secs(cert.sections_q), "q2_30_gain" => cert.gain_q)
    fp_aud !== nothing && (rep["fixed_point_state_audit"] = _iir_fp_audit_dict(fp_aud))
    rpath = _write_json(joinpath(out_dir, "$(name)_report.json"), rep)
    ret = (workflow="IIR_SYNTHESIS",
        result=res, certification=cert, fixed_point_audit=fp_aud, rust_path=rs, report_path=rpath, manifest_path=nothing)
    gx = _apply_global_export(recipe, (res, cert), out_dir; stem=name, ir_class=:iir_sos, spdx=spdx,
        fs_hz=fs, recipe_result=ret)
    mpath = (gx !== nothing && haskey(gx, :manifest)) ? gx[:manifest][1] : nothing
    return merge(ret, (manifest_path=mpath, global_exports=gx))
end
