# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Included by RecipeRunner: orthogonal [phase] policy execution for FIR_SYNTHESIS
# (linear, minimum, maximum, natural via Operator C, mixed_tfs via C^2 blend + ArbitraryPhaseBlend,
# apodizing, low_delay) with unified Gate 3 metrology, ExportGate, and GlobalExporter dispatch.

using ..PhaseEngine: PHASE_POLICY_MINIMUM, PHASE_POLICY_NATURAL, PHASE_POLICY_ARBITRARY,
    PhaseEvidenceItem, ArbitraryPhaseBlend, ArbitraryPhaseCurve,
    EVIDENCE_KNOWN_MODEL, EVIDENCE_RECONSTRUCTED_MINIMUM,
    REF_FRAME_INTRINSIC, NUM_VALID, NUM_FLOOR, classify_phase_validity,
    build_phase_target, build_natural_phase_target, compute_operator_c,
    synthesize_prescribed_phase_fir, certify_minphase_auto, apply_causalization
using ..TfsAndApodizing: build_tfs_phase_blend, compute_oscillatory_preringing_db, _factor_pd_minphase_kolmogorov
using ..CrossoversAndPhase: eval_crossover_response
using ..FixedPoint: QFormatSpec, compute_preringing_db
using ..ManifestV0Exporter: ManifestBankSpec, quantize_taps_to_int64
using ..ExportGate: assert_export_allowed

const PHASE_POLICIES = ("linear", "minimum", "maximum", "natural", "mixed_tfs", "apodizing", "low_delay")

function _parse_ref_iir(ph_d::AbstractDict)::Union{Nothing, CrossoverSpec}
    raw = get(ph_d, "reference_iir_prototype", nothing)
    raw isa AbstractDict || return nothing
    fam = Symbol(lowercase(String(get(raw, "family", "butterworth"))))
    pt = Symbol(lowercase(String(get(raw, "pass_type", "low_pass"))))
    ord = Int(get(raw, "order", 4))
    fc = Float64(get(raw, "fc_hz", 1_000.0))
    return CrossoverSpec(fam, pt, ord, fc; phase_mode=:minimum, fc_high_hz=get(raw, "fc_high_hz", nothing))
end

function _build_phase_target_mag(recipe::AbstractDict, base_dir::AbstractString, freqs::Vector{Float64}, fs_hz::Float64, ws::SpectralWorkspace, ref_iir)
    a = _block(recipe, "advanced_fir")
    if haskey(a, "passband_edge") && haskey(a, "stopband_edge")
        wp, ws_e = _edges(a)
        mag = Float64[
            let w = 2π * f / fs_hz
                if w <= wp
                    1.0
                elseif w >= ws_e
                    1e-5
                else
                    max(0.5 * (1.0 + cos(π * (w - wp) / (ws_e - wp))), 1e-5)
                end
            end for f in freqs
        ]
        mask = Bool[2π * f / fs_hz <= wp for f in freqs]
        return mag, mask, (wp, ws_e)
    end
    eq_b = _parse_eq_bands(recipe)
    if !isempty(eq_b)
        H = eval_eq_bank_response(eq_b, freqs; preamp_db=Float64(get(recipe, "preamp_db", 0.0)))
        mag = max.(abs.(H), 1e-5)
        c = _block(recipe, "constraints")
        lo, hi = Float64(get(c, "band_low_hz", 20.0)), Float64(get(c, "band_high_hz", 0.45 * fs_hz))
        return mag, Bool[lo <= f <= hi for f in freqs], nothing
    end
    if ref_iir !== nothing
        H = eval_crossover_response(ref_iir, freqs)
        mag = max.(abs.(H), 1e-5)
        return mag, Bool[abs(H[k]) >= 0.05 for k in eachindex(freqs)], nothing
    end
    if haskey(recipe, "measured_csv") && recipe["measured_csv"] !== nothing
        spec = build_spec_from_recipe(recipe, base_dir)
        grid = build_target_grid(spec, ws)
        c = spec.constraints
        return max.(grid.eq_mag_lin, 1e-5), Bool[c.band_low_hz <= f <= c.band_high_hz for f in freqs], nothing
    end
    # Default smooth lowpass at 0.35 * Nyquist so pure [phase] recipes always have a non-trivial target.
    wp, ws_e = 0.25 * π, 0.40 * π
    mag = Float64[
        let w = 2π * f / fs_hz
            w <= wp ? 1.0 : (w >= ws_e ? 1e-5 : max(0.5 * (1.0 + cos(π * (w - wp) / (ws_e - wp))), 1e-5))
        end for f in freqs
    ]
    return mag, Bool[2π * f / fs_hz <= wp for f in freqs], (wp, ws_e)
end

function _tfs_band_edges(ph_d::AbstractDict, fs_hz::Float64)::Tuple{Float64, Float64}
    raw = get(ph_d, "tfs_transition_hz", nothing)
    if raw isa AbstractVector && length(raw) == 2
        f1, f2 = Float64(raw[1]), Float64(raw[2])
        0.0 < f1 < f2 < 0.5 * fs_hz || throw(ArgumentError("[phase].tfs_transition_hz must satisfy 0 < f1 < f2 < fs/2"))
        return (f1, f2)
    elseif raw isa Real
        fc = Float64(raw)
        f1, f2 = clamp(0.6 * fc, 20.0, 0.40 * fs_hz), clamp(1.6 * fc, 40.0, 0.46 * fs_hz)
        f1 < f2 || throw(ArgumentError("[phase].tfs_transition_hz scalar produced invalid transition band"))
        return (f1, f2)
    end
    return (clamp(0.03 * fs_hz, 20.0, 0.12 * fs_hz), clamp(0.10 * fs_hz, 80.0, 0.30 * fs_hz))
end

function _run_phase_policy_fir_recipe(recipe::AbstractDict, base_dir::AbstractString, out_dir::AbstractString, targets, spdx)
    mkpath(out_dir)
    ph_d = _block(recipe, "phase")
    c = _block(recipe, "constraints")
    rep_d = _block(recipe, "representation")
    name = String(recipe["name"])
    policy = lowercase(String(get(ph_d, "policy", "linear")))
    policy in PHASE_POLICIES || throw(ArgumentError("Unsupported [phase].policy='$policy' (allowed: $(join(PHASE_POLICIES, ", ")))"))

    fs_hz = Float64(get(c, "fs_hz", 48_000.0))
    n_taps = Int(get(recipe, "n_taps", get(c, "n_max", 255)))
    n_taps >= 7 || throw(ArgumentError("n_taps must be >= 7 for [phase] FIR_SYNTHESIS"))
    n_fft = next_pow2(max(16 * n_taps, 4096))
    ws = SpectralWorkspace(n_fft)
    freqs = Float64[(k - 1) * fs_hz / n_fft for k in 1:(ws.n_rfft)]
    ref_iir = _parse_ref_iir(ph_d)
    mag_rfft, pb_mask, lp_edges = _build_phase_target_mag(recipe, base_dir, freqs, fs_hz, ws, ref_iir)

    min_tgt = build_phase_target(PHASE_POLICY_MINIMUM, mag_rfft, fs_hz, ws)
    phi_min = min_tgt.intrinsic_phase_rad
    d_lin = 0.5 * Float64(n_taps - 1)
    alpha = clamp(Float64(get(ph_d, "blend_alpha", 0.75)), 0.0, 1.0)
    apo_r = clamp(Float64(get(ph_d, "apodizing_rolloff", 0.2)), 0.0, 1.0)
    d_req = haskey(ph_d, "target_delay_samples") && ph_d["target_delay_samples"] !== nothing ?
        Float64(ph_d["target_delay_samples"]) : clamp(0.25 * (n_taps - 1), 2.0, d_lin)

    op_c_max_dev = 0.0
    phi_target = zeros(Float64, ws.n_rfft)
    delay_used = d_lin
    h_f64 = if policy == "linear"
        delay_used = d_lin
        phi_target = apply_causalization(zeros(Float64, ws.n_rfft), freqs, fs_hz, d_lin)
        synthesize_linear_windowed(mag_rfft, ws, n_taps; window_type=:kaiser, kaiser_beta=6.5)
    elseif policy == "minimum"
        delay_used = 0.0
        phi_target = copy(phi_min)
        h_lin_proto = synthesize_linear_windowed(mag_rfft, ws, n_taps; window_type=:kaiser, kaiser_beta=6.5)
        _factor_pd_minphase_kolmogorov(h_lin_proto, n_taps; pd_lift_db=-100.0)
    elseif policy == "maximum"
        delay_used = Float64(n_taps - 1)
        h_lin_proto = synthesize_linear_windowed(mag_rfft, ws, n_taps; window_type=:kaiser, kaiser_beta=6.5)
        h_mp = _factor_pd_minphase_kolmogorov(h_lin_proto, n_taps; pd_lift_db=-100.0)
        phi_target = apply_causalization(-phi_min, freqs, fs_hz, Float64(n_taps - 1))
        reverse(h_mp)
    elseif policy == "natural"
        delay_used = 0.0
        items = PhaseEvidenceItem[]
        if ref_iir !== nothing
            H_iir = eval_crossover_response(ref_iir, freqs)
            val = classify_phase_validity(abs.(H_iir); floor_db=-100.0)
            push!(items, PhaseEvidenceItem("ref_iir_natural", EVIDENCE_KNOWN_MODEL, angle.(H_iir), phi_min;
                alpha=alpha, reference_frame=REF_FRAME_INTRINSIC, validity=val))
        end
        nat = build_natural_phase_target(freqs, fs_hz, phi_min, items; baseline_provenance=EVIDENCE_RECONSTRUCTED_MINIMUM)
        op_c_max_dev = nat.operator_c.max_unit_mag_dev
        tgt = build_phase_target(PHASE_POLICY_NATURAL, mag_rfft, fs_hz, ws;
            evidence_items=items, baseline_phase_rad=phi_min)
        phi_target = apply_causalization(tgt.intrinsic_phase_rad, freqs, fs_hz, 0.0)
        if ref_iir === nothing
            h_lin_proto = synthesize_linear_windowed(mag_rfft, ws, n_taps; window_type=:kaiser, kaiser_beta=6.5)
            _factor_pd_minphase_kolmogorov(h_lin_proto, n_taps; pd_lift_db=-100.0)
        else
            synthesize_prescribed_phase_fir(mag_rfft, tgt, n_taps, fs_hz, ws; delay_samples=0.0, taper_fraction=0.0)
        end
    elseif policy == "mixed_tfs"
        f1, f2 = _tfs_band_edges(ph_d, fs_hz)
        blend = build_tfs_phase_blend(freqs, f1, f2; transition_shape=:smootherstep, log_freq=true)
        # Operator C captures the branch-invariant excess phase shift between linear and minimum phase.
        w_min_eff = clamp.(alpha .* blend.w_minimum, 0.0, 1.0)
        ev = PhaseEvidenceItem("tfs_operator_c", EVIDENCE_KNOWN_MODEL, phi_min, zeros(Float64, ws.n_rfft);
            alpha=w_min_eff, reference_frame=REF_FRAME_INTRINSIC)
        op_c = compute_operator_c(freqs, fs_hz, [ev])
        op_c_max_dev = op_c.max_unit_mag_dev
        # Blend group delay via ArbitraryPhaseBlend (branch-invariant trapezoidal integration), causalizing outside Operator C.
        d_hf = clamp(0.25 * (n_taps - 1), 2.0, d_lin)
        ab = ArbitraryPhaseBlend(1.0 .- w_min_eff, w_min_eff, zeros(Float64, ws.n_rfft); anchor_phase_rad=0.0)
        tgt_ab = build_phase_target(PHASE_POLICY_ARBITRARY, mag_rfft, fs_hz, ws; arbitrary_spec=ab)
        delay_used = d_hf
        phi_target = apply_causalization(tgt_ab.intrinsic_phase_rad, freqs, fs_hz, d_hf)
        synthesize_prescribed_phase_fir(mag_rfft, tgt_ab, n_taps, fs_hz, ws; delay_samples=d_hf, taper_fraction=0.03)
    elseif policy == "apodizing"
        delay_used = apo_r * d_lin
        phi_target = apply_causalization((1.0 - apo_r) .* phi_min, freqs, fs_hz, delay_used)
        synthesize_apodizing(mag_rfft, ws, n_taps; alpha=apo_r, kaiser_beta=6.0, mag_floor=1e-5)
    else # "low_delay"
        delay_used = d_req
        if lp_edges !== nothing && n_taps <= 1_025
            r_ld = design_low_delay_fir_socp(n_taps, lp_edges, d_req; adaptive_grid=(n_taps > 64))
            phi_target = apply_causalization(zeros(Float64, ws.n_rfft), freqs, fs_hz, d_req)
            r_ld.taps
        else
            phi_target = apply_causalization(zeros(Float64, ws.n_rfft), freqs, fs_hz, d_req)
            tgt_ld = build_phase_target(PHASE_POLICY_ARBITRARY, mag_rfft, fs_hz, ws;
                arbitrary_spec=ArbitraryPhaseCurve(freqs; phase_rad=zeros(length(freqs))))
            synthesize_prescribed_phase_fir(mag_rfft, tgt_ld, n_taps, fs_hz, ws; delay_samples=d_req, taper_fraction=0.03)
        end
    end

    # Quantize & Gate 3 certification
    q_str = uppercase(String(get(rep_d, "format", "Q1.23")))
    q_coeff = (q_str in ("FLOAT64", "FLOAT32", "CSD")) ? QFormatSpec(1, 23) : _parse_qformat(q_str)
    taps_int = quantize_taps_to_int64(h_f64, q_coeff)
    h_q = Float64.(taps_int) ./ ldexp(1.0, q_coeff.frac_bits)

    H_real = eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, h_q)
    gd_real = group_delay_samples!(Vector{Float64}(undef, ws.n_rfft), ws, h_q)
    pb_idx = findall(pb_mask)
    isempty(pb_idx) && (pb_idx = collect(1:ws.n_rfft))
    mag_err_db = Float64[20.0 * log10(max(abs(H_real[k]), 1e-12) / max(mag_rfft[k], 1e-12)) for k in pb_idx]
    ph_err_rad = Float64[abs(angle(cis(angle(H_real[k]) - phi_target[k]))) for k in pb_idx]
    gd_pb = gd_real[pb_idx]
    prering_peak_db = compute_preringing_db(h_q)
    prering_osc_db = compute_oscillatory_preringing_db(h_q)

    schur_status = if policy in ("minimum", "natural")
        string(certify_minphase_auto(h_q).status)
    elseif policy == "maximum"
        string(certify_minphase_auto(reverse(h_q)).status)
    else
        "not_applicable"
    end

    # Emit verified manifest v0.1.0 through ExportGate before GlobalExporter.
    sym = h_q == reverse(h_q) ? "EVEN_SYMMETRIC" : "NONE"
    q_io = QFormatSpec(1, 23)
    fs_i = round(Int, fs_hz)
    syn_map = Dict(
        "linear" => "HOUSEHOLDER_QR_WLS",
        "minimum" => "CONVEX_AUTOCORR_PD_CHOLESKY_OW",
        "maximum" => "CONVEX_AUTOCORR_PD_CHOLESKY_OW",
        "natural" => "CONVEX_AUTOCORR_PD_CHOLESKY_OW",
        "mixed_tfs" => "HOUSEHOLDER_QR_WLS",
        "apodizing" => "HOUSEHOLDER_QR_WLS",
        "low_delay" => "COMPLEX_SOCP_LOW_DELAY",
    )
    bundle = emit_manifest_v0_bundle(
        recipe, out_dir, name;
        topology=sym == "NONE" ? "FIR_TRANSPOSED" : "FIR_SYMMETRIC_FOLDED",
        synthesis=syn_map[policy],
        quantization_method="ROUND_HALF_TO_EVEN",
        fs_in=fs_i, fs_out=fs_i,
        q_in=q_io, q_coeff=q_coeff, q_out=q_io,
        banks=[ManifestBankSpec("$(name)_$(policy)", sym, taps_int)],
        ripple_db=maximum(abs, mag_err_db), atten_db=0.0,
        targets=targets, spdx=spdx, families=_families(_block(recipe, "advanced_fir")),
    )
    manifest, mpath = bundle.manifest, bundle.manifest_path
    assert_export_allowed(manifest)

    rep = Dict{String, Any}(
        "workflow" => "FIR_SYNTHESIS", "canonical_workflow" => "FIR_SYNTHESIS",
        "legacy_alias" => get(recipe, "legacy_alias", nothing),
        "phase_policy" => policy, "n_taps" => n_taps, "fs_hz" => fs_hz,
        "target_delay_samples" => delay_used,
        "pb_mag_rms_err_db" => sqrt(sum(abs2, mag_err_db) / length(mag_err_db)),
        "pb_mag_max_err_db" => maximum(abs, mag_err_db),
        "phase_err_rms_rad" => sqrt(sum(abs2, ph_err_rad) / length(ph_err_rad)),
        "phase_err_max_rad" => maximum(ph_err_rad),
        "gd_mean_samples" => sum(gd_pb) / length(gd_pb),
        "gd_max_samples" => maximum(gd_pb),
        "preringing_peak_db" => prering_peak_db,
        "preringing_osc_db" => prering_osc_db,
        "operator_c_max_unit_dev" => op_c_max_dev,
        "schur_cohn_status" => schur_status,
        "solver_warnings" => get(get(recipe, "solver", Dict{String, Any}()), "warnings", String[]),
    )
    rpath = _write_json(joinpath(out_dir, "$(name)_report.json"), rep)
    ret = (
        workflow="FIR_SYNTHESIS", canonical_workflow="FIR_SYNTHESIS",
        legacy_alias=get(recipe, "legacy_alias", nothing),
        phase_policy=policy, taps_f64=h_f64, taps_q=h_q, taps_int=taps_int,
        gate3=rep, schur_status=schur_status,
        manifest=manifest, manifest_path=mpath, report_path=rpath,
    )
    gx = _apply_global_export(recipe, ret, out_dir; stem=name, ir_class=:fir_single, spdx=spdx,
        fs_hz=fs_hz, manifest=manifest, recipe_result=ret)
    return merge(ret, (global_exports=gx,))
end
