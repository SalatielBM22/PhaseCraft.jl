# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Included by RecipeRunner: FIR_SYNTHESIS with [specification.phase]
# (linear, minimum, maximum, natural via Operator C, mixed_tfs via C^2 blend + ArbitraryPhaseBlend,
# apodizing, low_delay) with unified Gate 3 metrology, ExportGate, and GlobalExporter dispatch.
#
# Meaning of `policy = "natural"`:
# - With `reference_iir_prototype`: reproduces the causalized phase response of the analog/IIR
#   prototype via Operator C without recursion or fixed-point limit cycles.
# - Without `reference_iir_prototype`: formally reduces to the intrinsic Hilbert minimum phase of |D(w)|.

using ..PhaseEngine: PHASE_POLICY_MINIMUM, PHASE_POLICY_NATURAL, PHASE_POLICY_ARBITRARY,
    PhaseEvidenceItem, ArbitraryPhaseBlend, ArbitraryPhaseCurve,
    EVIDENCE_KNOWN_MODEL, EVIDENCE_RECONSTRUCTED_MINIMUM,
    REF_FRAME_INTRINSIC, NUM_VALID, NUM_FLOOR, classify_phase_validity,
    build_phase_target, build_natural_phase_target, compute_operator_c,
    synthesize_prescribed_phase_fir, certify_minphase_auto, apply_causalization,
    _linear_phase_split, _join_unit_circle_zeros
using ..TfsAndApodizing: build_tfs_phase_blend, compute_oscillatory_preringing_db, _factor_pd_minphase_kolmogorov, _kaiser_sinc_lowpass
using ..MultistageCascade: _kaiser_beta_from_db
using ..Synthesis: build_target_grid
using ..FilipRemez: design_remez_lowpass
using ..WindowCatalog: kaiser_window
using ..CrossoversAndPhase: eval_crossover_response
using ..FixedPoint: QFormatSpec, compute_preringing_db
using ..ManifestV0Exporter: ManifestBankSpec, quantize_taps_to_int64
using ..ExportGate: assert_export_allowed

function _estimate_proto_floor_db(h_proto::Vector{Float64}, freqs::Vector{Float64}, fs_hz::Float64, ws::SpectralWorkspace, lp_edges)::Float64
    H_p = abs.(eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, h_proto))
    if lp_edges !== nothing
        sb_idx = findall(k -> 2π * freqs[k] / fs_hz >= lp_edges[2], eachindex(freqs))
        if !isempty(sb_idx)
            # Least attenuation (worst-case peak) across the explicit stopband.
            return 20.0 * log10(max(maximum(@view H_p[sb_idx]), 1e-15))
        end
    end
    s = sort(H_p)
    q_idx = clamp(round(Int, 0.05 * length(s)), 1, length(s))
    return 20.0 * log10(max(s[q_idx], 1e-15))
end

# The factors here have zeros down to 1e-8 from the unit circle, closer than the argument principle resolves, so the
# exact step-down replaces it up to MAX_MINPHASE_TAPS (about 7 s there); the normalizer refuses longer recipes.
_certify_exact(h) = certify_minphase_auto(h; max_exact_taps=MAX_MINPHASE_TAPS)
_is_minphase(h)::Bool = _certify_exact(h).status == :strictly_minimum_phase

# Adaptive strictly PD lift (strict as in Olivier & Barnard, 2022; the levels are ours): preserves deep stopbands
# (-120..-180 dB) without silent -100 dB truncation, escalating +10 dB up to -80 dB only if Schur-Cohn fails or
# `survives` refuses the taps.
# Explicit `pd_lift_opt` is never overwritten and fails closed on non-minimum-phase certification.
function _factor_pd_adaptive(
    h_lin_proto::Vector{Float64},
    n_taps::Int,
    freqs::Vector{Float64},
    fs_hz::Float64,
    ws::SpectralWorkspace,
    lp_edges,
    pd_lift_opt::Union{Nothing, Float64};
    survives=h -> true,
)
    if pd_lift_opt !== nothing
        lift_db = Float64(pd_lift_opt)
        (isfinite(lift_db) && lift_db <= -40.0) ||
            throw(ArgumentError("[specification.phase].pd_lift_db must be finite and <= -40.0 dB (got $lift_db)"))
        h_mp = _factor_pd_minphase_kolmogorov(h_lin_proto, n_taps; pd_lift_db=lift_db, n_fft=ws.n_fft)
        sc = _certify_exact(h_mp)
        sc.status == :strictly_minimum_phase || throw(ArgumentError(
            "Explicit [specification.phase].pd_lift_db=$lift_db dB failed Schur-Cohn certification (status=$(sc.status), max_k=$(sc.max_reflection_coeff))"
        ))
        return (h_mp, lift_db, "explicit", sc)
    end
    proto_floor_db = _estimate_proto_floor_db(h_lin_proto, freqs, fs_hz, ws, lp_edges)
    lift_db = clamp(proto_floor_db - 20.0, -220.0, -100.0)
    sc = first_ok = nothing
    while true
        h_mp = _factor_pd_minphase_kolmogorov(h_lin_proto, n_taps; pd_lift_db=lift_db, n_fft=ws.n_fft)
        sc = _certify_exact(h_mp)
        if sc.status == :strictly_minimum_phase
            survives(h_mp) && return (h_mp, lift_db, "auto", sc)
            first_ok === nothing && (first_ok = (h_mp, lift_db, "auto", sc))
        end
        lift_db >= -80.0 - 1e-9 && break
        lift_db = min(lift_db + 10.0, -80.0)
    end
    first_ok === nothing || return first_ok
    throw(ArgumentError(
        "Adaptive PD lift failed Schur-Cohn certification up to -80.0 dB (proto_floor_db=$proto_floor_db, last status=$(sc.status), max_k=$(sc.max_reflection_coeff))"
    ))
end

# Minimum-phase taps of a linear-phase prototype. Without an explicit lift, the unit-circle zeros are extracted (|H| to
# Float64 accuracy) and return just inside the circle, at the smallest margin that is still minimum phase after
# quantization; the lift, which raises the whole floor, is the fallback. If neither survives quantization, the more
# accurate factor is kept and the report states the status of the quantized taps, as before.
function _factor_minphase_proto(h_proto, n_taps, freqs, fs_hz, ws, lp_edges, pd_lift_opt, q_coeff)
    # A wider margin or a lift also raises the peak tap, so a candidate can fail here by overflowing the format
    survives(h) = try
        _is_minphase(Float64.(quantize_taps_to_int64(h, q_coeff)) ./ ldexp(1.0, q_coeff.frac_bits))
    catch e
        e isa ArgumentError || rethrow()
        false
    end
    lifted(note="") = (r = _factor_pd_adaptive(h_proto, n_taps, freqs, fs_hz, ws, lp_edges, pd_lift_opt; survives);
        (r[1], (lift_db=r[2], mode=r[3], zero_margin=nothing, note=note)))
    pd_lift_opt === nothing || return lifted()
    n = min(n_taps, length(h_proto)) # a windowed prototype for an even n_taps has one tap more, dropped as the lift does
    best, note = nothing, "no zero radius kept the extracted factor minimum phase"
    try
        split = _linear_phase_split(h_proto)[2]
        for margin in (1e-8, 1e-6, 1e-5, 1e-4)
            h = _join_unit_circle_zeros(split, length(h_proto), margin)[1:n]
            _is_minphase(h) || continue
            cand = (h, (lift_db=nothing, mode="zero_extraction", zero_margin=margin, note=""))
            survives(h) && return cand
            best === nothing && (best = cand)
        end
    catch e
        e isa ErrorException || rethrow() # the extraction refused this prototype
        note = e.msg
    end
    best === nothing && return lifted(note)
    try
        alt = lifted()
        survives(alt[1]) && return alt
    catch e
        e isa ArgumentError || rethrow() # no lift was minimum phase
    end
    return best
end

_exact_notches(rspec::AbstractDict, lp_edges, fs_hz::Float64) = lp_edges !== nothing ? ParametricEQBand[] :
    unique(b -> b.fc_hz, filter(b -> b.enabled && b.kind == BAND_NOTCH && 0.0 < b.fc_hz < 0.5 * fs_hz, _parse_eq_bands(rspec)))

# A window fills the cusp of |H| at a notch (about -18 dB left at Q = 2, 255 taps). The amplitude of a real zero changes
# sign there, so the signed target is smooth; the smallest window-weighted correction (by QR) then makes A(w0) = 0.
function _build_notch_proto(recipe::AbstractDict, mag_rfft::Vector{Float64}, notches, freqs::Vector{Float64},
    fs_hz::Float64, ws::SpectralWorkspace, n_taps::Int, target_sb_db::Float64)::Vector{Float64}
    signed = Float64[mag_rfft[k] * prod(b -> freqs[k] < b.fc_hz ? 1.0 : -1.0, notches) for k in eachindex(freqs)]
    h = _build_lin_proto(recipe, signed, ws, n_taps, nothing, target_sb_db)
    N = length(h)
    length(notches) < (N + 1) ÷ 2 || throw(ArgumentError(
        "$(length(notches)) notches need at least $(2 * length(notches) + 1) taps, got n_taps=$n_taps"))
    root_w = sqrt.(kaiser_window(N, _proto_kaiser_beta(target_sb_db)))
    V = Float64[cos(2π * b.fc_hz / fs_hz * (i - (N + 1) / 2)) for i in 1:N, b in notches]
    F = qr(root_w .* V)
    return h .- root_w .* (Matrix(F.Q) * (F.R' \ (V' * h)))
end

# The half main lobe of the prototype window is the narrowest notch the filter can draw
function _notch_warnings(notches, fs_hz::Float64, n_taps::Int, target_sb_db::Float64)::Vector{String}
    lobe = hypot(1.0, _proto_kaiser_beta(target_sb_db) / π)
    return String["notch at $(b.fc_hz) Hz: $n_taps taps draw it wider than f0/Q = $(round(b.fc_hz / b.q; digits=1)) Hz; about $(ceil(Int, lobe * fs_hz * b.q / b.fc_hz)) taps are needed"
                  for b in notches if n_taps < lobe * fs_hz * b.q / b.fc_hz]
end

_proto_kaiser_beta(sb_db::Float64)::Float64 = sb_db > 67.0 ? clamp(0.1102 * (sb_db + 5.0 - 8.7), 6.5, 20.0) : 6.5

function _build_lin_proto(recipe::AbstractDict, mag_rfft::Vector{Float64}, ws::SpectralWorkspace, n_taps::Int, lp_edges, target_sb_db::Float64)::Vector{Float64}
    rdes = _block(recipe, "design")
    sm = lowercase(String(get(rdes, "resolved_method", "")))
    if sm == "remez" && lp_edges !== nothing
        return design_remez_lowpass(n_taps, lp_edges[1], lp_edges[2]; target_stopband_db=target_sb_db).taps_f64
    elseif lp_edges !== nothing
        # Kaiser's rule: the attenuation that this length reaches over the transition. A higher beta would only widen it.
        reach_db = 2.285 * (n_taps - 1) * (lp_edges[2] - lp_edges[1]) + 7.95
        beta = _kaiser_beta_from_db(min(target_sb_db + 5.0, reach_db))
        return _kaiser_sinc_lowpass(n_taps, (lp_edges[1] + lp_edges[2]) / 4π, beta)
    end
    return synthesize_linear_windowed(mag_rfft, ws, n_taps; window_type=:kaiser, kaiser_beta=_proto_kaiser_beta(target_sb_db))
end

function _parse_ref_iir(rspec::AbstractDict)::Union{Nothing, CrossoverSpec}
    raw = get(_block(rspec, "phase"), "reference_iir_prototype", nothing)
    raw isa AbstractDict || return nothing
    fam = Symbol(lowercase(String(get(raw, "family", "butterworth"))))
    pt = Symbol(lowercase(String(get(raw, "pass_type", "low_pass"))))
    ord = Int(get(raw, "order", 4))
    fc = Float64(get(raw, "fc_hz", 1_000.0))
    return CrossoverSpec(fam, pt, ord, fc; phase_mode=:minimum, fc_high_hz=get(raw, "fc_high_hz", nothing))
end

function _build_phase_target_mag(recipe::AbstractDict, base_dir::AbstractString, freqs::Vector{Float64}, fs_hz::Float64, ws::SpectralWorkspace, ref_iir, n_taps::Int, target_sb_db::Float64)
    rspec = _block(recipe, "specification")
    mag_floor = 10.0^(-target_sb_db / 20.0)
    if haskey(rspec, "passband_edge") && haskey(rspec, "stopband_edge")
        wp, ws_e = _edges(recipe)
        # The target is what a linear-phase filter of this length reaches: a drawn transition would be widened again
        # The floor lies 60 dB below the goal, because the minimum phase in the passband depends on the stopband as well
        h = _build_lin_proto(recipe, Float64[], ws, n_taps, (wp, ws_e), target_sb_db)
        mag = max.(abs.(eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, h)), 1e-3 * mag_floor)
        mask = Bool[2π * f / fs_hz <= wp for f in freqs]
        return mag, mask, (wp, ws_e)
    end
    eq_b = _parse_eq_bands(rspec)
    if !isempty(eq_b)
        H = eval_eq_bank_response(eq_b, freqs; preamp_db=Float64(get(rspec, "preamp_db", 0.0)))
        mag = max.(abs.(H), mag_floor)
        lo, hi = Float64(get(rspec, "band_low_hz", 20.0)), Float64(get(rspec, "band_high_hz", 0.45 * fs_hz))
        return mag, Bool[lo <= f <= hi for f in freqs], nothing
    end
    if ref_iir !== nothing
        H = eval_crossover_response(ref_iir, freqs)
        mag = max.(abs.(H), mag_floor)
        return mag, Bool[abs(H[k]) >= 0.05 for k in eachindex(freqs)], nothing
    end
    if haskey(_block(rspec, "measurement"), "file")
        spec = build_spec_from_recipe(recipe, base_dir)
        grid = build_target_grid(spec, ws)
        c = spec.constraints
        return max.(grid.eq_mag_lin, mag_floor), Bool[c.band_low_hz <= f <= c.band_high_hz for f in freqs], nothing
    end
    throw(ArgumentError("[specification] does not say which response the filter must have"))
end

function _tfs_band_edges(rspec::AbstractDict, fs_hz::Float64)::Tuple{Float64, Float64}
    raw = get(_block(rspec, "phase"), "tfs_transition_hz", nothing)
    if raw isa AbstractVector && length(raw) == 2
        f1, f2 = Float64(raw[1]), Float64(raw[2])
        0.0 < f1 < f2 < 0.5 * fs_hz || throw(ArgumentError("[specification.phase].tfs_transition_hz must satisfy 0 < f1 < f2 < fs/2"))
        return (f1, f2)
    elseif raw isa Real
        fc = Float64(raw)
        f1, f2 = clamp(0.6 * fc, 20.0, 0.40 * fs_hz), clamp(1.6 * fc, 40.0, 0.46 * fs_hz)
        f1 < f2 || throw(ArgumentError("[specification.phase].tfs_transition_hz scalar produced invalid transition band"))
        return (f1, f2)
    end
    return (clamp(0.03 * fs_hz, 20.0, 0.12 * fs_hz), clamp(0.10 * fs_hz, 80.0, 0.30 * fs_hz))
end

function _run_phase_policy_fir_recipe(recipe::AbstractDict, base_dir::AbstractString, out_dir::AbstractString, targets, spdx)
    rspec, rdes, rqnt = _block(recipe, "specification"), _block(recipe, "design"), _block(recipe, "quantization")
    pha = _block(rspec, "phase")
    name = String(recipe["name"])
    policy = String(pha["policy"]) # checked by normalize_recipe

    fs_hz = Float64(get(rspec, "fs_hz", 48_000.0))
    n_taps = Int(get(rdes, "n_taps", 255))
    n_taps >= 7 || throw(ArgumentError("n_taps must be >= 7 with [specification.phase]"))
    n_fft = next_pow2(max(16 * n_taps, 4096))
    ws = SpectralWorkspace(n_fft)
    freqs = Float64[(k - 1) * fs_hz / n_fft for k in 1:(ws.n_rfft)]
    ref_iir = _parse_ref_iir(rspec)
    target_sb_db = max(Float64(get(rspec, "min_stopband_atten_db", 100.0)), 100.0)
    mag_rfft, pb_mask, lp_edges = _build_phase_target_mag(recipe, base_dir, freqs, fs_hz, ws, ref_iir, n_taps, target_sb_db)
    pd_raw = get(pha, "pd_lift_db", nothing)
    pd_lift_opt = pd_raw === nothing ? nothing : Float64(pd_raw)

    q_str = uppercase(String(get(rqnt, "coeff_format", "Q1.23")))
    q_coeff = if q_str in ("FLOAT64", "Q1.31", "DS32")
        QFormatSpec(1, 31)
    elseif q_str == "FLOAT32"
        QFormatSpec(1, 23)
    else
        _parse_qformat(q_str)
    end

    min_tgt = build_phase_target(PHASE_POLICY_MINIMUM, mag_rfft, fs_hz, ws)
    phi_min = min_tgt.intrinsic_phase_rad
    d_lin = 0.5 * Float64(n_taps - 1)
    alpha = clamp(Float64(get(pha, "blend_alpha", 0.75)), 0.0, 1.0)
    apo_r = clamp(Float64(get(pha, "apodizing_rolloff", 0.2)), 0.0, 1.0)
    d_req = Float64(get(rspec, "target_delay_samples", clamp(0.25 * (n_taps - 1), 2.0, d_lin)))

    op_c_max_dev = 0.0
    fac = (lift_db=nothing, mode="not_applicable", zero_margin=nothing, note="")
    notches = _exact_notches(rspec, lp_edges, fs_hz)
    proto(n) = isempty(notches) ? _build_lin_proto(recipe, mag_rfft, ws, n, lp_edges, target_sb_db) :
        _build_notch_proto(recipe, mag_rfft, notches, freqs, fs_hz, ws, n, target_sb_db)
    function minphase_taps()
        # The window gives an odd length: for an even n_taps the last tap is dropped, except with a notch, which that would fill
        h = proto(iseven(n_taps) && !isempty(notches) ? n_taps - 1 : n_taps)
        h_mp, how = _factor_minphase_proto(h, n_taps, freqs, fs_hz, ws, lp_edges, pd_lift_opt, q_coeff)
        return [h_mp; zeros(n_taps - length(h_mp))], how
    end
    phi_target = zeros(Float64, ws.n_rfft)
    delay_used = d_lin
    h_f64 = if policy == "linear"
        delay_used = d_lin
        phi_target = apply_causalization(zeros(Float64, ws.n_rfft), freqs, fs_hz, d_lin)
        _build_lin_proto(recipe, mag_rfft, ws, n_taps, lp_edges, target_sb_db)
    elseif policy == "minimum"
        delay_used = 0.0
        phi_target = copy(phi_min)
        h_mp, fac = minphase_taps()
        h_mp
    elseif policy == "maximum"
        delay_used = Float64(n_taps - 1)
        h_mp, fac = minphase_taps()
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
            h_mp, fac = minphase_taps()
            h_mp
        else
            synthesize_prescribed_phase_fir(mag_rfft, tgt, n_taps, fs_hz, ws; delay_samples=0.0, taper_fraction=0.0)
        end
    elseif policy == "mixed_tfs"
        f1, f2 = _tfs_band_edges(rspec, fs_hz)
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
        # The target is already the response of a windowed filter: a second window would widen its transition
        ab = ArbitraryPhaseBlend(fill(apo_r, ws.n_rfft), fill(1.0 - apo_r, ws.n_rfft), zeros(Float64, ws.n_rfft); anchor_phase_rad=0.0)
        tgt_ap = build_phase_target(PHASE_POLICY_ARBITRARY, mag_rfft, fs_hz, ws; arbitrary_spec=ab)
        phi_target = apply_causalization(tgt_ap.intrinsic_phase_rad, freqs, fs_hz, delay_used)
        synthesize_prescribed_phase_fir(mag_rfft, tgt_ap, n_taps, fs_hz, ws; delay_samples=delay_used, taper_fraction=0.03)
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
    taps_int = quantize_taps_to_int64(h_f64, q_coeff)
    h_q = Float64.(taps_int) ./ ldexp(1.0, q_coeff.frac_bits)

    H_real = eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, h_q)
    gd_real = group_delay_samples!(Vector{Float64}(undef, ws.n_rfft), ws, h_q)
    pb_idx = findall(pb_mask)
    isempty(pb_idx) && (pb_idx = collect(1:ws.n_rfft))
    # With drawn band edges the passband goal is 0 dB; `mag_rfft` is then only the filter that the phase was derived from
    goal(k) = lp_edges === nothing ? max(mag_rfft[k], 1e-12) : 1.0
    mag_err_db = Float64[20.0 * log10(max(abs(H_real[k]), 1e-12) / goal(k)) for k in pb_idx]
    ph_err_rad = Float64[abs(angle(cis(angle(H_real[k]) - phi_target[k]))) for k in pb_idx]
    gd_pb = gd_real[pb_idx]
    prering_peak_db = compute_preringing_db(h_q)
    prering_osc_db = compute_oscillatory_preringing_db(h_q)
    sb_atten_db = if lp_edges !== nothing
        sb_idx = findall(k -> 2π * freqs[k] / fs_hz >= lp_edges[2], eachindex(freqs))
        isempty(sb_idx) ? nothing : -20.0 * log10(max(maximum(abs, @view H_real[sb_idx]), 1e-15))
    else
        nothing
    end

    sc_cert = if policy in ("minimum", "natural")
        _certify_exact(h_q)
    elseif policy == "maximum"
        _certify_exact(reverse(h_q))
    else
        nothing
    end
    schur_status = sc_cert === nothing ? "not_applicable" : string(sc_cert.status)
    schur_max_k = sc_cert === nothing || isnan(sc_cert.max_reflection_coeff) ? nothing : sc_cert.max_reflection_coeff

    # Emit verified manifest v0.1.0 through fail-closed ExportGate before writing any bytes or invoking GlobalExporter.
    sym = h_q == reverse(h_q) ? "EVEN_SYMMETRIC" : "NONE"
    q_io = q_coeff.frac_bits > 24 ? QFormatSpec(1, 15) : QFormatSpec(1, 23)
    fs_i = round(Int, fs_hz)
    sm_req = lowercase(String(get(rdes, "resolved_method", "")))
    syn_enum, syn_backend = if policy == "linear" && sm_req == "remez" && lp_edges !== nothing
        ("FILIP_REMEZ", "design_remez_lowpass")
    elseif policy == "linear"
        ("HOUSEHOLDER_QR_WLS", lp_edges === nothing ? "synthesize_linear_windowed" : "kaiser_sinc_lowpass")
    elseif policy in ("minimum", "maximum") || (policy == "natural" && ref_iir === nothing)
        ("CONVEX_AUTOCORR_PD_CHOLESKY_OW",
            fac.mode == "zero_extraction" ? "unit_circle_zero_extraction" : "pd_lifted_kolmogorov_factorization")
    elseif policy == "natural"
        # Frozen v0.1.0 schema lacks PRESCRIBED_PHASE_IFFT; exact backend recorded in report.synthesis_backend.
        ("HOUSEHOLDER_QR_WLS", "synthesize_prescribed_phase_fir")
    elseif policy == "mixed_tfs"
        ("HOUSEHOLDER_QR_WLS", "synthesize_prescribed_phase_fir_tfs")
    elseif policy == "apodizing"
        ("HOUSEHOLDER_QR_WLS", "synthesize_prescribed_phase_fir")
    elseif lp_edges !== nothing && n_taps <= 1_025
        ("COMPLEX_SOCP_LOW_DELAY", "design_low_delay_fir_socp")
    else
        ("HOUSEHOLDER_QR_WLS", "synthesize_prescribed_phase_fir_low_delay")
    end
    req_sb = (lp_edges !== nothing && haskey(rspec, "min_stopband_atten_db")) ? Float64(rspec["min_stopband_atten_db"]) : 0.0
    sb_bands = req_sb > 0.0 ? [(lp_edges[2], Float64(π))] : nothing
    sb_max = req_sb > 0.0 ? -req_sb : nothing
    pb_bands = lp_edges === nothing ? nothing : [(0.0, lp_edges[1])]
    pb_max = lp_edges === nothing ? nothing : _passband_limit_db(recipe)
    bundle = emit_manifest_v0_bundle(
        recipe, out_dir, name;
        topology=sym == "NONE" ? "FIR_TRANSPOSED" : "FIR_SYMMETRIC_FOLDED",
        synthesis=syn_enum,
        quantization_method="ROUND_HALF_TO_EVEN",
        fs_in=fs_i, fs_out=fs_i,
        q_in=q_io, q_coeff=q_coeff, q_out=q_io,
        banks=[ManifestBankSpec("phase_$(policy)", sym, taps_int)],
        ripple_db=maximum(mag_err_db) - minimum(mag_err_db), atten_db=something(sb_atten_db, 0.0),
        schur_ref=(sc_cert !== nothing && sc_cert.status == :strictly_minimum_phase) ? sc_cert.max_reflection_coeff : nothing,
        targets=targets, spdx=spdx, families=_families(recipe),
        stopbands_rad=sb_bands, max_stopband_db=sb_max, passbands_rad=pb_bands, max_passband_ripple_db=pb_max,
    )
    manifest, mpath = bundle.manifest, bundle.manifest_path
    cb = lp_edges === nothing ? nothing : certify_manifest_continuous_stopband(manifest, [(lp_edges[2], Float64(π))];
        target_stopband_db=sb_max, fail_closed=(sb_max !== nothing))

    rep = Dict{String, Any}(
        "workflow" => "FIR_SYNTHESIS",
        "phase_policy" => policy, "synthesis_method_enum" => syn_enum, "synthesis_backend" => syn_backend,
        "synthesis_enum_note" => "manifest oracleProvenance.synthesisMethod uses frozen v0.1.0 schema enum; see synthesis_backend for exact Julia routine",
        "n_taps" => n_taps, "fs_hz" => fs_hz,
        "target_delay_samples" => delay_used,
        "pb_mag_rms_err_db" => sqrt(sum(abs2, mag_err_db) / length(mag_err_db)),
        "pb_mag_max_err_db" => maximum(abs, mag_err_db),
        "stopband_atten_db" => sb_atten_db,
        "phase_err_rms_rad" => sqrt(sum(abs2, ph_err_rad) / length(ph_err_rad)),
        "phase_err_max_rad" => maximum(ph_err_rad),
        "gd_mean_samples" => sum(gd_pb) / length(gd_pb),
        "gd_max_samples" => maximum(gd_pb),
        "preringing_peak_db" => prering_peak_db,
        "preringing_osc_db" => prering_osc_db,
        "operator_c_max_unit_dev" => op_c_max_dev,
        "effective_pd_lift_db" => fac.lift_db,
        "pd_lift_mode" => fac.mode,
        "unit_circle_zero_margin" => fac.zero_margin,
        "coeff_format" => q_str,
        "schur_cohn_status" => schur_status,
        "schur_cohn_max_k" => schur_max_k,
        "solver_warnings" => get(rdes, "warnings", String[]),
    )
    isempty(fac.note) || (rep["solver_warnings"] = [rep["solver_warnings"]; "$(fac.note); the positive-definite lift was used"])
    if fac.mode != "not_applicable" && !isempty(notches)
        depth = Float64[20.0 * log10(max(abs(sum(h_q[i] * cis(-2π * b.fc_hz / fs_hz * (i - 1)) for i in 1:n_taps)), 1e-15)) for b in notches]
        rep["notch_hz"], rep["notch_depth_db"] = Float64[b.fc_hz for b in notches], depth
        rep["solver_warnings"] = [rep["solver_warnings"]; _notch_warnings(notches, fs_hz, n_taps, target_sb_db)]
        fac.mode == "zero_extraction" ||
            push!(rep["solver_warnings"], "the positive-definite lift limits the notch depth to $(round(maximum(depth); digits=1)) dB")
    end
    cb !== nothing && (rep["continuous_post_quantization_bound"] = _continuous_bound_report_dict(cb))
    pb_bands !== nothing && (rep["continuous_passband_bound"] = _continuous_passband_report_dict(
        certify_manifest_continuous_passband(manifest, pb_bands; max_passband_ripple_db=pb_max)))
    ret = (
        workflow="FIR_SYNTHESIS",
        phase_policy=policy, taps_f64=h_f64, taps_q=h_q, taps_int=taps_int,
        gate3=rep, schur_status=schur_status,
        manifest=manifest, manifest_path=mpath,
    )
    gx = _apply_global_export(recipe, ret, out_dir; stem=name, ir_class=:fir_single, spdx=spdx,
        fs_hz=fs_hz, manifest=manifest, sampled_ir=h_q, recipe_result=ret)
    if gx !== nothing && haskey(gx, :output_quantizer)
        rep["output_quantizer"] = JSON3.read(read(gx[:output_quantizer][1], String), Dict{String, Any})
    end
    rpath = _write_json(joinpath(out_dir, "$(name)_report.json"), rep)
    return merge(ret, (report_path=rpath, global_exports=gx))
end
