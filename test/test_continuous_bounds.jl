# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using JSON3
using Random
using PhaseCraft
using PhaseCraft.ContinuousBounds
using PhaseCraft.Contracts: ProductionExportBlockedError
using PhaseCraft.ExportGate: assert_export_allowed, certify_manifest_continuous_passband,
    certify_manifest_continuous_stopband
using PhaseCraft.FilipRemez: RemezBand, design_filip_remez
using PhaseCraft.FixedPoint: QFormatSpec, compute_l1_acc_bits
using PhaseCraft.ManifestV0Exporter: ManifestBankSpec, OracleProvenanceSpec, ParhiFoldedEdge,
    ParhiScheduleSpec, SiliconResourceBudget, build_manifest_v0, quantize_taps_to_int64
using PhaseCraft.PhaseEngine: factor_minimum_phase_pei_lin
using PhaseCraft.RecipeRunner: compile_recipe
using PhaseCraft.SpectralFFTL: SpectralWorkspace, eval_freq_response!

@inline function _exact_fir_eval(h::Vector{Float64}, w::Float64)::ComplexF64
    return sum(h[n] * cis(-w * Float64(n - 1)) for n in eachindex(h))
end

@testset "Continuous-Frequency Analytic FIR Bounds (Peano/Lipschitz + IEEE-754 + NBR 5891)" begin
    # The stopband peak of this filter is proved in exact arithmetic (experiments/formal_proof): the envelope lies just above it
    proof = JSON3.read(read(joinpath(@__DIR__, "..", "experiments", "formal_proof", "certificate.json"), String))
    exact(s) = //(parse.(BigInt, split(s, "/"))...)
    proved = proof.lowpass.stopband_peak
    envelope = bound_fir_band_continuous(proof.lowpass.taps_int ./ 2.0^23, π / 3, Float64(π); n_fft=65536).continuous_upper_mag
    @test exact(proved.upper) <= envelope <= 1.01 * exact(proved.upper)

    # 1. Deep-stopband Type-I linear-phase Remez LPF
    bands = [
        RemezBand(0.0, 0.20 * π, 1.0, 1.0),
        RemezBand(0.35 * π, Float64(π), 0.0, 10.0),
    ]
    rem = design_filip_remez(63, bands)
    h_lp = rem.taps_f64

    # Check both passband and stopband at coarse n_fft=2048 against 65536-pt ultra-dense truth
    ws_dense = SpectralWorkspace(65536)
    H_dense = eval_freq_response!(Vector{ComplexF64}(undef, ws_dense.n_rfft), ws_dense, h_lp)
    w_dense = Float64[(k - 1) * 2π / 65536 for k in 1:(ws_dense.n_rfft)]

    for (w_lo, w_hi, is_sb) in ((0.0, 0.20 * π, false), (0.35 * π, Float64(π), true))
        b = bound_fir_band_continuous(h_lp, w_lo, w_hi; n_fft=2048)
        idx = findall(w -> w_lo <= w <= w_hi, w_dense)
        true_max = maximum(abs(H_dense[k]) for k in idx)
        true_min = minimum(abs(H_dense[k]) for k in idx)
        @test b.continuous_upper_mag >= true_max
        @test b.continuous_lower_mag <= true_min
        @test b.margin_2nd_order < b.margin_1st_order # O(dw^2) strictly tighter than O(dw)
        if is_sb
            # Adaptive n_fft=0 auto-sizing must certify 60 dB without manual FFT tuning
            cert_auto = certify_fir_stopband_continuous(h_lp, w_lo, w_hi, 60.0)
            @test cert_auto.passed
            @test cert_auto.bound.continuous_stopband_atten_db > 60.0
        else
            @test b.continuous_passband_ripple_db < 0.15
        end
    end

    # 2. Deep stopband (> 90 dB) adaptive n_fft=0 certification (prevents L_2 = Theta(N^2) stall)
    rem_deep = design_filip_remez(101, [
        RemezBand(0.0, 0.18 * π, 1.0, 1.0),
        RemezBand(0.35 * π, Float64(π), 0.0, 10.0),
    ])
    cert_deep = certify_fir_stopband_continuous(rem_deep.taps_f64, 0.35 * π, Float64(π), 90.0)
    @test cert_deep.passed
    @test cert_deep.bound.continuous_stopband_atten_db >= 90.0
    @test cert_deep.bound.n_fft >= 16384

    # 3. Adversarial inter-bin peak & notch placed strictly halfway between two FFT bins
    N_adv = 63
    M_coarse = 256 # exact next_pow2(4 * N_adv)
    dw_c = 2.0 * Float64(π) / Float64(M_coarse)
    k_mid = 47
    w_mid = (Float64(k_mid) + 0.5) * dw_c
    mid_idx = (N_adv - 1) >> 1
    h_peak = Float64[(2.0 / N_adv) * cos(w_mid * Float64((n - 1) - mid_idx)) for n in 1:N_adv]
    true_peak_mid = abs(_exact_fir_eval(h_peak, w_mid))
    b_peak = bound_fir_band_continuous(h_peak, (k_mid - 2) * dw_c, (k_mid + 3) * dw_c; n_fft=M_coarse)
    # Discrete grid strictly misses the off-grid peak; continuous envelope strictly encloses it
    @test b_peak.grid_max_mag < true_peak_mid
    @test b_peak.continuous_upper_mag >= true_peak_mid

    h_notch = Float64[((n - 1) == mid_idx ? 1.0 : 0.0) - h_peak[n] for n in 1:N_adv]
    true_min_mid = abs(_exact_fir_eval(h_notch, w_mid))
    b_notch = bound_fir_band_continuous(h_notch, (k_mid - 2) * dw_c, (k_mid + 3) * dw_c; n_fft=M_coarse)
    @test b_notch.grid_min_mag > true_min_mid
    @test b_notch.continuous_lower_mag <= true_min_mid

    # 4. Asymmetric non-linear-phase FIR (random decaying impulse) — verifies phase-centering c1/c2
    rng = MersenneTwister(20261217)
    h_asym = Float64[randn(rng) * exp(-0.07 * (n - 1)) for n in 1:47]
    H_asym = eval_freq_response!(Vector{ComplexF64}(undef, ws_dense.n_rfft), ws_dense, h_asym)
    b_asym = bound_fir_band_continuous(h_asym, 0.12 * π, 0.88 * π; n_fft=2048)
    idx_a = findall(w -> 0.12 * π <= w <= 0.88 * π, w_dense)
    @test b_asym.continuous_upper_mag >= maximum(abs(H_asym[k]) for k in idx_a)
    @test b_asym.continuous_lower_mag <= minimum(abs(H_asym[k]) for k in idx_a)

    # 5. Minimum-phase FIR & Hz-domain wrapper
    h_mp = factor_minimum_phase_pei_lin(h_lp).taps
    H_mp = eval_freq_response!(Vector{ComplexF64}(undef, ws_dense.n_rfft), ws_dense, h_mp)
    b_hz = bound_fir_band_continuous_hz(h_mp, 8_400.0, 24_000.0, 48_000.0; n_fft=4096)
    idx_m = findall(w -> 2π * 8_400.0 / 48_000.0 <= w <= Float64(π), w_dense)
    @test b_hz.continuous_upper_mag >= maximum(abs(H_mp[k]) for k in idx_m)
    @test b_hz.continuous_lower_mag <= minimum(abs(H_mp[k]) for k in idx_m)

    # 6. Higham (2002) conservative upward inflation on L1/L2 constants
    lc = fir_lipschitz_constants(h_lp)
    raw_l1_norm = sum(abs, h_lp)
    raw_l1_d = sum(abs((i - 1) - lc.c1) * abs(h_lp[i]) for i in eachindex(h_lp))
    raw_l2_d = sum(((i - 1) - lc.c2)^2 * abs(h_lp[i]) for i in eachindex(h_lp))
    @test lc.l1_norm > raw_l1_norm
    @test lc.l1_deriv > raw_l1_d
    @test lc.l2_second_deriv > raw_l2_d

    # 7. Metrological reporting: ABNT NBR 5891:2014 (nominal) + Rump (2010) outward decimal rounding
    s_pb = summarize_continuous_bound(bound_fir_band_continuous(h_lp, 0.0, 0.20 * π; n_fft=4096); digits=3)
    b_pb = bound_fir_band_continuous(h_lp, 0.0, 0.20 * π; n_fft=4096)
    @test s_pb.continuous_upper_db >= b_pb.continuous_upper_db
    @test s_pb.continuous_lower_db <= b_pb.continuous_lower_db
    @test s_pb.continuous_stopband_atten_db <= b_pb.continuous_stopband_atten_db
    @test s_pb.continuous_passband_ripple_db >= b_pb.continuous_passband_ripple_db
    @test s_pb.margin_1st_order >= b_pb.margin_1st_order
    @test s_pb.margin_2nd_order >= b_pb.margin_2nd_order

    # Exact ABNT NBR 5891:2014 half-to-even tie-breaking on nominal fields
    b_tie = ContinuousBandBound(
        0.0, 1.0, 4096, 0.00125, 0.0, 0.0, 0.0, 0.0,
        0.12345, 0.12355, 0.00011, 0.00001, 1.0, 0.9,
        0.00011, -0.91514, 60.12349, 0.04511,
    )
    s_tie = summarize_continuous_bound(b_tie; digits=4)
    @test s_tie.grid_max_mag == 0.1234 # half-to-even: 4 is even
    @test s_tie.grid_min_mag == 0.1236 # half-to-even: 6 is even
    @test s_tie.dw_rad == 0.0012       # half-to-even: 2 is even
    @test s_tie.continuous_stopband_atten_db == 60.1234 # RoundDown preserves soundness
    @test s_tie.continuous_passband_ripple_db == 0.0452 # RoundUp preserves soundness

    # 8. Exact-zero impulse (F16: lower_db == -Inf, never -300.0), ultra-narrow band, single-point & invalid inputs
    b_zero = bound_fir_band_continuous(zeros(Float64, 15), 0.0, Float64(π))
    @test b_zero.continuous_upper_mag == 0.0 && b_zero.continuous_lower_mag == 0.0
    @test b_zero.continuous_upper_db == -Inf && b_zero.continuous_lower_db == -Inf
    b_tiny_h = bound_fir_band_continuous(fill(1e-12, 15), 0.0, Float64(π))
    @test isfinite(b_tiny_h.continuous_upper_db) && b_tiny_h.continuous_upper_db < -200.0
    # Verify outward BigFloat(128) rounding soundness against 512-bit reference
    b_chk = bound_fir_band_continuous(h_lp, 0.0, 0.20 * π; n_fft=4096)
    setprecision(BigFloat, 512) do
        @test BigFloat(b_chk.continuous_upper_db) >= BigFloat(20) * log10(BigFloat(b_chk.continuous_upper_mag))
        @test BigFloat(b_chk.continuous_lower_db) <= BigFloat(20) * log10(BigFloat(b_chk.continuous_lower_mag))
    end
    b_pt = bound_fir_band_continuous(h_lp, 0.1 * π, 0.1 * π; n_fft=512)
    @test b_pt.continuous_upper_mag >= b_pt.continuous_lower_mag
    b_tiny = bound_fir_band_continuous(h_lp, 0.25, nextfloat(0.25); n_fft=512)
    @test b_tiny.continuous_upper_mag >= b_tiny.continuous_lower_mag
    @test_throws ArgumentError bound_fir_band_continuous(Float64[], 0.0, 1.0)
    @test_throws ArgumentError bound_fir_band_continuous(Float64[1.0, NaN], 0.0, 1.0)
    @test_throws ArgumentError bound_fir_band_continuous(Float64[1.0, 0.5], 2.0, 1.0)
    @test_throws ArgumentError summarize_continuous_bound(b_zero; digits=-1)

    # 8b. Analytic fp_pad: grows with N and log2(M), dominates the actual FFTL node error, and
    # exact_nodes=true (BigFloat(128) nodes, no FFT) agrees with the default envelope
    pad = PhaseCraft.ContinuousBounds._fp_pad
    @test issorted([pad(n, 4096, 1.0) for n in (31, 63, 127, 255, 511)]; lt=<=)
    @test issorted([pad(63, 1 << m, 1.0) for m in 12:18]; lt=<=)
    @test pad(63, 4096, 0.0) == 0.0
    for h_t in (h_lp, h_asym), M_t in (1024, 4096)
        ws_t = SpectralWorkspace(M_t)
        H_t = eval_freq_response!(Vector{ComplexF64}(undef, ws_t.n_rfft), ws_t, h_t)
        err = setprecision(BigFloat, 256) do
            maximum(1:97:(ws_t.n_rfft)) do k
                z = cispi(-BigFloat(2 * (k - 1)) / M_t)
                Float64(abs(evalpoly(z, BigFloat.(h_t)) - H_t[k]))
            end
        end
        @test err <= pad(length(h_t), M_t, sum(abs, h_t))
    end
    for (w_lo, w_hi) in ((0.0, 0.20 * π), (0.35 * π, Float64(π)))
        b_fft = bound_fir_band_continuous(h_lp, w_lo, w_hi; n_fft=1024)
        b_ex = bound_fir_band_continuous(h_lp, w_lo, w_hi; n_fft=1024, exact_nodes=true)
        @test b_ex.n_fft == b_fft.n_fft
        @test isapprox(b_ex.continuous_upper_mag, b_fft.continuous_upper_mag; atol=1e-12)
        @test isapprox(b_ex.continuous_lower_mag, b_fft.continuous_lower_mag; atol=1e-12)
        @test b_ex.margin_2nd_order < b_fft.margin_2nd_order # no FFT term in the pad
        w_in = range(w_lo, w_hi; length=301)
        @test b_ex.continuous_upper_mag >= maximum(w -> abs(_exact_fir_eval(h_lp, w)), w_in)
        @test b_ex.continuous_lower_mag <= minimum(w -> abs(_exact_fir_eval(h_lp, w)), w_in)
    end

    # 9. ExportGate certify_manifest_continuous_stopband on quantized manifest taps (h_Q)
    function _cb_test_manifest(taps_f64::Vector{Float64}, q_c::QFormatSpec, id::String)
        taps_int = quantize_taps_to_int64(taps_f64, q_c)
        q_in = QFormatSpec(1, 23)
        max_l1 = sum(abs(BigInt(t)) for t in taps_int; init=BigInt(0))
        acc_frac = q_in.frac_bits + q_c.frac_bits
        q_acc = QFormatSpec(max(2, compute_l1_acc_bits(q_in.total_bits, max_l1) - acc_frac + 1), acc_frac)
        prov = OracleProvenanceSpec("JULIA_BIGFLOAT", "PhaseCraft 0.1.0", 256, "FILIP_REMEZ",
            "ROUND_HALF_TO_EVEN", 16, 20261220, 0.1, 60.0, nothing, 0.5, nothing)
        parhi = ParhiScheduleSpec("UNFOLDED_PARALLEL", 1, 1, nothing, 2, true, false,
            ParhiFoldedEdge[], [SiliconResourceBudget("XC7A50T", 10, 0)])
        return build_manifest_v0(
            manifest_id=id, project_scope="SHARED", provenance=prov, topology="FIR_SYMMETRIC_FOLDED",
            input_sample_rate_hz=48_000, output_sample_rate_hz=48_000, fabric_clock_hz=98_304_000,
            input_format=q_in, coeff_format=q_c, accumulator_format=q_acc, output_format=q_in,
            rounding_mode="CONVERGENT_HALF_TO_EVEN", overflow_policy="SYMMETRIC_SATURATE",
            parhi_schedule=parhi, banks=[ManifestBankSpec("cb_main", "EVEN_SYMMETRIC", taps_int)],
        )
    end

    m_q23 = _cb_test_manifest(rem_deep.taps_f64, QFormatSpec(1, 23), "cb_q23_pass")
    cert_q23 = certify_manifest_continuous_stopband(m_q23, [(0.35 * π, Float64(π))]; target_stopband_db=-60.0, fail_closed=true)
    @test cert_q23.passed
    @test cert_q23.worst_upper_bound_db >= cert_q23.nominal_worst_db
    @test cert_q23.worst_upper_bound_db <= -60.0
    @test cert_q23.inter_sample_margin_db >= 0.0
    @test cert_q23.min_acc_bits_l1_bound == m_q23["payload"]["bitGrowthAndGain"]["minAccBitsL1Bound"]
    @test assert_export_allowed(m_q23; stopbands_rad=[(0.35 * π, Float64(π))], max_stopband_db=-60.0) === nothing
    @info "ExportGate Q1.23 continuous stopband" nominal_db = cert_q23.nominal_worst_db upper_db = cert_q23.worst_upper_bound_db margin_db = cert_q23.inter_sample_margin_db

    # Coarse Q1.7 quantization degrades deep stopband and MUST fail closed with ProductionExportBlockedError
    m_q7 = _cb_test_manifest(rem_deep.taps_f64, QFormatSpec(1, 7), "cb_q7_fail")
    cert_q7 = certify_manifest_continuous_stopband(m_q7, [(0.35 * π, Float64(π))]; target_stopband_db=-60.0, fail_closed=false)
    @test !cert_q7.passed && cert_q7.worst_upper_bound_db > -60.0
    @test_throws ProductionExportBlockedError certify_manifest_continuous_stopband(m_q7, [(0.35 * π, Float64(π))]; target_stopband_db=-60.0, fail_closed=true)
    @test_throws ProductionExportBlockedError assert_export_allowed(m_q7; stopbands_rad=[(0.35 * π, Float64(π))], max_stopband_db=-60.0)
    # F34 regression: fail-closed ExportGate blocks BEFORE creating output directory or writing any files
    blocked_dir = joinpath(mktempdir(), "must_not_exist")
    @test_throws ProductionExportBlockedError PhaseCraft.ExportGate.export_impulse_bundle(
        m_q7, blocked_dir, "blocked";
        stopbands_rad=[(0.35 * π, Float64(π))], max_stopband_db=-60.0,
    )
    @test !isdir(blocked_dir)
    @test_throws ProductionExportBlockedError PhaseCraft.ExportGate.export_codegen_bundle(
        m_q7, blocked_dir, "blocked";
        stopbands_rad=[(0.35 * π, Float64(π))], max_stopband_db=-60.0,
    )
    @test !isdir(blocked_dir)
    @info "ExportGate Q1.7 fail-closed stopband" nominal_db = cert_q7.nominal_worst_db upper_db = cert_q7.worst_upper_bound_db margin_db = cert_q7.inter_sample_margin_db

    # Without a target there is no pass/fail verdict: telemetry only, never a vacuous `true`
    @test cert_q23.passed === true && cert_q23.status === :certified_pass
    @test cert_q7.passed === false && cert_q7.status === :certified_fail
    cert_tel = certify_manifest_continuous_stopband(m_q23, [(0.35 * π, Float64(π))]; fail_closed=true)
    @test cert_tel.passed === nothing && cert_tel.status === :telemetry_only

    # 10. Continuous passband-ripple certificate on h_Q
    pb = [(0.0, 0.18 * π)]
    pb_q23 = certify_manifest_continuous_passband(m_q23, pb; max_passband_ripple_db=0.1, fail_closed=true)
    @test pb_q23.passed === true && pb_q23.status === :certified_pass
    @test pb_q23.nominal_ripple_db <= pb_q23.worst_ripple_upper_db <= 0.1
    pb_tel = certify_manifest_continuous_passband(m_q23, pb)
    @test pb_tel.passed === nothing && pb_tel.status === :telemetry_only
    pb_q7 = certify_manifest_continuous_passband(m_q7, pb; max_passband_ripple_db=0.1)
    @test pb_q7.passed === false && pb_q7.status === :certified_fail
    @test_throws ProductionExportBlockedError certify_manifest_continuous_passband(m_q7, pb; max_passband_ripple_db=0.1, fail_closed=true)
    @test_throws ArgumentError certify_manifest_continuous_passband(m_q23, Tuple{Float64, Float64}[])
    @test assert_export_allowed(m_q23; passbands_rad=pb, max_passband_ripple_db=0.1) === nothing
    @test_throws ProductionExportBlockedError assert_export_allowed(m_q7; passbands_rad=pb, max_passband_ripple_db=0.1)
    # A limit without its band (or the reverse) must not silently skip the gate
    @test_throws ArgumentError assert_export_allowed(m_q23; max_passband_ripple_db=0.1)

    # CLI: a passband limit gates all three single-stage handlers before any byte is written
    function _pb_recipe(dir, tag, body, limit)
        path = joinpath(dir, "$(tag).toml")
        write(path, "schemaVersion = \"0.3.0\"\nname = \"$(tag)\"\n" * replace(body, "[specification]" => "[specification]\nfs_hz = 48000.0\n$(limit)"))
        return path
    end
    lp_edges_toml = "[specification]\npassband_edge = 0.2\nstopband_edge = 0.35\n"
    pb_cases = (
        ("pb_hb", "workflow = \"MULTIRATE_FIR\"\n[specification]\npassband_edge = 0.4\n[design]\ntopology = \"half_band\"\nn_taps = 31\n"),
        ("pb_wls", "workflow = \"FIR_SYNTHESIS\"\n" * lp_edges_toml * "[design]\nmethod = \"wls_qr\"\nn_taps = 41\n"),
        ("pb_phase", "workflow = \"FIR_SYNTHESIS\"\n" * lp_edges_toml * "[specification.phase]\npolicy = \"linear\"\n[design]\nn_taps = 63\n"),
    )
    tmp_pb = mktempdir()
    for (tag, body) in pb_cases
        ok = compile_recipe(_pb_recipe(tmp_pb, tag, body, "max_passband_ripple_db = 1.0"), joinpath(tmp_pb, tag * "_ok"); render_plots=false)
        d = JSON3.read(read(ok.report_path, String), Dict{String, Any})["continuous_passband_bound"]
        @test d["status"] == "certified_pass" && d["passed"] === true
        @test d["nominal_ripple_db"] <= d["ripple_upper_bound_db"] <= 1.0
        tel = compile_recipe(_pb_recipe(tmp_pb, tag, body, ""), joinpath(tmp_pb, tag * "_tel"); render_plots=false)
        dt = JSON3.read(read(tel.report_path, String), Dict{String, Any})["continuous_passband_bound"]
        @test dt["status"] == "telemetry_only" && dt["passed"] === nothing
        blocked = joinpath(tmp_pb, tag * "_blocked")
        @test_throws ProductionExportBlockedError compile_recipe(
            _pb_recipe(tmp_pb, tag, body, "max_passband_ripple_db = 1e-7"), blocked; render_plots=false)
        @test !isdir(blocked) || isempty(readdir(blocked))
    end

    # CLI report integration for low_delay_socp_lowpass.toml and half_band_decimator.toml
    tmp_cb = mktempdir()
    cb_recipes = normpath(joinpath(@__DIR__, "..", "examples", "recipes"))
    for fname in ("low_delay_socp_lowpass.toml", "half_band_decimator.toml")
        r = compile_recipe(joinpath(cb_recipes, fname), joinpath(tmp_cb, splitext(fname)[1]); render_plots=false)
        @test isfile(r.report_path)
        rep = JSON3.read(read(r.report_path, String), Dict{String, Any})
        @test haskey(rep, "continuous_post_quantization_bound")
        cb = rep["continuous_post_quantization_bound"]
        @test cb["certified_on"] == "quantized_manifest_taps"
        @test cb["status"] == "certified_pass" && cb["passed"] === true
        @test cb["worst_upper_bound_db"] >= cb["nominal_worst_db"]
        @test cb["inter_sample_margin_db"] >= 0.0
        @test cb["min_acc_bits_l1_bound"] == r.manifest["payload"]["bitGrowthAndGain"]["minAccBitsL1Bound"]
        @test haskey(rep, "continuous_passband_bound")
        cp = rep["continuous_passband_bound"]
        @test cp["status"] == "certified_pass" && cp["passed"] === true
        @test cp["nominal_ripple_db"] <= cp["ripple_upper_bound_db"] <= cp["max_passband_ripple_db"]
        @info "CLI continuous_post_quantization_bound" recipe = fname nominal_db = cb["nominal_worst_db"] upper_db = cb["worst_upper_bound_db"] margin_db = cb["inter_sample_margin_db"]
    end

    # The CIC and its compensator are certified together, as one FIR at the CIC input rate
    cic_toml = read(joinpath(cb_recipes, "cic_compensation_ddc.toml"), String)
    r_cic = compile_recipe(joinpath(cb_recipes, "cic_compensation_ddc.toml"), joinpath(tmp_cb, "cic"); render_plots=false)
    rep_cic = JSON3.read(read(r_cic.report_path, String), Dict{String, Any})
    cb_cic, cp_cic = rep_cic["continuous_post_quantization_bound"], rep_cic["continuous_passband_bound"]
    @test cb_cic["status"] == cp_cic["status"] == "certified_pass"
    @test cb_cic["certified_on"] == cp_cic["certified_on"] == "cic_cascade_of_quantized_manifest_taps"
    @test -rep_cic["quantized_stopband_atten_db"] - 1e-3 <= cb_cic["worst_upper_bound_db"] <= -rep_cic["quantized_stopband_atten_db"] + 0.5
    @test rep_cic["quantized_passband_ripple_db"] - 1e-6 <= cp_cic["ripple_upper_bound_db"] <= 0.1
    for (tag, from, to) in (("sb", "min_stopband_atten_db = 40.0", "min_stopband_atten_db = $(rep_cic["quantized_stopband_atten_db"] - 1e-4)"),
        ("pb", "max_passband_ripple_db = 0.1", "max_passband_ripple_db = 1e-4"))
        write(joinpath(tmp_cb, "cic_$tag.toml"), replace(cic_toml, from => to))
        blocked = joinpath(tmp_cb, "cic_$(tag)_blocked")
        # The grid check alone would let the first one through: only the continuous bound refuses it
        @test_throws ProductionExportBlockedError compile_recipe(joinpath(tmp_cb, "cic_$tag.toml"), blocked; render_plots=false)
        @test !isdir(blocked) || isempty(readdir(blocked))
    end

    # The search judges attenuation from the mean passband gain; its winner is certified against the same reference
    for fname in ("demo_harman_eq.toml", "sparse_fir_rust_nostd.toml")
        r = compile_recipe(joinpath(cb_recipes, fname), joinpath(tmp_cb, splitext(fname)[1]); render_plots=false)
        json = hasproperty(r, :json_path) ? r.json_path : r.exports.json
        cb = JSON3.read(read(json, String), Dict{String, Any})["continuous_post_quantization_bound"]
        @test cb["status"] == "certified_pass"
        atten = cb["mean_passband_gain_db"] - cb["worst_upper_bound_db"]
        @test 0 <= atten - only(cb["bands"])["stopband_atten_lower_db"] <= 1.001e-4 # from the passband, rounded down at 4 digits
        @test isapprox(atten, r.moo.winner.stopband_atten_db; atol=0.1)
    end
    # Same filter, scaled: the verdict follows the mean passband gain, not the absolute stopband level
    limits(sb) = (fs_hz=48_000.0, band_low_hz=20.0, band_high_hz=4_000.0, min_stopband_atten_db=sb)
    gate(h, sb) = PhaseCraft.RecipeRunner._certify_search_stopband(h, limits(sb), "scaled FIR")
    d0 = gate(h_lp, 40.0)
    for g in (0.01, 1.0, 100.0)
        d = gate(g .* h_lp, 40.0)
        atten = d["mean_passband_gain_db"] - d["worst_upper_bound_db"]
        @test isapprox(atten, d0["mean_passband_gain_db"] - d0["worst_upper_bound_db"]; atol=1e-6)
        @test gate(g .* h_lp, atten - 0.01)["status"] == "certified_pass"
        @test_throws ProductionExportBlockedError gate(g .* h_lp, atten + 0.01)
    end

    # A passband limit these topologies cannot certify is rejected, never silently dropped
    rational_toml = "schemaVersion = \"0.3.0\"\nname = \"rational\"\nworkflow = \"MULTIRATE_FIR\"\n" *
        "[specification]\nfs_hz = 44100.0\noutput_sample_rate_hz = 48000\nmin_stopband_atten_db = 90.0\n" *
        "[design]\ntopology = \"rational_sinc\"\ntransition_ratio = 0.25\n"
    for (topo, toml) in (
        ("multistage", read(joinpath(cb_recipes, "multistage_decimator_8x_ds32_shaped.toml"), String)),
        ("rational_sinc", rational_toml),
    )
        limited = joinpath(tmp_cb, "$(topo)_limited.toml")
        write(limited, replace(toml, "[specification]\n" => "[specification]\nmax_passband_ripple_db = 0.5\n"))
        blocked = joinpath(tmp_cb, "$(topo)_blocked")
        err = @test_throws ArgumentError compile_recipe(limited, blocked; render_plots=false)
        @test occursin("\"$topo\"", err.value.msg) && occursin("max_passband_ripple_db", err.value.msg)
        @test !isdir(blocked) || isempty(readdir(blocked))
    end
end
