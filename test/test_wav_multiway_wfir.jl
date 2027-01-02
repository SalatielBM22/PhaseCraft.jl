# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using JSON3
using LinearAlgebra
using WAV
using PhaseCraft
using PhaseCraft.Spec: FrequencyResponse, harman_target_db, synthetic_transducer_fr
using PhaseCraft.SpectralFFTL: SpectralWorkspace, eval_freq_response!
using PhaseCraft.FixedPoint: QFormatSpec
using PhaseCraft.AcousticImporters
using PhaseCraft.ParametricEQ: ParametricEQBand, BAND_PEAKING, eval_eq_bank_response
using PhaseCraft.ParametricPhaseEQ: ParametricPhaseBand, PHASE_BELL
using PhaseCraft.MultiWayCrossover
using PhaseCraft.WarpedFIR
using PhaseCraft.ManifestV0Exporter: write_manifest_v0, verify_manifest_v0
using PhaseCraft.LatexExport: export_latex_bundle

const MW_ROOT = normpath(joinpath(@__DIR__, ".."))
const MW_SCHEMA = joinpath(MW_ROOT, "spec", "dsp-coeff-manifest.schema.json")
const MW_PY = joinpath(MW_ROOT, "scripts", "verify_manifest_python.py")

@testset "WAV Quasi-Anechoic IR, Keele Splice, MultiWayCrossover & WarpedFIR" begin
    @testset "ImpulseMeasurementIO: Peak Detection, Quasi-Anechoic Gating & Keele Splice" begin
        fs = 48_000.0
        n_samp = 2048
        # Synthetic IR: unit direct pulse at 4.0 ms (sample 193) + -6 dB reflection at 12.0 ms (sample 577)
        p_direct = round(Int, 4.0 * fs / 1000.0) + 1
        p_refl = round(Int, 12.0 * fs / 1000.0) + 1
        ir = zeros(Float64, n_samp)
        ir[p_direct] = 1.0
        ir[p_refl] = 0.5 # -6 dB comb-filtering reflection

        pk = detect_ir_peak(ir, fs)
        @test pk.peak_index == p_direct
        @test abs(pk.peak_time_ms - 4.0) < 1e-9
        @test pk.polarity == 1
        @test abs(pk.fractional_index - p_direct) < 1e-9
        @test_throws ArgumentError detect_ir_peak(Float64[], fs)
        @test_throws ArgumentError detect_ir_peak(zeros(16), fs)
        @test_throws ArgumentError detect_ir_peak([1.0, NaN], fs)

        tmp = mktempdir()
        wav_path = joinpath(tmp, "synthetic_ir.wav")
        wavwrite(reshape(ir, :, 1), wav_path; Fs=Int(fs), nbits=64, compression=WAVE_FORMAT_IEEE_FLOAT)

        # Ungated measurement shows strong comb filtering (~ +/- 6 dB); gated (5.0 ms) eliminates reflection
        ungated = load_wav_measurement(wav_path; align_to_peak=true)
        @test maximum(ungated.record.response.mag_db) - minimum(ungated.record.response.mag_db) > 8.0

        gated = load_wav_measurement(wav_path; gate_left_ms=2.0, gate_right_ms=5.0, align_to_peak=true)
        @test gated.gate !== nothing
        @test gated.gate.f_min_valid_hz ≈ 200.0 atol = 1e-9
        @test gated.record.source_format == :wav_ir
        @test gated.record.metadata["f_min_valid_hz"] == "200.0"
        @test abs(parse(Float64, gated.record.metadata["bulk_delay_ms"]) - 4.0) < 1e-9
        valid_idxs = findall(f -> f >= 200.0 && f <= 20_000.0, gated.record.response.freqs_hz)
        @test maximum(abs.(gated.record.response.mag_db[valid_idxs])) < 0.15

        # load_measurement_auto recognizes .wav
        auto_rec = load_measurement_auto(wav_path)
        @test auto_rec.source_format == :wav_ir

        # Keele splice: S_port / S_d = 0.25 -> sqrt(S_port/S_d) = 0.5 -> +20 log10(1 + 0.5) = +3.5218 dB in-phase sum
        f_nf = exp.(range(log(15.0), log(1000.0); length=128))
        cone = MeasurementRecord(FrequencyResponse(f_nf, fill(0.0, length(f_nf)), zeros(length(f_nf))), nothing, :csv, :rad, Dict{String, String}())
        port = MeasurementRecord(FrequencyResponse(f_nf, fill(0.0, length(f_nf)), zeros(length(f_nf))), nothing, :csv, :rad, Dict{String, String}())

        # Rejects splice_hz below far-field gate floor f_min_valid_hz = 200 Hz
        @test_throws ArgumentError splice_nearfield_farfield(cone, gated.record, 150.0)

        spliced = splice_nearfield_farfield(cone, gated.record, 300.0;
            nearfield_port=port, cone_area_cm2=200.0, port_area_cm2=50.0, transition_oct=0.25)
        @test spliced.source_format == :keele_spliced
        @test parse(Float64, spliced.metadata["keele_port_scale"]) ≈ 0.5 atol = 1e-12
        # Verify port scaling affects the raw combined level before alignment (+3.5218 dB relative to 0 dB cone)
        @test abs(parse(Float64, spliced.metadata["splice_offset_db"]) - (-20.0 * log10(1.5))) < 0.15
        @test spliced.response.freqs_hz[1] <= 20.0 && spliced.response.freqs_hz[end] >= 18_000.0
    end

    @testset "MultiWayCrossover: 2-, 3-, and 4-Way Linear & Minimum-Phase All-Pass Trees" begin
        fs = 48_000.0

        # 1. 3-way LR4 :linear (300 Hz / 3000 Hz)
        spec_3lin = MultiWayCrossoverSpec(
            "lr4_3way_lin"; fs_hz=fs, n_taps=1025, crossover_freqs_hz=[300.0, 3000.0],
            family=:linkwitz_riley, order=4, phase_mode=:linear,
            ways=[CrossoverWaySpec("woofer"), CrossoverWaySpec("midrange"), CrossoverWaySpec("tweeter")],
        )
        res_3lin = compile_multiway_crossover(spec_3lin)
        @test length(res_3lin.ways) == 3
        @test res_3lin.sum_audit.max_sum_ripple_db < 0.15
        @test res_3lin.sum_audit.is_allpass_sum && !res_3lin.sum_audit.passband_null_detected
        @test res_3lin.sum_audit.max_sum_gd_spread_ms < 0.05

        # 2. 3-way LR4 :minimum with exact D'Appolito all-pass tree
        spec_3min = MultiWayCrossoverSpec(
            "lr4_3way_min"; fs_hz=fs, n_taps=1025, crossover_freqs_hz=[300.0, 3000.0],
            family=:linkwitz_riley, order=4, phase_mode=:minimum, window_kind=:tukey, window_alpha=0.25,
            ways=[CrossoverWaySpec("woofer"), CrossoverWaySpec("midrange"), CrossoverWaySpec("tweeter")],
        )
        res_3min = compile_multiway_crossover(spec_3min)
        @test res_3min.sum_audit.max_sum_ripple_db < 0.25
        @test res_3min.sum_audit.is_allpass_sum && !res_3min.sum_audit.passband_null_detected

        # 3. 2-way LR2 :minimum with automatic polarity inversion on high-pass (m=1 odd)
        spec_2lr2 = MultiWayCrossoverSpec(
            "lr2_2way_min"; fs_hz=fs, n_taps=1025, crossover_freqs_hz=[1500.0],
            family=:linkwitz_riley, order=2, phase_mode=:minimum, window_kind=:tukey, window_alpha=0.25,
            ways=[CrossoverWaySpec("woofer"), CrossoverWaySpec("tweeter")],
        )
        res_2lr2 = compile_multiway_crossover(spec_2lr2)
        @test res_2lr2.ways[1].auto_polarity_sign == 1
        @test res_2lr2.ways[2].auto_polarity_sign == -1
        @test res_2lr2.sum_audit.max_sum_ripple_db < 0.25
        @test !res_2lr2.sum_audit.passband_null_detected

        # :minimum adds no bulk delay: each way starts at n = 0 and the sum stays flat (issue #15)
        min_2way(; way_kw...) = compile_multiway_crossover(MultiWayCrossoverSpec(
            "lr4_2way_min"; fs_hz=fs, n_taps=1025, crossover_freqs_hz=[1000.0], order=4, phase_mode=:minimum,
            ways=[CrossoverWaySpec("woofer"), CrossoverWaySpec("tweeter"; way_kw...)],
        ))
        res_lr4 = min_2way()
        @test res_lr4.sum_audit.shared_delay_samples == 0.0
        @test res_lr4.sum_audit.max_sum_ripple_db < 0.01
        @test all(w -> argmax(abs.(w.taps_q)) <= 64, res_lr4.ways)
        k10 = round(Int, 10_000.0 / fs * spec_3min.n_fft) + 1
        @test abs(res_lr4.ways[2].analysis.freq.group_delay_ms[k10]) < 0.05
        # A minimum-phase way EQ keeps the crossover causal; a linear-phase one or an acoustic offset needs the bulk delay
        pk(mode) = [ParametricEQBand(BAND_PEAKING, 6000.0, 4.0, 2.0; phase_mode=mode)]
        res_eq = min_2way(eq_bands=pk(:minimum))
        @test res_eq.sum_audit.shared_delay_samples == 0.0 && argmax(abs.(res_eq.ways[2].taps_q)) <= 4
        @test min_2way(eq_bands=pk(:linear)).sum_audit.shared_delay_samples == 512.0
        @test min_2way(acoustic_delay_ms=0.1).sum_audit.shared_delay_samples > 512.0

        # 4. 4-way Hermite-C2 with physical acoustic_delay_ms offsets
        spec_4h = MultiWayCrossoverSpec(
            "hermite_4way_delayed"; fs_hz=fs, n_taps=1025, crossover_freqs_hz=[120.0, 600.0, 3500.0],
            family=:hermite_c2, order=4, phase_mode=:linear, hk_ratio=1.5,
            ways=[
                CrossoverWaySpec("sub"; acoustic_delay_ms=1.2),
                CrossoverWaySpec("lowmid"; acoustic_delay_ms=0.6),
                CrossoverWaySpec("highmid"; acoustic_delay_ms=0.2),
                CrossoverWaySpec("tweeter"; acoustic_delay_ms=0.0),
            ],
        )
        res_4h = compile_multiway_crossover(spec_4h)
        @test length(res_4h.ways) == 4
        @test res_4h.ways[1].applied_delay_ms ≈ 0.0 atol = 1e-12
        @test res_4h.ways[4].applied_delay_ms ≈ 1.2 atol = 1e-12
        @test res_4h.sum_audit.max_sum_ripple_db < 0.20

        # 5. Multi-bank v0.1.0 manifest verified in Julia & Python + per-way impulse export + LaTeX
        tmp = mktempdir()
        m = multiway_to_manifest_v0(res_3lin)
        @test length(m["payload"]["banks"]) == 3
        mpath = write_manifest_v0(joinpath(tmp, "lr4_3way.manifest.json"), m; schema_path=MW_SCHEMA)
        @test verify_manifest_v0(m; schema_path=MW_SCHEMA)
        py = JSON3.read(read(`python3 $MW_PY $mpath $MW_SCHEMA`, String), Dict{String, Any})
        @test py["status"] == "PASS" && py["banksCount"] == 3

        receipts = export_multiway_impulses(res_3lin, joinpath(tmp, "impulse"); manifest=m)
        @test length(receipts) == 3 && all(r -> all(isfile, Iterators.flatten(values(r.paths))), receipts)
        lb = export_latex_bundle(m, joinpath(tmp, "latex"), "lr4_3way"; style=:ieee_en)
        @test isfile(lb.pgfplots_standalone_path)
    end

    @testset "WarpedFIR: Bark Warping, N=64 Room EQ (< 0.5 dB), BigFloat Oracle & Rust Export" begin
        fs = 48_000.0
        lam = bark_warping_lambda(fs)
        @test 0.75 < lam < 0.78
        ftp = warped_turning_point_hz(lam, fs)
        @test 4000.0 < ftp < 6000.0
        for w in (0.0, 0.05π, 0.25π, 0.6π, π)
            @test abs(unwarp_omega(warp_omega(w, lam), lam) - w) < 1e-14
        end

        # Realistic room/transducer EQ target with bass modes + treble shelf
        freqs = exp.(range(log(20.0), log(20_000.0); length=512))
        eq_scene = [
            ParametricEQBand(BAND_PEAKING, 55.0, -7.5, 4.0; phase_mode=:minimum),
            ParametricEQBand(BAND_PEAKING, 140.0, 4.5, 2.5; phase_mode=:minimum),
            ParametricEQBand(BAND_PEAKING, 1200.0, -3.0, 1.5; phase_mode=:minimum),
            ParametricEQBand(BAND_PEAKING, 6500.0, 2.5, 1.2; phase_mode=:minimum),
        ]
        target_db = 20.0 .* log10.(abs.(eval_eq_bank_response(eq_scene, freqs)))

        wf = design_wfir(freqs, target_db, fs; n_taps=64, lambda=lam, phase_mode=:minimum)
        @test length(wf.weights) == 64
        @test wf.erb_err_f64_db < 0.5

        # Cross-check time-domain all-pass delay line FFT against closed-form eval_wfir_freq_response
        n_fft = 16_384
        imp = zeros(Float64, n_fft); imp[1] = 1.0
        h_td = eval_wfir_time_domain(wf.weights, wf.lambda, imp; T=Float64)
        ws = SpectralWorkspace(n_fft)
        H_td = eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, h_td)
        f_fft = Float64[(k - 1) * fs / n_fft for k in 1:(ws.n_rfft)]
        H_an = eval_wfir_freq_response(wf.weights, wf.lambda, f_fft, fs)
        @test norm(H_td .- H_an) / norm(H_an) < 1e-11

        # Post-quantization certification (both weights and lambda quantized) vs BigFloat(256)
        cert = certify_wfir(wf, freqs, target_db; coeff_format=QFormatSpec(1, 23), lambda_format=QFormatSpec(1, 23), bits=256)
        @test cert.erb_err_q_db < 0.5
        @test cert.rel_l2_f64 < 1e-12
        @test cert.rel_l2_f32 < 1e-4
        @test cert.denormal_free_f32

        # Rust #![no_std] #![forbid(unsafe_code)] export compiles clean under rustc 2024 -D warnings
        tmp = mktempdir()
        rs_path = export_wfir_rust_const(wf, joinpath(tmp, "bark_wfir.rs"); module_name="bark_wfir")
        @test isfile(rs_path) && occursin("pub fn process_sample", read(rs_path, String))
        if Sys.which("rustc") !== nothing
            @test success(`rustc --edition=2024 --crate-type=lib -D warnings -o $(joinpath(tmp, "bark_wfir.rlib")) $rs_path`)
        end
    end
end
