# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using JSON3
using PhaseCraft
using PhaseCraft.FixedPoint: QFormatSpec
using PhaseCraft.DiffIIRBiquads: BiquadSection
using PhaseCraft.PulseShapingAndPFB
using PhaseCraft.IIRFixedPointAudit
using PhaseCraft.ManifestV0Exporter: verify_manifest_v0, write_manifest_v0
using PhaseCraft.RecipeRunner: compile_recipe, check_recipe
using PhaseCraft.LatexExport: export_latex_bundle_from_recipe_result

const SDR_ROOT = normpath(joinpath(@__DIR__, ".."))
const SDR_RECIPES = joinpath(SDR_ROOT, "examples", "recipes")
const SDR_MSCHEMA = joinpath(SDR_ROOT, "spec", "dsp-coeff-manifest.schema.json")
const SDR_PY = joinpath(SDR_ROOT, "scripts", "verify_manifest_python.py")

function _sdr_balanced_braces(s::AbstractString)::Bool
    d = 0
    for ch in s
        ch == '{' && (d += 1)
        ch == '}' && (d -= 1)
        d < 0 && return false
    end
    return d == 0
end

@testset "SDR Pulse Shaping, PFB Channelizer, IIR Limit Cycles & Extended Recipes" begin
    @testset "RRC & Nyquist M-th Band Pulse Shaping (ISI, Singularities, Quantization)" begin
        # span=16 at rolloff=0.25 avoids zero-crossing truncation-lobe clipping (< -40 dB peak ISI, > 0.99 eye)
        rrc16 = design_rrc_filter(8, 0.25, 16; coeff_format=QFormatSpec(1, 23))
        @test length(rrc16.taps_f64) == 129
        @test all(isfinite, rrc16.taps_f64) && all(isfinite, rrc16.taps_q)
        @test isapprox(sum(abs2, rrc16.taps_f64), 1.0; atol=1e-12)
        @test rrc16.taps_int == reverse(rrc16.taps_int)
        # Verify exact finite values at singularities t = 0 (idx 65) and t = +/- 1/(4*0.25) = +/- 1 (idx 57, 73)
        @test isfinite(rrc16.taps_f64[65]) && rrc16.taps_f64[65] > 0.3
        @test isfinite(rrc16.taps_f64[57]) && isapprox(rrc16.taps_f64[57], rrc16.taps_f64[73]; atol=1e-14)
        @test rrc16.metrics_f64.peak_isi_db < -40.0
        @test rrc16.metrics_q.peak_isi_db < -40.0
        @test rrc16.metrics_q.eye_opening_ratio > 0.99

        # rolloff=0.35 at span=12 also achieves < -40 dB peak ISI and > 0.99 eye opening
        rrc35 = design_rrc_filter(8, 0.35, 12; coeff_format=QFormatSpec(1, 23))
        @test rrc35.metrics_q.peak_isi_db < -40.0 && rrc35.metrics_q.eye_opening_ratio > 0.99

        # rolloff=0.25 at span=12: verify exact singularities, ACLR > 40 dB, and Q1.23 parity
        rrc12 = design_rrc_filter(8, 0.25, 12; coeff_format=QFormatSpec(1, 23))
        @test length(rrc12.taps_f64) == 97
        @test isfinite(rrc12.taps_f64[49]) && isapprox(rrc12.taps_f64[41], rrc12.taps_f64[57]; atol=1e-14)
        @test rrc12.metrics_q.eye_opening_ratio > 0.96 && rrc12.metrics_q.aclr_db > 40.0
        @test abs(rrc12.metrics_q.peak_isi_db - rrc12.metrics_f64.peak_isi_db) < 0.05

        # Nyquist M-th band (M = 4): exact structural zero ISI preserved identically after quantization
        nyq = design_nyquist_m_filter(4, 0.25, 12; coeff_format=QFormatSpec(1, 23))
        D = (length(nyq.taps_int) - 1) >> 1
        @test nyq.metrics_f64.peak_isi_linear == 0.0
        @test nyq.metrics_q.peak_isi_linear == 0.0
        @test nyq.metrics_q.eye_opening_ratio == 1.0
        @test all(nyq.taps_int[D + 1 + k * 4] == 0 for k in -6:6 if k != 0)
        @test_throws ArgumentError design_rrc_filter(1, 0.25, 12)
        @test_throws ArgumentError design_nyquist_m_filter(4, 1.5, 12)
    end

    @testset "16-Channel DFT-Polyphase Filter Bank (PFB) Channelizer" begin
        pfb = design_pfb_channelizer(16, 8; passband_frac=0.80, stopband_atten_db=70.0,
            oversample_factor=1, coeff_format=QFormatSpec(1, 17))
        @test length(pfb.branches_int) == 16
        @test all(b -> length(b) == 8, pfb.branches_int)
        @test pfb.channel_ripple_db < 0.2
        @test pfb.adjacent_channel_rejection_db > 65.0
        @test pfb.alias_isolation_db > 60.0

        # Direct end-to-end tone simulation in channel 3 via run_pfb_analysis
        branches_f64 = [Float64.(b) ./ exp2(17) for b in pfb.branches_int]
        x_tone = Float64[cos(2.0 * π * 3 * (n - 1) / 16) for n in 1:512]
        Y = run_pfb_analysis(branches_f64, x_tone; oversample_factor=1)
        @test size(Y, 1) == 16
        steady = 12:size(Y, 2)
        rms_ch = [sqrt(sum(abs2, @view Y[c, steady]) / length(steady)) for c in 1:16]
        leak = maximum(rms_ch[c] for c in 1:16 if (c - 1) != 3 && (c - 1) != 13)
        @test 20.0 * log10(rms_ch[4] / max(leak, 1e-12)) > 60.0

        # 2x oversampled (M/2) PFB channelizer also isolates channels cleanly
        pfb_os2 = design_pfb_channelizer(16, 8; passband_frac=0.80, stopband_atten_db=70.0,
            oversample_factor=2, coeff_format=QFormatSpec(1, 17))
        @test pfb_os2.alias_isolation_db > 60.0

        # Verified FIR_POLYPHASE manifest v0 (Julia + Python parity)
        m = pfb_to_manifest_v0(pfb; fs_hz=30_720_000.0, manifest_id="pfb16_test_v0")
        @test m["payload"]["topology"] == "FIR_POLYPHASE"
        @test length(m["payload"]["banks"]) == 16
        @test m["payload"]["banks"][1]["bankId"] == "pfb_ch_0"
        @test m["payload"]["banks"][16]["bankId"] == "pfb_ch_15"
        @test verify_manifest_v0(m; schema_path=SDR_MSCHEMA)
        # A branch holds every 16th tap of the prototype, whether the bank is oversampled or not
        for bank in (pfb, pfb_os2)
            @test PhaseCraft.ExportGate.manifest_bank_rate_hz(pfb_to_manifest_v0(bank; fs_hz=48_000.0)["payload"], 1) == 3_000.0
        end
        tmp = mktempdir()
        mp = write_manifest_v0(joinpath(tmp, "pfb16.manifest.json"), m)
        py_res = JSON3.read(read(`python3 $SDR_PY $mp $SDR_MSCHEMA`, String), Dict{String, Any})
        @test py_res["status"] == "PASS"
    end

    @testset "IIR Fixed-Point Limit-Cycle & Error-Feedback Audit (3 Classes)" begin
        fs = 48_000.0
        # 1) Class 2 Overflow Limit Cycles: resonant 500 Hz Q=8 LPF in Q1.15
        w500 = 2.0 * π * 500.0 / fs
        al500 = sin(w500) / (2.0 * 8.0)
        a0_500 = 1.0 + al500
        sec_500 = [BiquadSection((1.0 - cos(w500)) / (2.0 * a0_500), (1.0 - cos(w500)) / a0_500,
            (1.0 - cos(w500)) / (2.0 * a0_500), -2.0 * cos(w500) / a0_500, (1.0 - al500) / a0_500)]
        aud_sat = audit_iir_fixed_point(sec_500, 1.0, fs;
            q_state=QFormatSpec(1, 15), q_coeff=QFormatSpec(2, 30),
            requant=:magnitude_truncation, overflow=:symmetric_saturate, error_feedback=:none)
        aud_wrap = audit_iir_fixed_point(sec_500, 1.0, fs;
            q_state=QFormatSpec(1, 15), q_coeff=QFormatSpec(2, 30),
            requant=:magnitude_truncation, overflow=:wrap_around, error_feedback=:none)
        @test aud_sat.overflow_limit_cycle_free && aud_sat.overload_recovery_tail_peak_lsb == 0
        @test !aud_wrap.overflow_limit_cycle_free && aud_wrap.overload_recovery_tail_peak_lsb > 10_000

        # 2) Class 1 (Granular) & Class 3 (Error-Feedback SQNR Gain): high-Q 100 Hz LPF in Q1.23
        w100 = 2.0 * π * 100.0 / fs
        al100 = sin(w100) / (2.0 * 8.0)
        a0_100 = 1.0 + al100
        sec_100 = [BiquadSection((1.0 - cos(w100)) / (2.0 * a0_100), (1.0 - cos(w100)) / a0_100,
            (1.0 - cos(w100)) / (2.0 * a0_100), -2.0 * cos(w100) / a0_100, (1.0 - al100) / a0_100)]

        aud_ef_exact = audit_iir_fixed_point(sec_100, 1.0, fs;
            q_state=QFormatSpec(1, 23), q_coeff=QFormatSpec(2, 30),
            requant=:round_half_to_even, overflow=:symmetric_saturate, error_feedback=:second_order_exact)
        aud_ef_int = audit_iir_fixed_point(sec_100, 1.0, fs;
            q_state=QFormatSpec(1, 23), q_coeff=QFormatSpec(2, 30),
            requant=:round_half_to_even, overflow=:symmetric_saturate, error_feedback=:second_order_integer)
        aud_mag_tr = audit_iir_fixed_point(sec_100, 1.0, fs;
            q_state=QFormatSpec(1, 23), q_coeff=QFormatSpec(2, 30),
            requant=:magnitude_truncation, overflow=:symmetric_saturate, error_feedback=:none)
        aud_tpdf = audit_iir_fixed_point(sec_100, 1.0, fs;
            q_state=QFormatSpec(1, 23), q_coeff=QFormatSpec(2, 30),
            requant=:tpdf_dither, overflow=:symmetric_saturate, error_feedback=:second_order_exact)

        @test aud_ef_exact.zero_input_limit_cycle_free && aud_ef_exact.overflow_limit_cycle_free
        @test aud_ef_exact.ef_noise_reduction_db > 15.0
        @test aud_ef_int.zero_input_limit_cycle_free && aud_ef_int.ef_noise_reduction_db > 15.0
        @test aud_mag_tr.zero_input_limit_cycle_free && aud_mag_tr.zero_input_tail_peak_lsb == 0
        @test aud_tpdf.zero_input_limit_cycle_free && aud_tpdf.ef_noise_reduction_db > 15.0
        @test aud_ef_exact.oracle_bits == 256

        # F17 regression: allow_input_overload=true triggers genuine internal +6 dBFS saturation (diverges from clamped input),
        # and Kaiser beta=18 SFDR window achieves > 130 dB on a clean 997 Hz tone (not capped at Blackman-Harris -92 dB)
        x_ov = Float64[n <= 128 ? 2.0 : (n <= 256 ? -2.0 : 0.0) for n in 1:512]
        _, yi_clamped = eval_sos_fixed_point(sec_500, 1.0, x_ov;
            q_state=QFormatSpec(1, 15), q_coeff=QFormatSpec(2, 30),
            overflow=:symmetric_saturate, allow_input_overload=false)
        _, yi_over = eval_sos_fixed_point(sec_500, 1.0, x_ov;
            q_state=QFormatSpec(1, 15), q_coeff=QFormatSpec(2, 30),
            overflow=:symmetric_saturate, allow_input_overload=true)
        @test yi_over != yi_clamped
        x_997 = Float64[0.5 * sin(2π * 997.0 * (n - 1) / fs) for n in 1:8192]
        @test IIRFixedPointAudit._measure_sfdr_db(x_997, fs, 997.0) > 130.0
    end

    @testset "2 Official Recipes (Multi-Way, Bark WFIR) + LaTeX (:abnt_ptbr) + Cross-Language Checks" begin
        tmp = mktempdir()
        for rname in ("three_way_lr24_crossover", "bark_wfir_room_eq")
            rpath = joinpath(SDR_RECIPES, "$(rname).toml")
            check_recipe(rpath)
            out = joinpath(tmp, rname)
            res = compile_recipe(rpath, out)
            lb = export_latex_bundle_from_recipe_result(res, joinpath(out, "latex"), rname; style=:abnt_ptbr)
            for p in (lb.metrics_tex_path, lb.datasheet_tex_path, lb.model_eq_tex_path,
                      lb.pgfplots_fragment_path, lb.pgfplots_standalone_path, lb.bode_dat_path, lb.impulse_dat_path)
                @test isfile(p) && filesize(p) > 0
            end
            for tp in (lb.metrics_tex_path, lb.datasheet_tex_path, lb.model_eq_tex_path,
                       lb.pgfplots_fragment_path, lb.pgfplots_standalone_path)
                @test _sdr_balanced_braces(read(tp, String))
            end
            for dp in (lb.bode_dat_path, lb.impulse_dat_path)
                raw = read(dp, String)
                @test !occursin("NaN", raw) && !occursin("Inf", raw)
            end
            ds_tex = read(lb.datasheet_tex_path, String)
            eq_tex = read(lb.model_eq_tex_path, String)
            met_tex = read(lb.metrics_tex_path, String)
            @test occursin("Fonte:", ds_tex) && occursin(",", ds_tex)
            if rname == "three_way_lr24_crossover"
                @test isfile(joinpath(out, "latex", "$(rname)_multiway.dat"))
                @test occursin("Soma acústica", ds_tex)
            elseif rname == "bark_wfir_room_eq"
                @test occursin("A(z)^k", eq_tex) && occursin("f_{\\mathrm{tp}}", eq_tex)
            end
            if res.manifest_path !== nothing
                @test verify_manifest_v0(JSON3.read(read(res.manifest_path, String), Dict{String, Any}); schema_path=SDR_MSCHEMA)
                @test JSON3.read(read(`python3 $SDR_PY $(res.manifest_path) $SDR_MSCHEMA`, String), Dict{String, Any})["status"] == "PASS"
            end
            if Sys.which("rustc") !== nothing
                for rs in filter(endswith(".rs"), readdir(out; join=true))
                    @test success(`rustc --edition=2024 --crate-type=lib -D warnings -o $(rs[1:end - 3] * ".rlib") $rs`)
                end
            end
            if Sys.which("verilator") !== nothing
                svs = filter(endswith(".sv"), readdir(out; join=true))
                !isempty(svs) && @test success(pipeline(`verilator --lint-only -Wall $svs`; stdout=devnull))
            end
        end

        # IIR_SYNTHESIS with fixed_point_state_audit enabled -> JSON + LaTeX datasheet rows
        iir_p = joinpath(tmp, "iir_fp_audit.toml")
        write(iir_p, """
        schemaVersion = "0.3.0"
        name = "iir_fp_audit"
        workflow = "IIR_SYNTHESIS"

        [specification]
        fs_hz = 48000.0
        band_low_hz = 25.0
        band_high_hz = 16000.0
        max_erb_rms_error_db = 0.5

        [[specification.parametric_eq]]
        kind = "peaking"
        fc_hz = 120.0
        gain_db = 4.5
        q = 3.0
        phase_mode = "minimum"

        [design]
        parametrization = "cytomic_svf"
        n_sections = 2
        minimum_phase = true
        r_max = 0.998
        n_grid = 256
        iterations = 250
        n_starts = 2
        seed = 20260401

        [quantization.fixed_point_state_audit]
        q_state = "Q1.23"
        error_feedback = "second_order_exact"
        """)
        check_recipe(iir_p)
        iir_res = compile_recipe(iir_p, joinpath(tmp, "iir_fp"))
        @test iir_res.fixed_point_audit !== nothing
        @test iir_res.fixed_point_audit.zero_input_limit_cycle_free
        rep = JSON3.read(read(iir_res.report_path, String))
        @test haskey(rep, "fixed_point_state_audit")
        lb_iir = export_latex_bundle_from_recipe_result(iir_res, joinpath(tmp, "iir_fp", "latex"), "iir_fp_audit"; style=:ieee_en)
        @test occursin("Error-Feedback gain", read(lb_iir.datasheet_tex_path, String))
    end
end
