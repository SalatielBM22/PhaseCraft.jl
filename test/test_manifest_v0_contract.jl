# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using JSON3
using WAV
using PhaseCraft
using PhaseCraft.Contracts
using PhaseCraft.HalfBandAndCIC
using PhaseCraft.FarrowAndSplines
using PhaseCraft.OracleBMOA
using PhaseCraft.ManifestV0Exporter
using PhaseCraft.ExportGate
using PhaseCraft.SparseConvexFIR

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
const SCHEMA_PATH = joinpath(REPO_ROOT, "spec", "dsp-coeff-manifest.schema.json")
const PY_VERIFIER = joinpath(REPO_ROOT, "scripts", "verify_manifest_python.py")

function _run_python_verifier(manifest_path::AbstractString)
    out = read(`python3 $PY_VERIFIER $manifest_path $SCHEMA_PATH`, String)
    return JSON3.read(out, Dict{String,Any})
end

@testset "ManifestV0Exporter & Julia <-> Python Cross-Language Parity" begin
    @testset "Canonical JSON, Exact Dyadic Decimal & L1 Accumulator Bounds" begin
        @test exact_dyadic_decimal_string(BigInt(0), 17) == "0"
        @test exact_dyadic_decimal_string(BigInt(3), 2) == "0.75"
        @test exact_dyadic_decimal_string(BigInt(-5), 3) == "-0.625"
        @test exact_dyadic_decimal_string(BigInt(1) << 23, 23) == "1"

        # Exact power-of-2 boundary test: W_x=16, l1=4 -> M=2^15 * 4 = 2^17 -> ceil(log2(2^17+1))+1 = 18 + 1 = 19
        @test compute_l1_acc_bits(16, BigInt(4)) == 19
        @test compute_tap_acc_bits(16, 18, 1) == 34
        @test compute_tap_acc_bits(16, 18, 32) == 39
        @test compute_tap_acc_bits(16, 18, 33) == 40

        d = Dict{String,Any}("b" => 2, "a" => [true, false, nothing, "hi\n\"ok\""])
        @test canonical_json_string(d) == "{\"a\":[true,false,null,\"hi\\n\\\"ok\\\"\"],\"b\":2}"

        # F35 regression: CanonicalJSON float formatting matches Python json.dumps verbatim
        vals = [0.0, -0.0, 1e-5, 1e-4, 1e6, 1e15, 1e16, 1234567.5, -1e10]
        jl_floats = [PhaseCraft.ManifestV0Exporter._format_python_float(v) for v in vals]
        py_floats_cmd = "import json; print('\\n'.join(json.dumps(x) for x in [0.0, -0.0, 1e-5, 1e-4, 1e6, 1e15, 1e16, 1234567.5, -1e10]))"
        py_floats = split(strip(read(`python3 -c $py_floats_cmd`, String)), '\n')
        @test jl_floats == py_floats
        @test jl_floats[2] == "-0.0" && jl_floats[5] == "1000000.0" && jl_floats[6] == "1000000000000000.0" && jl_floats[7] == "1e+16"
    end

    @testset "Manifest 1: Hogenauer CIC + Inverse-Sinc Compensation FIR" begin
        cic = CICSpec(5, 16, 1, 16)
        @test cic_exact_width(cic) == 36

        comp = design_cic_compensation_fir(cic, 31, 0.25 * π, 0.45 * π; method=:remez, pb_weight=4.0, sb_weight=1.0)
        q_in = QFormatSpec(1, 15)    # Q1.15 (16-bit)
        q_coeff = QFormatSpec(2, 16) # Q2.16 (18-bit signed, covers [-2, 2) on single MULT18X18D / DSP48E1)
        taps_int = quantize_taps_to_int64(comp.taps, q_coeff)
        # Preserve exact linear-phase symmetry after rounding
        @test taps_int == reverse(taps_int)
        taps_q = Float64.(taps_int) ./ Float64(1 << q_coeff.frac_bits)

        # >128-bit BigFloat(256) BMOA oracle verification over quantized taps
        audit = run_bmoa_audit(taps_q; n_samples=128, bits=256)
        @test audit.zero_alloc_verified
        @test audit.worst_double64_rel_err < 1e-28

        l1_int = sum(abs(BigInt(t)) for t in taps_int)
        min_l1_bits = compute_l1_acc_bits(q_in.total_bits, l1_int)
        # Exact product fractional alignment: 15 + 16 = 31 frac bits -> Q6.31 (37-bit signed accumulator)
        q_acc = QFormatSpec(max(6, min_l1_bits - 31 + 1), 31)
        q_out = QFormatSpec(1, 23) # Q1.23 (24-bit output)

        parhi = ParhiScheduleSpec(
            "FOLDED_TIME_MUX",
            16, # N = 16 time-multiplexed cycles per low-rate sample
            1,
            nothing,
            3,  # DSP slice pipeline depth P_U = 3
            true,
            true,
            [
                ParhiFoldedEdge("e_preadd_to_mult", 0, 1, 1, 1), # D_F = 16*1 - 1 + 1 - 0 = 16 >= 0
                ParhiFoldedEdge("e_mult_to_acc", 1, 2, 1, 3),    # D_F = 16*1 - 3 + 2 - 1 = 14 >= 0
                ParhiFoldedEdge("e_acc_feedback", 2, 2, 1, 1),   # D_F = 16*1 - 1 + 2 - 2 = 15 >= 0
            ],
            [
                SiliconResourceBudget("LFE5U_25F", 2, 1),
                SiliconResourceBudget("XC7A50T", 2, 1),
                SiliconResourceBudget("GW5A_25", 2, 1),
            ],
        )

        prov = OracleProvenanceSpec(
            "JULIA_BIGFLOAT",
            "PhaseCraft 0.1.0",
            256,
            "FILIP_REMEZ",
            "ROUND_HALF_TO_EVEN",
            16,
            20260401,
            comp.cascade_passband_ripple_db,
            abs(comp.cascade_stopband_atten_db),
            nothing,
            audit.worst_fma_ulps,
            nothing,
        )

        manifest = build_manifest_v0(
            manifest_id="cic5_r16_comp_fir31_v0",
            project_scope="OPENSTRATA", # OPENSTRATA / TESSERASYN stay valid v0.1.0 projectScope values (compatibility)
            provenance=prov,
            topology="FIR_SYMMETRIC_FOLDED",
            input_sample_rate_hz=768_000,
            output_sample_rate_hz=48_000,
            fabric_clock_hz=98_304_000,
            input_format=q_in,
            coeff_format=q_coeff,
            accumulator_format=q_acc,
            output_format=q_out,
            rounding_mode="CONVERGENT_HALF_TO_EVEN",
            overflow_policy="SYMMETRIC_SATURATE",
            nominal_passband_gain_decimal="1.0",
            cic_exact_width_bits=nothing,
            parhi_schedule=parhi,
            banks=[ManifestBankSpec("comp_fir_main", "EVEN_SYMMETRIC", taps_int)],
            schema_path=SCHEMA_PATH,
        )

        tmp = mktempdir()
        mpath = joinpath(tmp, "cic_comp.manifest.json")
        write_manifest_v0(mpath, manifest; schema_path=SCHEMA_PATH)

        py_res = _run_python_verifier(mpath)
        @test py_res["status"] == "PASS"
        @test py_res["manifestId"] == "cic5_r16_comp_fir31_v0"
        @test py_res["projectScope"] == "OPENSTRATA"
        @test py_res["payloadSha256"] == manifest["integrity"]["payloadSha256"]
        @test py_res["tapsBinarySha256"] == manifest["integrity"]["tapsBinarySha256"]
        @test py_res["l1NormInt"] == manifest["payload"]["bitGrowthAndGain"]["l1NormInt"]
        @test py_res["minAccBitsL1Bound"] == manifest["payload"]["bitGrowthAndGain"]["minAccBitsL1Bound"]
        @test py_res["banksCount"] == 1
    end

    @testset "Manifest 2: Vesma-Saramaki Modified Farrow ASRC (< -140 dB)" begin
        far = design_modified_farrow(10, 5, 0.22; n_images=4, pb_weight=1.0, sb_weight=1.0, n_phases_audit=128)
        @test far.worst_case_imaging_db < -140.0

        # Q5.23 (28-bit signed) covers the |c| <= 8 bound of the design LP; Q6.18 realizes only ~ -120 dB imaging
        q_in = QFormatSpec(1, 23)    # Q1.23 (24-bit audio)
        q_coeff = QFormatSpec(5, 23) # Q5.23 (28-bit signed)

        banks = ManifestBankSpec[]
        for p in 0:far.degree_P
            ti = quantize_taps_to_int64(far.subfilters[p + 1], q_coeff)
            sym = iseven(p) ? "EVEN_SYMMETRIC" : "ODD_ANTISYMMETRIC"
            if iseven(p)
                @test ti == reverse(ti)
            else
                @test ti == -reverse(ti)
            end
            push!(banks, ManifestBankSpec("c$(p)", sym, ti))
        end

        # Quantization creates a new filter, so imaging is re-measured on the quantized banks
        subs_q = [Float64.(b.taps_int) ./ Float64(1 << q_coeff.frac_bits) for b in banks]
        aud = verify_farrow_imaging(subs_q, 0.22; n_phases=128, n_images=4, n_freq=160)
        @test aud.worst_case_imaging_db < -140.0

        # Verify BigFloat(256) BMOA oracle on mid-phase mu_tilde = 0.0 (bank c0)
        c0_q = subs_q[1]
        audit = run_bmoa_audit(c0_q; n_samples=128, bits=256)
        @test audit.zero_alloc_verified
        @test audit.worst_double64_rel_err < 1e-28

        max_l1 = maximum(sum(abs(BigInt(t)) for t in b.taps_int) for b in banks)
        min_l1_bits = compute_l1_acc_bits(q_in.total_bits, max_l1)
        # Exact product fractional alignment: 23 + 23 = 46 frac bits -> signed accumulator <= 54 bits
        q_acc = QFormatSpec(min_l1_bits - 46 + 1, 46)
        q_out = QFormatSpec(1, 23)

        parhi = ParhiScheduleSpec(
            "FOLDED_TIME_MUX",
            8,
            1,
            nothing,
            3,
            true,
            true,
            [
                ParhiFoldedEdge("e_subfilter_to_horner", 0, 1, 1, 3), # D_F = 8*1 - 3 + 1 - 0 = 6 >= 0
                ParhiFoldedEdge("e_horner_stage", 1, 2, 1, 3),        # D_F = 8*1 - 3 + 2 - 1 = 6 >= 0
            ],
            [
                SiliconResourceBudget("XC7A50T", 6, 2),
                SiliconResourceBudget("LFE5U_45F", 6, 2),
            ],
        )

        prov = OracleProvenanceSpec(
            "JULIA_BIGFLOAT",
            "PhaseCraft 0.1.0",
            256,
            "VESMA_SARAMAKI_MODIFIED_FARROW",
            "ROUND_HALF_TO_EVEN",
            16,
            20260402,
            aud.passband_ripple_db,
            abs(aud.worst_case_imaging_db),
            aud.worst_case_imaging_db,
            audit.worst_fma_ulps,
            nothing,
        )

        manifest = build_manifest_v0(
            manifest_id="farrow_n10_p5_asrc_v0",
            project_scope="TESSERASYN",
            provenance=prov,
            topology="FARROW_MODIFIED",
            input_sample_rate_hz=48_000,
            output_sample_rate_hz=96_000,
            fabric_clock_hz=98_304_000,
            input_format=q_in,
            coeff_format=q_coeff,
            accumulator_format=q_acc,
            output_format=q_out,
            rounding_mode="CONVERGENT_HALF_TO_EVEN",
            overflow_policy="SYMMETRIC_SATURATE",
            nominal_passband_gain_decimal="1.0",
            cic_exact_width_bits=nothing,
            parhi_schedule=parhi,
            banks=banks,
            schema_path=SCHEMA_PATH,
        )

        tmp = mktempdir()
        mpath = joinpath(tmp, "farrow_asrc.manifest.json")
        write_manifest_v0(mpath, manifest; schema_path=SCHEMA_PATH)

        py_res = _run_python_verifier(mpath)
        @test py_res["status"] == "PASS"
        @test py_res["manifestId"] == "farrow_n10_p5_asrc_v0"
        @test py_res["projectScope"] == "TESSERASYN"
        @test py_res["topology"] == "FARROW_MODIFIED"
        @test py_res["payloadSha256"] == manifest["integrity"]["payloadSha256"]
        @test py_res["tapsBinarySha256"] == manifest["integrity"]["tapsBinarySha256"]
        @test py_res["l1NormInt"] == manifest["payload"]["bitGrowthAndGain"]["l1NormInt"]
        @test py_res["minAccBitsL1Bound"] == manifest["payload"]["bitGrowthAndGain"]["minAccBitsL1Bound"]
        @test py_res["banksCount"] == 6
    end

    @testset "Negative Contract Enforcement (Parhi D_F < 0, Tampering, Sync Reset)" begin
        @test_throws ArgumentError SiliconResourceBudget("XC7A50T", 4, 1; sync_reset_required=false)

        # Parhi causality violation: N=2, w=0, P_U=3, u=1, v=0 -> D_F = 0 - 3 + 0 - 1 = -4 < 0
        bad_parhi = ParhiScheduleSpec(
            "FOLDED_TIME_MUX",
            2,
            1,
            nothing,
            3,
            false,
            false,
            [ParhiFoldedEdge("e_bad", 1, 0, 0, 3)],
            [SiliconResourceBudget("XC7A50T", 2, 0)],
        )
        prov = OracleProvenanceSpec(
            "JULIA_BIGFLOAT", "0.1.0", 256, "FILIP_REMEZ", "ROUND_HALF_TO_EVEN", 16, 1,
            0.01, 80.0, nothing, 0.5, nothing,
        )
        @test_throws ArgumentError build_manifest_v0(
            manifest_id="bad_parhi_test_v0",
            project_scope="SHARED",
            provenance=prov,
            topology="FIR_TRANSPOSED",
            input_sample_rate_hz=48_000,
            output_sample_rate_hz=48_000,
            fabric_clock_hz=48_000_000,
            input_format=QFormatSpec(1, 15),
            coeff_format=QFormatSpec(1, 17),
            accumulator_format=QFormatSpec(6, 32),
            output_format=QFormatSpec(1, 23),
            rounding_mode="CONVERGENT_HALF_TO_EVEN",
            overflow_policy="SYMMETRIC_SATURATE",
            parhi_schedule=bad_parhi,
            banks=[ManifestBankSpec("b0", "EVEN_SYMMETRIC", Int64[100, 200, 100])],
            schema_path=SCHEMA_PATH,
        )

        # Valid manifest then tampered tap must fail BOTH Julia and Python verifiers
        good_parhi = ParhiScheduleSpec(
            "UNFOLDED_PARALLEL", 1, 1, nothing, 2, true, false,
            ParhiFoldedEdge[], [SiliconResourceBudget("XC7A50T", 2, 0)],
        )
        m = build_manifest_v0(
            manifest_id="tamper_detect_test_v0",
            project_scope="SHARED",
            provenance=prov,
            topology="FIR_SYMMETRIC_FOLDED",
            input_sample_rate_hz=48_000,
            output_sample_rate_hz=48_000,
            fabric_clock_hz=48_000_000,
            input_format=QFormatSpec(1, 15),
            coeff_format=QFormatSpec(1, 17),
            accumulator_format=QFormatSpec(6, 32),
            output_format=QFormatSpec(1, 23),
            rounding_mode="CONVERGENT_HALF_TO_EVEN",
            overflow_policy="SYMMETRIC_SATURATE",
            parhi_schedule=good_parhi,
            banks=[ManifestBankSpec("b0", "EVEN_SYMMETRIC", Int64[1000, 2000, 1000])],
            schema_path=SCHEMA_PATH,
        )
        m["payload"]["banks"][1]["tapsInt"][2] += 1
        @test_throws ErrorException verify_manifest_v0(m; schema_path=SCHEMA_PATH)

        # F35 regression: verify_manifest_v0 catches tampered l1NormInt / minAccBitsL1Bound even with recomputed hash
        for (field, bad_val) in (("l1NormInt", "999999"), ("minAccBitsL1Bound", 2))
            m_bg = deepcopy(m)
            m_bg["payload"]["banks"][1]["tapsInt"][2] -= 1 # restore original taps
            m_bg["payload"]["bitGrowthAndGain"][field] = bad_val
            m_bg["integrity"]["payloadSha256"] = compute_payload_sha256(m_bg["payload"])
            @test_throws ErrorException verify_manifest_v0(m_bg; schema_path=SCHEMA_PATH)
        end

        tmp = mktempdir()
        bad_path = joinpath(tmp, "tampered.json")
        open(bad_path, "w") do io
            write(io, canonical_json_string(m))
        end
        @test !success(`python3 $PY_VERIFIER $bad_path $SCHEMA_PATH`)
    end

    @testset "ensure_ascii=True Canonical JSON Hash Hygiene (Julia <-> Python)" begin
        sample = Dict{String,Any}(
            "ascii" => "plain_ok",
            "bmp" => "μs — Filtro αβγ",
            "del" => "a\x7fb",
            "astral" => "audio 🎵 DSP",
        )
        jl_canon = canonical_json_string(sample)
        @test all(b < 0x80 for b in codeunits(jl_canon))
        @test occursin("\\u03bcs", jl_canon)
        @test occursin("\\u007f", jl_canon)
        @test occursin("\\ud83c\\udfb5", jl_canon)

        py_cmd = """
import json
obj = {"ascii": "plain_ok", "bmp": "\\u03bcs \\u2014 Filtro \\u03b1\\u03b2\\u03b3", "del": "a\\x7fb", "astral": "audio \\U0001f3b5 DSP"}
print(json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True), end="")
"""
        py_canon = read(`python3 -c $py_cmd`, String)
        @test jl_canon == py_canon

        # End-to-end manifest with non-ASCII edgeId must produce byte-identical payloadSha256
        prov = OracleProvenanceSpec(
            "JULIA_BIGFLOAT", "0.1.0", 256, "FILIP_REMEZ", "ROUND_HALF_TO_EVEN", 16, 42,
            0.01, 80.0, nothing, 0.5, nothing,
        )
        parhi_uni = ParhiScheduleSpec(
            "FOLDED_TIME_MUX", 4, 1, nothing, 2, true, true,
            [ParhiFoldedEdge("edge_μs_αβ", 0, 1, 1, 2)],
            [SiliconResourceBudget("XC7A50T", 2, 1)],
        )
        m_uni = build_manifest_v0(
            manifest_id="unicode_ascii_hash_v0",
            project_scope="SHARED",
            provenance=prov,
            topology="FIR_SYMMETRIC_FOLDED",
            input_sample_rate_hz=48_000,
            output_sample_rate_hz=48_000,
            fabric_clock_hz=48_000_000,
            input_format=QFormatSpec(1, 15),
            coeff_format=QFormatSpec(1, 17),
            accumulator_format=QFormatSpec(6, 32),
            output_format=QFormatSpec(1, 23),
            rounding_mode="CONVERGENT_HALF_TO_EVEN",
            overflow_policy="SYMMETRIC_SATURATE",
            parhi_schedule=parhi_uni,
            banks=[ManifestBankSpec("b0", "EVEN_SYMMETRIC", Int64[1000, 2000, 1000])],
            schema_path=SCHEMA_PATH,
        )
        tmp = mktempdir()
        upath = joinpath(tmp, "unicode_edge.manifest.json")
        write_manifest_v0(upath, m_uni; schema_path=SCHEMA_PATH)
        @test all(b < 0x80 for b in read(upath))
        py_u = _run_python_verifier(upath)
        @test py_u["status"] == "PASS"
        @test py_u["payloadSha256"] == m_uni["integrity"]["payloadSha256"]
    end

    @testset "All Impulse File Formats, Stereo/Dual-Mono WAV & Manifest ExportGate" begin
        cic = CICSpec(5, 16, 1, 16)
        comp = design_cic_compensation_fir(cic, 31, 0.25 * π, 0.45 * π; method=:remez, pb_weight=4.0, sb_weight=1.0)
        q_in = QFormatSpec(1, 15)
        q_coeff = QFormatSpec(2, 16)
        taps_int = quantize_taps_to_int64(comp.taps, q_coeff)
        taps_f64 = Float64.(taps_int) ./ ldexp(1.0, q_coeff.frac_bits)
        # Normalize to [-0.5, 0.5] copy for exact PCM32 / INT32 / INT16 saturation-free round-trip test
        taps_int_norm = quantize_taps_to_int64(0.5 .* comp.taps, q_coeff)
        taps_f64_norm = Float64.(taps_int_norm) ./ ldexp(1.0, q_coeff.frac_bits)
        l1_int = sum(abs(BigInt(t)) for t in taps_int_norm)
        q_acc = QFormatSpec(max(6, compute_l1_acc_bits(16, l1_int) - 31 + 1), 31)

        prov = OracleProvenanceSpec(
            "JULIA_BIGFLOAT", "0.1.0", 256, "FILIP_REMEZ", "ROUND_HALF_TO_EVEN", 16, 7,
            comp.cascade_passband_ripple_db, abs(comp.cascade_stopband_atten_db), nothing, 0.5, nothing,
        )
        parhi = ParhiScheduleSpec(
            "UNFOLDED_PARALLEL", 1, 1, nothing, 2, true, false,
            ParhiFoldedEdge[], [SiliconResourceBudget("LFE5U_25F", 2, 1)],
        )
        manifest = build_manifest_v0(
            manifest_id="sdr_exportgate_impulse_v0",
            project_scope="SHARED",
            provenance=prov,
            topology="FIR_SYMMETRIC_FOLDED",
            input_sample_rate_hz=768_000,
            output_sample_rate_hz=48_000,
            fabric_clock_hz=98_304_000,
            input_format=q_in,
            coeff_format=q_coeff,
            accumulator_format=q_acc,
            output_format=QFormatSpec(1, 23),
            rounding_mode="CONVERGENT_HALF_TO_EVEN",
            overflow_policy="SYMMETRIC_SATURATE",
            parhi_schedule=parhi,
            banks=[ManifestBankSpec("b0", "EVEN_SYMMETRIC", taps_int_norm)],
            schema_path=SCHEMA_PATH,
        )

        out_dir = mktempdir()
        all_11_fmts = (
            IMPULSE_WAV_F32, IMPULSE_WAV_F64, IMPULSE_WAV_PCM32, IMPULSE_WAV_PCM24, IMPULSE_WAV_PCM16,
            IMPULSE_TXT_ASCII, IMPULSE_BIN_F32, IMPULSE_BIN_F64, IMPULSE_BIN_INT32, IMPULSE_BIN_INT16,
            IMPULSE_C_HEADER,
        )
        receipt = export_impulse_bundle(manifest, out_dir, "sdr_mono"; formats=all_11_fmts, schema_path=SCHEMA_PATH)
        @test receipt.gate_status == VALIDATION_PASS
        @test receipt.sha256 == manifest["integrity"]["payloadSha256"]
        @test all(isfile(only(receipt.paths[f])) for f in all_11_fmts)

        # Verify PCM32 WAV round-trip (signed 32-bit LPCM)
        y_p32, fs_p32, nbits_p32, _ = WAV.wavread(only(receipt.paths[IMPULSE_WAV_PCM32]))
        @test fs_p32 == 48_000.0 && nbits_p32 == 32 && size(y_p32) == (31, 1)
        @test maximum(abs.(vec(y_p32) .- taps_f64_norm)) < 1e-7

        # Verify raw INT32 and INT16 little-endian binary formats
        i32_vals = reinterpret(Int32, read(only(receipt.paths[IMPULSE_BIN_INT32])))
        @test length(i32_vals) == 31
        @test maximum(abs.(Float64.(i32_vals) ./ ldexp(1.0, 31) .- taps_f64_norm)) < 1e-7
        i16_vals = reinterpret(Int16, read(only(receipt.paths[IMPULSE_BIN_INT16])))
        @test length(i16_vals) == 31
        @test maximum(abs.(Float64.(i16_vals) ./ ldexp(1.0, 15) .- taps_f64_norm)) < 1e-4

        # Dual-Mono WAV (channels=2)
        p_dm = only(export_impulse_bundle(manifest, out_dir, "sdr_dualmono"; formats=(IMPULSE_WAV_F64,), channels=2, schema_path=SCHEMA_PATH).paths[IMPULSE_WAV_F64])
        y_dm, _ = WAV.wavread(p_dm)
        @test size(y_dm) == (31, 2)
        @test y_dm[:, 1] == y_dm[:, 2]
        @test maximum(abs.(y_dm[:, 1] .- taps_f64_norm)) < 1e-14

        # True Stereo WAV (distinct right channel)
        h_right = 0.5 .* reverse(taps_f64_norm) .- 0.01
        p_st = only(export_impulse_bundle(manifest, out_dir, "sdr_stereo"; formats=(IMPULSE_WAV_PCM32,), channels=2, taps_right=h_right, schema_path=SCHEMA_PATH).paths[IMPULSE_WAV_PCM32])
        y_st, _, nb_st, _ = WAV.wavread(p_st)
        @test size(y_st) == (31, 2) && nb_st == 32
        @test maximum(abs.(y_st[:, 1] .- taps_f64_norm)) < 1e-7
        @test maximum(abs.(y_st[:, 2] .- h_right)) < 1e-7

        # Fail-closed on mismatched stereo length and tampered manifest
        @test_throws ArgumentError export_impulse_bundle(manifest, out_dir, "bad_len"; formats=(IMPULSE_WAV_F32,), taps_right=[0.1, 0.2], schema_path=SCHEMA_PATH)
        tampered = deepcopy(manifest)
        tampered["payload"]["banks"][1]["tapsInt"][1] += 1
        @test_throws ErrorException export_impulse_bundle(tampered, out_dir, "bad_sha"; formats=(IMPULSE_WAV_F32,), schema_path=SCHEMA_PATH)
    end

    @testset "Auxiliary ROM (.mem / .coe) & Sync-Reset SystemVerilog Audit" begin
        # Exact 18-bit signed two's-complement corner values: [-1, 0, 1, -2^17, 2^17-1]
        corner_taps = Int64[-1, 0, 1, -(1 << 17), (1 << 17) - 1]
        prov = OracleProvenanceSpec(
            "JULIA_BIGFLOAT", "0.1.0", 256, "FILIP_REMEZ", "ROUND_HALF_TO_EVEN", 16, 9,
            0.01, 80.0, nothing, 0.25, nothing,
        )
        parhi = ParhiScheduleSpec(
            "UNFOLDED_PARALLEL", 1, 1, nothing, 2, false, false,
            ParhiFoldedEdge[], [SiliconResourceBudget("XC7A50T", 2, 1)],
        )
        m18 = build_manifest_v0(
            manifest_id="rom_corner_18bit_v0",
            project_scope="SHARED",
            provenance=prov,
            topology="FIR_TRANSPOSED",
            input_sample_rate_hz=48_000,
            output_sample_rate_hz=48_000,
            fabric_clock_hz=98_304_000,
            input_format=QFormatSpec(1, 15),
            coeff_format=QFormatSpec(1, 17),
            accumulator_format=QFormatSpec(8, 32),
            output_format=QFormatSpec(1, 23),
            rounding_mode="CONVERGENT_HALF_TO_EVEN",
            overflow_policy="SYMMETRIC_SATURATE",
            parhi_schedule=parhi,
            banks=[ManifestBankSpec("b0", "NONE", corner_taps)],
            schema_path=SCHEMA_PATH,
        )

        tmp = mktempdir()
        mem_path = joinpath(tmp, "corner18.mem")
        coe_path = joinpath(tmp, "corner18.coe")
        export_verilog_memh(m18, mem_path; schema_path=SCHEMA_PATH)
        export_xilinx_coe(m18, coe_path; schema_path=SCHEMA_PATH)

        mem_lines = filter(l -> !isempty(l) && !startswith(l, "//"), strip.(readlines(mem_path)))
        @test mem_lines == ["3FFFF", "00000", "00001", "20000", "1FFFF"]

        coe_txt = read(coe_path, String)
        @test occursin("memory_initialization_radix=16;", coe_txt)
        @test occursin("memory_initialization_vector=", coe_txt)
        @test occursin("3FFFF,\n00000,\n00001,\n20000,\n1FFFF;", coe_txt)

        # Tampered manifest must fail ROM export
        m18_bad = deepcopy(m18)
        m18_bad["payload"]["banks"][1]["tapsInt"][1] = 0
        @test_throws ErrorException export_verilog_memh(m18_bad, joinpath(tmp, "bad.mem"); schema_path=SCHEMA_PATH)
        @test_throws ErrorException export_xilinx_coe(m18_bad, joinpath(tmp, "bad.coe"); schema_path=SCHEMA_PATH)

        # Verify SparseFirSystemVerilog.jl uses strict synchronous reset and registered BRAM read
        sv_src = read(joinpath(REPO_ROOT, "src", "export", "SparseFirSystemVerilog.jl"), String)
        @test !occursin("negedge rst_n", sv_src)
        @test occursin("always_ff @(posedge clk)", sv_src)
        @test occursin("rd_sample <= sample_ram[rd_addr];", sv_src)
    end

    @testset "Committed Reference Manifest (examples/manifests/cic_compensation_ddc.manifest.json)" begin
        ref_path = joinpath(REPO_ROOT, "examples", "manifests", "cic_compensation_ddc.manifest.json")
        @test isfile(ref_path)
        ref_m = JSON3.read(read(ref_path, String), Dict{String, Any})
        @test verify_manifest_v0(ref_m; schema_path=SCHEMA_PATH)
        @test ref_m["oracleProvenance"]["producerVersion"] == "PhaseCraft 0.1.0"
        py_ref = _run_python_verifier(ref_path)
        @test py_ref["status"] == "PASS"
        @test py_ref["payloadSha256"] == ref_m["integrity"]["payloadSha256"]
        @test py_ref["tapsBinarySha256"] == ref_m["integrity"]["tapsBinarySha256"]
    end
end
