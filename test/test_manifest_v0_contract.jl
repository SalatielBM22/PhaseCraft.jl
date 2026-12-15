# SPDX-License-Identifier: MPL-2.0
using Test
using JSON3
using ScientificFIRCompiler
using ScientificFIRCompiler.HalfBandAndCIC
using ScientificFIRCompiler.FarrowAndSplines
using ScientificFIRCompiler.OracleBMOA
using ScientificFIRCompiler.ManifestV0Exporter

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
const SCHEMA_PATH = joinpath(REPO_ROOT, "spec", "dsp-coeff-manifest.schema.json")
const PY_VERIFIER = joinpath(REPO_ROOT, "scripts", "verify_manifest_python.py")

function _run_python_verifier(manifest_path::AbstractString)
    out = read(`python3 $PY_VERIFIER $manifest_path $SCHEMA_PATH`, String)
    return JSON3.read(out, Dict{String,Any})
end

@testset "WO-05: ManifestV0Exporter & Julia <-> Python Cross-Language Parity" begin
    @testset "5.1 Canonical JSON, Exact Dyadic Decimal & L1 Accumulator Bounds" begin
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
    end

    @testset "5.2 Manifest 1 (OPENSTRATA): Hogenauer CIC + Inverse-Sinc Compensation FIR" begin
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
            "ScientificFIRCompiler 0.2.0",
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
            manifest_id="openstrata_cic5_r16_comp_fir31_v0",
            project_scope="OPENSTRATA",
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
        mpath = joinpath(tmp, "openstrata_cic_comp.manifest.json")
        write_manifest_v0(mpath, manifest; schema_path=SCHEMA_PATH)

        py_res = _run_python_verifier(mpath)
        @test py_res["status"] == "PASS"
        @test py_res["manifestId"] == "openstrata_cic5_r16_comp_fir31_v0"
        @test py_res["projectScope"] == "OPENSTRATA"
        @test py_res["payloadSha256"] == manifest["integrity"]["payloadSha256"]
        @test py_res["tapsBinarySha256"] == manifest["integrity"]["tapsBinarySha256"]
        @test py_res["l1NormInt"] == manifest["payload"]["bitGrowthAndGain"]["l1NormInt"]
        @test py_res["minAccBitsL1Bound"] == manifest["payload"]["bitGrowthAndGain"]["minAccBitsL1Bound"]
        @test py_res["banksCount"] == 1
    end

    @testset "5.3 Manifest 2 (TESSERASYN): Vesma-Saramaki Modified Farrow ASRC (< -140 dB)" begin
        far = design_modified_farrow(10, 5, 0.22; n_images=4, pb_weight=1.0, sb_weight=1.0, n_phases_audit=128)
        @test far.worst_case_imaging_db < -140.0

        # Choose Q6.18 (24-bit signed, covers [-32, 32) for higher-order derivative subfilters C_p)
        q_in = QFormatSpec(1, 23)    # Q1.23 (24-bit audio)
        q_coeff = QFormatSpec(6, 18) # Q6.18 (24-bit signed)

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

        # Verify BigFloat(256) BMOA oracle on mid-phase mu_tilde = 0.0 (bank c0)
        c0_q = Float64.(banks[1].taps_int) ./ Float64(1 << q_coeff.frac_bits)
        audit = run_bmoa_audit(c0_q; n_samples=128, bits=256)
        @test audit.zero_alloc_verified
        @test audit.worst_double64_rel_err < 1e-28

        max_l1 = maximum(sum(abs(BigInt(t)) for t in b.taps_int) for b in banks)
        min_l1_bits = compute_l1_acc_bits(q_in.total_bits, max_l1)
        # Exact product fractional alignment: 23 + 18 = 41 frac bits -> signed accumulator <= 54 bits
        q_acc = QFormatSpec(max(10, min_l1_bits - 41 + 1), 41)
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
            "ScientificFIRCompiler 0.2.0",
            256,
            "VESMA_SARAMAKI_MODIFIED_FARROW",
            "ROUND_HALF_TO_EVEN",
            16,
            20260402,
            far.passband_ripple_db,
            abs(far.worst_case_imaging_db),
            far.worst_case_imaging_db,
            audit.worst_fma_ulps,
            nothing,
        )

        manifest = build_manifest_v0(
            manifest_id="tesserasyn_farrow_n10_p5_asrc_v0",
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
        mpath = joinpath(tmp, "tesserasyn_farrow_asrc.manifest.json")
        write_manifest_v0(mpath, manifest; schema_path=SCHEMA_PATH)

        py_res = _run_python_verifier(mpath)
        @test py_res["status"] == "PASS"
        @test py_res["manifestId"] == "tesserasyn_farrow_n10_p5_asrc_v0"
        @test py_res["projectScope"] == "TESSERASYN"
        @test py_res["topology"] == "FARROW_MODIFIED"
        @test py_res["payloadSha256"] == manifest["integrity"]["payloadSha256"]
        @test py_res["tapsBinarySha256"] == manifest["integrity"]["tapsBinarySha256"]
        @test py_res["l1NormInt"] == manifest["payload"]["bitGrowthAndGain"]["l1NormInt"]
        @test py_res["minAccBitsL1Bound"] == manifest["payload"]["bitGrowthAndGain"]["minAccBitsL1Bound"]
        @test py_res["banksCount"] == 6
    end

    @testset "5.4 Negative Contract Enforcement (Parhi D_F < 0, Tampering, Sync Reset)" begin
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
            "JULIA_BIGFLOAT", "0.2.0", 256, "FILIP_REMEZ", "ROUND_HALF_TO_EVEN", 16, 1,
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

        tmp = mktempdir()
        bad_path = joinpath(tmp, "tampered.json")
        open(bad_path, "w") do io
            write(io, canonical_json_string(m))
        end
        @test !success(`python3 $PY_VERIFIER $bad_path $SCHEMA_PATH`)
    end
end
