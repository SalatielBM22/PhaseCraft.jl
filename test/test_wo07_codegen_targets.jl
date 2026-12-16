# SPDX-License-Identifier: MPL-2.0
using Test
using JSON3
using JSONSchema
using ScientificFIRCompiler
using ScientificFIRCompiler.Contracts
using ScientificFIRCompiler.FixedPoint
using ScientificFIRCompiler.HalfBandAndCIC
using ScientificFIRCompiler.FarrowAndSplines
using ScientificFIRCompiler.ManifestV0Exporter
using ScientificFIRCompiler.CodegenCommon
using ScientificFIRCompiler.CodegenRust
using ScientificFIRCompiler.CodegenSystemVerilog
using ScientificFIRCompiler.CodegenAmaranth
using ScientificFIRCompiler.ExportGate
using ScientificFIRCompiler.RecipeRunner

const WO07_REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
const WO07_SCHEMA_PATH = joinpath(WO07_REPO_ROOT, "spec", "dsp-coeff-manifest.schema.json")
const WO07_RECIPE_SCHEMA = joinpath(WO07_REPO_ROOT, "spec", "compiler-recipe.schema.json")

function _make_edge_manifest(
    taps_int::Vector{Int64};
    manifest_id::String="edge_sat_test_v0",
    w_in::Int=16,
    coeff_int_bits::Int=1,
    coeff_frac_bits::Int=15,
    acc_frac_bits::Int=30,
    out_int_bits::Int=1,
    out_frac_bits::Int=15,
    rounding_mode::String="CONVERGENT_HALF_TO_EVEN",
    overflow_policy::String="SYMMETRIC_SATURATE",
    topology::String="FIR_TRANSPOSED",
    cic_exact::Union{Nothing,Int}=nothing,
)
    q_in = QFormatSpec(1, w_in - 1)
    q_c = QFormatSpec(coeff_int_bits, coeff_frac_bits)
    q_out = QFormatSpec(out_int_bits, out_frac_bits)
    l1_int = sum(abs(BigInt(t)) for t in taps_int)
    min_l1 = compute_l1_acc_bits(q_in.total_bits, l1_int)
    acc_int_bits = max(8, min_l1 - acc_frac_bits + 2)
    q_acc = QFormatSpec(acc_int_bits, acc_frac_bits)
    prov = OracleProvenanceSpec(
        "JULIA_BIGFLOAT", "0.2.0", 256, "FILIP_REMEZ", "ROUND_HALF_TO_EVEN", 16, 123,
        0.01, 80.0, nothing, 0.25, nothing,
    )
    parhi = ParhiScheduleSpec(
        "UNFOLDED_PARALLEL", 1, 1, nothing, 2, false, false,
        ParhiFoldedEdge[], [SiliconResourceBudget("XC7A50T", 4, 1)],
    )
    return build_manifest_v0(
        manifest_id=manifest_id,
        project_scope="SHARED",
        provenance=prov,
        topology=topology,
        input_sample_rate_hz=48_000,
        output_sample_rate_hz=48_000,
        fabric_clock_hz=98_304_000,
        input_format=q_in,
        coeff_format=q_c,
        accumulator_format=q_acc,
        output_format=q_out,
        rounding_mode=rounding_mode,
        overflow_policy=overflow_policy,
        cic_exact_width_bits=cic_exact,
        parhi_schedule=parhi,
        banks=[ManifestBankSpec("b0", "NONE", taps_int)],
        schema_path=WO07_SCHEMA_PATH,
    )
end

function _make_openstrata_manifest()
    cic = CICSpec(5, 16, 1, 16)
    comp = design_cic_compensation_fir(cic, 31, 0.25 * π, 0.45 * π; method=:remez, pb_weight=4.0, sb_weight=1.0)
    q_in = QFormatSpec(1, 15)
    q_c = QFormatSpec(2, 16)
    taps_int = quantize_taps_to_int64(comp.taps, q_c)
    l1_int = sum(abs(BigInt(t)) for t in taps_int)
    q_acc = QFormatSpec(max(6, compute_l1_acc_bits(16, l1_int) - 31 + 1), 31)
    q_out = QFormatSpec(1, 23)
    prov = OracleProvenanceSpec(
        "JULIA_BIGFLOAT", "0.2.0", 256, "FILIP_REMEZ", "ROUND_HALF_TO_EVEN", 16, 20260401,
        comp.cascade_passband_ripple_db, abs(comp.cascade_stopband_atten_db), nothing, 0.5, nothing,
    )
    parhi = ParhiScheduleSpec(
        "FOLDED_TIME_MUX", 16, 1, nothing, 3, true, true,
        [ParhiFoldedEdge("e0", 0, 1, 1, 3)], [SiliconResourceBudget("LFE5U_25F", 2, 1)],
    )
    return build_manifest_v0(
        manifest_id="openstrata_cic_comp31_wo07",
        project_scope="OPENSTRATA",
        provenance=prov,
        topology="FIR_SYMMETRIC_FOLDED",
        input_sample_rate_hz=768_000,
        output_sample_rate_hz=48_000,
        fabric_clock_hz=98_304_000,
        input_format=q_in,
        coeff_format=q_c,
        accumulator_format=q_acc,
        output_format=q_out,
        rounding_mode="CONVERGENT_HALF_TO_EVEN",
        overflow_policy="SYMMETRIC_SATURATE",
        parhi_schedule=parhi,
        banks=[ManifestBankSpec("comp_main", "EVEN_SYMMETRIC", taps_int)],
        schema_path=WO07_SCHEMA_PATH,
    )
end

function _make_tesserasyn_farrow_manifest()
    far = design_modified_farrow(10, 5, 0.22; n_images=4, pb_weight=1.0, sb_weight=1.0, n_phases_audit=64)
    q_in = QFormatSpec(1, 23)
    q_c = QFormatSpec(6, 18)
    banks = ManifestBankSpec[
        ManifestBankSpec("c$(p)", iseven(p) ? "EVEN_SYMMETRIC" : "ODD_ANTISYMMETRIC",
            quantize_taps_to_int64(far.subfilters[p + 1], q_c))
        for p in 0:far.degree_P
    ]
    max_l1 = maximum(sum(abs(BigInt(t)) for t in b.taps_int) for b in banks)
    min_l1 = compute_l1_acc_bits(24, max_l1)
    q_acc = QFormatSpec(max(10, min_l1 - 41 + 1), 41)
    q_out = QFormatSpec(1, 23)
    prov = OracleProvenanceSpec(
        "JULIA_BIGFLOAT", "0.2.0", 256, "VESMA_SARAMAKI_MODIFIED_FARROW", "ROUND_HALF_TO_EVEN", 16, 20260402,
        far.passband_ripple_db, abs(far.worst_case_imaging_db), far.worst_case_imaging_db, 0.5, nothing,
    )
    parhi = ParhiScheduleSpec(
        "FOLDED_TIME_MUX", 8, 1, nothing, 3, true, true,
        [ParhiFoldedEdge("e_farrow", 0, 1, 1, 3)], [SiliconResourceBudget("XC7A50T", 6, 2)],
    )
    return build_manifest_v0(
        manifest_id="tesserasyn_farrow_n10_p5_wo07",
        project_scope="TESSERASYN",
        provenance=prov,
        topology="FARROW_MODIFIED",
        input_sample_rate_hz=48_000,
        output_sample_rate_hz=96_000,
        fabric_clock_hz=98_304_000,
        input_format=q_in,
        coeff_format=q_c,
        accumulator_format=q_acc,
        output_format=q_out,
        rounding_mode="CONVERGENT_HALF_TO_EVEN",
        overflow_policy="SYMMETRIC_SATURATE",
        parhi_schedule=parhi,
        banks=banks,
        schema_path=WO07_SCHEMA_PATH,
    ), far
end

@testset "WO-07: RePhaseWriters Extraction & Polyglot Drop-In Codegen (Rust / SV / Amaranth)" begin
    @testset "7.1 Exact 0-LSB Convergent Rounding (K=0/1/>=2), Saturation Policies & Fail-Closed Guards" begin
        # Exact round-half-to-even for K=0, K=1, K=2 across positive and negative .5 ties
        @test round_convergent_shift(Int128(-5), 0) == Int128(-5)
        @test round_convergent_shift(Int128(1), 1) == Int128(0)
        @test round_convergent_shift(Int128(3), 1) == Int128(2)
        @test round_convergent_shift(Int128(5), 1) == Int128(2)
        @test round_convergent_shift(Int128(7), 1) == Int128(4)
        @test round_convergent_shift(Int128(-1), 1) == Int128(0)
        @test round_convergent_shift(Int128(-3), 1) == Int128(-2)
        @test round_convergent_shift(Int128(-5), 1) == Int128(-2)
        @test round_convergent_shift(Int128(-7), 1) == Int128(-4)

        @test round_convergent_shift(Int128(2), 2) == Int128(0)
        @test round_convergent_shift(Int128(6), 2) == Int128(2)
        @test round_convergent_shift(Int128(10), 2) == Int128(2)
        @test round_convergent_shift(Int128(14), 2) == Int128(4)
        @test round_convergent_shift(Int128(-2), 2) == Int128(0)
        @test round_convergent_shift(Int128(-6), 2) == Int128(-2)
        @test round_convergent_shift(Int128(-10), 2) == Int128(-2)
        @test round_convergent_shift(Int128(-14), 2) == Int128(-4)
        @test round_convergent_shift(Int128(-5), 2) == Int128(-1)
        @test round_convergent_shift(Int128(-7), 2) == Int128(-2)

        # Twin manifests: exact -2^(W_out - 1) = -32768 stimulus under SYMMETRIC vs TWOS_COMPLEMENT
        m_sym = _make_edge_manifest(Int64[1]; manifest_id="edge_sym_k0", acc_frac_bits=15, out_frac_bits=15, overflow_policy="SYMMETRIC_SATURATE")
        m_twos = _make_edge_manifest(Int64[1]; manifest_id="edge_twos_k0", acc_frac_bits=15, out_frac_bits=15, overflow_policy="TWOS_COMPLEMENT_SATURATE")
        ir_sym = extract_codegen_ir(m_sym; schema_path=WO07_SCHEMA_PATH, require_fir_policy=true)
        ir_twos = extract_codegen_ir(m_twos; schema_path=WO07_SCHEMA_PATH, require_fir_policy=true)
        @test ir_sym.out_min_neg == -32767 && ir_sym.out_max_pos == 32767
        @test ir_twos.out_min_neg == -32768 && ir_twos.out_max_pos == 32767
        @test eval_fixed_point_fir_reference(Int64[-32768, 32767, -32767], Int64[1], ir_sym) == Int64[-32767, 32767, -32767]
        @test eval_fixed_point_fir_reference(Int64[-32768, 32767, -32767], Int64[1], ir_twos) == Int64[-32768, 32767, -32767]

        # Fail-closed guards: EXACT_CIC_MODULO_WRAP, TPDF_DITHER_2LSB, invalid SPDX, tampered manifest
        tmp = mktempdir()
        m_wrap = _make_edge_manifest(
            Int64[1]; manifest_id="bad_wrap_v0", topology="CIC_DECIMATOR", cic_exact=36,
            acc_frac_bits=15, out_frac_bits=15, overflow_policy="EXACT_CIC_MODULO_WRAP",
        )
        @test_throws ArgumentError export_rust_fir(m_wrap, joinpath(tmp, "w.rs"); schema_path=WO07_SCHEMA_PATH)
        @test_throws ArgumentError export_sv_fir(m_wrap, joinpath(tmp, "w.sv"); schema_path=WO07_SCHEMA_PATH)
        @test_throws ArgumentError export_amaranth_fir(m_wrap, joinpath(tmp, "w.py"); schema_path=WO07_SCHEMA_PATH)

        m_tpdf = _make_edge_manifest(Int64[1]; manifest_id="bad_tpdf_v0", acc_frac_bits=15, out_frac_bits=15, rounding_mode="TPDF_DITHER_2LSB")
        @test_throws ArgumentError export_rust_fir(m_tpdf, joinpath(tmp, "t.rs"); schema_path=WO07_SCHEMA_PATH)

        @test_throws ArgumentError validate_spdx_license("MIT")
        @test sanitize_snake_ident("match") == "match_id"
        @test sanitize_snake_ident("123-mod") == "fir_123_mod"
        @test sanitize_pascal_ident("123-class") == "Fir123Class"

        m_tampered = deepcopy(m_sym)
        m_tampered["payload"]["banks"][1]["tapsInt"][1] = 2
        @test_throws ErrorException export_rust_coeffs(m_tampered, joinpath(tmp, "bad.rs"); schema_path=WO07_SCHEMA_PATH)
    end

    m_os = _make_openstrata_manifest()
    m_ts, far_ts = _make_tesserasyn_farrow_manifest()

    @testset "7.2 Real Rust Edition 2024 Compilation (-D warnings) & 0-LSB Execution Harness" begin
        tmp = mktempdir()
        # 1. OpenStrata CIC comp FIR (31 taps) + TesseraSyn Farrow (6 banks)
        rs_os_c = export_rust_coeffs(m_os, joinpath(tmp, "os_coeffs.rs"); spdx_license="MPL-2.0", schema_path=WO07_SCHEMA_PATH)
        rs_os_f = export_rust_fir(m_os, joinpath(tmp, "os_fir.rs"); struct_name="OpenStrataCompFir", spdx_license="MPL-2.0", schema_path=WO07_SCHEMA_PATH)
        rs_ts_c = export_rust_coeffs(m_ts, joinpath(tmp, "ts_coeffs.rs"); spdx_license="GPL-3.0-or-later", schema_path=WO07_SCHEMA_PATH)
        rs_ts_f = export_rust_fir(m_ts, joinpath(tmp, "ts_fir.rs"); struct_name="TesseraFarrow", spdx_license="GPL-3.0-or-later", schema_path=WO07_SCHEMA_PATH)

        # 2. Edge-case manifests: K=1 ties + K=4 SYMMETRIC vs TWOS_COMPLEMENT saturation
        m_k1_sym = _make_edge_manifest(Int64[1, -1]; manifest_id="edge_k1_sym", acc_frac_bits=16, out_frac_bits=15, overflow_policy="SYMMETRIC_SATURATE")
        m_k4_sym = _make_edge_manifest(Int64[16, 1]; manifest_id="edge_k4_sym", acc_frac_bits=19, out_frac_bits=15, overflow_policy="SYMMETRIC_SATURATE")
        m_k4_twos = _make_edge_manifest(Int64[16, 1]; manifest_id="edge_k4_twos", acc_frac_bits=19, out_frac_bits=15, overflow_policy="TWOS_COMPLEMENT_SATURATE")
        m_k0_sym = _make_edge_manifest(Int64[1]; manifest_id="edge_k0_sym", acc_frac_bits=15, out_frac_bits=15, overflow_policy="SYMMETRIC_SATURATE")
        m_k0_twos = _make_edge_manifest(Int64[1]; manifest_id="edge_k0_twos", acc_frac_bits=15, out_frac_bits=15, overflow_policy="TWOS_COMPLEMENT_SATURATE")

        rs_k1 = export_rust_fir(m_k1_sym, joinpath(tmp, "k1_sym.rs"); struct_name="EdgeK1Sym", schema_path=WO07_SCHEMA_PATH)
        rs_k4s = export_rust_fir(m_k4_sym, joinpath(tmp, "k4_sym.rs"); struct_name="EdgeK4Sym", schema_path=WO07_SCHEMA_PATH)
        rs_k4t = export_rust_fir(m_k4_twos, joinpath(tmp, "k4_twos.rs"); struct_name="EdgeK4Twos", schema_path=WO07_SCHEMA_PATH)
        rs_k0s = export_rust_fir(m_k0_sym, joinpath(tmp, "k0_sym.rs"); struct_name="EdgeK0Sym", schema_path=WO07_SCHEMA_PATH)
        rs_k0t = export_rust_fir(m_k0_twos, joinpath(tmp, "k0_twos.rs"); struct_name="EdgeK0Twos", schema_path=WO07_SCHEMA_PATH)

        # Compile EVERY generated crate under Edition 2024 with -D warnings (zero warnings!)
        crates = [
            ("os_coeffs", rs_os_c), ("os_fir", rs_os_f),
            ("ts_coeffs", rs_ts_c), ("ts_fir", rs_ts_f),
            ("k1_sym", rs_k1), ("k4_sym", rs_k4s), ("k4_twos", rs_k4t),
            ("k0_sym", rs_k0s), ("k0_twos", rs_k0t),
        ]
        for (cname, rpath) in crates
            rlib = joinpath(tmp, "lib$(cname).rlib")
            @test success(`rustc --edition=2024 --crate-type=lib --crate-name=$cname -D warnings -o $rlib $rpath`)
        end

        # Build golden 0-LSB reference vectors in Julia
        x_os = Int64[32767, 0, -32768, 16384, -16384, 1, -1, 32767, -32767, 32767, -32767, 12345, -23456, 0, 0, 0]
        ir_os = extract_codegen_ir(m_os; schema_path=WO07_SCHEMA_PATH, require_fir_policy=true)
        y_os_ref = eval_fixed_point_fir_reference(x_os, ir_os.banks[1].taps_int, ir_os)

        x_k1 = Int64[1, 0, 3, 0, 5, 0, -1, 0, -3, 0, -5, 0, -7, 0]
        ir_k1 = extract_codegen_ir(m_k1_sym; schema_path=WO07_SCHEMA_PATH, require_fir_policy=true)
        y_k1_ref = eval_fixed_point_fir_reference(x_k1, ir_k1.banks[1].taps_int, ir_k1)

        x_k4 = Int64[-32768, 0, 32767, 0, -2048, 8, -2048, -8, 1, 8, -1, -8]
        ir_k4s = extract_codegen_ir(m_k4_sym; schema_path=WO07_SCHEMA_PATH, require_fir_policy=true)
        ir_k4t = extract_codegen_ir(m_k4_twos; schema_path=WO07_SCHEMA_PATH, require_fir_policy=true)
        y_k4s_ref = eval_fixed_point_fir_reference(x_k4, ir_k4s.banks[1].taps_int, ir_k4s)
        y_k4t_ref = eval_fixed_point_fir_reference(x_k4, ir_k4t.banks[1].taps_int, ir_k4t)

        x_k0 = Int64[-32768, -32767, 0, 32767, -32768]
        ir_k0s = extract_codegen_ir(m_k0_sym; schema_path=WO07_SCHEMA_PATH, require_fir_policy=true)
        ir_k0t = extract_codegen_ir(m_k0_twos; schema_path=WO07_SCHEMA_PATH, require_fir_policy=true)
        y_k0s_ref = eval_fixed_point_fir_reference(x_k0, ir_k0s.banks[1].taps_int, ir_k0s)
        y_k0t_ref = eval_fixed_point_fir_reference(x_k0, ir_k0t.banks[1].taps_int, ir_k0t)
        @test y_k0s_ref[1] == -32767 && y_k0t_ref[1] == -32768

        # TesseraSyn Farrow 6-bank 0-LSB fixed-point reference
        x_ts = Int64[8388607, -4194304, 2097152, -1048576, 524288, 0, 0, 0, 0, 0]
        ir_ts = extract_codegen_ir(m_ts; schema_path=WO07_SCHEMA_PATH, require_fir_policy=true)
        y_ts_banks_ref = [eval_fixed_point_fir_reference(x_ts, b.taps_int, ir_ts) for b in ir_ts.banks]

        # Write and run real Rust harness asserting 0 LSB exact equality
        harness_rs = joinpath(tmp, "harness.rs")
        open(harness_rs, "w") do io
            println(io, "fn main() {")
            println(io, "    let x_os: [i32; $(length(x_os))] = [", join(x_os, ", "), "];")
            println(io, "    let ref_os: [i32; $(length(y_os_ref))] = [", join(y_os_ref, ", "), "];")
            println(io, "    let mut f_os = os_fir::OpenStrataCompFir::new();")
            println(io, "    let mut out_os = [0i32; $(length(x_os))];")
            println(io, "    f_os.process_block_fixed(&x_os, &mut out_os);")
            println(io, "    assert_eq!(out_os, ref_os, \"OpenStrata 0-LSB mismatch\");")
            println(io, "    f_os.reset();")
            println(io, "    assert_eq!(f_os.process_sample_fixed(x_os[0]), ref_os[0]);")
            println(io)
            println(io, "    let x_k1: [i32; $(length(x_k1))] = [", join(x_k1, ", "), "];")
            println(io, "    let ref_k1: [i32; $(length(y_k1_ref))] = [", join(y_k1_ref, ", "), "];")
            println(io, "    let mut fk1 = k1_sym::EdgeK1Sym::new();")
            println(io, "    let mut out_k1 = [0i32; $(length(x_k1))];")
            println(io, "    fk1.process_block_fixed(&x_k1, &mut out_k1);")
            println(io, "    assert_eq!(out_k1, ref_k1, \"K=1 round-half-to-even mismatch\");")
            println(io)
            println(io, "    let x_k4: [i32; $(length(x_k4))] = [", join(x_k4, ", "), "];")
            println(io, "    let ref_k4s: [i32; $(length(y_k4s_ref))] = [", join(y_k4s_ref, ", "), "];")
            println(io, "    let ref_k4t: [i32; $(length(y_k4t_ref))] = [", join(y_k4t_ref, ", "), "];")
            println(io, "    let mut fk4s = k4_sym::EdgeK4Sym::new();")
            println(io, "    let mut fk4t = k4_twos::EdgeK4Twos::new();")
            println(io, "    let mut out_k4s = [0i32; $(length(x_k4))];")
            println(io, "    let mut out_k4t = [0i32; $(length(x_k4))];")
            println(io, "    fk4s.process_block_fixed(&x_k4, &mut out_k4s);")
            println(io, "    fk4t.process_block_fixed(&x_k4, &mut out_k4t);")
            println(io, "    assert_eq!(out_k4s, ref_k4s, \"K=4 SYMMETRIC mismatch\");")
            println(io, "    assert_eq!(out_k4t, ref_k4t, \"K=4 TWOS_COMPLEMENT mismatch\");")
            println(io)
            println(io, "    let x_k0: [i32; $(length(x_k0))] = [", join(x_k0, ", "), "];")
            println(io, "    let ref_k0s: [i32; $(length(y_k0s_ref))] = [", join(y_k0s_ref, ", "), "];")
            println(io, "    let ref_k0t: [i32; $(length(y_k0t_ref))] = [", join(y_k0t_ref, ", "), "];")
            println(io, "    let mut fk0s = k0_sym::EdgeK0Sym::new();")
            println(io, "    let mut fk0t = k0_twos::EdgeK0Twos::new();")
            println(io, "    let mut out_k0s = [0i32; $(length(x_k0))];")
            println(io, "    let mut out_k0t = [0i32; $(length(x_k0))];")
            println(io, "    fk0s.process_block_fixed(&x_k0, &mut out_k0s);")
            println(io, "    fk0t.process_block_fixed(&x_k0, &mut out_k0t);")
            println(io, "    assert_eq!(out_k0s, ref_k0s, \"K=0 SYMMETRIC mismatch\");")
            println(io, "    assert_eq!(out_k0t, ref_k0t, \"K=0 TWOS_COMPLEMENT mismatch\");")
            println(io)
            println(io, "    let x_ts: [i32; $(length(x_ts))] = [", join(x_ts, ", "), "];")
            println(io, "    let mut f_ts = ts_fir::TesseraFarrow::new();")
            for n in 1:length(x_ts)
                exp = [y_ts_banks_ref[b][n] for b in 1:length(ir_ts.banks)]
                println(io, "    assert_eq!(f_ts.eval_subfilters_fixed(x_ts[$(n-1)]), [", join(exp, ", "), "]);")
            end
            # Check Farrow Horner f64 impulse response at mu_tilde = 0.25 against quantized taps
            mu_t = 0.25
            scale_ts = ldexp(1.0, ir_ts.coeff_frac_bits)
            q_subs = [Float64.(b.taps_int) ./ scale_ts for b in ir_ts.banks]
            h_mu_ref = eval_modified_farrow_taps(q_subs, mu_t)
            println(io, "    let mut f_ts2 = ts_fir::TesseraFarrow::new();")
            println(io, "    let y_imp0 = f_ts2.eval_horner_f64(1.0, 0.25);")
            println(io, "    assert!((y_imp0 - (", h_mu_ref[1], ")).abs() < 1e-12);")
            println(io, "    println!(\"RUST_0LSB_HARNESS_PASS\");")
            println(io, "}")
        end

        harness_bin = joinpath(tmp, "harness_bin")
        cmd = `rustc --edition=2024 -D warnings -o $harness_bin $harness_rs
            --extern os_fir=$(joinpath(tmp, "libos_fir.rlib"))
            --extern ts_fir=$(joinpath(tmp, "libts_fir.rlib"))
            --extern k1_sym=$(joinpath(tmp, "libk1_sym.rlib"))
            --extern k4_sym=$(joinpath(tmp, "libk4_sym.rlib"))
            --extern k4_twos=$(joinpath(tmp, "libk4_twos.rlib"))
            --extern k0_sym=$(joinpath(tmp, "libk0_sym.rlib"))
            --extern k0_twos=$(joinpath(tmp, "libk0_twos.rlib"))`
        @test success(cmd)
        out_str = strip(read(`$harness_bin`, String))
        @test out_str == "RUST_0LSB_HARNESS_PASS"
    end

    @testset "7.3 Python / Amaranth Validation (py_compile, verify_taps_hash, AST & optional Simulator)" begin
        tmp = mktempdir()
        py_os_c = export_amaranth_coeffs(m_os, joinpath(tmp, "os_coeffs.py"); spdx_license="CERN-OHL-W-2.0", schema_path=WO07_SCHEMA_PATH)
        py_os_f = export_amaranth_fir(m_os, joinpath(tmp, "os_fir.py"); class_name="OpenStrataCompFir", spdx_license="CERN-OHL-W-2.0", schema_path=WO07_SCHEMA_PATH)
        py_ts_c = export_amaranth_coeffs(m_ts, joinpath(tmp, "ts_coeffs.py"); spdx_license="GPL-3.0-or-later", schema_path=WO07_SCHEMA_PATH)
        py_ts_f = export_amaranth_fir(m_ts, joinpath(tmp, "ts_fir.py"); class_name="TesseraFarrow", spdx_license="GPL-3.0-or-later", schema_path=WO07_SCHEMA_PATH)

        for p in (py_os_c, py_os_f, py_ts_c, py_ts_f)
            @test success(`python3 -m py_compile $p`)
        end

        # Execute verify_taps_hash() and tamper detection in real Python
        py_check = """
import importlib.util, sys
for path in [$(repr(py_os_c)), $(repr(py_ts_c))]:
    spec = importlib.util.spec_from_file_location("m", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    assert mod.verify_taps_hash() is True
    first_bank = mod.BANK_ORDER[0]
    taps = list(mod.BANKS_TAPS_INT[first_bank])
    taps[0] += 1
    mod.BANKS_TAPS_INT[first_bank] = tuple(taps)
    try:
        mod.verify_taps_hash()
        sys.exit(1)
    except ValueError:
        pass
print("AMARANTH_HASH_CHECK_PASS")
"""
        @test strip(read(`python3 -c $py_check`, String)) == "AMARANTH_HASH_CHECK_PASS"

        # Structural audit of generated Amaranth HDL component
        fir_py = read(py_os_f, String)
        @test occursin("class OpenStrataCompFir(wiring.Component):", fir_py)
        @test occursin("verify_taps_hash()", fir_py)
        @test occursin("m.d.sync", fir_py)
        @test occursin("EVEN_SYMMETRIC", fir_py)
        @test occursin("--emit-verilog", fir_py)
        @test occursin("--emit-rtlil", fir_py)

        # Live amaranth.sim.Simulator 0-LSB check against the Int128 oracle (mandatory in CI, never skipped there)
        has_amaranth = success(`python3 -c "import amaranth"`)
        @test has_amaranth || !haskey(ENV, "CI")
        if has_amaranth
            sim_code = """
import importlib.util, json, sys
from amaranth.sim import Simulator
path, cls, ports, xs = sys.argv[1], sys.argv[2], json.loads(sys.argv[3]), json.loads(sys.argv[4])
spec = importlib.util.spec_from_file_location("dut_mod", path)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)
dut = getattr(mod, cls)()
rows = []
async def bench(ctx):
    for i in range(len(xs) + 6):
        ctx.set(dut.in_valid, 1 if i < len(xs) else 0)
        ctx.set(dut.in_sample, xs[i] if i < len(xs) else 0)
        await ctx.tick()
        if ctx.get(dut.out_valid):
            rows.append([ctx.get(getattr(dut, p)) for p in ports])
sim = Simulator(dut)
sim.add_clock(1e-8)
sim.add_testbench(bench)
sim.run()
print(json.dumps(rows))
"""
            amaranth_rows(path, cls, ports, x) =
                JSON3.read(read(`python3 -c $sim_code $path $cls $(JSON3.write(ports)) $(JSON3.write(x))`, String), Vector{Vector{Int64}})
            lcg(n, w, seed) = (st = UInt64(seed); Int64[(st = st * 0x5851f42d4c957f2d + 0x14057b7ef767814f; Int64(st >> (64 - w)) - (Int64(1) << (w - 1))) for _ in 1:n])
            ir_os = extract_codegen_ir(m_os; schema_path=WO07_SCHEMA_PATH, require_fir_policy=true)
            x_os = vcat(Int64[32767, 0, -32768, -32768, -32768, 16384, -16384, 1, -1, 32767, -32767, 12345, -23456], lcg(96, ir_os.w_in, 7))
            rows_os = amaranth_rows(py_os_f, "OpenStrataCompFir", ["out_sample"], x_os)
            @test [r[1] for r in rows_os] == eval_fixed_point_fir_reference(x_os, ir_os.banks[1].taps_int, ir_os)

            ir_ts = extract_codegen_ir(m_ts; schema_path=WO07_SCHEMA_PATH, require_fir_policy=true)
            x_ts = vcat(Int64[8388607, -8388608, -8388608, 2097152, -1048576, 524288, 0, 0], lcg(48, ir_ts.w_in, 11))
            ports_ts = vcat("out_sample", ["out_" * sanitize_snake_ident(b.bank_id; prefix="b_") for b in ir_ts.banks])
            rows_ts = amaranth_rows(py_ts_f, "TesseraFarrow", ports_ts, x_ts)
            @test [r[1] for r in rows_ts] == eval_fixed_point_fir_reference(x_ts, ir_ts.banks[1].taps_int, ir_ts)
            for (b, bank) in enumerate(ir_ts.banks)
                @test [r[b + 1] for r in rows_ts] == eval_fixed_point_fir_reference(x_ts, bank.taps_int, ir_ts)
            end
        else
            @info "WO-07: python3 module 'amaranth' not installed on host; skipped amaranth.sim.Simulator 0-LSB check"
        end
    end

    @testset "7.4 SystemVerilog IEEE 1800-2017 Audit (:valid_ready, :axi4_stream, Vendor-Neutral & Optional Verilator)" begin
        tmp = mktempdir()
        sv_pkg = export_sv_coeffs_pkg(m_os, joinpath(tmp, "os_pkg.sv"); spdx_license="CERN-OHL-W-2.0", schema_path=WO07_SCHEMA_PATH)
        sv_vr = export_sv_fir(m_os, joinpath(tmp, "os_fir_vr.sv"); module_name="os_fir_vr", interface=:valid_ready, spdx_license="CERN-OHL-W-2.0", schema_path=WO07_SCHEMA_PATH)
        sv_ax = export_sv_fir(m_os, joinpath(tmp, "os_fir_ax.sv"); module_name="os_fir_ax", interface=:axi4_stream, spdx_license="CERN-OHL-W-2.0", schema_path=WO07_SCHEMA_PATH)
        sv_far = export_sv_fir(m_ts, joinpath(tmp, "ts_farrow.sv"); module_name="ts_farrow", interface=:valid_ready, spdx_license="GPL-3.0-or-later", schema_path=WO07_SCHEMA_PATH)

        m_sym = _make_edge_manifest(Int64[1]; manifest_id="sv_sym_chk", acc_frac_bits=15, out_frac_bits=15, overflow_policy="SYMMETRIC_SATURATE")
        m_twos = _make_edge_manifest(Int64[1]; manifest_id="sv_twos_chk", acc_frac_bits=15, out_frac_bits=15, overflow_policy="TWOS_COMPLEMENT_SATURATE")
        sv_sym = export_sv_fir(m_sym, joinpath(tmp, "sv_sym.sv"); schema_path=WO07_SCHEMA_PATH)
        sv_twos = export_sv_fir(m_twos, joinpath(tmp, "sv_twos.sv"); schema_path=WO07_SCHEMA_PATH)

        for p in (sv_pkg, sv_vr, sv_ax, sv_far, sv_sym, sv_twos)
            txt = read(p, String)
            @test !occursin("negedge rst_n", txt)
            for prim in ("DSP48E1", "MULT18X18D", "EHXPLLL", "rPLL", "RAMB36E1")
                @test !occursin(prim, txt)
            end
        end

        ax_txt = read(sv_ax, String)
        @test occursin("s_axis_tvalid", ax_txt) && occursin("s_axis_tready", ax_txt) && occursin("m_axis_tlast", ax_txt)
        @test occursin("out_subfilter", read(sv_far, String))
        @test occursin("OUT_MIN_NEG = -23'sd32767;", read(sv_sym, String))
        @test occursin("SAT_MIN_OUT = -16'sd32767;", read(sv_sym, String))
        @test occursin("OUT_MIN_NEG = -23'sd32768;", read(sv_twos, String))
        @test occursin("SAT_MIN_OUT = 16'sh8000;", read(sv_twos, String))

        # Verify every quantized tap of OpenStrata appears in SV package
        pkg_txt = read(sv_pkg, String)
        for t in m_os["payload"]["banks"][1]["tapsInt"]
            lit = t >= 0 ? "18'sd$(t)" : "-18'sd$(abs(t))"
            @test occursin(lit, pkg_txt)
        end

        if Sys.which("verilator") !== nothing
            @test success(`verilator --lint-only -Wall $sv_pkg $sv_vr`)
            @test success(`verilator --lint-only -Wall $sv_pkg $sv_ax`)
        else
            @info "WO-07: 'verilator' not in PATH; skipped verilator --lint-only -Wall (structural IEEE 1800-2017 audit passed)"
        end
    end

    @testset "7.5 ExportGate Codegen Bundle & Additive Recipe Schema Validation" begin
        tmp = mktempdir()
        all_targets = (
            CODEGEN_RUST_COEFFS, CODEGEN_RUST_FIR,
            CODEGEN_SV_PKG, CODEGEN_SV_FIR,
            CODEGEN_AMARANTH_COEFFS, CODEGEN_AMARANTH_FIR,
        )
        rec = export_codegen_bundle(m_os, tmp, "bundle_os"; targets=all_targets, spdx_license="Apache-2.0", schema_path=WO07_SCHEMA_PATH)
        @test rec.manifest_id == m_os["manifestId"]
        @test rec.payload_sha256 == m_os["integrity"]["payloadSha256"]
        @test all(isfile(rec.paths[t]) for t in all_targets)

        # Validate additive compiler-recipe.schema.json with codegen_targets + codegen_spdx_license
        recipe_obj = Dict{String,Any}(
            "schemaVersion" => "0.2.0",
            "name" => "wo07_recipe_check",
            "workflow" => "MULTIRATE_CIC_COMP",
            "projectScope" => "OPENSTRATA",
            "fpga_export" => Dict{String,Any}(
                "architecture" => "PARALLEL",
                "emit_manifest_v0" => true,
                "codegen_targets" => ["RUST_FIR", "SV_PKG", "SV_FIR", "AMARANTH_FIR"],
                "codegen_spdx_license" => "CERN-OHL-W-2.0",
            ),
        )
        rschema = JSONSchema.Schema(JSON3.read(read(WO07_RECIPE_SCHEMA, String), Dict{String,Any}))
        @test JSONSchema.validate(rschema, recipe_obj) === nothing
        tgts, spdx = parse_recipe_codegen_config(recipe_obj)
        @test tgts == [CODEGEN_RUST_FIR, CODEGEN_SV_PKG, CODEGEN_SV_FIR, CODEGEN_AMARANTH_FIR]
        @test spdx == "CERN-OHL-W-2.0"
    end
end
