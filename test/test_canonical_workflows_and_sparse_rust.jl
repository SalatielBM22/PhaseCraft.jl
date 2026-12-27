# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using JSON3
using TOML
using PhaseCraft
using PhaseCraft.CodegenRust: export_rust_fir
using PhaseCraft.GlobalExporter: EXPORT_CAPABILITY_MATRIX, export_global_targets
using PhaseCraft.ManifestV0Exporter: verify_manifest_v0
using PhaseCraft.RecipeRunner: CANONICAL_WORKFLOWS, list_workflows, normalize_recipe, compile_recipe, check_recipe
using PhaseCraft.AutoPlanner: plan_solver_budget
using PhaseCraft.RealizedDatasets: sampled_ir_dataset

const CW_ROOT = normpath(joinpath(@__DIR__, ".."))
const CW_RECIPES = joinpath(CW_ROOT, "examples", "recipes")
const CW_MSCHEMA = joinpath(CW_ROOT, "spec", "dsp-coeff-manifest.schema.json")
const CW_PY = joinpath(CW_ROOT, "scripts", "verify_manifest_python.py")

function _round_half_to_even_i128(acc::Int128, k::Int)::Int128
    k == 0 && return acc
    shifted = acc >> k
    guard = shifted & Int128(1)
    round_bit = (acc >> (k - 1)) & Int128(1)
    sticky_mask = (Int128(1) << (k - 1)) - Int128(1)
    sticky = (acc & sticky_mask) != Int128(0) ? Int128(1) : Int128(0)
    return shifted + (round_bit & (sticky | guard))
end

function _eval_manifest_fir_exact(manifest::AbstractDict, x_i32::Vector{Int32})::Vector{Int32}
    p = manifest["payload"]
    taps = Int64.(p["banks"][1]["tapsInt"])
    k = Int(p["bitGrowthAndGain"]["outputRightShiftBits"])
    w_out = Int(p["fixedPoint"]["outputFormat"]["totalBits"])
    qmax = Int128((Int64(1) << (w_out - 1)) - 1)
    qmin = Int128(-qmax)
    y = Vector{Int32}(undef, length(x_i32))
    for i in eachindex(x_i32)
        acc = Int128(0)
        for j in 1:min(i, length(taps))
            acc += Int128(x_i32[i - j + 1]) * Int128(taps[j])
        end
        y[i] = Int32(clamp(_round_half_to_even_i128(acc, k), qmin, qmax))
    end
    return y
end

@testset "Canonical 6 Workflows, Strict Rejection, Sparse Rust & Global Exporter" begin
    @testset "6 Canonical Workflows & Fail-Closed Rejection of Legacy Names" begin
        wfs = first.(list_workflows())
        @test wfs == ["FIR_SYNTHESIS", "IIR_SYNTHESIS", "MULTIRATE_FIR", "FRACTIONAL_DELAY", "WARPED_FIR", "ACOUSTIC_WORKBENCH"]
        @test length(CANONICAL_WORKFLOWS) == 6

        # Former workflow names fail closed with ArgumentError listing the 6 valid workflows
        for old_wf in (
            "EQ_MOO", "SPARSE_FPGA_MOO", "LOW_DELAY_SOCP", "FWL_CSD",
            "DIFF_FIR_MULTIPOINT", "DIFF_IIR_BIQUADS", "MULTIRATE_CIC_COMP",
            "MULTIRATE_HALF_BAND", "MULTIRATE_NARROWBAND", "FARROW_ASRC",
            "PARAMETRIC_WORKBENCH", "MULTI_WAY_CROSSOVER",
        )
            err = try
                normalize_recipe(Dict{String, Any}("schemaVersion" => "0.3.0", "name" => "reject_probe", "workflow" => old_wf))
                nothing
            catch e
                e
            end
            @test err isa ArgumentError
            for cw in wfs
                @test occursin(cw, err.msg)
            end
        end

        # The four blocks reach the design unchanged, with the resolved method
        sp = normalize_recipe(Dict{String, Any}(
            "schemaVersion" => "0.3.0", "name" => "sp_probe", "workflow" => "FIR_SYNTHESIS",
            "design" => Dict{String, Any}("method" => "sobol_qmc"),
            "quantization" => Dict{String, Any}("coeff_format" => "Q1.17", "sparsity" => Dict{String, Any}("mode" => "l1_reweighted")),
            "export" => Dict{String, Any}("rtl_architecture" => "TDM", "targets" => ["manifest", "systemverilog"]),
        ))
        @test sp["workflow"] == "FIR_SYNTHESIS"
        @test sp["quantization"]["coeff_format"] == "Q1.17"
        @test sp["quantization"]["sparsity"]["mode"] == "l1_reweighted"
        @test sp["export"]["rtl_architecture"] == "TDM"

        df = normalize_recipe(Dict{String, Any}(
            "schemaVersion" => "0.3.0", "name" => "df_probe", "workflow" => "FIR_SYNTHESIS",
            "specification" => Dict{String, Any}("measurement" => Dict{String, Any}("synthetic_positions" => 2)),
        ))
        @test df["workflow"] == "FIR_SYNTHESIS"
        @test df["design"]["resolved_method"] == "adjoint_grad"

        # Filter length against the limit of each method
        budget(method, n; kw...) = plan_solver_budget(method, n; kw...).resolved_method
        @test_throws ArgumentError budget("kyp_sdp", 321)
        @test budget("kyp_sdp", 321; allow_large_order=true) == "kyp_sdp"
        @test_throws ArgumentError budget("milp", 256)
        @test budget("convex_socp", 1025) == "convex_socp"
        @test_throws ArgumentError budget("convex_socp", 4098)
        @test budget("kyp_sdp", 129) == "kyp_sdp"
        @test budget("milp", 81) == "milp"
    end

    @testset "Target-Agnostic Sparse FIR -> Rust no_std (0 LSB parity: dense / unrolled / indexed)" begin
        tmp = mktempdir()
        rec = joinpath(CW_RECIPES, "sparse_fir_rust_nostd.toml")
        @test check_recipe(rec)["workflow"] == "FIR_SYNTHESIS"
        res = compile_recipe(rec, joinpath(tmp, "sp_rust"))
        @test res.workflow == "FIR_SYNTHESIS"
        @test isempty(res.sv_path) # no SystemVerilog unless requested
        @test res.manifest_path !== nothing && verify_manifest_v0(res.manifest; schema_path=CW_MSCHEMA)
        @test isfile(res.global_exports[:rust_no_std][1])
        @test isfile(res.global_exports[:wav][1])

        if Sys.which("rustc") !== nothing
            rs_dense = export_rust_fir(res.manifest, joinpath(tmp, "fir_dense.rs"); module_name="fir_dense", struct_name="TestFir", rust_layout=:dense)
            rs_unroll = export_rust_fir(res.manifest, joinpath(tmp, "fir_unroll.rs"); module_name="fir_unroll", struct_name="TestFir", rust_layout=:sparse_unrolled)
            rs_index = export_rust_fir(res.manifest, joinpath(tmp, "fir_index.rs"); module_name="fir_index", struct_name="TestFir", rust_layout=:sparse_indexed)
            for (nm, rs) in (("fir_dense", rs_dense), ("fir_unroll", rs_unroll), ("fir_index", rs_index))
                @test success(`rustc --edition=2024 --crate-name $nm --crate-type=lib -D warnings -o $(joinpath(tmp, "lib$(nm).rlib")) $rs`)
            end
            @test occursin("pub const RUST_LAYOUT: &str = \"sparse_unrolled\";", read(rs_unroll, String))
            @test occursin("pub const NONZERO_TAPS: &[(u16,", read(rs_index, String))

            # Execute compiled Rust binary comparing all 3 layouts against Julia Int128 exact oracle (0 LSB!)
            xs = Int32[round(Int32, 0.7 * exp2(23) * sin(0.37 * n) + 0.1 * exp2(23) * cos(1.13 * n)) for n in 1:96]
            ys_ref = _eval_manifest_fir_exact(res.manifest, xs)
            driver = joinpath(tmp, "parity_main.rs")
            write(driver, """
                fn main() {
                    let xs: [i32; $(length(xs))] = [$(join(xs, ", "))];
                    let ys_ref: [i32; $(length(ys_ref))] = [$(join(ys_ref, ", "))];
                    let mut fd = fir_dense::TestFir::new();
                    let mut fu = fir_unroll::TestFir::new();
                    let mut fi = fir_index::TestFir::new();
                    for i in 0..xs.len() {
                        let yd = fd.process_sample_fixed(xs[i]);
                        let yu = fu.process_sample_fixed(xs[i]);
                        let yi = fi.process_sample_fixed(xs[i]);
                        assert_eq!(yd, ys_ref[i], "dense != julia at {i}");
                        assert_eq!(yu, yd, "unrolled != dense at {i}");
                        assert_eq!(yi, yd, "indexed != dense at {i}");
                    }
                    println!("RUST_0LSB_PARITY_OK");
                }
            """)
            bin = joinpath(tmp, "parity_bin")
            @test success(`rustc --edition=2024 -L $tmp --extern fir_dense=$(joinpath(tmp, "libfir_dense.rlib")) --extern fir_unroll=$(joinpath(tmp, "libfir_unroll.rlib")) --extern fir_index=$(joinpath(tmp, "libfir_index.rlib")) -o $bin $driver`)
            @test occursin("RUST_0LSB_PARITY_OK", read(`$bin`, String))
        end
    end

    @testset "New Interpolator Selectors: MULTIRATE_FIR rational_sinc & FRACTIONAL_DELAY thiran/omoms5" begin
        tmp = mktempdir()
        rs_rec = joinpath(tmp, "rat_sinc.toml")
        write(rs_rec, """
        schemaVersion = "0.3.0"
        name = "cli_rational_160_147"
        workflow = "MULTIRATE_FIR"

        [specification]
        fs_hz = 44100.0
        output_sample_rate_hz = 48000
        min_stopband_atten_db = 90.0

        [design]
        topology = "rational_sinc"
        transition_ratio = 0.25

        [design.window]
        kind = "kaiser"

        [quantization]
        coeff_format = "Q1.23"

        [export]
        targets = ["manifest", "wav"]
        """)
        @test check_recipe(rs_rec)["workflow"] == "MULTIRATE_FIR"
        rr = compile_recipe(rs_rec, joinpath(tmp, "rat"))
        @test rr.workflow == "MULTIRATE_FIR" && rr.topology == :rational_sinc
        @test rr.design.spec.L == 160 && rr.design.spec.M == 147
        @test rr.global_exports !== nothing && isfile(rr.global_exports[:manifest][1])
        # the whole prototype is delivered, and the limit holds for its quantized taps
        @test length(rr.manifest["payload"]["banks"][1]["tapsInt"]) == rr.design.n_proto_taps
        @test 90.0 <= rr.realized.atten_db == rr.manifest["oracleProvenance"]["verifiedMetrics"]["stopbandAttenuationDb"]
        write(rs_rec, replace(read(rs_rec, String), "Q1.23" => "Q1.15"))
        @test_throws r"Quantized realization stopband" compile_recipe(rs_rec, joinpath(tmp, "rat_q15"))
        @test !isdir(joinpath(tmp, "rat_q15"))
        # the certificate never exceeds the true attenuation, with the tight bound and with the BigFloat sweep
        for (coeff, atten) in (("Q1.15", 60.0), ("Q1.15", 185.0), ("Q1.31", 185.0))
            r = PhaseCraft.LagrangeAndSincInterp.design_rational_polyphase_sinc(2, 1; target_stopband_db=atten, transition_ratio=0.3)
            h = round.(r.prototype_f64 .* exp2(parse(Int, coeff[4:5]))) ./ exp2(parse(Int, coeff[4:5]))
            claimed, how, _ = PhaseCraft.LagrangeAndSincInterp._certify_sinc_stopband(h, π / 2, atten, 256)
            truth = -20 * log10(maximum(w -> abs(evalpoly(cis(-w), h)), range(π / 2, π; length=100_001)))
            @test truth - 1.0 < claimed <= truth + 1e-6 && (how === :continuous_bounds) == (coeff == "Q1.15")
        end
        # without a limit in the recipe, 80 dB is the target and the limit
        for (topo, more) in (("rational_sinc", "output_sample_rate_hz = 96000\n"), ("multistage", "rate_factor = 2\n"))
            write(rs_rec, "schemaVersion = \"0.3.0\"\nname = \"d80\"\nworkflow = \"MULTIRATE_FIR\"\n[specification]\nfs_hz = 48000.0\n$more" *
                "[design]\ntopology = \"$topo\"\n[quantization]\ncoeff_format = \"Q1.11\"\n")
            @test_throws r"required 80.0 dB" compile_recipe(rs_rec, joinpath(tmp, "d80"))
        end

        th_rec = joinpath(tmp, "thiran_fd.toml")
        write(th_rec, """
        schemaVersion = "0.3.0"
        name = "cli_thiran_ap"
        workflow = "FRACTIONAL_DELAY"

        [specification]
        fs_hz = 44100.0
        passband_edge = 0.75
        target_delay_samples = 4.35

        [design]
        method = "thiran_allpass"
        order = 4

        [export]
        targets = ["manifest", "wav", "rust_no_std"]
        """)
        @test check_recipe(th_rec)["workflow"] == "FRACTIONAL_DELAY"
        tr = compile_recipe(th_rec, joinpath(tmp, "th"))
        @test tr.workflow == "FRACTIONAL_DELAY" && tr.method == :thiran_allpass
        @test tr.design.schur_cohn.status == :strictly_minimum_phase
        @test isfile(tr.global_exports[:wav][1]) && isfile(tr.global_exports[:rust_no_std][1])
        @test verify_manifest_v0(JSON3.read(read(tr.manifest_path, String), Dict{String, Any}); schema_path=CW_MSCHEMA)

        om_rec = joinpath(tmp, "omoms5_fd.toml")
        write(om_rec, """
        schemaVersion = "0.3.0"
        name = "cli_omoms5"
        workflow = "FRACTIONAL_DELAY"

        [specification]
        fs_hz = 44100.0

        [design]
        method = "omoms5"

        [export]
        targets = ["wav"]
        """)
        @test check_recipe(om_rec)["workflow"] == "FRACTIONAL_DELAY"
        omr = compile_recipe(om_rec, joinpath(tmp, "om"))
        @test omr.workflow == "FRACTIONAL_DELAY" && omr.method == :omoms5
        @test isfile(omr.global_exports[:wav][1])
        # The plots of a sampled response use the rate of the recipe
        @test all(r -> sampled_ir_dataset(r, r.workflow, "x").fs_hz == 44_100.0, (tr, omr))
    end

    @testset "GlobalExporter Capability Matrix & Simultaneous Multi-Target Emission" begin
        tmp = mktempdir()
        # 1. ACOUSTIC_WORKBENCH (3-way) simultaneously emitting manifest + wav + rust_no_std + rust_ds32 + systemverilog
        wb_rec = joinpath(tmp, "wb_global.toml")
        wb_dict = TOML.parsefile(joinpath(CW_RECIPES, "three_way_lr24_crossover.toml"))
        wb_dict["export"] = Dict{String, Any}("targets" => ["manifest", "wav", "rust_no_std", "rust_ds32", "systemverilog"])
        open(io -> TOML.print(io, wb_dict), wb_rec, "w")
        wb_res = compile_recipe(wb_rec, joinpath(tmp, "wb_out"))
        @test wb_res.workflow == "ACOUSTIC_WORKBENCH"
        for k in (:manifest, :wav, :rust_no_std, :rust_ds32, :systemverilog)
            @test haskey(wb_res.global_exports, k) && all(isfile, wb_res.global_exports[k])
        end
        @test length(wb_res.global_exports[:systemverilog]) == 6 # 3 ways * (pkg.sv + fir.sv)

        # 2. FIR_SYNTHESIS multipoint adjoint_grad exporting rust_no_std + rust_ds32 + systemverilog + wav
        df_rec = joinpath(tmp, "df_global.toml")
        write(df_rec, """
        schemaVersion = "0.3.0"
        name = "df_global_test"
        workflow = "FIR_SYNTHESIS"

        [specification]
        fs_hz = 48000.0
        target = "FLAT"
        band_low_hz = 40.0
        band_high_hz = 16000.0
        max_group_delay_ms = 12.0
        max_preringing_db = -20.0
        max_true_peak_dbtp = -1.0

        [specification.measurement]
        synthetic_positions = 2

        [design]
        method = "adjoint_grad"
        phase_mode = "minimum"
        n_taps = 63
        n_fft = 2048
        n_outer = 1
        iterations = 30

        [quantization]
        coeff_format = "Q1.23"

        [export]
        targets = ["rust_no_std", "rust_ds32", "systemverilog", "wav"]
        """)
        df_res = compile_recipe(df_rec, joinpath(tmp, "df_out"))
        @test df_res.workflow == "FIR_SYNTHESIS" && df_res.solver_method == "adjoint_grad"
        for k in (:rust_no_std, :rust_ds32, :systemverilog, :wav)
            @test haskey(df_res.global_exports, k) && all(isfile, df_res.global_exports[k])
        end

        # 3. IIR_SYNTHESIS fails closed on incompatible systemverilog, passes on manifest + wav
        iir_bad = joinpath(tmp, "iir_bad.toml")
        iir_bad_dict = TOML.parsefile(joinpath(CW_RECIPES, "cytomic_svf_peq_iir.toml"))
        iir_bad_dict["export"] = Dict{String, Any}("targets" => ["systemverilog"])
        open(io -> TOML.print(io, iir_bad_dict), iir_bad, "w")
        bad_dir = joinpath(tmp, "iir_bad_out")
        @test_throws ArgumentError compile_recipe(iir_bad, bad_dir)
        @test !isdir(bad_dir) || isempty(readdir(bad_dir))

        iir_ok = joinpath(tmp, "iir_ok.toml")
        iir_ok_dict = TOML.parsefile(joinpath(CW_RECIPES, "cytomic_svf_peq_iir.toml"))
        iir_ok_dict["export"] = Dict{String, Any}("targets" => ["manifest", "wav"])
        open(io -> TOML.print(io, iir_ok_dict), iir_ok, "w")
        ok_res = compile_recipe(iir_ok, joinpath(tmp, "iir_ok_out"))
        @test ok_res.workflow == "IIR_SYNTHESIS"
        @test ok_res.manifest_path !== nothing && verify_manifest_v0(JSON3.read(read(ok_res.manifest_path, String), Dict{String, Any}); schema_path=CW_MSCHEMA)
        @test JSON3.read(read(`python3 $CW_PY $(ok_res.manifest_path) $CW_MSCHEMA`, String))["status"] == "PASS"
        @test haskey(ok_res.global_exports, :wav) && all(isfile, ok_res.global_exports[:wav])
    end

    @testset "Sparsity options: format, min_zeros, threshold_db and RTL bit-exactness" begin
        sobol = Dict{String, Any}("method" => "sobol_qmc")
        fir(; design=sobol, kw...) = Dict{String, Any}("schemaVersion" => "0.3.0", "name" => "sp", "workflow" => "FIR_SYNTHESIS",
            "design" => design, (String(k) => v for (k, v) in kw)...)
        sparse = Dict{String, Any}("sparsity" => Dict{String, Any}("mode" => "l1_reweighted"))
        # options that would be ignored are rejected
        @test_throws r"does not use \[quantization.sparsity\].min_zeros" normalize_recipe(
            fir(quantization=Dict{String, Any}("sparsity" => Dict{String, Any}("min_zeros" => 0.2))))
        @test_throws r"does not use \[export\].rtl_architecture" normalize_recipe(fir(; :export => Dict{String, Any}("rtl_architecture" => "TDM")))
        @test_throws r"needs the systemverilog target" normalize_recipe(
            fir(; quantization=sparse, :export => Dict{String, Any}("rtl_architecture" => "TDM")))
        @test_throws r"does not use \[design\].memetic_polish" normalize_recipe(
            fir(design=merge(sobol, Dict("memetic_polish" => true)), quantization=sparse))
        @test_throws r"phase.*chooses the design method"i normalize_recipe(fir(quantization=sparse,
            specification=Dict{String, Any}("phase" => Dict{String, Any}("policy" => "linear"))))

        tmp = mktempdir()
        base = replace(read(joinpath(CW_RECIPES, "sparse_fir_rust_nostd.toml"), String), "rust_layout = \"auto\"\n" => "")
        run_variant(name, subs...) = (p = joinpath(tmp, "$name.toml"); write(p, replace(base, subs...)); compile_recipe(p, joinpath(tmp, name); render_plots=false))
        @test_throws r"min_zeros" run_variant("too_sparse", "min_zeros = 0.25" => "min_zeros = 0.95")
        # a design outside the recipe limits, dense or sparse, writes nothing; a recipe outside the schema does not run
        dense = ["[quantization.sparsity]\nmode = \"l1_reweighted\"\nmin_zeros = 0.25\n" => "", "\"Q1.17\"" => "\"Q1.23\"", "max_erb_rms_error_db = 4.5" => "max_erb_rms_error_db = 0.01"]
        @test_throws r"max_erb_rms_error_db" run_variant("dense_infeasible", dense...)
        @test_throws r"compiler-recipe.schema.json" run_variant("unknown_key", "[export]" => "[export]\ntypo = 1")
        @test !any(isdir(joinpath(tmp, d)) for d in ("too_sparse", "dense_infeasible", "unknown_key"))
        @test_throws r"min_stopband_atten_db" run_variant("stopband", "min_stopband_atten_db = 0.0" => "min_stopband_atten_db = 200.0")
        @test_throws r"fractional bits" run_variant("few_bits", "\"Q1.17\"" => "\"Q2.1\"")
        @test_throws r"not Q1.17" run_variant("dense_q117", dense[1])
        @test normalize_recipe(fir(design=Dict{String, Any}("method" => "sobol_refine")))["design"]["resolved_method"] == "sobol_refine"
        @test_throws ArgumentError run_variant("float", "format = \"Q1.17\"" => "format = \"FLOAT32\"")

        zeros_at(name, subs...) = run_variant(name, subs...).moo.winner.sparse.zero_fraction
        @test zeros_at("pruned", "min_zeros = 0.25" => "min_zeros = 0.25\nthreshold_db = -14.0") > zeros_at("searched") # threshold_db is used

        for (arch, frac) in (("PARALLEL", 15), ("TDM", 30))
            res = run_variant("sp_$arch", "\"Q1.17\"" => "\"Q1.$frac\"",
                "\"rust_no_std\"]" => "\"systemverilog\"]\nrtl_architecture = \"$arch\"")
            sp = res.moo.winner.sparse
            @test occursin("K_ACTIVE", read(res.sv_path, String)) && count(endswith(".sv"), readdir(dirname(res.sv_path))) == 1
            @test sp.coeff_format.total_bits == frac + 1 && sp.taps_q == sp.coeffs_int ./ 2^frac
            @test sp.zero_fraction == count(iszero, sp.coeffs_int) / length(sp.coeffs_int) >= 0.25
            @test res.manifest["payload"]["fixedPoint"]["coeffFormat"]["totalBits"] == frac + 1
            @test all(res.manifest["payload"]["fixedPoint"][k]["fracBits"] == 17 for k in ("inputFormat", "outputFormat"))
            @test res.global_exports[:systemverilog] == [res.sv_path]
            haskey(ENV, "CI") && @test Sys.which("iverilog") !== nothing
            Sys.which("iverilog") === nothing && continue
            x = Int64[round(Int64, 0.9 * 2^17 * sin(0.37n) * cos(0.011n^2)) for n in 1:200]
            push!(x, (-(2^17 - 1) .* sign.(reverse(sp.coeffs_int)))..., ((2^17 - 1) .* sign.(reverse(sp.coeffs_int)))...) # largest output of each sign
            y = [sum(Int128(sp.coeffs_int[k]) * (n >= k ? x[n - k + 1] : 0) for k in eachindex(sp.coeffs_int)) for n in eachindex(x)]
            for f in (frac, frac - 1) # one fractional bit less doubles the gain and drives the output into saturation
                y_ref = [clamp(Int64(round(BigInt, big(v) // 2^f, RoundNearest)), -(2^17 - 1), 2^17 - 1) for v in y]
                f < frac && @test extrema(y_ref) == (-(2^17 - 1), 2^17 - 1)
                tb = joinpath(tmp, "tb_$arch.sv")
                write(tb, """
                module tb;
                  logic clk = 0, rst_n = 0, in_valid = 0, out_valid;
                  logic signed [17:0] in_sample = 0, out_sample;
                  logic signed [17:0] xs [0:$(length(x) - 1)];
                  sparse_fir_rust_nostd_fir #(.FRAC_BITS($f)) u (.clk, .rst_n, .in_valid, .in_sample, .out_valid, .out_sample$(arch == "TDM" ? ", .busy()" : ""));
                  always #5 clk = ~clk;
                  always @(posedge clk) if (out_valid) \$display("%0d", out_sample);
                  initial begin
                $(join(("    xs[$(i - 1)] = $(v < 0 ? "-" : "")18'sd$(abs(v));" for (i, v) in enumerate(x)), "\n"))
                    repeat ($(2 * length(sp.coeffs_int) + 40)) @(negedge clk);
                    rst_n = 1;
                    for (int i = 0; i < $(length(x)); i++) begin
                      @(negedge clk) begin in_sample = xs[i]; in_valid = 1; end
                      @(negedge clk) in_valid = 0;
                      repeat ($(arch == "TDM" ? 2 * sp.n_active_taps + 4 : 0)) @(negedge clk);
                    end
                    repeat (10) @(negedge clk);
                    \$finish;
                  end
                endmodule
                """)
                vvp = joinpath(tmp, "$arch.vvp")
                run(pipeline(`iverilog -g2012 -o $vvp $tb $(res.sv_path)`; stderr=devnull))
                warm = length(sp.coeffs_int) # the TDM sample RAM has no reset: compare once the delay line is full
                @test tryparse.(Int64, readlines(`vvp -n $vvp`))[(warm + 1):length(x)] == y_ref[(warm + 1):end]
            end
        end
    end
end
