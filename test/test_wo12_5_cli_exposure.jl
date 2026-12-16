# SPDX-License-Identifier: MPL-2.0
using Test
using JSON3
using TOML
using ScientificFIRCompiler
using ScientificFIRCompiler.RecipeRunner: run_recipe, list_workflows, validate_recipe
using ScientificFIRCompiler.ManifestV0Exporter: verify_manifest_v0

const WO125_ROOT = normpath(joinpath(@__DIR__, ".."))
const WO125_RECIPES = joinpath(WO125_ROOT, "examples", "recipes")
const WO125_MSCHEMA = joinpath(WO125_ROOT, "spec", "dsp-coeff-manifest.schema.json")
const WO125_PY = joinpath(WO125_ROOT, "scripts", "verify_manifest_python.py")
const WO125_CLI = `$(Base.julia_cmd()) --project=$WO125_ROOT $(joinpath(WO125_ROOT, "bin", "fir_compiler.jl"))`

_wo125_py(path) = JSON3.read(read(`python3 $WO125_PY $path $WO125_MSCHEMA`, String), Dict{String, Any})

function _wo125_write_recipe(dir, name, body)
    path = joinpath(dir, "$name.toml")
    write(path, "schemaVersion = \"0.2.0\"\nname = \"$name\"\nseed = 20260401\n" * body)
    return path
end

# Manifest (Julia + Python verifiers), every generated .rs (rustc 2024 -D warnings) and .sv (verilator -Wall when present)
function _wo125_check_artifacts(res, out_dir)
    if res.manifest_path !== nothing
        @test verify_manifest_v0(JSON3.read(read(res.manifest_path, String), Dict{String, Any}); schema_path=WO125_MSCHEMA)
        @test _wo125_py(res.manifest_path)["status"] == "PASS"
    end
    if Sys.which("rustc") !== nothing
        for rs in filter(endswith(".rs"), readdir(out_dir; join=true))
            @test success(`rustc --edition=2024 --crate-type=lib -D warnings -o $(rs[1:end - 3] * ".rlib") $rs`)
        end
    end
    if Sys.which("verilator") !== nothing
        for sv in filter(endswith(".sv"), readdir(out_dir; join=true))
            @test success(pipeline(`verilator --lint-only -Wall $sv`; stdout=devnull))
        end
    end
end

@testset "WO-12.5: CLI exposure of advanced solvers & Direct DDSP" begin
    @testset "12.5.1 Workflow catalog, --list-workflows and --validate-recipe" begin
        schema = JSON3.read(read(joinpath(WO125_ROOT, "spec", "compiler-recipe.schema.json"), String), Dict{String, Any})
        enum = Set(String.(schema["properties"]["workflow"]["enum"]))
        wfs = first.(list_workflows())
        @test length(wfs) == 12 && Set(wfs) == enum
        for f in filter(endswith(".toml"), readdir(WO125_RECIPES; join=true))
            @test validate_recipe(f)["workflow"] in enum
        end
        tmp = mktempdir()
        bad = _wo125_write_recipe(tmp, "bad_recipe", "workflow = \"MULTIRATE_FRM\"\n[advanced_fir]\npassband_edge = 0.4\nunknown_key = 1\n")
        @test_throws ArgumentError validate_recipe(bad)

        listing = read(`$WO125_CLI --list-workflows`, String)
        @test all(w -> occursin(w, listing), wfs)
        good = joinpath(WO125_RECIPES, "openstrata_frm_narrowband.toml")
        @test occursin("VALID", read(`$WO125_CLI --validate-recipe $good`, String)) # invalid path: @test_throws above
    end

    @testset "12.5.2 Official recipes: MULTIRATE_FRM, LOW_DELAY_SOCP (OpenStrata), DIFF_IIR_BIQUADS (TesseraSyn)" begin
        tmp = mktempdir()
        frm = run_recipe(joinpath(WO125_RECIPES, "openstrata_frm_narrowband.toml"), joinpath(tmp, "frm"))
        @test frm.workflow == "MULTIRATE_FRM"
        @test frm.manifest["projectScope"] == "OPENSTRATA"
        @test frm.realized.atten_db >= 50.0 && frm.design.multiplier_savings_ratio > 1.0
        @test isfile(frm.mem_path) && isfile(frm.coe_path)
        rep = JSON3.read(read(frm.report_path, String))
        @test rep["equivalent_taps"] == length(frm.manifest["payload"]["banks"][1]["tapsInt"])
        _wo125_check_artifacts(frm, joinpath(tmp, "frm"))

        ld = run_recipe(joinpath(WO125_RECIPES, "openstrata_low_delay_socp.toml"), joinpath(tmp, "ld"))
        @test ld.workflow == "LOW_DELAY_SOCP"
        @test ld.manifest["oracleProvenance"]["synthesisMethod"] == "COMPLEX_SOCP_LOW_DELAY"
        @test ld.realized.atten_db >= 45.0
        @test JSON3.read(read(ld.report_path, String))["quantized_max_group_delay_err_samples"] < 1.0
        _wo125_check_artifacts(ld, joinpath(tmp, "ld"))

        iir = run_recipe(joinpath(WO125_RECIPES, "tesserasyn_cytomic_svf_iir.toml"), joinpath(tmp, "svf"))
        @test iir.workflow == "DIFF_IIR_BIQUADS"
        @test iir.certification.erb_err_q_db < 0.5 && iir.certification.max_pole_radius < 0.998
        @test iir.certification.rel_l2_f64 < 1e-12 && iir.certification.denormal_free_f32
        @test length(iir.result.svf) == 5 && occursin("pub const SVF", read(iir.rust_path, String))
        _wo125_check_artifacts(iir, joinpath(tmp, "svf"))
    end

    @testset "12.5.3 MULTIRATE_IFIR, FWL_CSD, DIFF_FIR_MULTIPOINT and EQ_MOO (batched spectra)" begin
        tmp = mktempdir()
        p = _wo125_write_recipe(tmp, "wo125_ifir", """
            workflow = "MULTIRATE_IFIR"
            [constraints]
            fs_hz = 48000.0
            min_stopband_atten_db = 60.0
            [advanced_fir]
            passband_edge = 0.04
            stopband_edge = 0.06
            delta_p = 0.01
            delta_s = 0.001
            coeff_format = "Q1.23"
            [fpga_export]
            codegen_targets = ["RUST_FIR"]
            """)
        validate_recipe(p)
        ifir = run_recipe(p, joinpath(tmp, "ifir"))
        @test ifir.realized.atten_db >= 60.0 && ifir.design.multiplier_savings_ratio > 2.0
        @test ifir.manifest["payload"]["banks"][1]["symmetry"] == "EVEN_SYMMETRIC"
        _wo125_check_artifacts(ifir, joinpath(tmp, "ifir"))

        p = _wo125_write_recipe(tmp, "wo125_csd", """
            workflow = "FWL_CSD"
            n_taps = 81
            [constraints]
            fs_hz = 48000.0
            min_stopband_atten_db = 45.0
            [advanced_fir]
            passband_edge = 0.2
            stopband_edge = 0.3
            coeff_format = "Q1.13"
            max_spt = 3
            [fpga_export]
            codegen_targets = ["RUST_FIR", "SV_FIR"]
            """)
        validate_recipe(p)
        csd = run_recipe(p, joinpath(tmp, "csd"))
        @test csd.manifest["oracleProvenance"]["quantizationMethod"] == "CSD_MCM_EXACT"
        rep = JSON3.read(read(csd.report_path, String))
        @test rep["gain_db_vs_direct"] > 0.0 && all(d -> count(!=(0), d) <= 3, rep["csd_digits_lsb_first"])
        _wo125_check_artifacts(csd, joinpath(tmp, "csd"))

        p = _wo125_write_recipe(tmp, "wo125_diff_fir", """
            workflow = "DIFF_FIR_MULTIPOINT"
            target = "FLAT"
            n_taps = 255
            [constraints]
            fs_hz = 48000.0
            band_low_hz = 30.0
            band_high_hz = 16000.0
            max_group_delay_ms = 12.0
            max_preringing_db = -30.0
            max_true_peak_dbtp = -1.0
            quantization = "Q1.23"
            [direct_ddsp]
            synthetic_positions = 3
            phase = "minimum"
            n_fft = 4096
            n_outer = 2
            iterations = 80
            schroeder_hz = 250.0
            max_modal_boost_db = 0.0
            [fpga_export]
            codegen_targets = ["RUST_FIR"]
            """)
        validate_recipe(p)
        dfir = run_recipe(p, joinpath(tmp, "dfir"))
        @test dfir.workflow == "DIFF_FIR_MULTIPOINT"
        @test length(dfir.manifest["payload"]["banks"][1]["tapsInt"]) == 255
        @test all(isfile, values(dfir.rephase.paths))
        rep = JSON3.read(read(dfir.report_path, String))
        @test rep["observations"] == ["synthetic_p1", "synthetic_p2", "synthetic_p3"]
        sel = rep[dfir.result.accepted ? "proposal" : "warm_start"]
        @test sel["feasible"] # the selected realization honours every hard limit on its quantized taps
        _wo125_check_artifacts(dfir, joinpath(tmp, "dfir"))

        eq = TOML.parsefile(joinpath(WO125_RECIPES, "demo_harman_eq.toml"))
        eq["optimizer"] = Dict{String, Any}("algorithm" => "NSGA2", "pop_size" => 12, "f_calls_limit" => 36, "spectral_backend" => "batched")
        p = joinpath(tmp, "eq_batched.toml")
        open(io -> TOML.print(io, eq), p, "w")
        validate_recipe(p)
        moo = run_recipe(p, joinpath(tmp, "eq"); render_plots=false)
        @test moo.workflow == "EQ_MOO" && moo.moo.spectral_backend == :batched
        @test moo.bigfloat_rel_err < 1e-12
    end
end
