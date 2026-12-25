# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using JSON3
using TOML
using PhaseCraft
using PhaseCraft.RecipeRunner: compile_recipe, list_workflows, check_recipe
using PhaseCraft.ManifestV0Exporter: verify_manifest_v0

const CLI_ROOT = normpath(joinpath(@__DIR__, ".."))
const CLI_RECIPES = joinpath(CLI_ROOT, "examples", "recipes")
const CLI_MSCHEMA = joinpath(CLI_ROOT, "spec", "dsp-coeff-manifest.schema.json")
const CLI_PY = joinpath(CLI_ROOT, "scripts", "verify_manifest_python.py")
const CLI_CLI = `$(Base.julia_cmd()) --project=$CLI_ROOT $(joinpath(CLI_ROOT, "bin", "phasecraft.jl"))`

_cli_py(path) = JSON3.read(read(`python3 $CLI_PY $path $CLI_MSCHEMA`, String), Dict{String, Any})

function _cli_write_recipe(dir, name, body)
    path = joinpath(dir, "$name.toml")
    write(path, "schemaVersion = \"0.3.0\"\nname = \"$name\"\n" * body)
    return path
end

# Manifest (Julia + Python verifiers), every generated .rs (rustc 2024 -D warnings) and .sv (verilator -Wall when present)
function _cli_check_artifacts(res, out_dir)
    if res.manifest_path !== nothing
        @test verify_manifest_v0(JSON3.read(read(res.manifest_path, String), Dict{String, Any}); schema_path=CLI_MSCHEMA)
        @test _cli_py(res.manifest_path)["status"] == "PASS"
    end
    if Sys.which("rustc") !== nothing
        for rs in filter(endswith(".rs"), readdir(out_dir; join=true))
            @test success(`rustc --edition=2024 --crate-type=lib -D warnings -o $(rs[1:end - 3] * ".rlib") $rs`)
        end
    end
    if Sys.which("verilator") !== nothing
        svs = sort(filter(endswith(".sv"), readdir(out_dir; join=true)); by=p -> (endswith(p, "_pkg.sv") ? 0 : 1, p))
        !isempty(svs) && @test success(pipeline(`verilator --lint-only -Wall $svs`; stdout=devnull))
    end
end

@testset "CLI Workflows: Advanced Solvers & Direct DDSP Recipes" begin
    @testset "Workflow catalog, workflows, check, compile and verify" begin
        schema = JSON3.read(read(joinpath(CLI_ROOT, "spec", "compiler-recipe.schema.json"), String), Dict{String, Any})
        enum = Set(String.(schema["properties"]["workflow"]["enum"]))
        wfs = first.(list_workflows())
        canon = Set(wfs)
        @test length(wfs) == 6 && canon == Set(["FIR_SYNTHESIS", "IIR_SYNTHESIS", "MULTIRATE_FIR", "FRACTIONAL_DELAY", "WARPED_FIR", "ACOUSTIC_WORKBENCH"])
        @test enum == canon
        covered_wfs = Set{String}()
        for f in filter(endswith(".toml"), readdir(CLI_RECIPES; join=true))
            wf = String(check_recipe(f)["workflow"])
            @test wf in canon
            push!(covered_wfs, wf)
        end
        @test covered_wfs == canon # all 6 canonical workflows must have at least one valid example recipe
        tmp = mktempdir()
        bad = _cli_write_recipe(tmp, "bad_recipe", "workflow = \"MULTIRATE_FIR\"\n[specification]\nfs_hz = 48000.0\nunknown_key = 1\n")
        @test_throws r"violates" check_recipe(bad)
        spec48 = "[specification]\nfs_hz = 48000.0\n"
        bad_alg = _cli_write_recipe(tmp, "bad_alg", "workflow = \"FIR_SYNTHESIS\"\n$(spec48)[design]\nmethod = \"nsga2\"\n")
        @test_throws r"violates" check_recipe(bad_alg)
        for bad_name in ("PFB_CHANNELIZER", "EQ_MOO", "SPARSE_FPGA_MOO")
            bad_wf = _cli_write_recipe(tmp, "bad_wf_$(lowercase(bad_name))", "workflow = \"$bad_name\"\n$spec48")
            @test_throws r"violates" check_recipe(bad_wf)
            @test_throws ArgumentError compile_recipe(bad_wf, joinpath(tmp, "out_$(lowercase(bad_name))"))
        end
        old_layout = _cli_write_recipe(tmp, "old_layout", "workflow = \"FIR_SYNTHESIS\"\n$(spec48)[solver]\nmethod = \"auto\"\n")
        @test_throws r"violates" check_recipe(old_layout)

        # `check` refuses what `compile` would ignore or refuse
        edges = spec48 * "passband_edge = 0.2\nstopband_edge = 0.3\n"
        for (i, (wf, body, msg)) in enumerate((
            ("FIR_SYNTHESIS", edges * "[design]\nmethod = \"convex_lp\"\nn_taps = 41\nmax_spt = 3\n", r"does not use \[design\].max_spt"),
            ("FIR_SYNTHESIS", edges, r"\"sobol_qmc\" does not use \[specification\].passband_edge, \[specification\].stopband_edge"),
            ("FIR_SYNTHESIS", edges * "[design]\nmethod = \"windowed\"\n", r"does not support \[design\].method"),
            ("FIR_SYNTHESIS", edges * "[design]\nmethod = \"remez\"\nn_taps = 41\n", r"needs \[specification.phase\]"),
            ("FIR_SYNTHESIS", edges * "[design]\nmethod = \"wls_qr\"\nn_taps = 41\n[quantization]\ncoeff_format = \"FLOAT32\"\n", r"as Qm.n, not FLOAT32"),
            ("FIR_SYNTHESIS", spec48 * "[specification.phase]\npolicy = \"linear\"\n", r"does not say which response"),
            ("FIR_SYNTHESIS", edges * "[specification.phase]\npolicy = \"linear\"\npd_lift_db = -90.0\n", r"does not use \[specification.phase\].pd_lift_db"),
            ("IIR_SYNTHESIS", spec48 * "rew_filters_file = \"a.txt\"\n[specification.measurement]\nfile = \"b.csv\"\n", r"more than one desired response"),
            ("IIR_SYNTHESIS", spec48 * "rew_filters_file = \"a.txt\"\n[quantization]\ncoeff_format = \"Q1.23\"\n", r"supports .*Q2.30, not Q1.23"),
            ("MULTIRATE_FIR", edges, r"missing required key 'topology'"),
            ("MULTIRATE_FIR", edges * "[design]\ntopology = \"frm\"\nmethod = \"remez\"\n", r"does not support \[design\].method"),
        ))
            @test_throws msg check_recipe(_cli_write_recipe(tmp, "refused_$i", "workflow = \"$wf\"\n" * body))
        end
        warped = replace(read(joinpath(CLI_RECIPES, "bark_wfir_room_eq.toml"), String), "[export]" => "[export]\ntargets = [\"systemverilog\"]")
        no_rtl = joinpath(tmp, "warped_rtl.toml")
        write(no_rtl, warped)
        @test_throws ArgumentError compile_recipe(no_rtl, joinpath(tmp, "warped_rtl")) # no RTL for a warped FIR
        @test !isdir(joinpath(tmp, "warped_rtl"))
        listing = read(`$CLI_CLI workflows`, String)
        @test all(w -> occursin(w, listing), wfs)
        @test !occursin("MULTIRATE_IFIR", listing) && !occursin("MULTIRATE_FRM", listing)
        @test !occursin("PULSE_SHAPING_RRC", listing) && !occursin("PFB_CHANNELIZER", listing)
        @test !occursin("EQ_MOO", listing) && !occursin("FARROW_ASRC", listing)
        good = joinpath(CLI_RECIPES, "frm_narrowband_lowpass.toml")
        @test occursin("VALID", read(`$CLI_CLI check $good`, String)) # invalid path: @test_throws above
        manifest = joinpath(CLI_ROOT, "examples", "manifests", "cic_compensation_ddc.manifest.json")
        @test occursin("VERIFIED", read(`$CLI_CLI verify $manifest`, String))
        tampered = joinpath(tmp, "tampered.manifest.json")
        write(tampered, replace(read(manifest, String), r"(\"tapsInt\"\s*:\s*\[\s*-?)(\d+)" => s"\g<1>1\g<2>"; count=1))
        broken = joinpath(tmp, "broken.toml")
        write(broken, "name = \n")
        for (args, msg) in ((`verify $tampered`, "Sha256 mismatch"), (`check $old_layout`, "violates"), (`compile`, "needs a file"), (`compile $good --out --no-plots`, "missing value"), (`check $broken`, "not valid TOML"), (`frobnicate`, "unknown command"))
            err = IOBuffer()
            @test !success(pipeline(`$CLI_CLI $args`; stdout=devnull, stderr=err))
            text = String(take!(err))
            @test occursin(msg, text) && !occursin("Stacktrace", text)
        end
    end

    @testset "Official recipes: MULTIRATE_FIR (FRM & IFIR), FIR_SYNTHESIS (SOCP), IIR_SYNTHESIS" begin
        tmp = mktempdir()
        frm = compile_recipe(joinpath(CLI_RECIPES, "frm_narrowband_lowpass.toml"), joinpath(tmp, "frm"))
        @test frm.workflow == "MULTIRATE_FIR" && frm.topology == :frm
        @test frm.manifest["projectScope"] == "SHARED"
        @test frm.realized.atten_db >= 50.0 && frm.design.multiplier_savings_ratio > 1.0
        @test isfile(frm.mem_path) && isfile(frm.coe_path)
        rep = JSON3.read(read(frm.report_path, String))
        @test rep["equivalent_taps"] == length(frm.manifest["payload"]["banks"][1]["tapsInt"])
        @test rep["mode"] == "frm" && rep["topology"] == "frm"
        _cli_check_artifacts(frm, joinpath(tmp, "frm"))

        ld = compile_recipe(joinpath(CLI_RECIPES, "low_delay_socp_lowpass.toml"), joinpath(tmp, "ld"))
        @test ld.workflow == "FIR_SYNTHESIS" && ld.solver_method == "convex_socp"
        @test ld.manifest["oracleProvenance"]["synthesisMethod"] == "COMPLEX_SOCP_LOW_DELAY"
        @test ld.realized.atten_db >= 45.0
        @test JSON3.read(read(ld.report_path, String))["quantized_max_group_delay_err_samples"] < 1.0
        _cli_check_artifacts(ld, joinpath(tmp, "ld"))

        iir = compile_recipe(joinpath(CLI_RECIPES, "cytomic_svf_peq_iir.toml"), joinpath(tmp, "svf"))
        @test iir.workflow == "IIR_SYNTHESIS"
        @test iir.certification.erb_err_q_db < 0.5 && iir.certification.max_pole_radius < 0.998
        @test iir.certification.rel_l2_f64 < 1e-12 && iir.certification.denormal_free_f32
        @test length(iir.result.svf) == 5 && occursin("pub const SVF", read(iir.rust_path, String))
        _cli_check_artifacts(iir, joinpath(tmp, "svf"))
    end

    @testset "MULTIRATE_FIR (auto->IFIR), FIR_SYNTHESIS (CSD, multipoint adjoint_grad, batched QMC)" begin
        tmp = mktempdir()
        p = _cli_write_recipe(tmp, "cli_ifir", """
            workflow = "MULTIRATE_FIR"

            [specification]
            fs_hz = 48000.0
            passband_edge = 0.04
            stopband_edge = 0.06
            min_stopband_atten_db = 60.0

            [design]
            topology = "auto"
            delta_p = 0.01
            delta_s = 0.001

            [quantization]
            coeff_format = "Q1.23"

            [export]
            targets = ["manifest", "rust_no_std"]
            """)
        check_recipe(p)
        ifir = compile_recipe(p, joinpath(tmp, "ifir"))
        @test ifir.workflow == "MULTIRATE_FIR" && ifir.topology == :ifir
        @test ifir.realized.atten_db >= 60.0 && ifir.design.multiplier_savings_ratio > 2.0
        @test ifir.manifest["payload"]["banks"][1]["symmetry"] == "EVEN_SYMMETRIC"
        _cli_check_artifacts(ifir, joinpath(tmp, "ifir"))
        @test PhaseCraft.IfirAndFrm.select_narrowband_topology(0.04π, 0.06π; mode=:auto) == :ifir
        @test PhaseCraft.IfirAndFrm.select_narrowband_topology(0.40π, 0.42π; mode=:auto) == :frm
        @test PhaseCraft.IfirAndFrm.select_narrowband_topology(0.04π, 0.06π; mode=:frm) == :frm
        @test_throws ArgumentError PhaseCraft.IfirAndFrm.select_narrowband_topology(0.35π, 0.40π; mode=:ifir)
        @test_throws ArgumentError PhaseCraft.IfirAndFrm.select_narrowband_topology(0.04π, 0.06π; mode=:bogus)

        p = _cli_write_recipe(tmp, "cli_csd", """
            workflow = "FIR_SYNTHESIS"

            [specification]
            fs_hz = 48000.0
            passband_edge = 0.2
            stopband_edge = 0.3
            min_stopband_atten_db = 45.0

            [design]
            method = "csd_local_search"
            n_taps = 81
            max_spt = 3

            [quantization]
            coeff_format = "Q1.13"

            [export]
            targets = ["manifest", "rust_no_std", "systemverilog"]
            """)
        check_recipe(p)
        csd = compile_recipe(p, joinpath(tmp, "csd"))
        @test csd.manifest["oracleProvenance"]["quantizationMethod"] == "CSD_MCM_EXACT"
        rep = JSON3.read(read(csd.report_path, String))
        @test rep["gain_db_vs_direct"] > 0.0 && all(d -> count(!=(0), d) <= 3, rep["csd_digits_lsb_first"])
        _cli_check_artifacts(csd, joinpath(tmp, "csd"))

        # F33 regression: design.method = "milp" without max_spt genuinely executes HiGHS MILP (FWLMILPResult)
        p_milp = _cli_write_recipe(tmp, "cli_milp", """
            workflow = "FIR_SYNTHESIS"

            [specification]
            fs_hz = 48000.0
            passband_edge = 0.25
            stopband_edge = 0.50

            [design]
            method = "milp"
            n_taps = 15
            time_limit_s = 10.0

            [quantization]
            coeff_format = "Q1.15"

            [export]
            targets = ["manifest"]
            """)
        check_recipe(p_milp)
        milp_res = compile_recipe(p_milp, joinpath(tmp, "milp"))
        @test milp_res.design isa PhaseCraft.SparseAndFWL.FWLMILPResult
        @test milp_res.manifest["oracleProvenance"]["quantizationMethod"] == "FWL_MILP_OPTIMAL"
        milp_rep = JSON3.read(read(milp_res.report_path, String))
        @test milp_rep["solver_method"] == "milp" && milp_rep["solver_used"] in ("HiGHS", "Clarabel")
        _cli_check_artifacts(milp_res, joinpath(tmp, "milp"))

        p = _cli_write_recipe(tmp, "cli_diff_fir", """
            workflow = "FIR_SYNTHESIS"

            [specification]
            fs_hz = 48000.0
            target = "FLAT"
            band_low_hz = 30.0
            band_high_hz = 16000.0
            max_group_delay_ms = 12.0
            max_preringing_db = -30.0
            max_true_peak_dbtp = -1.0

            [specification.measurement]
            synthetic_positions = 3

            [design]
            method = "adjoint_grad"
            phase_mode = "minimum"
            n_taps = 255
            n_fft = 4096
            n_outer = 2
            iterations = 80
            schroeder_hz = 250.0
            max_modal_boost_db = 0.0

            [quantization]
            coeff_format = "Q1.23"

            [export]
            targets = ["manifest", "rust_no_std"]
            """)
        check_recipe(p)
        dfir = compile_recipe(p, joinpath(tmp, "dfir"))
        @test dfir.workflow == "FIR_SYNTHESIS" && dfir.solver_method == "adjoint_grad"
        @test length(dfir.manifest["payload"]["banks"][1]["tapsInt"]) == 255
        @test all(isfile, values(dfir.rephase.paths))
        rep = JSON3.read(read(dfir.report_path, String))
        @test rep["observations"] == ["synthetic_p1", "synthetic_p2", "synthetic_p3"]
        sel = rep[dfir.result.accepted ? "proposal" : "warm_start"]
        @test sel["feasible"] # the selected realization honours every hard limit on its quantized taps
        _cli_check_artifacts(dfir, joinpath(tmp, "dfir"))

        eq = TOML.parsefile(joinpath(CLI_RECIPES, "demo_harman_eq.toml"))
        merge!(eq["design"], Dict("method" => "sobol_refine", "pop_size" => 12, "f_calls_limit" => 36, "spectral_backend" => "batched"))
        p = joinpath(tmp, "eq_batched.toml")
        open(io -> TOML.print(io, eq), p, "w")
        check_recipe(p)
        moo = compile_recipe(p, joinpath(tmp, "eq"); render_plots=false)
        @test moo.workflow == "FIR_SYNTHESIS" && moo.moo.spectral_backend == :batched
        @test moo.bigfloat_rel_err < 1e-12
    end
end
