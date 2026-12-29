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
        peq = "max_passband_ripple_db = 0.1\nparametric_eq = [{kind = \"peaking\", fc_hz = 1000.0, gain_db = 3.0, q = 1.0}]\n"
        two_way = "[specification.multiway_crossover]\ncrossover_freqs_hz = [2000.0]\n"
        for (i, (wf, body, msg)) in enumerate((
            ("FIR_SYNTHESIS", edges * "[design]\nmethod = \"convex_lp\"\nn_taps = 41\nmax_spt = 3\n", r"does not use \[design\].max_spt"),
            ("FIR_SYNTHESIS", edges, r"\"sobol_qmc\" does not use \[specification\].passband_edge, \[specification\].stopband_edge"),
            ("FIR_SYNTHESIS", spec48 * "[design]\nmethod = \"wls_qr\"\n", r"needs \[specification\].passband_edge, \[specification\].stopband_edge, \[design\].n_taps"),
            ("FIR_SYNTHESIS", spec48 * "[design]\nmethod = \"adjoint_grad\"\n", r"needs \[specification.measurement\].files"),
            ("MULTIRATE_FIR", edges * "[design]\ntopology = \"cic_comp\"\nn_taps = 31\n", r"needs \[specification\].cic"),
            ("FIR_SYNTHESIS", edges * "[design]\nmethod = \"windowed\"\n", r"does not support \[design\].method"),
            ("FIR_SYNTHESIS", edges * "[design]\nmethod = \"remez\"\nn_taps = 41\n", r"needs \[specification.phase\]"),
            ("FIR_SYNTHESIS", edges * "[design]\nmethod = \"wls_qr\"\nn_taps = 41\n[quantization]\ncoeff_format = \"FLOAT32\"\n", r"as Qm.n, not FLOAT32"),
            ("FIR_SYNTHESIS", spec48 * "[specification.phase]\npolicy = \"linear\"\n", r"does not say which response"),
            ("FIR_SYNTHESIS", edges * "[specification.phase]\npolicy = \"linear\"\npd_lift_db = -90.0\n", r"does not use \[specification.phase\].pd_lift_db"),
            ("IIR_SYNTHESIS", spec48 * "rew_filters_file = \"a.txt\"\n[specification.measurement]\nfile = \"b.csv\"\n", r"more than one desired response"),
            ("IIR_SYNTHESIS", spec48 * "rew_filters_file = \"a.txt\"\n[quantization]\ncoeff_format = \"Q1.23\"\n", r"supports .*Q2.30, not Q1.23"),
            ("FIR_SYNTHESIS", edges * "[design]\nmethod = \"wls_qr\"\nn_taps = 41\n[quantization.sparsity]\nmode = \"l1_reweighted\"\n", r"does not use \[quantization.sparsity\]|does not use \[quantization\].sparsity"),
            ("FIR_SYNTHESIS", edges * "[design]\nmethod = \"milp\"\nn_taps = 41\nmax_spt = 3\n", r"does not use \[design\].max_spt"),
            ("FIR_SYNTHESIS", edges * "[design]\nmethod = \"csd_local_search\"\nn_taps = 41\ntime_limit_s = 3.0\n", r"does not use \[design\].time_limit_s"),
            ("FIR_SYNTHESIS", edges * "target_delay_samples = 300.0\n[design]\nn_taps = 4201\n", r"convex_socp.*refuses n_taps=4201"),
            ("FIR_SYNTHESIS", spec48 * "[design]\nn_min = 300\nn_max = 100\n", r"n_min = 300 is above"),
            ("FIR_SYNTHESIS", spec48 * "[design]\nn_objectives = 4\nmcdm_weights = [0.5, 0.2, 0.3]\n", r"needs 4 values"),
            ("FIR_SYNTHESIS", spec48 * "[design]\nn_objectives = 2\n", r"violates"),
            ("FIR_SYNTHESIS", spec48 * "[quantization]\ncoeff_format = \"Q1.31\"\ninput_format = \"Q1.17\"\n[quantization.sparsity]\nmode = \"l1_reweighted\"\n[export]\ntargets = [\"manifest\"]\n", r"47 fractional bits"),
            ("FIR_SYNTHESIS", spec48 * "[export]\nmodule_name = \"../../x\"\n", r"violates"),
            ("FIR_SYNTHESIS", spec48 * "passband_edge = 0.2\n[specification.phase]\npolicy = \"linear\"\n", r"passband_edge and stopband_edge together"),
            ("FIR_SYNTHESIS", spec48 * peq * "[specification.phase]\npolicy = \"linear\"\n", r"max_passband_ripple_db needs passband_edge"),
            ("FIR_SYNTHESIS", edges * "max_boost_db = 3.0\n[specification.phase]\npolicy = \"linear\"\n", r"max_boost_db needs measurement.file"),
            ("FIR_SYNTHESIS", spec48 * "[specification.phase]\npolicy = \"natural\"\npd_lift_db = -90.0\nreference_iir_prototype = {family = \"linkwitz_riley\", order = 4, fc_hz = 1000.0}\n", r"does not use \[specification.phase\].pd_lift_db"),
            ("ACOUSTIC_WORKBENCH", spec48 * two_way * "[design]\nphase_mode = \"mixed\"\n", r"linear or minimum, not mixed"),
            ("ACOUSTIC_WORKBENCH", spec48 * two_way * "[design]\nmethod = \"minphase_kolmogorov\"\n", r"supports only .*windowed"),
            ("ACOUSTIC_WORKBENCH", spec48 * two_way * "[[specification.multiway_crossover.ways]]\nname = \"../x\"\n", r"violates[\s\S]*pattern"),
            ("FIR_SYNTHESIS", spec48 * "passband_edge = 0.4\nstopband_edge = 0.2\n[design]\nmethod = \"wls_qr\"\nn_taps = 41\n", r"must be below"),
            ("FIR_SYNTHESIS", edges * "[design]\nmethod = \"wls_qr\"\nn_taps = 41\n[quantization]\ncoeff_format = \"Q0.23\"\n", r"int_bits"),
            ("FIR_SYNTHESIS", edges * "[design]\nmethod = \"wls_qr\"\nn_taps = 41\n[quantization]\ncoeff_format = \"Q1.31\"\n", r"47 fractional bits"),
            ("FIR_SYNTHESIS", edges * "[design]\nmethod = \"wls_qr\"\nn_taps = 41\nlp = 6.0\n", r"lp has no effect.*irls_iters"),
            ("FIR_SYNTHESIS", edges * "[design]\nmethod = \"wls_qr\"\nn_taps = 41\n[export]\ntargets = [\"systemverilog\"]\nrust_layout = \"dense\"\n", r"rust_layout has no effect"),
            ("FIR_SYNTHESIS", edges * "[design]\nmethod = \"wls_qr\"\nn_taps = 41\n[export]\nrust_layout = \"dense\"\n", r"rust_layout has no effect"),
            ("IIR_SYNTHESIS", spec48 * "[specification.measurement]\nfile = \"m.csv\"\n[design]\nphase_weight = 0.5\n", r"phase_weight has no effect"),
            ("ACOUSTIC_WORKBENCH", spec48 * "[specification.measurement]\nmin_coherence = 0.95\n", r"min_coherence has no effect"),
            ("ACOUSTIC_WORKBENCH", spec48 * "[design]\nf_res_hz = 5.0\n", r"f_res_hz has no effect"),
            ("ACOUSTIC_WORKBENCH", spec48 * "[design]\nmethod = \"minphase_dhct\"\nwindow = {kind = \"kaiser\"}\n", r"window\] has no effect"),
            ("ACOUSTIC_WORKBENCH", spec48 * "[quantization]\ncoeff_format = \"Q1.31\"\n", r"47 fractional bits"),
            ("FIR_SYNTHESIS", edges * "[specification.phase]\npolicy = \"linear\"\n[design.eq_policy]\nsmoothing_mode = \"ERB\"\n", r"eq_policy\] has no effect"),
            ("FIR_SYNTHESIS", edges * "band_low_hz = 100.0\n[specification.phase]\npolicy = \"linear\"\n", r"band_low_hz.*do not apply"),
            ("FIR_SYNTHESIS", spec48 * "[specification.measurement]\nsynthetic_positions = 3\nweights = [1.0, 1.0, 1.0]\n[design]\nmethod = \"adjoint_grad\"\nn_taps = 63\n", r"one value per entry of files"),
            ("WARPED_FIR", spec48 * "target = \"HARMAN\"\n[design]\nn_taps = 31\n[export]\ntargets = [\"systemverilog\"]\n", r"incompatible with IR class"),
            ("FRACTIONAL_DELAY", spec48 * "[design]\nmethod = \"omoms5\"\n[export]\ntargets = [\"manifest\"]\n", r"incompatible with IR class"),
            ("FRACTIONAL_DELAY", spec48 * "[design]\nmethod = \"lagrange_farrow\"\nfarrow_degree = 6\n", r"farrow_degree 1 to 5"),
            ("MULTIRATE_FIR", spec48 * "passband_edge = 0.4\n[design]\ntopology = \"half_band\"\nn_taps = 33\n", r"4K - 1"),
            ("MULTIRATE_FIR", edges * "[specification.cic]\nstages = 3\nrate_change = 7\n[design]\ntopology = \"cic_comp\"\nn_taps = 41\n", r"does not divide"),
            ("MULTIRATE_FIR", edges, r"missing required key 'topology'"),
            ("MULTIRATE_FIR", edges * "[design]\ntopology = \"frm\"\nmethod = \"remez\"\n", r"does not support \[design\].method"),
        ))
            @test_throws msg check_recipe(_cli_write_recipe(tmp, "refused_$i", "workflow = \"$wf\"\n" * body))
        end
        # and accepts the options that belong to the given response
        phase = "[specification.phase]\npolicy = \"linear\"\n"
        for (wf, body) in (("FIR_SYNTHESIS", edges * "[design]\nmethod = \"milp\"\nn_taps = 41\n[quantization]\ninput_format = \"Q1.31\"\n"),
            ("FIR_SYNTHESIS", spec48 * "[quantization]\ncoeff_format = \"Q1.31\"\n[quantization.sparsity]\nmode = \"l1_reweighted\"\n[export]\ntargets = [\"systemverilog\"]\n"),
            ("MULTIRATE_FIR", spec48 * "passband_edge = 0.4\n[design]\ntopology = \"half_band\"\nn_taps = 31\n[quantization]\ninput_format = \"Q1.30\"\n"),
            ("ACOUSTIC_WORKBENCH", spec48 * "target_sample_rates_hz = [96000.0]\n[design]\nmethod = \"minphase_dhct\"\nwindow = {kind = \"kaiser\"}\n"))
            @test check_recipe(_cli_write_recipe(tmp, "accepted_$(lowercase(wf))", "workflow = \"$wf\"\n" * body)) isa AbstractDict
        end
        for (i, body) in enumerate((edges * "max_passband_ripple_db = 0.1\nmin_stopband_atten_db = 40.0\n",
            spec48 * "preamp_db = -3.0\nparametric_eq = [{kind = \"peaking\", fc_hz = 1000.0, gain_db = 3.0, q = 1.0}]\n",
            spec48 * "max_boost_db = 3.0\nalign_band_hz = [100.0, 4000.0]\nmeasurement = {file = \"m.csv\"}\n"))
            @test check_recipe(_cli_write_recipe(tmp, "accepted_$i", "workflow = \"FIR_SYNTHESIS\"\n" * body * phase)) isa AbstractDict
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
        # The search scales the passband, so the manifest states that gain and the attenuation counts from it
        @test parse(Float64, csd.manifest["payload"]["bitGrowthAndGain"]["nominalPassbandGainDecimal"]) ≈ rep["scale_alpha"]
        @test csd.realized.atten_db ≈ rep["csd_stopband_atten_db_rel_alpha"] atol = 0.1
        @test 0 <= csd.realized.atten_db - only(rep["continuous_post_quantization_bound"]["bands"])["stopband_atten_lower_db"] < 0.5 # a bound, on the same scale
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

            schroeder_hz = 250.0
            max_modal_boost_db = 0.0

            [specification.measurement]
            synthetic_positions = 3

            [design]
            method = "adjoint_grad"
            phase_mode = "minimum"
            n_taps = 255
            n_fft = 4096
            n_outer = 2
            iterations = 80

            [quantization]
            coeff_format = "Q1.23"

            [export]
            targets = ["manifest", "rust_no_std"]
            """)
        check_recipe(p)
        dfir = compile_recipe(p, joinpath(tmp, "dfir"))
        @test dfir.workflow == "FIR_SYNTHESIS" && dfir.solver_method == "adjoint_grad"
        @test length(dfir.manifest["payload"]["banks"][1]["tapsInt"]) == 255
        @test all(isfile, Iterators.flatten(values(dfir.impulse.paths)))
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

    # Each recipe here once passed check_recipe and then failed, or was refused although a filter meets it
    @testset "Defects found by the schema atlas" begin
        tmp = mktempdir()
        run(name, body) = (p = _cli_write_recipe(tmp, name, body); check_recipe(p); compile_recipe(p, joinpath(tmp, name); render_plots=false))
        lowpass = "workflow = \"FIR_SYNTHESIS\"\n[specification]\nfs_hz = 48000.0\npassband_edge = 0.2\nstopband_edge = 0.4\n"
        # The bank of the manifest was named after the recipe, and a dot or a long name broke its schema
        @test run("lowpass_0.2_" * "x"^49, lowpass * "phase = {policy = \"linear\"}\n[design]\nn_taps = 31\n").manifest_path !== nothing
        @test_throws ArgumentError check_recipe(_cli_write_recipe(tmp, "x"^62, lowpass * "[design]\nmethod = \"wls_qr\"\nn_taps = 31\n"))
        # The band edge fell between two points of the grid of the solver
        @test run("lp_ripple", lowpass * "max_passband_ripple_db = 0.6\n[design]\nmethod = \"convex_lp\"\nn_taps = 21\n").manifest_path !== nothing
        # The window widened a transition that was already drawn smooth: 30 dB where this length reaches 98 dB
        for policy in ("linear", "minimum")
            @test run("steep_$policy", replace(lowpass, "0.4" => "0.3") * "min_stopband_atten_db = 95.0\nphase = {policy = \"$policy\"}\n[design]\nn_taps = 127\n").manifest_path !== nothing
        end
        # A pure delay has reflection coefficient 0
        @test run("integer_delay", """
            workflow = "FRACTIONAL_DELAY"
            [specification]
            fs_hz = 48000.0
            target_delay_samples = 2.0
            passband_edge = 0.6
            [design]
            method = "wls_allpass"
            order = 2
            [export]
            targets = ["manifest"]
            """).manifest_path !== nothing
        # Natural phase from a measurement called a function that was not imported
        write(joinpath(tmp, "m.csv"), join(("$f,$(3sin(log(f))),0.0\n" for f in exp.(range(log(10.0), log(23000.0); length=300)))))
        @test run("natural_measured", """
            workflow = "FIR_SYNTHESIS"
            [specification]
            fs_hz = 48000.0
            target = "flat"
            measurement = {file = "m.csv", phase_unit = "deg"}
            phase = {policy = "natural"}
            [design]
            n_taps = 255
            """).manifest_path !== nothing
        @test_throws ArgumentError check_recipe(_cli_write_recipe(tmp, "brickwall_minimum", """
            workflow = "ACOUSTIC_WORKBENCH"
            [specification]
            fs_hz = 48000.0
            crossovers = [{family = "brickwall", pass_type = "low_pass", fc_hz = 1000.0, phase_mode = "minimum"}]
            """))
    end
end
