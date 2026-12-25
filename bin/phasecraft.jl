#!/usr/bin/env julia
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# PhaseCraft.jl command-line interface (offline, constraint-based 1D filter compiler)
# Usage:
#   julia --project=. bin/phasecraft.jl --doctor [--json]
#   julia --project=. bin/phasecraft.jl --list-workflows
#   julia --project=. bin/phasecraft.jl --validate-recipe examples/recipes/frm_narrowband_lowpass.toml
#   julia --project=plots bin/phasecraft.jl --recipe examples/recipes/cic_compensation_ddc.toml --out ./out_cic [--latex --latex-style ieee_en]
#   julia --project=plots bin/phasecraft.jl --demo --out ./out_demo [--latex --latex-style ieee_en]
# Figures need the `plots` environment (CairoMakie); with `--no-plots` the core environment (`--project=.`) is enough.

using Printf
using PhaseCraft
using PhaseCraft.Spec
using PhaseCraft.LatexExport
using PhaseCraft.PlotsABNT
using PhaseCraft.PlotsABNT: JSON3 # not a direct dependency of the `plots` environment
using PhaseCraft.Doctor
using PhaseCraft.RecipeRunner

function parse_cli_args(args::Vector{String})
    opts = Dict{String, String}(
        "mode" => "demo",
        "recipe" => "",
        "validate-recipe" => "",
        "out" => "out_phasecraft",
        "json" => "false",
        "latex" => "false",
        "latex-style" => "ieee_en",
        "no-plots" => "false",
    )
    i = 1
    while i <= length(args)
        a = args[i]
        if a == "--demo"
            opts["mode"] = "demo"
            i += 1
        elseif a == "--doctor"
            opts["mode"] = "doctor"
            i += 1
        elseif a == "--json"
            opts["json"] = "true"
            i += 1
        elseif a == "--latex"
            opts["latex"] = "true"
            i += 1
        elseif a == "--no-plots"
            opts["no-plots"] = "true"
            i += 1
        elseif a == "--list-workflows"
            opts["mode"] = "list-workflows"
            i += 1
        elseif a in ("--recipe", "--validate-recipe", "--out", "--latex-style")
            i + 1 <= length(args) || error("Missing value after $a")
            key = replace(a, "--" => "")
            opts[key] = args[i + 1]
            if a == "--recipe"
                opts["mode"] = "recipe"
            elseif a == "--validate-recipe"
                opts["mode"] = "validate-recipe"
            end
            i += 2
        elseif a in ("-h", "--help")
            println("""
            PhaseCraft CLI v0.1.0 (Julia 1.11+ | FFTL + JuMP/Clarabel/HiGHS)
            Options:
              --recipe <path>            Compile a declarative TOML/JSON recipe (spec/compiler-recipe.schema.json)
              --validate-recipe <path>   Validate a recipe against JSON Schema without running it
              --list-workflows           List the 6 recipe workflows
              --doctor [--json]          Check offline runtime environment and optional toolchains
              --demo                     Run built-in synthetic transducer + Harman target demo
              --out <dir>                Output directory (default: out_phasecraft)
              --no-plots                 Skip the ABNT figures (they need --project=plots)
              --latex                    Emit LaTeX + PGFPlots documentation bundle under <out>/latex/
              --latex-style <style>      LaTeX style: ieee_en | abnt_ptbr (default: ieee_en)
              -h, --help                 Show this help message and exit
            """)
            exit(0)
        else
            error("Unknown CLI argument: $a (use --help)")
        end
    end
    return opts
end

function build_demo_spec(seed::UInt64)::FIRDesignSpec
    fr = synthetic_transducer_fr(48_000.0; n_points=512)
    targ = FrequencyResponse(copy(fr.freqs_hz), harman_target_db(fr.freqs_hz))
    c = HardConstraints(48_000.0, 63, 511, 6.0, -18.0, 2.5, 12.0, -1.0, 20.0, 20_000.0, QUANT_Q1_23)
    eq = EQPolicy(SMOOTH_ERB, 3.0, 15.0, 6.0, -12.0, 1e-3, 5e-2, -18.0, 1.5)
    return FIRDesignSpec(
        "headphone_harman_48k",
        fr,
        targ,
        c,
        eq,
        [PHASE_MINIMUM_DHCT, PHASE_MINIMUM_KOLMOGOROV, PHASE_APODIZING, PHASE_MIXED_KIRKEBY, PHASE_LINEAR],
        seed,
    )
end

function main(opts::Dict{String, String})
    out_dir = opts["out"]

    if opts["mode"] == "doctor"
        rep = run_doctor()
        if opts["json"] == "true"
            JSON3.pretty(stdout, rep)
            println()
        else
            print(format_doctor_report(rep))
        end
        rep["status"] == "pass" || exit(1)
        return
    elseif opts["mode"] == "list-workflows"
        for (wf, desc) in list_workflows()
            println(rpad(wf, 22), desc)
        end
        return
    elseif opts["mode"] == "validate-recipe"
        p = opts["validate-recipe"]
        try
            r = validate_recipe(p)
            println("VALID: $p ($(r["workflow"]), spec/compiler-recipe.schema.json)")
        catch e
            e isa ArgumentError || rethrow()
            println(stderr, "INVALID: ", e.msg)
            exit(1)
        end
        return
    end

    emit_latex = opts["latex"] == "true"
    latex_style = Symbol(lowercase(opts["latex-style"]))
    if emit_latex && !(latex_style in (:ieee_en, :abnt_ptbr))
        error("Unsupported --latex-style '$(opts["latex-style"])' (expected ieee_en or abnt_ptbr)")
    end

    if opts["mode"] == "recipe"
        rec_dict = load_recipe_dict(opts["recipe"])
        stem = String(get(rec_dict, "name", splitext(basename(opts["recipe"]))[1]))
        do_plots = opts["no-plots"] != "true"
        res = run_recipe(opts["recipe"], out_dir; render_plots=do_plots)
        if do_plots && !(hasproperty(res, :plots) && res.plots !== nothing)
            plots = generate_abnt_plots_from_recipe_result(res, out_dir, stem)
            println("ABNT figures (PDF/SVG/PNG): ", join((basename(p) for (k, p) in pairs(plots) if p !== nothing && endswith(String(k), "_pdf")), ", "))
        end
        println("=== PhaseCraft: $stem ($(res.workflow)) ===")
        println("Output: $(abspath(out_dir))")
        hasproperty(res, :bigfloat_rel_err) && @printf("Frequency response vs. 256-bit reference: relative error %.2e\n", res.bigfloat_rel_err)
        hasproperty(res, :manifest_path) && res.manifest_path !== nothing && println("Coefficient manifest: $(res.manifest_path)")
        if emit_latex
            lb = export_latex_bundle_from_recipe_result(res, joinpath(out_dir, "latex"), stem; style=latex_style)
            println("LaTeX bundle ($(lb.style)):")
            println("  metrics:    ", lb.metrics_tex_path)
            println("  datasheet:  ", lb.datasheet_tex_path)
            println("  model_eq:   ", lb.model_eq_tex_path)
            println("  pgfplots:   ", lb.pgfplots_fragment_path)
            println("  standalone: ", lb.pgfplots_standalone_path)
        end
        return
    end

    seed = UInt64(20260401)
    spec = build_demo_spec(seed)
    println("=== PhaseCraft v0.1.0 ===")
    @printf("Spec: %s | fs = %.1f kHz | Algorithm = SOBOL_QMC | Seed = %d\n",
        spec.name, spec.constraints.fs_hz / 1000.0, seed)
    res = compile_fir_pipeline(
        spec,
        out_dir;
        algorithm=:SOBOL_QMC,
        pop_size=40,
        f_calls_limit=320,
        n_objectives=3,
        seed=seed,
        run_bigfloat_oracle=true,
        render_plots=opts["no-plots"] != "true",
    )

    w = res.moo.winner
    @printf("Completed in %.2f s | BLAS threads = %d\n", res.moo.elapsed_s, res.moo.blas_threads_in_worker)
    println("Selected design (best compromise by $(res.moo.mcdm.consensus_method)): $(w.phase_class), N = $(w.n_taps) taps")
    @printf("  ERB error: %.2f dB -> %.2f dB\n", w.baseline_erb_rms_db, w.erb_rms_err_db)
    @printf("  Max group delay: %.2f ms | Pre-ringing: %.1f dB\n", w.max_gd_ms, w.preringing_db)
    @printf("  True Peak (4x ITU-R BS.1770-5): %.2f dBTP\n", w.true_peak_dbtp)
    println("  Design limits: $(w.feasible ? "PASS" : "FAIL")")
    if emit_latex
        lb = export_latex_bundle_from_recipe_result(res, joinpath(out_dir, "latex"), spec.name; style=latex_style)
        println("LaTeX bundle ($(lb.style)): $(lb.pgfplots_standalone_path)")
    end
    println("Artifacts exported to: $(abspath(out_dir))")
end

const OPTS = parse_cli_args(ARGS)
if OPTS["mode"] in ("demo", "recipe") && OPTS["no-plots"] != "true" && Base.find_package("CairoMakie") !== nothing
    @eval import CairoMakie # loads PhaseCraftCairoMakieExt; when it is missing, PlotsABNT stops with instructions
end
main(OPTS)
