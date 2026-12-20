#!/usr/bin/env julia
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# PhaseCraft.jl command-line interface (offline, constraint-based filter compiler)
# Usage:
#   julia --project=. bin/phasecraft.jl --doctor [--json]
#   julia --project=. bin/phasecraft.jl --demo --out ./out_demo [--latex --latex-style ieee_en]
#   julia --project=. bin/phasecraft.jl --recipe examples/recipes/kz_sparse_fpga.toml --out ./out_kz [--latex]
#   julia --project=. bin/phasecraft.jl --spec path/to/spec.toml --algorithm SOBOL_QMC --pop 40 --evals 320 --out ./out
#   julia --project=. bin/phasecraft.jl --list-workflows
#   julia --project=. bin/phasecraft.jl --validate-recipe examples/recipes/frm_narrowband_lowpass.toml

using JSON3
using PhaseCraft
using PhaseCraft.Spec
using PhaseCraft.MetrologyExport
using PhaseCraft.LatexExport
using PhaseCraft.PlotsABNT
using PhaseCraft.Doctor
using PhaseCraft.RecipeRunner

function parse_cli_args(args::Vector{String})
    opts = Dict{String, String}(
        "mode" => "demo",
        "spec" => "",
        "recipe" => "",
        "algorithm" => "SOBOL_QMC",
        "pop" => "40",
        "evals" => "320",
        "objectives" => "3",
        "seed" => "20260401",
        "out" => "out_phasecraft",
        "validate-recipe" => "",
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
        elseif a in ("--spec", "--recipe", "--validate-recipe", "--algorithm", "--pop", "--evals", "--objectives", "--seed", "--out", "--latex-style")
            i + 1 <= length(args) || error("Missing value after $a")
            key = replace(a, "--" => "")
            opts[key] = args[i + 1]
            if a == "--spec"
                opts["mode"] = "spec"
            elseif a == "--recipe"
                opts["mode"] = "recipe"
            elseif a == "--validate-recipe"
                opts["mode"] = "validate-recipe"
            end
            i += 2
        elseif a in ("-h", "--help")
            println("""
            PhaseCraft CLI v0.1.0 (Julia 1.11+ | FFTL + JuMP/Clarabel/HiGHS + Sobol QMC)
            Options:
              --doctor                   Check offline runtime environment (Julia, FFTL, zero-FFTW policy, optional tools)
              --json                     Emit machine-readable JSON output (with --doctor)
              --demo                     Run built-in synthetic transducer + Harman target demo
              --recipe <path.toml|json>  Execute declarative compiler recipe (spec/compiler-recipe.schema.json)
              --validate-recipe <path>   Validate a recipe against spec/compiler-recipe.schema.json without running it
              --list-workflows           Print the 6 canonical domain-contract recipe workflows (13 legacy aliases supported)
              --latex                    Also emit LaTeX + PGFPlots technical documentation bundle under <out>/latex/
              --latex-style <style>      LaTeX style: ieee_en | abnt_ptbr (default: ieee_en)
              --no-plots                 Skip Matplotlib ABNT plot rendering (Bode, Impulse/ETC, Step, Pole-Zero, Pareto)
              --spec <path.toml|json>    Load FIRDesignSpec from TOML or JSON file
              --algorithm <name>         SOBOL_QMC | SOBOL_REFINE (default: SOBOL_QMC)
              --pop <int>                Population size (default: 40)
              --evals <int>              Max objective evaluations (default: 320)
              --objectives <3|4>         Number of objectives (default: 3)
              --seed <uint>              Seed for TPDF WAV dither & metadata (optimization is RNG-independent; default: 20260401)
              --out <dir>                Output directory for WAV, JSON, CSV, SV, manifests, LaTeX, and ABNT plots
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

function main()
    opts = parse_cli_args(ARGS)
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
            norm_r = normalize_recipe(r)
            alias_s = norm_r["legacy_alias"] === nothing ? "" : " -> $(norm_r["canonical_workflow"])"
            println("VALID: $p ($(r["workflow"])$(alias_s), spec/compiler-recipe.schema.json)")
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
            println("ABNT plots (PDF/SVG/PNG): Bode, Impulse+ETC, Step, Pole-Zero" * (plots.pareto_png !== nothing ? ", Pareto" : ""))
        end
        println("=== PhaseCraft Recipe ($(res.workflow)) ===")
        println("Output: $(abspath(out_dir))")
        hasproperty(res, :bigfloat_rel_err) && println("BigFloat 256-bit rel_err = $(res.bigfloat_rel_err)")
        hasproperty(res, :manifest_path) && res.manifest_path !== nothing && println("Manifest v0: $(res.manifest_path)")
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

    seed = parse(UInt64, opts["seed"])
    alg = Symbol(uppercase(opts["algorithm"]))
    pop = parse(Int, opts["pop"])
    evals = parse(Int, opts["evals"])
    n_obj = parse(Int, opts["objectives"])

    spec = if opts["mode"] == "spec"
        p = opts["spec"]
        endswith(lowercase(p), ".json") ? load_spec_json(p) : load_spec_toml(p)
    else
        build_demo_spec(seed)
    end

    println("=== PhaseCraft v0.1.0 ===")
    println("Spec: $(spec.name) | fs = $(fmt_ptbr(spec.constraints.fs_hz / 1000.0, 1)) kHz | Algoritmo = $alg | Seed = $seed")
    res = compile_fir_pipeline(
        spec,
        out_dir;
        algorithm=alg,
        pop_size=pop,
        f_calls_limit=evals,
        n_objectives=n_obj,
        seed=seed,
        run_bigfloat_oracle=true,
    )

    w = res.moo.winner
    println("Concluido em $(fmt_ptbr(res.moo.elapsed_s, 2)) s | BLAS threads = $(res.moo.blas_threads_in_worker)")
    println("Vencedor MCDM ($(res.moo.mcdm.consensus_method)): $(w.phase_class), N = $(w.n_taps) taps")
    println("  Erro ERB: $(fmt_ptbr(w.baseline_erb_rms_db, 2)) dB -> $(fmt_ptbr(w.erb_rms_err_db, 2)) dB")
    println("  Atraso de grupo max.: $(fmt_ptbr(w.max_gd_ms, 2)) ms | Pre-ringing: $(fmt_ptbr(w.preringing_db, 1)) dB")
    println("  True Peak (4x ITU-R BS.1770-5): $(fmt_ptbr(w.true_peak_dbtp, 2)) dBTP")
    println("  Restricoes rigidas satisfeitas: $(w.feasible ? "100% APROVADO" : "REPROVADO")")
    if emit_latex
        lb = export_latex_bundle_from_recipe_result(res, joinpath(out_dir, "latex"), spec.name; style=latex_style)
        println("LaTeX bundle ($(lb.style)): $(lb.pgfplots_standalone_path)")
    end
    println("Artefatos exportados em: $(abspath(out_dir))")
end

main()
