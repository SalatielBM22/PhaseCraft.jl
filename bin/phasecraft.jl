#!/usr/bin/env julia
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# PhaseCraft.jl command-line interface: check a recipe, compile it, verify the delivered manifest.
# Figures need the `plots` environment (CairoMakie); with `--no-plots` the core environment (`--project=.`) is enough.

using Printf
using PhaseCraft
using PhaseCraft.Contracts: ProductionExportBlockedError
using PhaseCraft.Doctor: format_doctor_report
using PhaseCraft.LatexExport: export_latex_bundle_from_recipe_result
using PhaseCraft.PlotsABNT: JSON3, generate_abnt_plots_from_recipe_result, require_plot_renderer # JSON3 is not a direct dependency of `plots`

const USAGE = """
PhaseCraft v$(pkgversion(PhaseCraft)): digital filters from specification to verified code

Usage: julia --project=plots bin/phasecraft.jl <command> [options]

  check <recipe>        Check a TOML/JSON recipe against its schema, without designing anything
  compile <recipe>      Design, quantize, verify and export the filter; nothing is delivered outside the recipe limits
  verify <manifest>     Check a delivered manifest: schema, SHA-256, tap counts and accumulator width
  workflows             List the recipe workflows
  doctor [--json]       Check the Julia environment and the optional toolchains

Options of compile:
  --out <dir>           Output directory (default: out_phasecraft)
  --no-plots            Skip the figures (they need --project=plots)
  --latex               Also write a LaTeX + PGFPlots report under <out>/latex/
  --latex-style <name>  ieee_en (default) or abnt_ptbr
"""

# Problems in the user's input: one line on stderr and exit code 1, without a stack trace
fail(msg) = (println(stderr, "ERROR: ", msg); exit(1))

function parse_cli_args(args::Vector{String})
    isempty(args) && fail("missing command\n\n$USAGE")
    (args[1] == "help" || any(in(("-h", "--help")), args)) && (print(USAGE); exit(0))
    opts = Dict{Symbol, Any}(:command => args[1], :file => "", :out => "out_phasecraft", :style => "ieee_en")
    allowed = args[1] == "compile" ? ("--out", "--no-plots", "--latex", "--latex-style") : args[1] == "doctor" ? ("--json",) : ()
    args[1] in ("check", "compile", "verify", "workflows", "doctor") || fail("unknown command '$(args[1])' (see --help)")
    i = 2
    while i <= length(args)
        a = args[i]
        if startswith(a, "--")
            a in allowed || fail("'$(args[1])' has no option '$a' (see --help)")
            if a in ("--out", "--latex-style")
                i += 1
                i <= length(args) && !startswith(args[i], "--") || fail("missing value after $a")
                opts[a == "--out" ? :out : :style] = args[i]
            else
                opts[Symbol(a)] = true
            end
        elseif opts[:file] == "" && args[1] in ("check", "compile", "verify")
            opts[:file] = a
        else
            fail("unexpected argument '$a' (see --help)")
        end
        i += 1
    end
    args[1] in ("check", "compile", "verify") && opts[:file] == "" && fail("'$(args[1])' needs a file (see --help)")
    opts[:style] in ("ieee_en", "abnt_ptbr") || fail("--latex-style must be ieee_en or abnt_ptbr")
    return opts
end

function compile(opts)
    out_dir, do_plots = opts[:out], !haskey(opts, Symbol("--no-plots"))
    do_plots && require_plot_renderer() # before the design, not after it
    stem = String(check_recipe(opts[:file])["name"])
    res = compile_recipe(opts[:file], out_dir; render_plots=do_plots)
    println("=== PhaseCraft: $stem ($(res.workflow)) ===")
    println("Output: $(abspath(out_dir))")
    if do_plots && !(hasproperty(res, :plots) && res.plots !== nothing)
        plots = generate_abnt_plots_from_recipe_result(res, out_dir, stem)
        println("Figures (PDF/SVG/PNG): ", join((basename(p) for (k, p) in pairs(plots) if p !== nothing && endswith(String(k), "_pdf")), ", "))
    end
    hasproperty(res, :bigfloat_rel_err) && @printf("Frequency response vs. 256-bit reference: relative error %.2e\n", res.bigfloat_rel_err)
    hasproperty(res, :manifest_path) && res.manifest_path !== nothing && println("Coefficient manifest: $(res.manifest_path)")
    if haskey(opts, Symbol("--latex"))
        lb = export_latex_bundle_from_recipe_result(res, joinpath(out_dir, "latex"), stem; style=Symbol(opts[:style]))
        println("LaTeX report ($(lb.style)): $(lb.pgfplots_standalone_path)")
    end
end

function main(opts)
    cmd, file = opts[:command], opts[:file]
    if cmd == "doctor"
        rep = run_doctor()
        haskey(opts, Symbol("--json")) ? (JSON3.pretty(stdout, rep); println()) : print(format_doctor_report(rep))
        rep["status"] == "pass" || exit(1)
    elseif cmd == "workflows"
        foreach(((wf, desc),) -> println(rpad(wf, 22), desc), list_workflows())
    elseif cmd == "check"
        println("VALID: $file ($(check_recipe(file)["workflow"]))")
    elseif cmd == "verify"
        p = verify_manifest(file)["payload"]
        q = p["fixedPoint"]["coeffFormat"]
        println("VERIFIED: $file ($(p["topology"]), $(p["bitGrowthAndGain"]["tapCountTotal"]) taps, Q$(q["intBits"]).$(q["fracBits"]))")
    else
        compile(opts)
    end
end

const OPTS = parse_cli_args(ARGS)
if OPTS[:command] == "compile" && !haskey(OPTS, Symbol("--no-plots")) && Base.find_package("CairoMakie") !== nothing
    @eval import CairoMakie # loads PhaseCraftCairoMakieExt; when it is missing, PlotsABNT stops with instructions
end
try
    main(OPTS)
catch e
    e isa Union{ArgumentError, DomainError, ErrorException, ProductionExportBlockedError} || rethrow()
    fail(sprint(showerror, e))
end
