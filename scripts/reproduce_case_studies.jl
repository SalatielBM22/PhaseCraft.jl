#!/usr/bin/env julia
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# One-command reproducible reference case-study bundle generator for PhaseCraft.jl.
# Usage: julia --project=. scripts/reproduce_case_studies.jl [--out out_case_studies] [--style abnt_ptbr|ieee_en] [--smoke]

using JSON3
using Printf
using PhaseCraft
using PhaseCraft.Doctor: run_doctor
using PhaseCraft.FixedPoint: QFormatSpec
using PhaseCraft.IIRFixedPointAudit: audit_iir_fixed_point
using PhaseCraft.LatexExport: export_latex_bundle, export_latex_bundle_from_recipe_result, _fmt_num, _tex_escape
using PhaseCraft.RecipeRunner: compile_recipe

const ROOT_DIR = normpath(joinpath(@__DIR__, ".."))
const RECIPES_DIR = joinpath(ROOT_DIR, "examples", "recipes")
const VERIFY_PY = joinpath(ROOT_DIR, "scripts", "verify_manifest_python.py")
const MANIFEST_SCHEMA = joinpath(ROOT_DIR, "spec", "dsp-coeff-manifest.schema.json")
const BIB_SRC = joinpath(ROOT_DIR, "docs", "references", "phasecraft.bib")

const FULL_CASES = [
    ("EC1", "pure_phase_and_magnitude_eq.toml"),
    ("EC1", "three_way_lr24_crossover.toml"),
    ("EC1", "bark_wfir_room_eq.toml"),
    ("EC2", "cic_compensation_ddc.toml"),
    ("EC2", "farrow_asrc_140db.toml"),
    ("EC2", "frm_narrowband_lowpass.toml"),
    ("EC3", "cytomic_svf_peq_iir.toml"),
]
const SMOKE_CASES = [
    ("EC2", "cic_compensation_ddc.toml"),
    ("EC3", "cytomic_svf_peq_iir.toml"),
]

function _parse_cli(args::Vector{String})
    out_dir, style, smoke = "out_case_studies", :abnt_ptbr, false
    i = 1
    while i <= length(args)
        a = args[i]
        if a == "--out" && i < length(args)
            out_dir = args[i + 1]; i += 2
        elseif a == "--style" && i < length(args)
            style = Symbol(args[i + 1]); i += 2
        elseif a == "--smoke"
            smoke = true; i += 1
        else
            throw(ArgumentError("Unknown option: $a (expected --out <dir>, --style <abnt_ptbr|ieee_en>, --smoke)"))
        end
    end
    style in (:abnt_ptbr, :ieee_en) || throw(ArgumentError("Unsupported --style $style"))
    return (out_dir=out_dir, style=style, smoke=smoke)
end

function _cross_verify(case_dir::AbstractString, manifest_path)::Dict{String, String}
    status = Dict{String, String}("python_manifest" => "SKIP", "verilator_sv" => "SKIP", "rustc_2024" => "SKIP")
    if manifest_path !== nothing && isfile(String(manifest_path)) && Sys.which("python3") !== nothing
        ok = try
            rep = JSON3.read(read(`python3 $VERIFY_PY $(String(manifest_path)) $MANIFEST_SCHEMA`, String), Dict{String, Any})
            get(rep, "status", "") == "PASS"
        catch
            false
        end
        status["python_manifest"] = ok ? "PASS" : "FAIL"
    end
    svs = sort(filter(endswith(".sv"), readdir(case_dir; join=true)))
    if !isempty(svs) && Sys.which("verilator") !== nothing
        status["verilator_sv"] = success(pipeline(`verilator --lint-only -Wall $svs`; stdout=devnull, stderr=devnull)) ? "PASS" : "FAIL"
    end
    rss = sort(filter(endswith(".rs"), readdir(case_dir; join=true)))
    if !isempty(rss) && Sys.which("rustc") !== nothing
        ok = all(rss) do rs
            rlib = joinpath(case_dir, basename(rs)[1:end - 3] * ".rlib")
            success(pipeline(`rustc --edition=2024 --crate-type=lib -D warnings -o $rlib $rs`; stdout=devnull, stderr=devnull))
        end
        status["rustc_2024"] = ok ? "PASS" : "FAIL"
    end
    return status
end

function _extract_case_row(study::String, stem::String, res, fp_exact, fp_int, style::Symbol, xver::Dict{String, String})
    wf = String(res.workflow)
    rep = (hasproperty(res, :report_path) && res.report_path !== nothing && isfile(String(res.report_path))) ?
        JSON3.read(read(String(res.report_path), String), Dict{String, Any}) : Dict{String, Any}()
    has_m = hasproperty(res, :manifest) && res.manifest !== nothing
    if has_m
        m = res.manifest
        pl, prov = m["payload"], m["oracleProvenance"]
        vm, fp, bg = prov["verifiedMetrics"], pl["fixedPoint"], pl["bitGrowthAndGain"]
        cf = fp["coeffFormat"]
        topo = String(pl["topology"])
        qfmt = "Q$(cf["intBits"]).$(cf["fracBits"])"
        acc_bits = Int(bg["minAccBitsL1Bound"])
        budgets = get(pl["parhiSchedule"], "targetResourceBudgets", Any[])
        dsp_slices = isempty(budgets) ? "---" : join(["$(b["maxDspSlices"]) ($(b["siliconFamily"]))" for b in budgets[1:min(2, length(budgets))]], ", ")
        sha_p = String(m["integrity"]["payloadSha256"])
        sha_t = String(m["integrity"]["tapsBinarySha256"])
        ulps = get(vm, "maxOracleErrorUlps", nothing)
        oracle_str = (ulps isa Real && isfinite(Float64(ulps))) ? "$(_fmt_num(ulps, 2, style))~ULP" : "BigFloat(256)"
        metric_str = if wf in ("FARROW_ASRC", "FRACTIONAL_DELAY") && haskey(vm, "worstCaseImagingDb")
            "Img. $(_fmt_num(vm["worstCaseImagingDb"], 2, style))~dB"
        elseif wf == "PULSE_SHAPING_RRC" && haskey(rep, "metrics_q")
            "ISI $(_fmt_num(rep["metrics_q"]["peak_isi_db"], 2, style))~dB"
        elseif wf == "PFB_CHANNELIZER" && haskey(rep, "alias_isolation_db")
            "Isol. $(_fmt_num(rep["alias_isolation_db"], 2, style))~dB"
        elseif wf in ("MULTI_WAY_CROSSOVER", "ACOUSTIC_WORKBENCH") && haskey(rep, "acoustic_sum")
            "Soma $(_fmt_num(rep["acoustic_sum"]["max_sum_ripple_db"], 3, style))~dB"
        elseif wf in ("MULTIRATE_NARROWBAND", "MULTIRATE_FIR") && haskey(rep, "multiplier_savings_ratio")
            "$(_fmt_num(rep["multiplier_savings_ratio"], 2, style))\$\\times\$ mult."
        elseif haskey(vm, "stopbandAttenuationDb") && vm["stopbandAttenuationDb"] isa Real
            "Rej. $(_fmt_num(vm["stopbandAttenuationDb"], 2, style))~dB"
        elseif haskey(vm, "passbandRippleDb") && vm["passbandRippleDb"] isa Real
            "Ond. $(_fmt_num(vm["passbandRippleDb"], 3, style))~dB"
        else
            "PASS"
        end
        return Dict{String, Any}(
            "study" => study, "recipe" => stem, "workflow" => wf, "topology" => topo, "coeff_format" => qfmt,
            "min_acc_bits" => acc_bits, "dsp_slices" => dsp_slices, "primary_metric_tex" => metric_str,
            "oracle_tex" => oracle_str, "payload_sha256" => sha_p, "taps_binary_sha256" => sha_t,
            "sha_short" => first(sha_p, 12), "cross_verify" => xver,
        )
    elseif wf == "WARPED_FIR"
        c = res.certification
        qfmt = "Q$(c.coeff_format.int_bits).$(c.coeff_format.frac_bits)"
        l2_s = Printf.format(Printf.Format("%.2e"), c.rel_l2_f64)
        return Dict{String, Any}(
            "study" => study, "recipe" => stem, "workflow" => wf, "topology" => "WARPED_FIR", "coeff_format" => qfmt,
            "min_acc_bits" => nothing, "dsp_slices" => "---",
            "primary_metric_tex" => "ERB $(_fmt_num(c.erb_err_q_db, 3, style))~dB",
            "oracle_tex" => "\$L_2\$ \\texttt{$(l2_s)}", "payload_sha256" => nothing,
            "taps_binary_sha256" => nothing, "sha_short" => "---", "cross_verify" => xver,
        )
    else # DIFF_IIR_BIQUADS
        c = res.certification
        qfmt = "Q$(c.qformat.int_bits).$(c.qformat.frac_bits)"
        l2_s = Printf.format(Printf.Format("%.2e"), c.rel_l2_f64)
        ef_tex = fp_exact === nothing ? "ERB $(_fmt_num(c.erb_err_q_db, 4, style))~dB" :
            "ERB $(_fmt_num(c.erb_err_q_db, 4, style))~dB; EF $(fp_exact.ef_noise_reduction_db >= 0.0 ? "+" : "")$(_fmt_num(fp_exact.ef_noise_reduction_db, 1, style))~dB"
        extra = fp_exact === nothing ? Dict{String, Any}() : Dict{String, Any}(
            "iir_fp_exact_ef_db" => fp_exact.ef_noise_reduction_db,
            "iir_fp_exact_zero_lc_free" => fp_exact.zero_input_limit_cycle_free,
            "iir_fp_exact_overflow_lc_free" => fp_exact.overflow_limit_cycle_free,
            "iir_fp_integer_ef_db" => fp_int === nothing ? nothing : fp_int.ef_noise_reduction_db,
        )
        return merge(Dict{String, Any}(
            "study" => study, "recipe" => stem, "workflow" => wf, "topology" => "IIR_CYTOMIC_SVF", "coeff_format" => qfmt,
            "min_acc_bits" => nothing, "dsp_slices" => "---", "primary_metric_tex" => ef_tex,
            "oracle_tex" => "\$L_2\$ \\texttt{$(l2_s)}", "payload_sha256" => nothing,
            "taps_binary_sha256" => nothing, "sha_short" => "---", "cross_verify" => xver,
        ), extra)
    end
end

function _write_master_table(path::AbstractString, rows::Vector{Dict{String, Any}}, style::Symbol)
    pt = style === :abnt_ptbr
    cap = pt ? "Síntese consolidada dos estudos de caso certificados pelo PhaseCraft.jl." :
        "Consolidated summary of certified PhaseCraft.jl case studies."
    hdr = pt ? "Estudo & Receita & Topologia & Formato & Métrica certificada & Oráculo BigFloat(256) & SHA-256" :
        "Study & Recipe & Topology & Format & Certified metric & BigFloat(256) oracle & SHA-256"
    src = pt ? "{\\footnotesize Fonte: Elaborado com PhaseCraft.jl v0.1.0 (ABNT NBR 5891:2014; ISO 80000-1:2022; IBGE 1993).}" :
        "{\\footnotesize Source: Generated by PhaseCraft.jl v0.1.0 (BigFloat(256) oracle verification).}"
    open(path, "w") do io
        println(io, "% Auto-generated by scripts/reproduce_case_studies.jl (style=$(style))")
        println(io, "\\begin{table}[htbp]\n\\centering\n\\scriptsize")
        println(io, "\\caption{$(cap)}\\label{tab:case_studies_master_summary}")
        println(io, "\\begin{tabular}{lllllll}\n\\toprule\n$(hdr) \\\\\n\\midrule")
        for r in rows
            println(io, "$(r["study"]) & \\texttt{$(_tex_escape(r["recipe"]))} & \\texttt{$(_tex_escape(r["topology"]))} & \\texttt{$(_tex_escape(r["coeff_format"]))} & $(r["primary_metric_tex"]) & $(r["oracle_tex"]) & \\texttt{$(_tex_escape(r["sha_short"]))} \\\\")
        end
        println(io, "\\bottomrule\n\\end{tabular}\n\\par\\vspace{2pt}$(src)\n\\end{table}")
    end
end

function _write_appendix_tex(path::AbstractString, rows::Vector{Dict{String, Any}}, style::Symbol)
    pt = style === :abnt_ptbr
    open(path, "w") do io
        println(io, "% Auto-generated master LaTeX appendix for Overleaf / abntex2 (style=$(style))")
        println(io, "% Required packages in main preamble: amsmath, amssymb, icomma, booktabs, tikz, pgfplots, pgfplotstable")
        println(io, "\\input{case_studies_master_table.tex}\n")
        for r in rows
            stem = r["recipe"]
            sec = pt ? "Estudo $(r["study"]): \\texttt{$(_tex_escape(stem))}" : "Study $(r["study"]): \\texttt{$(_tex_escape(stem))}"
            println(io, "\\subsection{$(sec)}")
            println(io, "\\pgfplotsset{table/search path={.,$(stem)/latex}}")
            println(io, "\\input{$(stem)/latex/$(stem)_datasheet_table.tex}")
            println(io, "\\input{$(stem)/latex/$(stem)_model_eq.tex}")
            println(io, "\\input{$(stem)/latex/$(stem)_pgfplots_fragment.tex}\n")
        end
    end
end

function run_case_studies_bundle(; out_dir::AbstractString="out_case_studies", style::Symbol=:abnt_ptbr, smoke::Bool=false)
    mkpath(out_dir)
    doc = run_doctor(; project_root=ROOT_DIR)
    open(joinpath(out_dir, "doctor_environment.json"), "w") do io
        JSON3.pretty(io, doc); println(io)
    end
    isfile(BIB_SRC) && cp(BIB_SRC, joinpath(out_dir, "phasecraft.bib"); force=true)

    cases = smoke ? SMOKE_CASES : FULL_CASES
    rows = Dict{String, Any}[]
    for (study, fname) in cases
        stem = replace(fname, ".toml" => "")
        case_dir = joinpath(out_dir, stem)
        latex_dir = joinpath(case_dir, "latex")
        println("[$(study)] Compiling $(fname) -> $(case_dir)")
        res = compile_recipe(joinpath(RECIPES_DIR, fname), case_dir; render_plots=false)
        fp_exact, fp_int = nothing, nothing
        if String(res.workflow) in ("DIFF_IIR_BIQUADS", "IIR_SYNTHESIS")
            fp_exact = audit_iir_fixed_point(res.result.sections, res.result.gain, res.result.fs_hz;
                q_state=QFormatSpec(1, 23), q_coeff=QFormatSpec(2, 30), error_feedback=:second_order_exact, bits=256)
            fp_int = audit_iir_fixed_point(res.result.sections, res.result.gain, res.result.fs_hz;
                q_state=QFormatSpec(1, 23), q_coeff=QFormatSpec(2, 30), error_feedback=:second_order_integer, bits=256)
            export_latex_bundle(res.result, res.certification, latex_dir, stem; style=style, fp_audit=fp_exact)
        else
            export_latex_bundle_from_recipe_result(res, latex_dir, stem; style=style)
        end
        mpath = hasproperty(res, :manifest_path) ? res.manifest_path : nothing
        xver = _cross_verify(case_dir, mpath)
        push!(rows, _extract_case_row(study, stem, res, fp_exact, fp_int, style, xver))
    end

    _write_master_table(joinpath(out_dir, "case_studies_master_table.tex"), rows, style)
    _write_appendix_tex(joinpath(out_dir, "case_studies_appendix_figures.tex"), rows, style)
    summary = Dict{String, Any}(
        "phasecraft_version" => doc["phasecraft_version"], "style" => String(style),
        "mode" => smoke ? "smoke" : "full", "doctor_status" => doc["status"], "cases" => rows,
    )
    open(joinpath(out_dir, "case_studies_summary.json"), "w") do io
        JSON3.pretty(io, summary); println(io)
    end
    println("Case-study bundle complete: $(length(rows)) case(s) written to $(out_dir)")
    return summary
end

if abspath(PROGRAM_FILE) == @__FILE__
    cfg = _parse_cli(copy(ARGS))
    run_case_studies_bundle(; out_dir=cfg.out_dir, style=cfg.style, smoke=cfg.smoke)
end
