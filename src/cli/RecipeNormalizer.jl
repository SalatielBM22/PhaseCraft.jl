# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Included by RecipeRunner: 6 canonical domain-contract workflows, 13 legacy backward-compatible
# aliases, orthogonal [spec]/[solver]/[representation]/[export] normalization, and fail-closed
# solver feasibility ceilings.

const CANONICAL_WORKFLOWS = [
    "FIR_SYNTHESIS" => "1D FIR synthesis & certification (QMC, SOCP, MILP/CSD, KYP-SDP, adjoint_grad; optional sparsity -> any target)",
    "IIR_SYNTHESIS" => "Stable recursive IIR / Cytomic TPT SVF synthesis & BigFloat(256) / Q2.30 / FP limit-cycle certification",
    "MULTIRATE_FIR" => "Multirate FIR synthesis (cic_comp, half_band, ifir, frm, rational_sinc, multistage, auto)",
    "FRACTIONAL_DELAY" => "Fractional-delay & spline interpolation (modified_farrow, transposed_farrow, lagrange_farrow, thiran_allpass, wls_allpass, omoms5)",
    "WARPED_FIR" => "Bark/ERB frequency-warped FIR synthesis with dual quantization of weights and lambda",
    "ACOUSTIC_WORKBENCH" => "Single- or multi-way electroacoustic workbench (PEQ, pure-phase EQ, crossovers, Linkwitz transform, Operator C)",
]

const CANONICAL_WORKFLOW_SET = Set(first.(CANONICAL_WORKFLOWS))

# Explicit 13 -> 6 backward-compatibility mapping preserving every historical workflow enum.
const LEGACY_WORKFLOW_ALIASES = Dict{String, NamedTuple}(
    "EQ_MOO" => (canonical="FIR_SYNTHESIS", solver_method="sobol_qmc", target_mode="single", rep_format=nothing, sparsity_mode=nothing, topology=nothing, fd_method=nothing, ways=nothing),
    "SPARSE_FPGA_MOO" => (canonical="FIR_SYNTHESIS", solver_method="sobol_qmc", target_mode="single", rep_format="Q1.17", sparsity_mode="threshold_reopt", topology=nothing, fd_method=nothing, ways=nothing),
    "LOW_DELAY_SOCP" => (canonical="FIR_SYNTHESIS", solver_method="convex_socp", target_mode="single", rep_format=nothing, sparsity_mode=nothing, topology=nothing, fd_method=nothing, ways=nothing),
    "FWL_CSD" => (canonical="FIR_SYNTHESIS", solver_method="milp", target_mode="single", rep_format="CSD", sparsity_mode=nothing, topology=nothing, fd_method=nothing, ways=nothing),
    "DIFF_FIR_MULTIPOINT" => (canonical="FIR_SYNTHESIS", solver_method="adjoint_grad", target_mode="multipoint", rep_format=nothing, sparsity_mode=nothing, topology=nothing, fd_method=nothing, ways=nothing),
    "DIFF_IIR_BIQUADS" => (canonical="IIR_SYNTHESIS", solver_method="adjoint_grad", target_mode=nothing, rep_format=nothing, sparsity_mode=nothing, topology=nothing, fd_method=nothing, ways=nothing),
    "MULTIRATE_CIC_COMP" => (canonical="MULTIRATE_FIR", solver_method=nothing, target_mode=nothing, rep_format=nothing, sparsity_mode=nothing, topology="cic_comp", fd_method=nothing, ways=nothing),
    "MULTIRATE_HALF_BAND" => (canonical="MULTIRATE_FIR", solver_method=nothing, target_mode=nothing, rep_format=nothing, sparsity_mode=nothing, topology="half_band", fd_method=nothing, ways=nothing),
    "MULTIRATE_NARROWBAND" => (canonical="MULTIRATE_FIR", solver_method=nothing, target_mode=nothing, rep_format=nothing, sparsity_mode=nothing, topology="auto", fd_method=nothing, ways=nothing),
    "FARROW_ASRC" => (canonical="FRACTIONAL_DELAY", solver_method=nothing, target_mode=nothing, rep_format=nothing, sparsity_mode=nothing, topology=nothing, fd_method="modified_farrow", ways=nothing),
    "PARAMETRIC_WORKBENCH" => (canonical="ACOUSTIC_WORKBENCH", solver_method=nothing, target_mode=nothing, rep_format=nothing, sparsity_mode=nothing, topology=nothing, fd_method=nothing, ways=1),
    "MULTI_WAY_CROSSOVER" => (canonical="ACOUSTIC_WORKBENCH", solver_method=nothing, target_mode=nothing, rep_format=nothing, sparsity_mode=nothing, topology=nothing, fd_method=nothing, ways=2),
    "WARPED_FIR" => (canonical="WARPED_FIR", solver_method=nothing, target_mode=nothing, rep_format=nothing, sparsity_mode=nothing, topology=nothing, fd_method=nothing, ways=nothing),
)

const _SOLVER_MAX_TAPS = Dict{String, Int}(
    "kyp_sdp" => 200,
    "milp" => 61,
    "convex_socp" => 512,
)

const _CODEGEN_TO_GLOBAL_TARGET = Dict{String, String}(
    "RUST_COEFFS" => "rust_no_std",
    "RUST_FIR" => "rust_no_std",
    "RUST_FIR_DS32" => "rust_ds32",
    "SV_PKG" => "systemverilog",
    "SV_FIR" => "systemverilog",
    "AMARANTH_COEFFS" => "amaranth",
    "AMARANTH_FIR" => "amaranth",
)

function _copy_dict(x)::Dict{String, Any}
    x isa AbstractDict || return Dict{String, Any}()
    return Dict{String, Any}(String(k) => v for (k, v) in x)
end

function _resolve_auto_solver(workflow::String, spec_d::AbstractDict, rep_format::AbstractString, n_taps::Union{Nothing, Int})::String
    if workflow == "FIR_SYNTHESIS"
        tm = lowercase(String(get(spec_d, "target_mode", "single")))
        tm == "multipoint" && return "adjoint_grad"
        if uppercase(String(rep_format)) == "CSD"
            return (n_taps !== nothing && n_taps <= 61) ? "milp" : "csd_local_search"
        end
        return "sobol_qmc"
    elseif workflow == "IIR_SYNTHESIS"
        return "adjoint_grad"
    elseif workflow == "FRACTIONAL_DELAY"
        return "lp_minimax"
    elseif workflow == "WARPED_FIR"
        return "wls_qr"
    else
        return "auto"
    end
end

"""
    validate_solver_feasibility(workflow, solver_method, n_taps, rep_format="Q1.23") -> String

Enforce fail-closed solver order ceilings (`kyp_sdp <= 200`, `milp <= 61`, `convex_socp <= 512`)
and deterministically resolve `solver_method == "auto"`. Throws `ArgumentError` on violations.
"""
function validate_solver_feasibility(
    workflow::AbstractString,
    solver_method::AbstractString,
    n_taps::Union{Nothing, Int},
    rep_format::AbstractString="Q1.23";
    spec_dict::AbstractDict=Dict{String, Any}(),
)::String
    wf = uppercase(String(workflow))
    sm = lowercase(String(solver_method))
    if sm == "auto"
        return _resolve_auto_solver(wf, spec_dict, rep_format, n_taps)
    end
    if haskey(_SOLVER_MAX_TAPS, sm) && n_taps !== nothing
        cap = _SOLVER_MAX_TAPS[sm]
        n_taps <= cap || throw(ArgumentError(
            "Solver '$sm' refuses n_taps=$n_taps (maximum supported order ceiling is $cap taps; use 'auto' or a scalable fallback)"
        ))
    end
    return sm
end

function _infer_n_taps(d::AbstractDict)::Union{Nothing, Int}
    if haskey(d, "n_taps") && d["n_taps"] !== nothing
        return Int(d["n_taps"])
    end
    c = get(d, "constraints", nothing)
    if c isa AbstractDict && haskey(c, "n_max") && c["n_max"] !== nothing
        return Int(c["n_max"])
    end
    return nothing
end

function _merge_targets!(out::Vector{String}, raw_list)
    seen = Set(lowercase.(out))
    for r in raw_list
        s = String(r)
        mapped = get(_CODEGEN_TO_GLOBAL_TARGET, uppercase(s), lowercase(s))
        if !(mapped in seen)
            push!(out, mapped); push!(seen, mapped)
        end
    end
    return out
end

"""
    normalize_recipe(recipe::AbstractDict) -> Dict{String, Any}

Pure deterministic normalizer mapping all 13 legacy workflow enums and flat keys onto the
6 canonical workflows (`CANONICAL_WORKFLOWS`) plus orthogonal `[spec]`, `[solver]`,
`[representation]`, and `[export]` dictionaries. Always populates `canonical_workflow`
and `legacy_alias` (or `nothing`).
"""
function normalize_recipe(recipe::AbstractDict)::Dict{String, Any}
    d = _copy_dict(recipe)
    raw_wf = uppercase(String(get(d, "workflow", "FIR_SYNTHESIS")))
    alias_info = get(LEGACY_WORKFLOW_ALIASES, raw_wf, nothing)
    canonical = if raw_wf in CANONICAL_WORKFLOW_SET
        raw_wf
    elseif alias_info !== nothing
        alias_info.canonical
    else
        throw(ArgumentError(
            "Unsupported recipe workflow '$raw_wf'. Canonical workflows: $(join(first.(CANONICAL_WORKFLOWS), ", "))"
        ))
    end
    legacy_alias = (alias_info !== nothing && raw_wf != canonical) ? raw_wf : nothing

    spec_d = _copy_dict(get(d, "spec", nothing))
    solver_d = _copy_dict(get(d, "solver", nothing))
    rep_d = _copy_dict(get(d, "representation", nothing))
    exp_d = _copy_dict(get(d, "export", nothing))
    sp_d = _copy_dict(get(rep_d, "sparsity", nothing))

    # Promote legacy flat sections into orthogonal defaults when absent
    c_d = _copy_dict(get(d, "constraints", nothing))
    opt_d = _copy_dict(get(d, "optimizer", nothing))
    fpga_d = _copy_dict(get(d, "fpga_export", nothing))
    mr_d = _copy_dict(get(d, "multirate", nothing))
    adv_d = _copy_dict(get(d, "advanced_fir", nothing))
    dd_d = _copy_dict(get(d, "direct_ddsp", nothing))
    mw_d = _copy_dict(get(d, "multiway_crossover", nothing))

    n_taps = _infer_n_taps(d)

    # Alias defaults (never overwrite explicit user values)
    if alias_info !== nothing
        if alias_info.target_mode !== nothing && !haskey(spec_d, "target_mode")
            spec_d["target_mode"] = alias_info.target_mode
        end
        if alias_info.solver_method !== nothing && !haskey(solver_d, "method")
            # Legacy FWL_CSD accepts N > 61 via csd_local_search (explicit solver.method="milp" still fails closed)
            if raw_wf == "FWL_CSD" && n_taps !== nothing && n_taps > 61
                solver_d["method"] = "csd_local_search"
            else
                solver_d["method"] = alias_info.solver_method
            end
        end
        if alias_info.rep_format !== nothing && !haskey(rep_d, "format")
            rep_d["format"] = alias_info.rep_format
        end
        if alias_info.sparsity_mode !== nothing && !haskey(sp_d, "mode")
            sp_d["mode"] = alias_info.sparsity_mode
        end
        if alias_info.topology !== nothing && !haskey(mr_d, "topology")
            if raw_wf == "MULTIRATE_NARROWBAND" && haskey(adv_d, "mode")
                mr_d["topology"] = lowercase(String(adv_d["mode"]))
            else
                mr_d["topology"] = alias_info.topology
            end
        end
        if alias_info.fd_method !== nothing && !haskey(mr_d, "method")
            mr_d["method"] = alias_info.fd_method
        end
        if alias_info.ways !== nothing && !haskey(spec_d, "ways")
            spec_d["ways"] = raw_wf == "MULTI_WAY_CROSSOVER" ? max(2, length(get(mw_d, "ways", Any[]))) : alias_info.ways
        end
    end

    # Populate missing orthogonal fields from legacy blocks
    if !haskey(spec_d, "target_mode")
        spec_d["target_mode"] = haskey(dd_d, "synthetic_positions") || haskey(dd_d, "measurement_files") ? "multipoint" : "single"
    end
    if !haskey(rep_d, "format")
        rep_d["format"] = String(get(adv_d, "coeff_format", get(mr_d, "coeff_format", get(c_d, "quantization", "Q1.23"))))
    end
    if !haskey(sp_d, "mode")
        sp_d["mode"] = "none"
    end
    rep_d["sparsity"] = sp_d
    if !haskey(rep_d, "rust_layout")
        rep_d["rust_layout"] = "auto"
    end
    if !haskey(solver_d, "method")
        if canonical == "FIR_SYNTHESIS"
            solver_d["method"] = haskey(adv_d, "target_delay") ? "convex_socp" : "auto"
        elseif canonical == "IIR_SYNTHESIS"
            solver_d["method"] = "adjoint_grad"
        else
            solver_d["method"] = "auto"
        end
    end
    if haskey(opt_d, "algorithm") && !haskey(solver_d, "algorithm")
        solver_d["algorithm"] = opt_d["algorithm"]
    end
    if haskey(opt_d, "pop_size") && !haskey(solver_d, "pop_size")
        solver_d["pop_size"] = opt_d["pop_size"]
    end
    if haskey(opt_d, "f_calls_limit") && !haskey(solver_d, "f_calls_limit")
        solver_d["f_calls_limit"] = opt_d["f_calls_limit"]
    end

    # Validate solver feasibility ceiling fail-closed (explicit milp/kyp_sdp/convex_socp rejected if over limit)
    resolved_method = validate_solver_feasibility(canonical, String(solver_d["method"]), n_taps, String(rep_d["format"]); spec_dict=spec_d)
    solver_d["resolved_method"] = resolved_method

    # Merge export block (preserving fpga_arch and merging legacy codegen_targets)
    if haskey(fpga_d, "architecture") && !haskey(exp_d, "fpga_arch")
        exp_d["fpga_arch"] = String(fpga_d["architecture"])
    end
    if haskey(fpga_d, "module_name") && !haskey(exp_d, "module_name")
        exp_d["module_name"] = String(fpga_d["module_name"])
    end
    if haskey(fpga_d, "codegen_spdx_license") && !haskey(exp_d, "spdx_license")
        exp_d["spdx_license"] = String(fpga_d["codegen_spdx_license"])
    end
    targets = String[]
    if haskey(exp_d, "targets")
        _merge_targets!(targets, exp_d["targets"])
    end
    if Bool(get(fpga_d, "emit_manifest_v0", false))
        _merge_targets!(targets, ["manifest"])
    end
    if haskey(fpga_d, "codegen_targets")
        _merge_targets!(targets, fpga_d["codegen_targets"])
    end
    if !isempty(targets)
        exp_d["targets"] = targets
    end

    # Store back normalized blocks + canonical/alias metadata
    d["workflow"] = canonical
    d["canonical_workflow"] = canonical
    d["legacy_alias"] = legacy_alias
    d["spec"] = spec_d
    d["solver"] = solver_d
    d["representation"] = rep_d
    d["export"] = exp_d
    !isempty(mr_d) && (d["multirate"] = mr_d)
    return d
end
