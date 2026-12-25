# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module Doctor

using Clarabel
using FFTL
using HiGHS
using JuMP
using LinearAlgebra
using TOML

export run_doctor,
    format_doctor_report

const _MIN_JULIA_VERSION = v"1.11.0"
const _CORE_SOLVERS = (
    ("FFTL", FFTL),
    ("Clarabel", Clarabel),
    ("HiGHS", HiGHS),
    ("JuMP", JuMP),
)
const _PY_MODULES = ("jsonschema", "amaranth")
const _CLI_TOOLS = ("rustc", "verilator", "iverilog", "yosys", "python3", "pdflatex", "tectonic")
const _TOOL_DISPLAY_ORDER = (
    "rustc", "verilator", "iverilog", "yosys", "python3",
    "jsonschema", "amaranth", "CairoMakie", "pdflatex", "tectonic",
)

function _repo_root()::String
    return normpath(joinpath(@__DIR__, "..", ".."))
end

function _pkg_version_str(mod::Module)::String
    try
        v = pkgversion(mod)
        return v === nothing ? "unknown" : string(v)
    catch
        return "unknown"
    end
end

function _check_core_solvers()::Tuple{Bool, Dict{String, String}}
    versions = Dict{String, String}()
    all_ok = true
    for (name, mod) in _CORE_SOLVERS
        v = _pkg_version_str(mod)
        versions[name] = v
        (v == "unknown" || isempty(v)) && (all_ok = false)
    end
    return all_ok, versions
end

function _check_temp_writable()::Bool
    try
        p = joinpath(tempdir(), "phasecraft_doctor_probe_$(getpid()).tmp")
        write(p, "ok")
        ok = isfile(p) && read(p, String) == "ok"
        rm(p; force=true)
        return ok
    catch
        return false
    end
end

function _probe_python_modules(has_python::Bool)::Dict{String, String}
    res = Dict{String, String}(m => "optional-missing" for m in _PY_MODULES)
    has_python || return res
    code = "import importlib.util; print(','.join(m for m in ('jsonschema','amaranth') if importlib.util.find_spec(m) is not None))"
    try
        found = split(strip(read(`python3 -c $code`, String)), ','; keepempty=false)
        for m in found
            haskey(res, m) && (res[m] = "pass")
        end
    catch
    end
    return res
end

"""
    run_doctor(; project_root=...) -> Dict{String, Any}

Run offline runtime and toolchain diagnostics for `PhaseCraft.jl`: execution metadata
(versions, OS/arch, Julia and BLAS thread counts), mandatory runtime checks
(`julia_runtime`, `core_solvers`, `temp_dir_writable`), and optional external toolchains.
"""
function run_doctor(; project_root::AbstractString=_repo_root())::Dict{String, Any}
    proj_path = joinpath(project_root, "Project.toml")
    pc_ver = isfile(proj_path) ? String(get(TOML.parsefile(proj_path), "version", "unknown")) : "unknown"

    julia_ok = VERSION >= _MIN_JULIA_VERSION
    solvers_ok, solver_versions = _check_core_solvers()
    tmp_ok = _check_temp_writable()

    mandatory = Dict{String, String}(
        "julia_runtime" => julia_ok ? "pass" : "fail",
        "core_solvers" => solvers_ok ? "pass" : "fail",
        "temp_dir_writable" => tmp_ok ? "pass" : "fail",
    )

    opt = Dict{String, String}()
    for t in _CLI_TOOLS
        opt[t] = Sys.which(t) !== nothing ? "pass" : "optional-missing"
    end
    merge!(opt, _probe_python_modules(opt["python3"] == "pass"))
    opt["CairoMakie"] = Base.find_package("CairoMakie") !== nothing ? "pass" : "optional-missing"

    all_ok = julia_ok && solvers_ok && tmp_ok
    return Dict{String, Any}(
        "status" => all_ok ? "pass" : "fail",
        "phasecraft_version" => pc_ver,
        "julia_version" => string(VERSION),
        "os" => string(Sys.KERNEL),
        "arch" => string(Sys.ARCH),
        "julia_threads" => Threads.nthreads(),
        "blas_threads" => BLAS.get_num_threads(),
        "fftl_version" => solver_versions["FFTL"],
        "clarabel_version" => solver_versions["Clarabel"],
        "highs_version" => solver_versions["HiGHS"],
        "jump_version" => solver_versions["JuMP"],
        "solver_versions" => solver_versions,
        "julia_runtime" => mandatory["julia_runtime"],
        "core_solvers" => mandatory["core_solvers"],
        "temp_dir_writable" => mandatory["temp_dir_writable"],
        "optional_tools" => opt,
        "checks" => merge(mandatory, opt),
    )
end

"""
    format_doctor_report(rep::AbstractDict) -> String

Format a `run_doctor()` dictionary as a human-readable terminal diagnostic summary.
"""
function format_doctor_report(rep::AbstractDict)::String
    buf = IOBuffer()
    println(buf, "=== PhaseCraft Doctor (v$(get(rep, "phasecraft_version", "unknown"))) ===")
    println(buf, "Status:         ", uppercase(String(get(rep, "status", "unknown"))))
    println(buf, "Julia:          ", get(rep, "julia_version", "?"), " (", get(rep, "os", "?"), "/", get(rep, "arch", "?"), ")")
    println(
        buf,
        "Core solvers:   FFTL=", get(rep, "fftl_version", "?"),
        ", Clarabel=", get(rep, "clarabel_version", "?"),
        ", HiGHS=", get(rep, "highs_version", "?"),
        ", JuMP=", get(rep, "jump_version", "?"),
    )
    println(buf, "Threads:        Julia=", get(rep, "julia_threads", "?"), ", BLAS=", get(rep, "blas_threads", "?"))
    println(buf, "\nRuntime checks:")
    for k in ("julia_runtime", "core_solvers", "temp_dir_writable")
        println(buf, "  ", rpad(k, 22), get(rep, k, "unknown"))
    end
    println(buf, "\nOptional toolchains:")
    opt = get(rep, "optional_tools", Dict{String, Any}())
    for k in _TOOL_DISPLAY_ORDER
        println(buf, "  ", rpad(k, 22), get(opt, k, "optional-missing"))
    end
    return String(take!(buf))
end

end # module Doctor
