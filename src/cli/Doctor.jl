# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module Doctor

using FFTL
using LinearAlgebra
using TOML

export run_doctor,
    format_doctor_report

const _FORBIDDEN_DEPS = ("FFTW", "FFTW_jll", "MKL_jll", "Enzyme_jll")
const _PY_MODULES = ("jsonschema", "amaranth", "matplotlib")
const _CLI_TOOLS = ("python3", "rustc", "verilator", "iverilog", "pdflatex", "tectonic")

function _repo_root()::String
    return normpath(joinpath(@__DIR__, "..", ".."))
end

function _check_zero_fftw(proj_path::AbstractString, manifest_path::AbstractString)::Bool
    isfile(proj_path) || return false
    d = TOML.parsefile(proj_path)
    deps = get(d, "deps", Dict{String, Any}())
    compat = get(d, "compat", Dict{String, Any}())
    for name in _FORBIDDEN_DEPS
        (haskey(deps, name) || haskey(compat, name)) && return false
    end
    if isfile(manifest_path)
        m = TOML.parsefile(manifest_path)
        mdeps = get(m, "deps", Dict{String, Any}())
        for name in _FORBIDDEN_DEPS
            haskey(mdeps, name) && return false
        end
    end
    return true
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
    code = "import importlib.util; print(','.join(m for m in ('jsonschema','amaranth','matplotlib') if importlib.util.find_spec(m) is not None))"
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

Run 100% offline environment diagnostics for `PhaseCraft.jl`: Julia/FFTL/BLAS runtime metadata,
mandatory `zero_fftw_policy` and `temp_dir_writable` checks, and optional external tool availability.
"""
function run_doctor(; project_root::AbstractString=_repo_root())::Dict{String, Any}
    proj_path = joinpath(project_root, "Project.toml")
    manifest_path = joinpath(project_root, "Manifest.toml")
    pc_ver = isfile(proj_path) ? String(get(TOML.parsefile(proj_path), "version", "unknown")) : "unknown"
    fftl_ver = let v = pkgversion(FFTL)
        v === nothing ? "unknown" : string(v)
    end

    zero_fftw_ok = _check_zero_fftw(proj_path, manifest_path)
    tmp_ok = _check_temp_writable()
    mandatory = Dict{String, String}(
        "zero_fftw_policy" => zero_fftw_ok ? "pass" : "fail",
        "temp_dir_writable" => tmp_ok ? "pass" : "fail",
    )

    opt = Dict{String, String}()
    for t in _CLI_TOOLS
        opt[t] = Sys.which(t) !== nothing ? "pass" : "optional-missing"
    end
    merge!(opt, _probe_python_modules(opt["python3"] == "pass"))

    all_ok = zero_fftw_ok && tmp_ok
    return Dict{String, Any}(
        "status" => all_ok ? "pass" : "fail",
        "julia_version" => string(VERSION),
        "arch" => string(Sys.ARCH),
        "os" => string(Sys.KERNEL),
        "phasecraft_version" => pc_ver,
        "fftl_version" => fftl_ver,
        "blas_threads" => BLAS.get_num_threads(),
        "julia_threads" => Threads.nthreads(),
        "zero_fftw_policy" => mandatory["zero_fftw_policy"],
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
    println(buf, "FFTL.jl:        ", get(rep, "fftl_version", "?"))
    println(buf, "Threads:        Julia=", get(rep, "julia_threads", "?"), ", BLAS=", get(rep, "blas_threads", "?"))
    println(buf, "\nMandatory checks:")
    for k in ("zero_fftw_policy", "temp_dir_writable")
        println(buf, "  ", rpad(k, 22), get(rep, k, "unknown"))
    end
    println(buf, "\nOptional ecosystem tools:")
    opt = get(rep, "optional_tools", Dict{String, Any}())
    for k in ("python3", "jsonschema", "amaranth", "matplotlib", "rustc", "verilator", "iverilog", "pdflatex", "tectonic")
        println(buf, "  ", rpad(k, 22), get(opt, k, "optional-missing"))
    end
    return String(take!(buf))
end

end # module Doctor
