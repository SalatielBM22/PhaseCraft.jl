# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Validation atlas: compiles every recipe of scripts/atlas/cases.jl, measures each delivered filter again from its files,
# draws one sheet per filter, and checks that the recipes use every choice of spec/compiler-recipe.schema.json.
# Usage: julia --project=plots scripts/run_schema_atlas.jl run OUT [--shard=I/N] [--no-sheets] [--only=REGEX]
#        julia --project=plots scripts/run_schema_atlas.jl refuse OUT     (recipes that must be refused)
#        julia --project=plots scripts/run_schema_atlas.jl report OUT [--docs=DIR]   (coverage and table of all shards;
#            with --docs, also the page DIR/schema-coverage.md, DIR/filters.csv and the sheets that the page shows)
using JSON3, LinearAlgebra, Printf, SHA, TOML, WAV
using PhaseCraft
using PhaseCraft: RecipeRunner
using PhaseCraft.PlotsABNT: generate_abnt_plots_from_recipe_result
"--no-sheets" in ARGS || get(ARGS, 1, "") != "run" || @eval using CairoMakie

include("atlas/cases.jl")
include("atlas/measure.jl")
const SCHEMA = JSON3.read(read(joinpath(@__DIR__, "..", "spec", "compiler-recipe.schema.json"), String), Dict{String, Any})

# Input files that some recipes read: a headphone response, a second position, a filter list and an impulse response
function write_inputs(dir)
    mkpath(dir)
    bell(x, f0, g, q) = g / (1 + (q * (x / f0 - f0 / x))^2)
    for (name, shift, phase) in (("headphone.csv", 1.0, rad2deg), ("headphone_rad.csv", 1.0, identity), ("position2.csv", 1.1, rad2deg))
        open(joinpath(dir, name), "w") do io
            for f in exp.(range(log(10.0), log(23000.0); length=600))
                m = bell(f, 90shift, 5.0, 1.5) + bell(f, 3100shift, -6.0, 2.0) + bell(f, 8200.0, 4.0, 4.0)
                println(io, join((f, m, -phase(atan(f / 9000)) / 2, 0.97), ","))
            end
        end
    end
    write(joinpath(dir, "filters.txt"), "Preamp: -6.0 dB\nFilter 1: ON PK Fc 105 Hz Gain 4.0 dB Q 1.20\nFilter 2: ON PK Fc 2400 Hz Gain -3.5 dB Q 2.00\nFilter 3: ON HSC Fc 8000 Hz Gain 2.0 dB Q 0.707\n")
    ir = zeros(4096)
    ir[200] = 0.8
    for n in 0:800
        ir[200+n] += 0.1 * exp(-n / 90) * sin(0.13n)
    end
    wavwrite(ir, joinpath(dir, "impulse.wav"); Fs=48000, nbits=32, compression=WAV.WAVE_FORMAT_IEEE_FLOAT)
end

function run_case(case, number, out; sheets)
    dir = mkpath(joinpath(out, "work", case.name))
    path = joinpath(out, "inputs", case.name * ".toml")
    open(io -> TOML.print(io, case.recipe; sorted=true), path, "w")
    row = Dict{String, Any}("number" => number, "group" => case.group, "name" => case.name, "recipe" => case.recipe)
    seconds = @elapsed try
        check_recipe(path)
        result = compile_recipe(path, dir; render_plots=sheets && "plots" in case.recipe["export"]["targets"])
        title = "Filtro $(lpad(number, 4, '0')) – $(case.name)"
        if sheets
            files = generate_abnt_plots_from_recipe_result(result, joinpath(out, "sheets"), case.name; sheet_title=title)
            data = JSON3.read(read(files.plot_data_json, String), Dict{String, Any})
            rm(files.plot_data_json)
            row["size"], row["label"] = data["size"], data["label"]
            merge!(row, measure(result, case.recipe, data, dir))
            row["broken"] = judge(row, case.recipe)
            row["ok"] = isempty(row["broken"])
        else
            row["ok"], row["broken"], row["not_measured"] = true, String[], true
        end
        row["files"] = length(readdir(dir))
    catch e
        e isa InterruptException && rethrow()
        row["ok"], row["broken"] = false, [first(sprint(showerror, e), 400)]
    end
    row["seconds"] = round(seconds; digits=2)
    rm(dir; recursive=true, force=true)
    return row
end

option(name, default) = (i = findfirst(startswith("--$name="), ARGS); i === nothing ? default : split(ARGS[i], "="; limit=2)[2])

function run_atlas(out)
    shard, shards = parse.(Int, split(option("shard", "1/1"), "/"))
    only_names = Regex(option("only", ""))
    check_judge()
    write_inputs(joinpath(out, "inputs"))
    mkpath(joinpath(out, "sheets"))
    failed = 0
    open(joinpath(out, "rows_$(shard)_of_$(shards).jsonl"), "w") do io
        for (number, case) in enumerate(atlas_cases())
            mod1(number, shards) == shard && occursin(only_names, case.name) || continue
            row = run_case(case, number, out; sheets=!("--no-sheets" in ARGS))
            println(io, JSON3.write(row))
            flush(io)
            row["ok"] || (failed += 1; println("FAILED ", case.name, ": ", join(row["broken"], "; ")); flush(stdout))
        end
    end
    println("shard $shard/$shards done, $failed failed")
    return failed == 0
end

# --- coverage: what the schema offers against what the compiled recipes use ---

"""Every option of the schema as `block.key`, and every choice of an `enum` as `block.key = value`."""
function offered(node, path, out)
    haskey(node, "enum") && foreach(v -> push!(out, "$path = $v"), node["enum"])
    for (k, v) in get(node, "properties", Dict())
        child = isempty(path) ? k : "$path.$k"
        push!(out, child)
        offered(v, child, out)
    end
    haskey(node, "items") && offered(node["items"], path, out)
    foreach(v -> offered(v, path, out), get(node, "oneOf", ()))
    return out
end

function used(x, path, out)
    if x isa AbstractDict
        for (k, v) in x
            child = isempty(path) ? String(k) : "$path.$k"
            push!(out, child)
            used(v, child, out)
        end
    elseif x isa AbstractVector
        foreach(v -> used(v, path, out), x)
    else
        push!(out, "$path = $x")
    end
    return out
end

function route_of(recipe)
    d = RecipeRunner.normalize_recipe(recipe)
    return RecipeRunner._recipe_route(d["workflow"], d, d["design"]["resolved_method"])
end

is_refused(recipe, dir) = (path = joinpath(dir, "refused.toml"); open(io -> TOML.print(io, recipe), path, "w");
    try check_recipe(path); false catch e; e isa ArgumentError || rethrow(); true end)

"""
Recipes that must be refused. An option that a route accepts must belong to a filter of the atlas, so each option is added to
one recipe of every route that never uses it: accepting it there means that it is either ignored or not validated.
"""
function refuse_atlas(out)
    routes = Dict{Symbol, Vector{Dict{String, Any}}}()
    sample = Dict{String, Any}() # block.key => a value that some other recipe uses
    for case in atlas_cases()
        push!(get!(routes, route_of(case.recipe), Dict{String, Any}[]), case.recipe)
        for b in ("specification", "design", "quantization", "export"), (k, v) in case.recipe[b]
            get!(sample, "$b.$k", v)
        end
    end
    rows = NamedTuple[]
    record(kind, route, what, recipe) = push!(rows, (kind=kind, route=string(route), what=what, refused=mktempdir(dir -> is_refused(recipe, dir))))
    for (route, recipes) in sort!(collect(routes); by=first), (option, value) in sort!(collect(sample); by=first)
        b, k = split(option, ".")
        any(r -> haskey(r[b], k), recipes) && continue
        r = deepcopy(first(recipes))
        r[b][k] = value
        record("option of another route", route, option, r)
    end
    for (route, recipes) in sort!(collect(routes); by=first)
        r = deepcopy(first(recipes)); r["specification"]["passband_edg"] = 0.2
        record("misspelled option", route, "specification.passband_edg", r)
        r = deepcopy(first(recipes)); r["specification"]["fs_hz"] = -48000.0
        record("negative sample rate", route, "specification.fs_hz", r)
        r = deepcopy(first(recipes)); r["quantization"]["coeff_format"] = "Q0.0"
        record("format without bits", route, "quantization.coeff_format", r)
        r = deepcopy(first(recipes)); r["export"]["targets"] = ["vhdl"]
        record("unknown target", route, "export.targets", r)
    end
    for family in LINEAR_PHASE_ONLY, (route, option) in ((:workbench, "crossovers"), (:multiway, "multiway_crossover"))
        r = deepcopy(first(filter(r -> haskey(r["specification"], option), routes[route])))
        x = r["specification"][option]
        (x isa AbstractVector ? first(x) : x)["family"] = family
        (x isa AbstractVector ? first(x) : r["design"])["phase_mode"] = "minimum"
        record("minimum phase of a linear-phase crossover", route, family, r)
    end
    for kind in PhaseCraft.WindowCatalog.list_supported_windows()
        kind === :kaiser && continue
        r = deepcopy(first(routes[:rational_sinc])); r["design"]["window"] = Dict{String, Any}("kind" => string(kind))
        record("window that the interpolator does not support", :rational_sinc, string(kind), r)
    end
    for (key, block) in (("method", "design"), ("topology", "design")), value in SCHEMA["properties"][block]["properties"][key]["enum"], (_, recipes) in routes
        base = first(recipes)
        any(rs -> any(r -> r["workflow"] == base["workflow"] && get(r[block], key, "") == value, rs), values(routes)) && continue
        r = deepcopy(base); r[block][key] = value
        any(x -> x.kind == "$key of another workflow" && x.route == base["workflow"] && x.what == value, rows) || record("$key of another workflow", base["workflow"], value, r)
    end
    open(io -> JSON3.pretty(io, rows), joinpath(mkpath(out), "refusals.json"), "w")
    accepted = filter(x -> !x.refused, rows)
    foreach(x -> println("ACCEPTED ", x.kind, ": ", x.route, " with ", x.what), accepted)
    println("$(length(rows)) recipes, $(length(accepted)) accepted")
    return isempty(accepted)
end

"""Schema choices (`block.key = value`), coefficient formats and windows that `recipe` uses."""
function choices(recipe)
    fmt = get(recipe["quantization"], "coeff_format", "")
    return push!(used(recipe, "", Set{String}()), "coeff_format = " * (startswith(fmt, "Q") ? "Qm.n" : fmt))
end

"""Few filters that together show every choice: each time, the one that shows the most choices not yet shown."""
function sheets_to_show(good, uses, wanted)
    left, picked = Set(wanted), Dict{String, Any}[]
    while !isempty(left)
        k = argmax([count(in(left), u) for u in uses])
        any(in(left), uses[k]) || break
        push!(picked, good[k])
        setdiff!(left, uses[k])
    end
    return sort!(picked; by=r -> r["number"])
end

function write_docs(docs, out, rows, good, uses, wanted)
    shown = sheets_to_show(good, uses, wanted)
    mkpath(joinpath(docs, "sheets"))
    foreach(f -> rm(joinpath(docs, "sheets", f)), readdir(joinpath(docs, "sheets")))
    foreach(r -> cp(joinpath(out, "sheets", r["name"] * ".png"), joinpath(docs, "sheets", r["name"] * ".png")), shown)
    cp(joinpath(out, "atlas_summary.csv"), joinpath(docs, "filters.csv"); force=true)
    refused = JSON3.read(read(joinpath(out, "refusals.json"), String))
    link(r) = "[$(r["name"])](sheets/$(r["name"]).png)"
    span(v, digits) = isempty(v) ? "" : (lo = round(minimum(v); digits); hi = round(maximum(v); digits); lo == hi ? "$lo" : "$lo to $hi")
    open(joinpath(docs, "schema-coverage.md"), "w") do io
        println(io, """
            <!-- SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22 -->
            <!-- SPDX-License-Identifier: Apache-2.0 -->

            # Validation atlas: every choice of the recipe schema

            Generated by `scripts/run_schema_atlas.jl`; do not edit. The [`atlas` workflow](../ci.md) repeats it.

            The atlas compiled $(length(rows)) recipes and $(length(good)) of them passed. Together they use all $(length(wanted)) choices that [`compiler-recipe.schema.json`](../../spec/compiler-recipe.schema.json) offers, all coefficient formats and all windows. It is one filter per tested combination, not every possible combination of options.

            * [`filters.csv`](filters.csv) lists every filter with its measured numbers.
            * This page shows $(length(shown)) filters, the fewest found that show every choice at least once. The workflow artifact `validation-atlas` holds the sheets of all filters.
            * $(length(refused)) further recipes ask for something wrong, such as an option of another route, a misspelled option or an unknown format. $(count(r -> r["refused"], refused)) were refused.

            ## What is measured

            The script reads the coefficients back from the delivered files and evaluates the response by direct sums, without the code of `src/`: the integers of the manifest, the quantized sections of the report for an IIR, the `Float64` coefficients of the report for an all-pass, and the exported WAV for the sampled O-MOMS kernel. A cascade is the product of its stages, a CIC compensator is measured together with the CIC, and a Farrow structure as the continuous-time response of its interpolator. A filter passes when:

            1. the plotted magnitude is within 0.01 dB of that response, down to 100 dB below the peak for FIR structures, 80 dB for IIR, all-pass and crossovers, and 60 dB for warped FIR, whose plot uses a truncated impulse response, and for searched floating-point taps, which the manifest rounds again;
            2. the stopband attenuation, relative to the passband gain that the filter should have, and the passband ripple meet the limits that the recipe states. If one of these limits was not measured, that counts as a failure;
            3. the passband gain is within 0.1 dB of its nominal value, or within the ripple limit where that is larger, or within 0.4 dB for a Lagrange interpolator, which droops by definition. The nominal value is 1, except for the CSD search, where it is the scale that the manifest declares;
            4. a lone equalizer band, shelf or crossover has the level that its definition fixes at one frequency, within 0.5 dB: the gain of the band, or -3 dB (Butterworth) and -6 dB (Linkwitz-Riley) at the corner;
            5. an all-pass has unit gain; a Thiran one has the requested delay near DC within 0.01 samples, and the largest delay error of a least-squares one in its band is the one that the report states within 0.01 samples, and below the 0.5 samples of a plain delay line; the poles of an all-pass or IIR lie inside the unit circle;
            6. the manifest, where the route writes one, passes `verify_manifest`.

            Before each run the script checks that these rules refuse an all-zero filter, a scaled impulse, an unmeasured limit, a plot without numbers and a pole on the unit circle.

            ## What is not measured here

            * $(count(r -> !any(k -> haskey(r, k), ("ripple_db", "attenuation_db", "level_error_db", "delay_error_samples")), good)) filters have no number of their own in the table, because no rule above fixes one: equalizers with several bands or fitted to a curve, notches, warped filters, band-pass and multi-way crossovers, and similar. Only rules 1 and 6 apply to them. They show that the plot matches the delivered file, not that the response is the one asked for; that is judged by the compiler alone.
            * Every other limit of a recipe, such as ERB error, group delay, pre-ringing, true peak, boost and cut, is applied by the compiler alone.
            * A choice counts as used when it stands in a recipe that passed. The atlas does not show that it changed the result.
            * Apart from the WAV of the O-MOMS kernel, the exported files (Rust, SystemVerilog, WAV, LaTeX and others) are not read back here, and neither are the output quantizer and the floating-point forms of the coefficients. The test suite covers the formats.

            ## Groups

            | Group | Filters | Length or order | Attenuation (dB) | Passband ripple (dB) | Largest plot error (dB) |
            | :--- | ---: | ---: | ---: | ---: | ---: |""")
        for g in unique(r["group"] for r in good)
            of = filter(r -> r["group"] == g, good)
            col(k) = Float64[r[k] for r in of if get(r, k, nothing) isa Real]
            println(io, "| $g | $(length(of)) | $(replace(span(col("size"), 0), ".0" => "")) | $(span(col("attenuation_db"), 1)) | $(span(col("ripple_db"), 4)) | $(@sprintf("%.1e", maximum(col("response_error_db")))) |")
        end
        println(io, "\n## Choices\n\n| Choice | Filters | Example |\n| :--- | ---: | :--- |")
        for w in sort!(collect(wanted))
            k = findfirst(r -> w in choices(r["recipe"]), shown)
            println(io, "| `$w` | $(count(u -> w in u, uses)) | $(link(shown[k])) |")
        end
        println(io, "\n## Sheets\n")
        for r in shown
            println(io, "### $(r["name"])\n\n$(r["group"]), filter $(r["number"]).\n\n![Response sheet of $(r["name"])](sheets/$(r["name"]).png)\n")
        end
    end
end

function report(out)
    rows = [JSON3.read(l, Dict{String, Any}) for f in readdir(out; join=true) if endswith(f, ".jsonl") for l in eachline(f)]
    sort!(rows; by=r -> r["number"])
    length(rows) == length(atlas_cases()) || println("INCOMPLETE: $(length(rows)) of $(length(atlas_cases())) filters were run")
    good = filter(r -> r["ok"] && !haskey(r, "not_measured"), rows) # compiled by --no-sheets: not evidence
    uses = [choices(r["recipe"]) for r in good]
    want = offered(SCHEMA, "", Set{String}())
    union!(want, ("coeff_format = $f" for f in ("FLOAT64", "FLOAT32", "DS32", "Qm.n")))
    union!(want, ("design.window.kind = $k" for k in PhaseCraft.WindowCatalog.list_supported_windows()))
    missed = sort!(collect(setdiff(want, uses...)))
    wanted = filter(contains(" = "), want)
    counts = Dict(w => count(u -> w in u, uses) for w in wanted)
    open(joinpath(out, "atlas_summary.csv"), "w") do io
        println(io, "number,group,name,workflow,method,coeff_format,size,plot_error_db,passband_ripple_db,passband_gain_error_db,attenuation_db,level_error_db,delay_error_samples,pole_radius,ok")
        for r in rows
            number(k) = haskey(r, k) && r[k] isa Real ? @sprintf("%.4g", r[k]) : ""
            println(io, join((r["number"], r["group"], r["name"], r["recipe"]["workflow"], get(r["recipe"]["design"], "method", ""), get(r["recipe"]["quantization"], "coeff_format", ""), get(r, "size", ""),
                number.(("response_error_db", "ripple_db", "gain_error_db", "attenuation_db", "level_error_db", "delay_error_samples", "pole_radius"))..., r["ok"]), ","))
        end
    end
    open(io -> JSON3.pretty(io, (filters=length(rows), met=length(good), options=length(want), options_used=length(want) - length(missed), missed=missed, choices=counts)), joinpath(out, "coverage.json"), "w")
    println("$(length(good)) of $(length(rows)) filters met; $(length(want) - length(missed)) of $(length(want)) schema options and choices used")
    foreach(m -> println("NOT COVERED ", m), missed)
    done = length(good) == length(rows) == length(atlas_cases()) && isempty(missed)
    docs = option("docs", "")
    isempty(docs) || (done ? write_docs(abspath(docs), out, rows, good, uses, wanted) : println("the page is written only when every filter passes"))
    return done
end

length(ARGS) >= 2 || error("usage: run_schema_atlas.jl run|refuse|report OUT [options]")
const COMMANDS = Dict("run" => run_atlas, "refuse" => refuse_atlas, "report" => report)
COMMANDS[ARGS[1]](abspath(ARGS[2])) || exit(1)
