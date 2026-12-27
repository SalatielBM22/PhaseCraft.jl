# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using TOML

ARGS == ["--precompile"] && exit() # Pkg.test has just compiled the test environment, which is all the CI cache job needs

const GROUPS = TOML.parsefile(joinpath(@__DIR__, "groups.toml"))
const SELECTED = isempty(ARGS) ? sort!(collect(keys(GROUPS))) : ARGS

@testset "Test groups cover every file, and CI has every tool" begin
    listed = ["test_$name.jl" for name in reduce(vcat, values(GROUPS))]
    @test sort(listed) == sort(filter(startswith("test_"), readdir(@__DIR__)))
    @test issubset(SELECTED, keys(GROUPS))
    # Without these tools many tests skip their RTL or Rust half
    haskey(ENV, "CI") && @test all(tool -> Sys.which(tool) !== nothing, ("rustc", "iverilog", "verilator", "python3"))
end

for group in SELECTED, name in GROUPS[group]
    include("test_$name.jl")
end
