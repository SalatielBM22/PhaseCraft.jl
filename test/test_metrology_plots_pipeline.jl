# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using PhaseCraft
using PhaseCraft.MetrologyExport
using PhaseCraft.PlotsABNT
using JSON3
import CairoMakie # loads the figure renderer (PhaseCraftCairoMakieExt)
using WAV

@testset "Metrology, ABNT Plots & End-to-End Pipeline" begin
    @testset "ABNT NBR 5891:2014 Half-to-Even Rounding & pt-BR Formatting" begin
        @test abnt_round(2.35, 1) == 2.4
        @test abnt_round(2.45, 1) == 2.4
        @test abnt_round(2.55, 1) == 2.6
        @test fmt_ptbr(-1.25, 2) == "-1,25"
        @test fmt_ptbr(-1.25, 2; unicode_minus=true) == "−1,25"
    end

    @testset "A tap outside [-1, 1) leaves out the PCM24 file" begin
        wav64, wav24 = export_wav_artifacts([0.25, 1.5, 0.25], 48_000.0, mktempdir(), "loud")
        @test vec(WAV.wavread(wav64)[1]) == [0.25, 1.5, 0.25] && wav24 === nothing
    end

    @testset "End-to-End Pipeline, WAV/JSON/CSV/IBGE & Vector ABNT Plots" begin
        out_dir = mktempdir()
        recipe = joinpath(out_dir, "e2e.toml")
        write(recipe, replace(read(joinpath(@__DIR__, "..", "examples", "recipes", "demo_harman_eq.toml"), String),
            "sobol_qmc" => "sobol_refine", "pop_size = 40" => "pop_size = 24", "f_calls_limit = 320" => "f_calls_limit = 144"))
        res = compile_recipe(recipe, out_dir)

        @test res.moo.winner.feasible
        @test res.moo.winner.true_peak_dbtp <= -1.0
        @test res.moo.winner.erb_improvement_db > 0.5
        @test res.bigfloat_rel_err < 1e-13

        for p in (
            res.exports.wav64, res.exports.wav24, res.exports.csv,
            res.exports.json, res.exports.ibge_md, res.exports.ibge_tex,
            res.plots.bode_pdf, res.plots.bode_svg, res.plots.bode_png,
            res.plots.freq_pdf, res.plots.freq_svg, res.plots.freq_png,
            res.plots.impulse_pdf, res.plots.impulse_svg, res.plots.impulse_png,
            res.plots.step_pdf, res.plots.step_svg, res.plots.step_png,
            res.plots.pz_pdf, res.plots.pz_svg, res.plots.pz_png,
            res.plots.sparsity_pdf, res.plots.sparsity_svg, res.plots.sparsity_png,
            res.plots.pareto_pdf, res.plots.pareto_svg, res.plots.pareto_png,
        )
            @test isfile(p)
            @test filesize(p) > 0
        end

        y64, fs_read = WAV.wavread(res.exports.wav64)
        @test fs_read == 48_000.0
        @test length(y64) == res.moo.winner.n_taps

        meta = JSON3.read(read(res.exports.json, String))
        @test meta["winner"]["all_constraints_satisfied"] == true
        @test all(chk["status"] == "PASS" for chk in meta["constraints"])
    end
end
