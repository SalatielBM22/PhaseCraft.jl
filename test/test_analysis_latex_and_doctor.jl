# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using JSON3
using LinearAlgebra
using Random
using PhaseCraft
using PhaseCraft.Contracts: NumericalValidity, NUM_VALID, NUM_FLOOR
using PhaseCraft.SpectralFFTL: SpectralWorkspace, next_pow2, eval_freq_response!
using PhaseCraft.OptimizationMOO: EvalWorkerBuffer, compute_true_peak_4x_dbtp!
using PhaseCraft.ParametricEQ: ParametricEQBand, BAND_PEAKING, eval_eq_bank_response
using PhaseCraft.CrossoversAndPhase: CrossoverSpec, AllpassSection, eval_crossover_response, eval_allpass_response
using PhaseCraft.Synthesis: synthesize_linear_windowed
using PhaseCraft.DiffIIRBiquads: fit_sos_ddsp, eval_svf_time_domain
using PhaseCraft.RealizationAnalysis
using PhaseCraft.LatexExport
using PhaseCraft.Doctor: run_doctor, format_doctor_report
using PhaseCraft.RecipeRunner: run_recipe

const AN_ROOT = normpath(joinpath(@__DIR__, ".."))
const AN_RECIPES = joinpath(AN_ROOT, "examples", "recipes")
const AN_CLI = `$(Base.julia_cmd()) --project=$AN_ROOT $(joinpath(AN_ROOT, "bin", "phasecraft.jl"))`

function _braces_balanced(tex::AbstractString)::Bool
    depth = 0
    escaped = false
    for ch in tex
        if escaped
            escaped = false
            continue
        end
        if ch == '\\'
            escaped = true
        elseif ch == '{'
            depth += 1
        elseif ch == '}'
            depth -= 1
            depth < 0 && return false
        end
    end
    return depth == 0
end

function _assert_clean_dat(path::AbstractString)
    @test isfile(path) && filesize(path) > 0
    txt = read(path, String)
    @test !occursin(r"\bNaN\b|\bInf\b|-Inf", txt)
    lines = filter(!isempty, split(txt, '\n'))
    @test length(lines) >= 2
end

function _assert_latex_bundle(lb::LatexBundle, style::Symbol; expect_pz::Union{Nothing, Bool}=nothing)
    @test lb.style == style
    for p in (lb.metrics_tex_path, lb.datasheet_tex_path, lb.model_eq_tex_path,
              lb.pgfplots_fragment_path, lb.pgfplots_standalone_path)
        @test isfile(p) && filesize(p) > 0
        txt = read(p, String)
        @test _braces_balanced(txt)
        @test !occursin(r"\bNaN\b|\bInf\b", txt)
    end
    _assert_clean_dat(lb.bode_dat_path)
    _assert_clean_dat(lb.impulse_dat_path)
    if expect_pz === true
        @test lb.pz_dat_path !== nothing
        _assert_clean_dat(lb.pz_dat_path)
    elseif expect_pz === false
        @test lb.pz_dat_path === nothing
    elseif lb.pz_dat_path !== nothing
        _assert_clean_dat(lb.pz_dat_path)
    end

    mtxt = read(lb.metrics_tex_path, String)
    for macro_name in (
        "PhaseCraftVersion", "PhaseCraftFilterName", "PhaseCraftWorkflow", "PhaseCraftTopology",
        "PhaseCraftSampleRateKHz", "PhaseCraftLength", "PhaseCraftCoeffFormat", "PhaseCraftMinAccBits",
        "PhaseCraftDspSlices", "PhaseCraftRippleDb", "PhaseCraftStopbandDb", "PhaseCraftMaxGdMs",
        "PhaseCraftPreringingDb", "PhaseCraftTruePeakDbtp", "PhaseCraftOracleMaxUlps",
        "PhaseCraftMinPhaseStatus", "PhaseCraftPayloadShaShort",
    )
        @test occursin("\\newcommand{\\$(macro_name)}{", mtxt)
    end

    dtxt = read(lb.datasheet_tex_path, String)
    ftxt = read(lb.pgfplots_fragment_path, String)
    stxt = read(lb.pgfplots_standalone_path, String)
    @test occursin("\\usepackage{fontspec}", stxt)
    @test !occursin(r"\{-\d", mtxt)
    @test !occursin(r"&\s*-\d", dtxt)
    @test occursin(r"axis y line\*=right, axis x line=none, ylabel=\{[^}]*\}, ylabel style=\{pcVermilion\}, ymin=[-0-9.]+, ymax=[-0-9.]+", ftxt)
    if style === :abnt_ptbr
        @test occursin("Fonte:", dtxt) && occursin("Fonte:", ftxt)
        @test occursin("Pré-ringing", dtxt)
        @test occursin("Frequência (Hz)", ftxt) && occursin("Magnitude (dB)", ftxt) && occursin("Atraso de grupo (ms)", ftxt)
        @test occursin("use comma", ftxt)
        @test occursin(r"\d+,\d+", dtxt)
        @test occursin("left=3.0cm,top=3.0cm,right=2.0cm,bottom=2.0cm", stxt)
        @test occursin("\\usepackage{icomma}", stxt)
    else
        @test occursin("Source:", dtxt) && occursin("Source:", ftxt)
        @test !occursin("use comma", ftxt)
        @test occursin(r"\d+\.\d+", dtxt)
        @test occursin("margin=1.8cm", stxt)
        @test !occursin("\\usepackage{icomma}", stxt)
    end
end

@testset "RealizationAnalysis, LaTeX/PGFPlots Export, CLI --doctor & On-Demand Workflow" begin
    @testset "RealizationAnalysis: FIR, 4x True Peak parity, root order policy, SOS & decomposition" begin
        # 1a. Alternating Nyquist impulse & 33-tap HPF: exact 4x True Peak parity (< 1e-12 dB) + :companion_exact
        fs = 48_000.0
        h_alt = Float64[1.0, -1.0, 1.0, -1.0] ./ 4.0
        ds_alt = analyze_realization(h_alt, fs; name="nyq_alt", n_fft=256)
        buf_alt = EvalWorkerBuffer(256, 1024)
        eval_freq_response!(buf_alt.H_buf, buf_alt.ws, h_alt)
        tp_hm_alt = compute_true_peak_4x_dbtp!(buf_alt, h_alt, -Inf)
        @test abs(ds_alt.time.true_peak_4x_dbtp - tp_hm_alt) < 1e-12
        @test ds_alt.pz.roots_policy == :companion_exact
        @test length(ds_alt.pz.zeros) == 3 && ds_alt.pz.max_pole_radius == 0.0

        ws_hp = SpectralWorkspace(2048)
        f_hp = Float64[(k - 1) * fs / 2048 for k in 1:(ws_hp.n_rfft)]
        mag_hp = abs.(eval_crossover_response(CrossoverSpec(:butterworth, :high_pass, 4, 4000.0; phase_mode=:linear), f_hp))
        h33 = synthesize_linear_windowed(mag_hp, ws_hp, 33; window_type=:kaiser, kaiser_beta=6.0)
        ds33 = analyze_realization(h33, fs; name="hpf33", n_fft=2048)
        buf33 = EvalWorkerBuffer(2048, 8192)
        eval_freq_response!(buf33.H_buf, buf33.ws, h33)
        @test abs(ds33.time.true_peak_4x_dbtp - compute_true_peak_4x_dbtp!(buf33, h33, -Inf)) < 1e-12
        @test ds33.pz.roots_policy == :companion_exact && length(ds33.pz.zeros) == 32
        @test maximum(ds33.time.etc_db) ≈ 0.0 atol = 1e-9
        @test minimum(ds33.time.etc_db) >= -180.0

        # 1b. High-order FIR (N = 255 > 128) skips companion roots cleanly and populates minphase_status
        h255 = synthesize_linear_windowed(mag_hp, ws_hp, 255; window_type=:kaiser, kaiser_beta=6.0)
        ds255 = analyze_realization(h255, fs; name="hpf255")
        @test ds255.pz.roots_policy == :skipped_high_order
        @test isempty(ds255.pz.zeros) && isempty(ds255.pz.poles)
        @test ds255.pz.minphase_status isa Symbol
        @test_throws ArgumentError analyze_realization([1.0, NaN], fs)
        @test_throws ArgumentError analyze_realization(h33, 0.0)

        # 2. SOS + Cytomic TPT SVF realization (:exact_sos + eval_svf_time_domain)
        f_fit = exp.(range(log(20.0), log(20_000.0); length=256))
        eq_t = [ParametricEQBand(BAND_PEAKING, 1000.0, 5.0, 1.5; phase_mode=:minimum)]
        T_db = 20.0 .* log10.(abs.(eval_eq_bank_response(eq_t, f_fit)))
        fit = fit_sos_ddsp(f_fit, T_db, fs; parametrization=:cytomic_svf, n_sections=2, iterations=400, n_starts=2)
        ds_sos = analyze_sos_realization(fit.sections, fit.gain, fs; svf=fit.svf, name="svf_peq", n_impulse=1024)
        @test ds_sos.topology == "IIR_CYTOMIC_SVF"
        @test ds_sos.pz.roots_policy == :exact_sos
        @test length(ds_sos.pz.poles) == 4 && ds_sos.pz.max_pole_radius < 1.0
        imp = zeros(Float64, 1024); imp[1] = 1.0
        @test norm(ds_sos.time.impulse .- eval_svf_time_domain(fit.svf, imp; T=Float64)) < 1e-14
        # Analytical group delay agrees with numerical finite difference -d(phi)/dw in-band
        k_mid = argmin(abs.(ds_sos.freq.freqs_hz .- 1000.0))
        df_bin = ds_sos.freq.freqs_hz[k_mid + 1] - ds_sos.freq.freqs_hz[k_mid - 1]
        gd_fd_ms = -(ds_sos.freq.phase_unwrapped_rad[k_mid + 1] - ds_sos.freq.phase_unwrapped_rad[k_mid - 1]) / (2π * df_bin) * 1000.0
        @test abs(ds_sos.freq.group_delay_ms[k_mid] - gd_fd_ms) < 5e-3
        # Hybrid log+linear grid preserves sub-bass density even at 192 kHz
        ds_sos_192 = analyze_sos_realization(fit.sections, fit.gain, 192_000.0; svf=fit.svf, name="svf_192", n_impulse=512)
        @test count(f -> 20.0 <= f <= 100.0, ds_sos_192.freq.freqs_hz) >= 50

        # 3. Minimum / excess phase decomposition: |H_ex| == 1, recon err < 1e-12 rad, zero 2pi leakage
        n_fft = 2048
        freqs = Float64[(k - 1) * fs / n_fft for k in 1:(n_fft ÷ 2 + 1)]
        H_min_true = eval_eq_bank_response([ParametricEQBand(BAND_PEAKING, 800.0, 6.0, 1.8; phase_mode=:minimum)], freqs)
        H_ap_true = eval_allpass_response(AllpassSection(2, 1500.0; q=1.0), freqs) .* cis.(-2π .* freqs .* 0.001)
        H_obs = H_min_true .* H_ap_true
        dec = decompose_minimum_excess_phase(freqs, H_obs, fs)
        @test maximum(abs.(abs.(dec.excess_response) .- 1.0)) < 1e-14
        @test dec.max_wrapped_recon_err_rad < 1e-12
        # Inject random +/-pi noise inside explicit NUM_FLOOR bins and confirm valid band stays untouched
        rng = MersenneTwister(2026)
        val = fill(NUM_VALID, length(freqs))
        H_noisy = copy(H_obs)
        for k in eachindex(freqs)
            if 10.0 <= freqs[k] <= 60.0
                val[k] = NUM_FLOOR
                H_noisy[k] = abs(H_obs[k]) * cis(π * (2.0 * rand(rng) - 1.0))
            end
        end
        dec_n = decompose_minimum_excess_phase(freqs, H_noisy, fs; validity=val)
        @test all(k -> dec_n.excess_phase_rad[k] == 0.0, findall(==(NUM_FLOOR), val))
        @test maximum(abs.(abs.(dec_n.excess_response) .- 1.0)) < 1e-14
        @test dec_n.max_wrapped_recon_err_rad < 1e-12

        # 4. decimate_log_minmax preserves a 2-bin-wide -30 dB notch and +12 dB resonance peak
        f_lin = Float64[(k - 1) * fs / 8192 for k in 1:4097]
        v_lin = zeros(Float64, length(f_lin))
        kn = argmin(abs.(f_lin .- 1000.0))
        kp = argmin(abs.(f_lin .- 4000.0))
        v_lin[kn:(kn + 1)] .= -30.0
        v_lin[kp:(kp + 1)] .= 12.0
        fd, vd = decimate_log_minmax(f_lin, v_lin; n_bins=200, f_min=20.0, f_max=20_000.0)
        @test length(fd) <= 402 && issorted(fd)
        @test minimum(vd) <= -29.99
        @test maximum(vd) >= 11.99
    end

    @testset "LatexExport (IEEE & ABNT) across 6 workflows + fail-closed checks" begin
        tmp = mktempdir()
        recipes = [
            ("cic_compensation_ddc.toml", "cic_comp", true, "H_{\\mathrm{CIC}}"),
            ("farrow_asrc_140db.toml", "farrow_asrc", true, "H(z, \\tilde{\\mu})"),
            ("pure_phase_and_magnitude_eq.toml", "phase_eq", false, "\\sum_{n=0}"),
            ("frm_narrowband_lowpass.toml", "frm_lp", false, "H_a(z^"),
            ("csd_multiplierless_lowpass.toml", "csd_lp", true, "\\sum_{n=0}"),
            ("multipoint_room_ddsp.toml", "ddsp_fir", false, "\\sum_{n=0}"),
            ("cytomic_svf_peq_iir.toml", "svf_iir", true, "\\prod_{s=1}"),
        ]
        for (fname, stem, expect_pz, eq_needle) in recipes
            res = run_recipe(joinpath(AN_RECIPES, fname), joinpath(tmp, "run_$stem"); render_plots=false)
            for st in (:ieee_en, :abnt_ptbr)
                lb = export_latex_bundle_from_recipe_result(res, joinpath(tmp, "tex_$(stem)_$(st)"), stem; style=st)
                _assert_latex_bundle(lb, st; expect_pz=expect_pz)
                @test occursin(eq_needle, read(lb.model_eq_tex_path, String))
                if stem == "farrow_asrc"
                    mtxt = read(lb.metrics_tex_path, String)
                    dtxt = read(lb.datasheet_tex_path, String)
                    @test occursin("\\newcommand{\\PhaseCraftImagingAttenDb}{", mtxt)
                    if st === :abnt_ptbr
                        @test occursin(r"\\newcommand\{\\PhaseCraftImagingAttenDb\}\{\\ensuremath\{-\}1[45]\d,\d{2}\}", mtxt)
                        @test occursin(r"\\ensuremath\{-\}1[45]\d,\d{2}~dB", dtxt)
                    else
                        @test occursin(r"\\newcommand\{\\PhaseCraftImagingAttenDb\}\{\\ensuremath\{-\}1[45]\d\.\d{2}\}", mtxt)
                        @test occursin(r"\\ensuremath\{-\}1[45]\d\.\d{2}~dB", dtxt)
                    end
                end
                if stem == "svf_iir"
                    dtxt = read(lb.datasheet_tex_path, String)
                    @test occursin("_sos}", dtxt) && occursin("_svf}", dtxt)
                    @test occursin("\\ensuremath{-}", dtxt)
                end
                if stem == "cic_comp"
                    @test occursin("LFE5U\\_25F", read(lb.datasheet_tex_path, String))
                end
            end
        end

        # Fail-closed on invalid style and tampered manifest
        @test_throws ArgumentError export_latex_bundle(Dict{String, Any}(), joinpath(tmp, "bad"), "bad"; style=:bogus)

        # F36 regression: omoms5 (:omoms_spline) supports :plots and :latex without ArgumentError,
        # and thiran_allpass emits rational all-pass equation (not Farrow H(z, \tilde{\mu}))
        for (name, body, eq_must, eq_must_not) in (
            ("reg_omoms5", "[multirate]\nmethod = \"omoms5\"\n", "OMOMS5", "H(z, \\tilde{\\mu})"),
            ("reg_thiran", "[multirate]\nmethod = \"thiran_allpass\"\norder = 4\ntarget_delay = 4.35\npassband_edge = 0.75\n", "A(z^{-1})", "H(z, \\tilde{\\mu})"),
        )
            rpath = joinpath(tmp, "$(name).toml")
            write(rpath, "schemaVersion = \"0.2.0\"\nname = \"$(name)\"\nworkflow = \"FRACTIONAL_DELAY\"\n[constraints]\nfs_hz = 48000.0\n" * body * "[export]\ntargets = [\"plots\", \"latex\"]\n")
            res_fd = run_recipe(rpath, joinpath(tmp, "out_$(name)"); render_plots=true)
            lb_fd = export_latex_bundle_from_recipe_result(res_fd, joinpath(tmp, "tex_$(name)"), name; style=:abnt_ptbr)
            @test isfile(lb_fd.model_eq_tex_path)
            eq_txt = read(lb_fd.model_eq_tex_path, String)
            @test occursin(eq_must, eq_txt) && !occursin(eq_must_not, eq_txt)
            @test _braces_balanced(eq_txt)
            @test haskey(res_fd.global_exports, :plots) && !isempty(res_fd.global_exports[:plots])
            @test haskey(res_fd.global_exports, :latex) && !isempty(res_fd.global_exports[:latex])
        end
        ref_m = JSON3.read(read(joinpath(AN_ROOT, "examples", "manifests", "cic_compensation_ddc.manifest.json"), String), Dict{String, Any})
        ref_m["payload"]["banks"][1]["tapsInt"][1] += 1
        @test_throws ErrorException export_latex_bundle(ref_m, joinpath(tmp, "tampered"), "tampered")

        # Compile standalone .tex for real if tectonic or pdflatex is installed on the host
        tex_dir = joinpath(tmp, "tex_cic_comp_ieee_en")
        if Sys.which("tectonic") !== nothing
            @test success(Cmd(`tectonic cic_comp_standalone.tex`; dir=tex_dir))
            @test isfile(joinpath(tex_dir, "cic_comp_standalone.pdf"))
        elseif Sys.which("pdflatex") !== nothing
            @test success(Cmd(`pdflatex -interaction=nonstopmode -halt-on-error cic_comp_standalone.tex`; dir=tex_dir))
            @test isfile(joinpath(tex_dir, "cic_comp_standalone.pdf"))
        end
    end

    @testset "Doctor, CLI (--doctor --json, --latex) & compile-filter.yml preset parity" begin
        rep = run_doctor()
        @test rep["status"] == "pass"
        @test rep["julia_runtime"] == "pass"
        @test rep["core_solvers"] == "pass"
        @test rep["temp_dir_writable"] == "pass"
        @test rep["phasecraft_version"] == "0.1.0"
        @test rep["julia_version"] == string(VERSION)
        @test haskey(rep, "os") && haskey(rep, "arch")
        @test rep["julia_threads"] >= 1 && rep["blas_threads"] >= 1
        for k in ("FFTL", "Clarabel", "HiGHS", "JuMP")
            @test haskey(rep["solver_versions"], k) && rep["solver_versions"][k] != "unknown"
        end
        @test rep["fftl_version"] == rep["solver_versions"]["FFTL"]
        @test rep["clarabel_version"] == rep["solver_versions"]["Clarabel"]
        @test rep["highs_version"] == rep["solver_versions"]["HiGHS"]
        for t in ("rustc", "verilator", "iverilog", "python3", "jsonschema", "matplotlib", "amaranth", "pdflatex", "tectonic")
            @test haskey(rep["optional_tools"], t)
        end
        @test !haskey(rep, "zero_fftw_policy")
        txt_rep = format_doctor_report(rep)
        @test occursin("PhaseCraft Doctor", txt_rep)
        @test occursin("julia_runtime", txt_rep) && occursin("core_solvers", txt_rep) && occursin("temp_dir_writable", txt_rep)
        @test !occursin("zero_fftw", lowercase(txt_rep))

        doc_json = JSON3.read(read(`$AN_CLI --doctor --json`, String), Dict{String, Any})
        @test doc_json["status"] == "pass"
        @test doc_json["julia_runtime"] == "pass"
        @test doc_json["core_solvers"] == "pass"
        @test doc_json["temp_dir_writable"] == "pass"
        @test !haskey(doc_json, "zero_fftw_policy")

        tmp = mktempdir()
        out_cli = joinpath(tmp, "cli_cic")
        run(pipeline(`$AN_CLI --recipe $(joinpath(AN_RECIPES, "cic_compensation_ddc.toml")) --out $out_cli --latex --latex-style abnt_ptbr`; stdout=devnull))
        stand = joinpath(out_cli, "latex", "cic_compensation_ddc_standalone.tex")
        ds_tex = joinpath(out_cli, "latex", "cic_compensation_ddc_datasheet_table.tex")
        @test isfile(stand) && isfile(ds_tex)
        @test occursin("Fonte:", read(ds_tex, String))

        # Structural check of .github/workflows/compile-filter.yml: all presets match examples/recipes/*.toml
        wf_path = joinpath(AN_ROOT, ".github", "workflows", "compile-filter.yml")
        @test isfile(wf_path)
        wf_lines = readlines(wf_path)
        presets = String[]
        in_rp = false
        in_opts = false
        for ln in wf_lines
            if occursin(r"^\s+recipe_preset:", ln)
                in_rp = true
            elseif in_rp && occursin(r"^\s+options:", ln)
                in_opts = true
            elseif in_opts
                m = match(r"^\s+-\s+([a-zA-Z0-9_.-]+)\s*$", ln)
                if m !== nothing
                    push!(presets, String(m[1]))
                else
                    break
                end
            end
        end
        @test "custom_toml" in presets
        recipe_presets = Set(filter(!=("custom_toml"), presets))
        disk_recipes = Set(filter(endswith(".toml"), readdir(AN_RECIPES)))
        @test !isempty(recipe_presets)
        for rp in recipe_presets
            @test isfile(joinpath(AN_RECIPES, rp))
        end
        @test recipe_presets == disk_recipes
    end

    @testset "BibTeX sync audit & reproducible reference case-study bundle (--smoke)" begin
        if Sys.which("python3") !== nothing
            @test success(`python3 $(joinpath(AN_ROOT, "scripts", "check_bib_sync.py"))`)
        end
        tmp_cases = mktempdir()
        cases_script = joinpath(AN_ROOT, "scripts", "reproduce_case_studies.jl")
        @test success(pipeline(`$(Base.julia_cmd()) --project=$AN_ROOT --check-bounds=yes $cases_script --out $tmp_cases --style abnt_ptbr --smoke`; stdout=devnull))
        for fname in ("doctor_environment.json", "case_studies_summary.json", "case_studies_master_table.tex", "case_studies_appendix_figures.tex", "phasecraft.bib")
            p = joinpath(tmp_cases, fname)
            @test isfile(p) && filesize(p) > 0
        end
        mtab = read(joinpath(tmp_cases, "case_studies_master_table.tex"), String)
        @test _braces_balanced(mtab)
        @test occursin("Fonte:", mtab) && !occursin(r"&\s*-\d", mtab)
        summ = JSON3.read(read(joinpath(tmp_cases, "case_studies_summary.json"), String), Dict{String, Any})
        @test summ["mode"] == "smoke" && length(summ["cases"]) == 2
        @test summ["doctor_status"] == "pass"
    end
end
