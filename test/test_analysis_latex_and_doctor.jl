# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using JSON3
using LinearAlgebra
using Random
using PhaseCraft
import CairoMakie # loads the figure renderer (PhaseCraftCairoMakieExt)
using PhaseCraft.Contracts: NumericalValidity, NUM_VALID, NUM_FLOOR
using PhaseCraft.SpectralFFTL: SpectralWorkspace, next_pow2, eval_freq_response!
using PhaseCraft.OptimizationMOO: EvalWorkerBuffer, compute_true_peak_4x_dbtp!
using PhaseCraft.ParametricEQ: ParametricEQBand, BAND_PEAKING, eval_eq_bank_response
using PhaseCraft.CrossoversAndPhase: CrossoverSpec, AllpassSection, eval_crossover_response, eval_allpass_response
using PhaseCraft.Synthesis: synthesize_linear_windowed
using PhaseCraft.DiffIIRBiquads: fit_sos_ddsp, eval_svf_time_domain
using PhaseCraft.PolynomialRoots: fir_zeros
using PhaseCraft.PlotsABNT: generate_abnt_plots_from_dataset
using PhaseCraft.RealizationAnalysis
using PhaseCraft.DiffIIRBiquads: BiquadSection
using PhaseCraft.WarpedFIR: eval_wfir_freq_response
using PhaseCraft.LatexExport
using PhaseCraft.Doctor: run_doctor, format_doctor_report
using PhaseCraft.RecipeRunner: compile_recipe

const AN_ROOT = normpath(joinpath(@__DIR__, ".."))
const AN_RECIPES = joinpath(AN_ROOT, "examples", "recipes")
const AN_CLI = `$(Base.julia_cmd()) --project=$(Base.active_project()) $(joinpath(AN_ROOT, "bin", "phasecraft.jl"))`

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
    _assert_clean_dat(lb.freq_dat_path)
    lb.sparsity_dat_path === nothing || _assert_clean_dat(lb.sparsity_dat_path)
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

@testset "RealizationAnalysis, LaTeX/PGFPlots Export, CLI doctor & On-Demand Workflow" begin
    @testset "RealizationAnalysis: FIR, 4x True Peak parity, root order policy, SOS & decomposition" begin
        # 1a. Alternating Nyquist impulse & 33-tap HPF: exact 4x True Peak parity (< 1e-12 dB) + :aberth_certified
        fs = 48_000.0
        h_alt = Float64[1.0, -1.0, 1.0, -1.0] ./ 4.0
        ds_alt = analyze_realization(h_alt, fs; name="nyq_alt", n_fft=256)
        buf_alt = EvalWorkerBuffer(256, 1024)
        eval_freq_response!(buf_alt.H_buf, buf_alt.ws, h_alt)
        tp_hm_alt = compute_true_peak_4x_dbtp!(buf_alt, h_alt, -Inf)
        @test abs(ds_alt.time.true_peak_4x_dbtp - tp_hm_alt) < 1e-12
        @test ds_alt.pz.roots_policy == :aberth_certified
        @test length(ds_alt.pz.zeros) == 3 && ds_alt.pz.max_pole_radius == 0.0

        ws_hp = SpectralWorkspace(2048)
        f_hp = Float64[(k - 1) * fs / 2048 for k in 1:(ws_hp.n_rfft)]
        mag_hp = abs.(eval_crossover_response(CrossoverSpec(:butterworth, :high_pass, 4, 4000.0; phase_mode=:linear), f_hp))
        h33 = synthesize_linear_windowed(mag_hp, ws_hp, 33; window_type=:kaiser, kaiser_beta=6.0)
        ds33 = analyze_realization(h33, fs; name="hpf33", n_fft=2048)
        buf33 = EvalWorkerBuffer(2048, 8192)
        eval_freq_response!(buf33.H_buf, buf33.ws, h33)
        @test abs(ds33.time.true_peak_4x_dbtp - compute_true_peak_4x_dbtp!(buf33, h33, -Inf)) < 1e-12
        @test ds33.pz.roots_policy == :aberth_certified && length(ds33.pz.zeros) == 32
        @test maximum(ds33.time.etc_db) ≈ 0.0 atol = 1e-9
        @test minimum(ds33.time.etc_db) >= -180.0

        # 1b. High-order FIR (N = 255) keeps certified roots; above max_root_order they are skipped cleanly
        h255 = synthesize_linear_windowed(mag_hp, ws_hp, 255; window_type=:kaiser, kaiser_beta=6.0)
        @test analyze_realization(h255, fs).pz.roots_policy == :aberth_certified
        ds255 = analyze_realization(h255, fs; name="hpf255", max_root_order=128)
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

    @testset "Certified FIR zeros, sparsity of any FIR and pole-zero sets of warped / all-pass structures" begin
        taps(N) = round.([exp(-3n / N) * cos(0.7n) + 0.1 * sin(2.1n + 1) for n in 0:(N - 1)] .* 2.0^23) ./ 2.0^23
        evalpoly_h(h, z) = sum(h[k] * z^(1 - k) for k in eachindex(h))
        for N in (12, 255, 511)
            h = taps(N)
            r = fir_zeros(h)
            @test length(r.zeros) == N - 1 && r.n_poles_origin == N - 1 && r.max_radius < 1e-12
            # |H| rebuilt from the zeros matches the coefficients on the unit circle
            for w in (0.0, 0.3, 1.7, 3.0)
                z = cis(w)
                H = sum(log(abs(1 - q / z)) for q in r.zeros) + log(abs(h[1]))
                @test H ≈ log(abs(evalpoly_h(h, z))) atol = 1e-9
            end
        end
        lead = fir_zeros([0.0, 0.0, 1.0, -0.5, 0.0]) # z^-2 - 0.5 z^-3: one zero at 0.5, three poles at the origin
        @test lead.zeros ≈ [0.5] && lead.n_poles_origin == 3
        @test isempty(fir_zeros([0.0, 1.0]).zeros)
        dbl = fir_zeros([1.0, -2.0, 1.0]) # double zero at z = 1
        @test all(isfinite, dbl.zeros) && all(z -> abs(z - 1) < 1e-7, dbl.zeros)

        s = analyze_sparsity([0.0, 0.5, 0.0, 0.0, 1.0, 1e-17, 0.0, 0.5, 0.0])
        @test (s.n_active, s.longest_zero_run, s.symmetry, s.multiplies_per_sample) == (3, 2, :even, 2)
        @test s.zero_ratio ≈ 6 / 9
        @test analyze_sparsity([1.0, 0.0, -1.0]).symmetry == :odd
        s = analyze_sparsity([1.0, 0.5, 0.0]) # dense/float design, no symmetry: one multiply per active tap
        @test (s.symmetry, s.multiplies_per_sample) == (:none, 2)
        @test_throws ArgumentError analyze_sparsity(Float64[])

        w_f, lam, f = taps(12), 0.76, [100.0, 3_000.0, 15_000.0]
        pw = warped_pole_zero(w_f, lam, :minimum)
        @test length(pw.zeros) == 11 && pw.poles == fill(complex(lam), 11)
        zpk(pz, w) = prod(cis(w) .- pz.zeros) / prod(cis(w) .- pz.poles)
        Hw = eval_wfir_freq_response(w_f, lam, f, 48_000.0)
        Hz = zpk.(Ref(pw), 2π .* f ./ 48_000.0)
        @test abs.(Hz ./ Hz[1]) ≈ abs.(Hw ./ Hw[1]) rtol = 1e-10
        pa = allpass_pole_zero([1.0, -0.4, 0.2], :non_minimum_phase)
        @test pa.max_pole_radius < 1.0 && pa.zeros ≈ inv.(conj.(pa.poles))
        @test group_multiplicity(ComplexF64[0, 0, 1]) == [(0.0 + 0im, 2), (1.0 + 0im, 1)]

        # Figures: no Pareto data gives no Pareto figure and leaves no gap in the numbering
        out = mktempdir()
        p = generate_abnt_plots_from_dataset(analyze_realization([0.0, 0.1, 0.0, 0.5, 1.0, 0.5, 0.0, 0.1, 0.0], 3.072e6; topology="FIR_HALF_BAND"), out, "hb")
        @test p.pareto_pdf === nothing && basename(p.sparsity_pdf) == "hb_fig6_sparsity_abnt.pdf"
        @test all(filesize(joinpath(out, f)) > 0 for f in readdir(out)) && length(readdir(out)) == 1 + 3 * 6
        data = JSON3.read(read(p.plot_data_json, String))
        @test collect(data.sparsity.active_indices) == [1, 3, 4, 5, 7] && data.pole_zero.poles.multiplicity == [7]
        iir = analyze_sos_realization([BiquadSection(1.0, 0.3, 0.1, -1.8, 0.82)], 1.0, 48_000.0; n_impulse=512)
        @test generate_abnt_plots_from_dataset(iir, out, "iir").sparsity_pdf === nothing
    end

    @testset "LatexExport (IEEE & ABNT) across 6 workflows + fail-closed checks" begin
        tmp = mktempdir()
        recipes = [
            ("cic_compensation_ddc.toml", "cic_comp", true, "H_{\\mathrm{CIC}}"),
            ("farrow_asrc_140db.toml", "farrow_asrc", true, "H(z, \\tilde{\\mu})"),
            ("pure_phase_and_magnitude_eq.toml", "phase_eq", true, "\\sum_{n=0}"),
            ("frm_narrowband_lowpass.toml", "frm_lp", true, "H_a(z^"),
            ("csd_multiplierless_lowpass.toml", "csd_lp", true, "\\sum_{n=0}"),
            ("multipoint_room_ddsp.toml", "ddsp_fir", true, "\\sum_{n=0}"),
            ("cytomic_svf_peq_iir.toml", "svf_iir", true, "\\prod_{s=1}"),
        ]
        for (fname, stem, expect_pz, eq_needle) in recipes
            res = compile_recipe(joinpath(AN_RECIPES, fname), joinpath(tmp, "run_$stem"); render_plots=false)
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
            ("reg_omoms5", "[design]\nmethod = \"omoms5\"\n", "OMOMS5", "H(z, \\tilde{\\mu})"),
            ("reg_thiran", "target_delay_samples = 4.35\npassband_edge = 0.75\n[design]\nmethod = \"thiran_allpass\"\norder = 4\n", "A(z^{-1})", "H(z, \\tilde{\\mu})"),
        )
            rpath = joinpath(tmp, "$(name).toml")
            write(rpath, "schemaVersion = \"0.3.0\"\nname = \"$(name)\"\nworkflow = \"FRACTIONAL_DELAY\"\n[specification]\nfs_hz = 48000.0\n" * body * "[export]\ntargets = [\"plots\", \"latex\"]\n")
            res_fd = compile_recipe(rpath, joinpath(tmp, "out_$(name)"); render_plots=true)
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

    @testset "Doctor, CLI (doctor --json, compile --latex) & compile-filter.yml preset parity" begin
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
        for t in ("rustc", "verilator", "iverilog", "python3", "jsonschema", "CairoMakie", "amaranth", "pdflatex", "tectonic")
            @test haskey(rep["optional_tools"], t)
        end
        @test !haskey(rep, "zero_fftw_policy")
        txt_rep = format_doctor_report(rep)
        @test occursin("PhaseCraft Doctor", txt_rep)
        @test occursin("julia_runtime", txt_rep) && occursin("core_solvers", txt_rep) && occursin("temp_dir_writable", txt_rep)
        @test !occursin("zero_fftw", lowercase(txt_rep))

        doc_json = JSON3.read(read(`$AN_CLI doctor --json`, String), Dict{String, Any})
        @test doc_json["status"] == "pass"
        @test doc_json["julia_runtime"] == "pass"
        @test doc_json["core_solvers"] == "pass"
        @test doc_json["temp_dir_writable"] == "pass"
        @test !haskey(doc_json, "zero_fftw_policy")

        tmp = mktempdir()
        out_cli = joinpath(tmp, "cli_cic")
        run(pipeline(`$AN_CLI compile $(joinpath(AN_RECIPES, "cic_compensation_ddc.toml")) --out $out_cli --latex --latex-style abnt_ptbr`; stdout=devnull))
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
            # The gate refuses a theorem number for a source known by its abstract only
            probe = "import check_bib_sync as c; L = {'a': 'abstract_only', 'f': 'fulltext_verified'}; " *
                    "assert c.pointer_errors('X (2002, Lemma 3.5)', [(0, 7, 'a')], L); " *
                    "assert c.pointer_errors('Eq. (3) of X (2002)', [(11, 19, 'a')], L); " *
                    "assert not c.pointer_errors('X (2002, Lemma 3.5)', [(0, 7, 'f')], L); " *
                    "assert all(c.CITATION_RE.search(t) for t in ('Getreuer 2011', 'Getreuer (2011)', 'Getreuer, 2011'))"
            @test success(setenv(`python3 -c $probe`; dir=joinpath(AN_ROOT, "scripts")))
        end
        tmp_cases = mktempdir()
        cases_script = joinpath(AN_ROOT, "scripts", "reproduce_case_studies.jl")
        @test success(pipeline(`$(Base.julia_cmd()) --project=$(Base.active_project()) --check-bounds=yes $cases_script --out $tmp_cases --style abnt_ptbr --smoke`; stdout=devnull))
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
