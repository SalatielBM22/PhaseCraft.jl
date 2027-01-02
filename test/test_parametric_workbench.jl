# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using JSON3
using JSONSchema
using Statistics
using TOML
using WAV
using PhaseCraft
using PhaseCraft.Contracts
using PhaseCraft.Spec: FrequencyResponse
using PhaseCraft.SpectralFFTL
using PhaseCraft.PhaseEngine
using PhaseCraft.WindowCatalog
using PhaseCraft.Synthesis
using PhaseCraft.AcousticImporters
using PhaseCraft.ParametricEQ
using PhaseCraft.ParametricPhaseEQ
using PhaseCraft.CrossoversAndPhase
using PhaseCraft.ParametricWorkbench
using PhaseCraft.AutoPlanner
using PhaseCraft.ManifestV0Exporter
using PhaseCraft.ExportGate
using PhaseCraft.RecipeRunner

const WB_ROOT = normpath(joinpath(@__DIR__, ".."))
const WB_MANIFEST_SCHEMA = joinpath(WB_ROOT, "spec", "dsp-coeff-manifest.schema.json")
const WB_RECIPE_SCHEMA = joinpath(WB_ROOT, "spec", "compiler-recipe.schema.json")
const WB_PY_VERIFIER = joinpath(WB_ROOT, "scripts", "verify_manifest_python.py")

@testset "Acoustic Workbench Parity (Importers, Windows, EQ, Crossovers, Allpass, LT)" begin
    @testset "Acoustic Importers (REW, OpenSoundMeter + Coherence -> OperatorC, FRD, REW AutoEQ)" begin
        tmp = mktempdir()

        # 1. REW measurement fixture
        rew_meas_path = joinpath(tmp, "rew_meas.txt")
        open(rew_meas_path, "w") do io
            println(io, "* Measurement data saved by REW V5.31")
            println(io, "* Sample Rate: 48000 Hz")
            println(io, "* Freq(Hz) SPL(dB) Phase(degrees)")
            for f in (20.0, 100.0, 500.0, 1000.0, 5000.0, 20000.0)
                println(io, "$f  82.5  -45.0")
            end
        end
        m_rew = load_measurement_auto(rew_meas_path)
        @test m_rew.source_format == :rew
        @test m_rew.phase_unit_original == :deg
        @test length(m_rew.response.freqs_hz) == 6
        @test abs(m_rew.response.phase_rad[1] - (-π / 4)) < 1e-12
        @test haskey(m_rew.metadata, "Sample Rate")

        # 2. OpenSoundMeter 4-column fixture with low-coherence dip in [180, 320] Hz
        osm_path = joinpath(tmp, "osm_capture.txt")
        open(osm_path, "w") do io
            println(io, "# OpenSoundMeter Transfer Function Export")
            println(io, "Frequency Magnitude Phase Coherence")
            pts = [
                (20.0, 80.0, 10.0, 0.96),
                (100.0, 82.0, -20.0, 0.95),
                (200.0, 70.0, -110.0, 0.30),
                (300.0, 72.0, -140.0, 0.35),
                (500.0, 83.0, -60.0, 0.87), # linear |γ| -> γ² = 0.7569, inside the 0.70-0.80 ramp
                (1000.0, 84.0, -90.0, 0.98),
                (10000.0, 81.0, -150.0, 0.97),
            ]
            for (f, m, ph, c) in pts
                println(io, "$f $m $ph $c")
            end
        end
        m_osm = load_measurement_auto(osm_path)
        @test m_osm.source_format == :opensoundmeter
        @test m_osm.coherence !== nothing && length(m_osm.coherence) == 7
        target_f = Float64[50.0, 250.0, 500.0, 2000.0]
        supp, val = coherence_to_operator_c_support(m_osm, target_f; min_coherence=0.80, transition_width=0.10)
        @test supp[1] == 1.0 && val[1] == NUM_VALID
        @test supp[2] == 0.0 && val[2] == NUM_FLOOR
        @test 0.0 < supp[3] < 1.0 && val[3] == NUM_VALID
        @test supp[4] == 1.0 && val[4] == NUM_VALID
        # Nothing is claimed outside the measured band [20 Hz, 10 kHz]: no coherence extrapolated to DC or Nyquist
        s_out, v_out = coherence_to_operator_c_support(m_osm, [0.0, 10.0, 19.9, 10_000.1, 24_000.0])
        @test all(==(0.0), s_out) && all(==(NUM_FLOOR), v_out)
        # Bendat & Piersol phase-error model: fewer averages or lower coherence -> less support
        bp(g2, nd) = coherence_to_operator_c_support(
            MeasurementRecord(FrequencyResponse([100.0, 10_000.0], [0.0, 0.0], [0.0, 0.0]), [g2, g2], :opensoundmeter,
                :deg, Dict{String, String}()), [1000.0]; coherence_model=:bendat_piersol, n_averages=nd)[1][1]
        @test issorted([bp(g2, 16) for g2 in (0.2, 0.35, 0.5, 0.7, 0.95)])
        @test issorted([bp(0.5, nd) for nd in (2, 4, 8, 16, 64)])
        @test bp(0.5, 2) < bp(0.5, 64) && bp(0.2, 16) < bp(0.95, 16) && bp(0.95, 16) == 1.0

        # OSM coherence exported in percent, plus an informational delay header (never applied automatically)
        osm_pct = joinpath(tmp, "osm_percent.txt")
        open(osm_pct, "w") do io
            println(io, "# OpenSoundMeter Transfer Function Export")
            println(io, "# Delay: 3.45 ms")
            for (f, m, ph, c) in ((20.0, 80.0, 10.0, 96.0), (1000.0, 84.0, -90.0, 98.0), (10_000.0, 81.0, -150.0, 50.0))
                println(io, "$f $m $ph $c")
            end
        end
        m_pct = load_opensoundmeter_measurement(osm_pct; coherence_scale=:percent, coherence_quantity=:msc)
        @test m_pct.coherence ≈ [0.96, 0.98, 0.50]
        @test load_opensoundmeter_measurement(osm_pct; coherence_scale=:percent).coherence ≈ [0.96, 0.98, 0.50] .^ 2
        @test m_pct.metadata["delay_ms"] == "3.45"
        @test_throws ArgumentError load_opensoundmeter_measurement(osm_pct) # 96 > 1 on the unit scale

        # Stored::saveTXT / saveCSV layout from psmokotnin/osm: unprefixed "Created with Open Sound Meter" line,
        # tab (or comma) separated, `*` placeholders for bins without magnitude / phase, linear coherence |γ|
        osm_txt = joinpath(tmp, "osm_stored.txt")
        write(osm_txt, "Created with Open Sound Meter\n\n20\t80.5\t10\t0.96\n25\t*\t*\t0.12\n" *
                       "100\t82\t-20\t0.8\n1000\t84\t-90\t0.99\n")
        osm_csv = joinpath(tmp, "osm_stored.csv")
        write(osm_csv, "20,80.5,10,0.96\n25,*,*,0.12\n100,82,-20,0.8\n1000,84,-90,0.99\n")
        for path in (osm_txt, osm_csv)
            m = load_measurement_auto(path)
            @test m.source_format == :opensoundmeter
            @test m.response.freqs_hz == [20.0, 100.0, 1000.0] # placeholder row skipped
            @test m.coherence[2] == 0.8^2 && m.metadata["coherence_source_quantity"] == "linear"
        end
        m_txt = load_measurement_auto(osm_txt)
        @test m_txt.metadata["generator"] == "Open Sound Meter"
        # Bendat & Piersol on γ² = 0.64: σφ = sqrt(1 - 0.64) / (0.80 sqrt(2 n_d)), here 7.60° inside the 5-10° ramp
        nd, smax = 16, deg2rad(5.0)
        sigma = sqrt(1 - 0.64) / (0.80 * sqrt(2 * nd))
        s_bp = coherence_to_operator_c_support(m_txt, [100.0]; coherence_model=:bendat_piersol, n_averages=nd,
            max_phase_std_deg=5.0)[1][1]
        @test s_bp ≈ 0.5 * (1 + cos(π * (sigma - smax) / smax)) rtol = 1e-12
        @test 0.0 < s_bp < 1.0
        # A record holding |γ| gives the same support when declared :linear
        m_lin = MeasurementRecord(m_txt.response, sqrt.(m_txt.coherence), :opensoundmeter, :deg, Dict{String, String}())
        @test coherence_to_operator_c_support(m_lin, [100.0]; coherence_model=:bendat_piersol, n_averages=nd,
            max_phase_std_deg=5.0, coherence_quantity=:linear)[1][1] ≈ s_bp rtol = 1e-12

        # 3. Classic .frd fixture
        frd_path = joinpath(tmp, "driver.frd")
        open(frd_path, "w") do io
            println(io, "; Woofer nearfield response")
            println(io, "// Freq Mag Phase")
            println(io, "50.0 85.0 90.0")
            println(io, "500.0 88.0 0.0")
            println(io, "5000.0 70.0 -90.0")
        end
        m_frd = load_measurement_auto(frd_path)
        @test m_frd.source_format == :frd
        @test abs(m_frd.response.phase_rad[1] - (π / 2)) < 1e-12

        # 4. REW AutoEQ Filter Bank parser (all types + OFF ignored + malformed ON rejected)
        rew_flt_path = joinpath(tmp, "rew_eq.txt")
        open(rew_flt_path, "w") do io
            println(io, "* Filter Settings file created by REW")
            println(io, "Preamp: -3.5 dB")
            println(io, "Filter 1: ON PK Fc 120.5 Hz Gain -4.20 dB Q 3.500")
            println(io, "Filter 2: ON LS 6dB Fc 80 Hz Gain 3.0 dB")
            println(io, "Filter 3: ON HSC Fc 8000 Hz Gain -1.5 dB Q 0.707")
            println(io, "Filter 4: ON LP Fc 2000 Hz")
            println(io, "Filter 5: ON HPQ Fc 35 Hz Q 0.707")
            println(io, "Filter 6: ON NO Fc 50 Hz Q 12.0")
            println(io, "Filter 7: ON AP Fc 1000 Hz Q 1.0")
            println(io, "Filter 8: OFF PK Fc 500 Hz Gain 6.0 dB Q 2.0")
            println(io, "Filter 9: ON None")
        end
        bank = load_rew_filters(rew_flt_path)
        @test bank.preamp_db == -3.5
        @test length(bank.filters) == 9
        act = active_filters(bank)
        @test length(act) == 7
        @test act[1].kind == :peaking && act[1].fc_hz == 120.5 && act[1].gain_db == -4.2
        @test act[2].kind == :low_shelf && act[2].slope_db_oct == 6.0
        @test act[3].kind == :high_shelf && act[4].kind == :low_pass
        @test act[5].kind == :high_pass && act[6].kind == :notch && act[7].kind == :allpass

        bad_flt = joinpath(tmp, "bad_rew_eq.txt")
        open(bad_flt, "w") do io
            println(io, "Filter 1: ON PK Fc 100 Hz Q 2.0") # missing Gain
        end
        @test_throws ArgumentError load_rew_filters(bad_flt)
    end

    @testset "Complete Window Catalog (Closed-Form + DPSS + Blackman-Harris + Flat-Top + Albrecht 2..11)" begin
        wins = list_supported_windows()
        @test length(wins) >= 24
        for kind in wins
            w = build_window(kind, 129)
            @test length(w) == 129
            @test maximum(abs.(w .- reverse(w))) < 1e-14
            @test abs(w[65] - 1.0) < 1e-12
            met = window_metrology(w; kind=kind)
            @test isfinite(met.coherent_gain) && met.coherent_gain > 0.0
            @test isfinite(met.enbw_bins) && met.enbw_bins >= 1.0 - 1e-12
        end

        # Blackman-Harris 4-term < -92 dB peak sidelobe
        met_bh = window_metrology(build_window(:blackman_harris_4term, 257); kind=:blackman_harris_4term)
        @test met_bh.peak_sidelobe_db_est < -92.0

        # F02 regression: Flat-Top window_metrology advances past positive mainlobe ripple (PSL < -85 dB)
        # and bessel_i0(50.0) stays accurate via Hankel asymptotic expansion
        w_ft = build_window(:flat_top, 256)
        met_ft = window_metrology(w_ft; kind=:flat_top)
        @test met_ft.peak_sidelobe_db_est < -85.0
        w_dc = sum(w_ft)
        w_half = abs(sum(w_ft[n + 1] * cis(-π * n / 256) for n in 0:255))
        scallop_db = abs(20.0 * log10(w_half / w_dc))
        @test scallop_db < 0.02
        i0_50_ref = setprecision(BigFloat, 256) do
            x = BigFloat(50); hx = x / 2; t = BigFloat(1); s = BigFloat(1)
            for k in 1:250
                t *= (hx / k)^2; s += t
                t < BigFloat("1e-75") * s && break
            end
            Float64(s)
        end
        @test abs(WindowCatalog.bessel_i0(50.0) - i0_50_ref) / i0_50_ref < 1e-14

        # F01 regression: Albrecht 2..11 equiripple PSL verified in BigFloat(256) with zero far-out regrowth
        psls = Float64[]
        setprecision(BigFloat, 256) do
            phi_bf(k, u) = k == 0 ? sinc(u) : (sinc(u - BigFloat(k)) + sinc(u + BigFloat(k))) / BigFloat(2)
            for k in 2:11
                c = WindowCatalog._ALBRECHT_COEFFS[k]
                a_bf = BigFloat.(c)
                psl = BigFloat(0)
                for j in 0:600
                    u = BigFloat(k) + BigFloat(j) / BigFloat(30)
                    v = abs(sum(a_bf[i] * phi_bf(i - 1, u) for i in 1:k))
                    v > psl && (psl = v)
                end
                # Far-out spot check (u = 74.5..500.5) catches non-equiripple regrowth
                for u_far in (BigFloat(74.5), BigFloat(150.5), BigFloat(500.5))
                    v = abs(sum(a_bf[i] * phi_bf(i - 1, u_far) for i in 1:k))
                    v > psl && (psl = v)
                end
                push!(psls, Float64(20 * log10(psl / a_bf[1])))
            end
        end
        @test psls[1] < -42.0
        @test psls[8] < -234.0  # albrecht_9 (~ -234.73 dB)
        @test psls[9] < -262.0  # albrecht_10 (~ -262.87 dB)
        @test psls[10] < -289.0 # albrecht_11 (~ -289.68 dB)
        for i in 2:length(psls)
            @test psls[i] < psls[i - 1] - 25.0
        end

        # Retrocompatible dispatch inside synthesize_linear_windowed
        ws = SpectralWorkspace(1024)
        mag_lp = Float64[k <= 128 ? 1.0 : 0.0 for k in 1:(ws.n_rfft)]
        h_alb = synthesize_linear_windowed(mag_lp, ws, 65; window_type=:albrecht_6)
        @test length(h_alb) == 65 && maximum(abs.(h_alb .- reverse(h_alb))) < 1e-14
    end

    @testset "Parametric EQ & Shelving (Constant-Q, Proportional-Q, Constant-Shape, Raised-Cosine)" begin
        ws = SpectralWorkspace(4096)
        fs = 48_000.0
        freqs = Float64[(k - 1) * fs / ws.n_fft for k in 1:(ws.n_rfft)]
        fc = 1000.0
        q = 2.0

        # Exact gain at fc across all 4 algorithms
        for alg in (EQ_CONSTANT_Q, EQ_PROPORTIONAL_Q, EQ_CONSTANT_SHAPE, EQ_RAISED_COSINE)
            b = ParametricEQBand(BAND_PEAKING, fc, 6.0, q; algorithm=alg, phase_mode=:linear)
            H = eval_eq_band_response(b, [fc], ws)
            @test abs(20.0 * log10(abs(H[1])) - 6.0) < 1e-10
            @test imag(H[1]) == 0.0
        end

        # Proportional-Q bandwidth vs Constant-Q: narrower at +24 dB, wider at +3 dB
        f_off = fc * 2.0^(0.25)
        h_cq_hi = abs(eval_eq_band_response(ParametricEQBand(BAND_PEAKING, fc, 24.0, q; algorithm=EQ_CONSTANT_Q, phase_mode=:linear), [f_off])[1])
        h_pq_hi = abs(eval_eq_band_response(ParametricEQBand(BAND_PEAKING, fc, 24.0, q; algorithm=EQ_PROPORTIONAL_Q, phase_mode=:linear), [f_off])[1])
        @test h_pq_hi < h_cq_hi # narrower => lower skirt gain at offset

        h_cq_lo = abs(eval_eq_band_response(ParametricEQBand(BAND_PEAKING, fc, 3.0, q; algorithm=EQ_CONSTANT_Q, phase_mode=:linear), [f_off])[1])
        h_pq_lo = abs(eval_eq_band_response(ParametricEQBand(BAND_PEAKING, fc, 3.0, q; algorithm=EQ_PROPORTIONAL_Q, phase_mode=:linear), [f_off])[1])
        @test h_pq_lo > h_cq_lo # wider => higher skirt gain at offset

        # Raised-Cosine strict compact support: exact 0 dB outside +/- B_oct(Q)
        b_oct = octave_bandwidth_from_q(q)
        b_rc = ParametricEQBand(BAND_PEAKING, fc, 6.0, q; algorithm=EQ_RAISED_COSINE, phase_mode=:linear)
        H_out = eval_eq_band_response(b_rc, [fc * 2.0^(-1.05 * b_oct), fc * 2.0^(1.05 * b_oct)])
        @test abs(H_out[1] - 1.0) < 1e-14 && abs(H_out[2] - 1.0) < 1e-14

        # Constant-Shape log-frequency symmetry & exact half-gain at +/- B_oct/2
        b_cs = ParametricEQBand(BAND_PEAKING, fc, 8.0, q; algorithm=EQ_CONSTANT_SHAPE, phase_mode=:linear)
        H_sym = eval_eq_band_response(b_cs, [fc * 2.0^(-0.5 * b_oct), fc * 2.0^(0.5 * b_oct)])
        @test abs(abs(H_sym[1]) - abs(H_sym[2])) < 1e-14
        @test abs(20.0 * log10(abs(H_sym[1])) - 4.0) < 1e-10

        # Minimum-phase EQ yields non-zero phase and strictly minimum-phase FIR via Schur-Cohn
        b_mp = ParametricEQBand(BAND_PEAKING, fc, 6.0, q; algorithm=EQ_RAISED_COSINE, phase_mode=:minimum)
        H_mp = eval_eq_band_response(b_mp, freqs, ws)
        @test maximum(abs.(imag.(H_mp))) > 1e-2
        h_mp = synthesize_minphase_kolmogorov(abs.(H_mp), ws, 129)
        @test certify_schur_cohn(h_mp; bits=256).status == :strictly_minimum_phase

        # Low/High shelf DC, Nyquist, and midpoint checks + Notch + Tilt
        H_ls = eval_eq_band_response(ParametricEQBand(BAND_LOW_SHELF, 200.0, 6.0, 0.7071; phase_mode=:minimum), [0.0, 200.0, 20000.0])
        @test abs(20.0 * log10(abs(H_ls[1])) - 6.0) < 1e-10
        @test abs(20.0 * log10(abs(H_ls[2])) - 3.0) < 1e-3
        @test abs(20.0 * log10(abs(H_ls[3]))) < 0.05

        H_no = eval_eq_band_response(ParametricEQBand(BAND_NOTCH, 1000.0, 0.0, 10.0; phase_mode=:minimum), [10.0, 1000.0, 20000.0])
        @test abs(H_no[2]) <= 1e-5 && abs(abs(H_no[1]) - 1.0) < 1e-5

        H_tl = eval_eq_band_response(ParametricEQBand(BAND_TILT, 1000.0, -1.0, 1.0; phase_mode=:linear), [500.0, 1000.0, 2000.0])
        @test abs(20.0 * log10(abs(H_tl[1])) - 1.0) < 1e-10
        @test abs(20.0 * log10(abs(H_tl[2]))) < 1e-10
        @test abs(20.0 * log10(abs(H_tl[3])) - (-1.0)) < 1e-10
    end

    @testset "Crossovers (BW/LR/Bessel/HK/Brickwall), Allpass, LR24 Phase Linearizer & Linkwitz Transform" begin
        freqs = exp.(range(log(20.0), log(20_000.0); length=256))
        fc = 1000.0

        # Butterworth -3.0103 dB at fc for orders 1..8
        for ord in 1:8
            h_lp = eval_crossover_response(CrossoverSpec(:butterworth, :low_pass, ord, fc; phase_mode=:minimum), [fc])[1]
            h_hp = eval_crossover_response(CrossoverSpec(:butterworth, :high_pass, ord, fc; phase_mode=:minimum), [fc])[1]
            @test abs(20.0 * log10(abs(h_lp)) - (-3.0102999566)) < 1e-6
            @test abs(20.0 * log10(abs(h_hp)) - (-3.0102999566)) < 1e-6
        end

        # Linkwitz-Riley orders 2, 4, 8, 16 (LR12/24/48/96): -6.0206 dB at fc + exact complementary sums
        for ord in (2, 4, 8, 16)
            M = ord >> 1
            H_lp_lin = eval_crossover_response(CrossoverSpec(:linkwitz_riley, :low_pass, ord, fc; phase_mode=:linear), freqs)
            H_hp_lin = eval_crossover_response(CrossoverSpec(:linkwitz_riley, :high_pass, ord, fc; phase_mode=:linear), freqs)
            @test maximum(abs.(H_lp_lin .+ H_hp_lin .- 1.0)) < 1e-12

            h_fc = eval_crossover_response(CrossoverSpec(:linkwitz_riley, :low_pass, ord, fc; phase_mode=:minimum), [fc])[1]
            @test abs(20.0 * log10(abs(h_fc)) - (-6.0205999133)) < 1e-6

            H_lp_min = eval_crossover_response(CrossoverSpec(:linkwitz_riley, :low_pass, ord, fc; phase_mode=:minimum), freqs)
            H_hp_min = eval_crossover_response(CrossoverSpec(:linkwitz_riley, :high_pass, ord, fc; phase_mode=:minimum), freqs)
            sgn = iseven(M) ? 1.0 : -1.0
            @test maximum(abs.(abs.(H_lp_min .+ sgn .* H_hp_min) .- 1.0)) < 1e-12
        end

        # Bessel-Thomson orders 1..10: -3.0103 dB at fc + flat passband group delay
        for ord in 1:10
            h_bs = eval_crossover_response(CrossoverSpec(:bessel, :low_pass, ord, fc; phase_mode=:minimum), [fc])[1]
            @test abs(20.0 * log10(abs(h_bs)) - (-3.0102999566)) < 1e-5
        end
        f_pb = Float64[100.0, 200.0, 300.0, 400.0]
        H_bs4 = eval_crossover_response(CrossoverSpec(:bessel, :low_pass, 4, 1000.0; phase_mode=:minimum), f_pb)
        ph_bs4 = unwrap_phase!(zeros(4), H_bs4)
        gds = [-(ph_bs4[i + 1] - ph_bs4[i]) / (2π * (f_pb[i + 1] - f_pb[i])) for i in 1:3]
        @test (maximum(gds) - minimum(gds)) / mean(gds) < 0.01

        # Horbach-Keele & Brickwall complementary sum H_LP + H_HP == 1
        for fam in (:horbach_keele, :brickwall)
            H_lp = eval_crossover_response(CrossoverSpec(fam, :low_pass, 4, fc; phase_mode=:linear), freqs)
            H_hp = eval_crossover_response(CrossoverSpec(fam, :high_pass, 4, fc; phase_mode=:linear), freqs)
            @test maximum(abs.(H_lp .+ H_hp .- 1.0)) < 1e-12
        end

        # Allpass 1st-order (-90 deg at fc) & 2nd-order (-180 deg at fc), |H| == 1, exact conjugate inversion
        ap1 = AllpassSection(1, fc)
        ap1_inv = AllpassSection(1, fc; invert_phase=true)
        H_ap1 = eval_allpass_response(ap1, freqs)
        @test maximum(abs.(abs.(H_ap1) .- 1.0)) < 1e-14
        @test abs(angle(eval_allpass_response(ap1, [fc])[1]) - (-π / 2)) < 1e-12
        @test maximum(abs.(H_ap1 .* eval_allpass_response(ap1_inv, freqs) .- 1.0)) < 1e-14

        ap2 = AllpassSection(2, fc; q=0.7071067811865476)
        H_ap2 = eval_allpass_response(ap2, freqs)
        @test maximum(abs.(abs.(H_ap2) .- 1.0)) < 1e-14
        @test abs(abs(angle(eval_allpass_response(ap2, [fc])[1])) - π) < 1e-12

        # LR24 Phase Linearization via crossover_phase_linearizer + OperatorC + ParametricWorkbench
        xo_lr24 = CrossoverSpec(:linkwitz_riley, :low_pass, 4, 1500.0; phase_mode=:minimum)
        wb_lin = WorkbenchSpec(
            "lr24_phase_lin"; fs_hz=48_000.0, n_taps=513, synthesis_method=:windowed,
            window_kind=:albrecht_6, phase_linearizers=[xo_lr24],
        )
        res_lin = compile_parametric_workbench(wb_lin)
        H_xo_real = eval_crossover_response(xo_lr24, res_lin.freqs_hz)
        M_delay = 0.5 * (513 - 1)
        # De-embed causalization delay M_delay from combined LR24 * FIR_linearizer response
        pb_idx = findall(f -> 100.0 <= f <= 1400.0, res_lin.freqs_hz)
        max_ph_resid = maximum(
            abs(angle(H_xo_real[k] * res_lin.H_realized[k] * cis(2π * res_lin.freqs_hz[k] / 48_000.0 * M_delay)))
            for k in pb_idx
        )
        @test max_ph_resid < 0.05

        # Generalized Linkwitz Transform (f0=80, Q0=0.9 -> fp=40, Qp=0.7071): +12.0412 dB DC boost
        lt = LinkwitzTransformSpec(80.0, 0.9, 40.0, 1.0 / sqrt(2.0); phase_mode=:minimum, max_boost_db=15.0)
        @test abs(linkwitz_transform_dc_gain_db(lt) - 40.0 * log10(2.0)) < 1e-12
        H_lt = eval_linkwitz_transform(lt, vcat(0.0, freqs))
        @test abs(20.0 * log10(abs(H_lt[1])) - 40.0 * log10(2.0)) < 1e-10

        # Exact driver * H_LT == target 2nd-order sealed-box high-pass response
        s_vec = ComplexF64.(0.0, 2π .* freqs)
        w0 = 2π * 80.0; wp = 2π * 40.0
        H_driver = [s^2 / (s^2 + (w0 / 0.9) * s + w0^2) for s in s_vec]
        H_goal = [s^2 / (s^2 + (wp * sqrt(2.0)) * s + wp^2) for s in s_vec]
        @test maximum(abs.(H_driver .* H_lt[2:end] .- H_goal)) < 1e-12

        # Boost ceiling guard
        @test_throws ArgumentError LinkwitzTransformSpec(80.0, 0.9, 20.0, 0.707; max_boost_db=15.0, clamp_boost=false)
        lt_clamped = LinkwitzTransformSpec(80.0, 0.9, 20.0, 0.707; max_boost_db=12.0, clamp_boost=true)
        H_lt_c = eval_linkwitz_transform(lt_clamped, [0.0])
        @test abs(20.0 * log10(abs(H_lt_c[1])) - 12.0) < 1e-10
    end

    @testset "Minimum-phase targets carry no bulk delay (issue #15)" begin
        fs, N = 48_000.0, 511
        xo(pass) = CrossoverSpec(:linkwitz_riley, pass, 8, 3000.0; phase_mode=:minimum)
        comp(method; kw...) = compile_parametric_workbench(WorkbenchSpec("mp"; fs_hz=fs, n_taps=N, synthesis_method=method, kw...))
        # analog group delay of the prototype, in samples
        gd_analog(x, f) = -angle(prod(eval_crossover_response(x, [f + 0.01]) .* conj.(eval_crossover_response(x, [f - 0.01])))) / (2π * 0.02) * fs
        for method in (:windowed, :iterative_wls_irls)
            lp, hp = comp(method; crossovers=[xo(:low_pass)]), comp(method; crossovers=[xo(:high_pass)])
            ws = SpectralWorkspace(lp.spec.n_fft)
            for (res, pass, f) in ((lp, :low_pass, 1500.0), (lp, :low_pass, 3000.0), (hp, :high_pass, 3000.0), (hp, :high_pass, 12_000.0))
                k = round(Int, f / fs * ws.n_fft) + 1
                gd = PhaseCraft.SpectralFFTL.group_delay_samples!(Vector{Float64}(undef, ws.n_rfft), ws, res.taps_f64)[k]
                @test abs(gd - gd_analog(xo(pass), res.freqs_hz[k])) < 3.0 # the defect adds (N-1)/2 = 255 samples
            end
            # low-pass + high-pass stay an all-pass, as the analog Linkwitz-Riley pair does
            @test maximum(abs.(20.0 .* log10.(abs.(lp.H_realized .+ hp.H_realized)))) < 0.2
        end
        # the magnitude-only routes never had the delay and keep the analog magnitude
        kolm = comp(:minphase_kolmogorov; crossovers=[xo(:low_pass)])
        @test kolm.H_target ≈ eval_crossover_response(xo(:low_pass), kolm.freqs_hz)
        # fs/2 must not round past Nyquist in the prewarp (48 048 Hz does), and high orders must not overflow
        for (family, order) in ((:bessel, 4), (:butterworth, 96))
            res = compile_parametric_workbench(WorkbenchSpec("mp_hp"; fs_hz=48_048.0, n_taps=N, crossovers=[
                CrossoverSpec(family, :high_pass, order, 3000.0; phase_mode=:minimum)]))
            @test all(isfinite, res.taps_f64) && abs(res.H_target[end] - 1) < 0.01
        end
        # a disabled block changes nothing
        off = [ParametricEQBand(BAND_PEAKING, 8000.0, 6.0, 2.0; enabled=false)]
        @test comp(:windowed; eq_bands=off).taps_f64 == comp(:windowed).taps_f64
        eq(mode) = [ParametricEQBand(BAND_PEAKING, 8000.0, 6.0, 2.0; phase_mode=mode)]
        # the planner knows the design starts at n = 0: a 5 ms cap does not force another method
        capped = only(compile_multirate_set(WorkbenchSpec("mp_plan"; fs_hz=fs, eq_bands=eq(:minimum)), [fs];
            auto_plan=AutoPlanConfig(f_res_hz=20.0, max_group_delay_ms=5.0)))
        @test capped.plan.phase_mode == :minimum && capped.result.spec.synthesis_method == :windowed
        for method in (:windowed, :iterative_wls_irls)
            res = comp(method; eq_bands=eq(:minimum))
            @test argmax(abs.(res.taps_f64)) == 1
            @test res.max_band_err_db < 0.01
            # any linear-phase block needs the response centred on (N-1)/2
            mixed = comp(method; crossovers=[xo(:low_pass)], eq_bands=eq(:linear))
            @test abs(argmax(abs.(mixed.taps_f64)) - 1 - (N - 1) ÷ 2) <= 16
        end
    end

    @testset "End-to-End Workbench + TOML Recipe + Manifest v0.1.0 + Python Parity + Rust Codegen" begin
        tmp = mktempdir()
        rew_path = joinpath(tmp, "autoeq.txt")
        open(rew_path, "w") do io
            println(io, "Preamp: -12.5 dB")
            println(io, "Filter 1: ON PK Fc 250 Hz Gain -3.0 dB Q 2.0")
            println(io, "Filter 2: ON HS Fc 6000 Hz Gain -1.5 dB Q 0.707")
        end
        bank = load_rew_filters(rew_path)
        xo = CrossoverSpec(:linkwitz_riley, :low_pass, 4, 2000.0; phase_mode=:linear)
        lt = LinkwitzTransformSpec(80.0, 0.9, 40.0, 1.0 / sqrt(2.0); phase_mode=:minimum, max_boost_db=15.0)

        # 1. Windowed Albrecht-6 compilation (1025 taps to resolve 40 Hz Linkwitz Transform at 48 kHz)
        wb_win = WorkbenchSpec(
            "e2e_impulse_albrecht6"; fs_hz=48_000.0, n_taps=1025,
            synthesis_method=:windowed, window_kind=:albrecht_6,
            rew_filters=bank, crossovers=[xo], linkwitz_transforms=[lt],
        )
        res_win = compile_parametric_workbench(wb_win)
        @test length(res_win.taps_f64) == 1025
        @test res_win.erb_rms_err_db < 1.5

        # 2. Iterative Householder-QR WLS/IRLS compilation on compact N=257 taps
        wb_irls = WorkbenchSpec(
            "e2e_impulse_irls"; fs_hz=48_000.0, n_taps=257,
            synthesis_method=:iterative_wls_irls, irls_iters=3,
            eq_bands=[ParametricEQBand(BAND_PEAKING, 1000.0, -4.0, 2.0; algorithm=EQ_RAISED_COSINE, phase_mode=:linear)],
            crossovers=[xo],
        )
        res_irls = compile_parametric_workbench(wb_irls)
        @test length(res_irls.taps_f64) == 257
        @test maximum(abs.(res_irls.taps_f64 .- reverse(res_irls.taps_f64))) < 1e-13
        @test res_irls.erb_rms_err_db < 1.0

        # 3. Manifest v0.1.0 + Python verifier parity + impulse files + Rust Edition 2024 compilation
        manifest = workbench_to_manifest_v0(res_win; manifest_id="workbench_albrecht6_v0", project_scope="SHARED")
        mpath = write_manifest_v0(joinpath(tmp, "wb.manifest.json"), manifest; schema_path=WB_MANIFEST_SCHEMA)
        py_res = JSON3.read(read(`python3 $WB_PY_VERIFIER $mpath $WB_MANIFEST_SCHEMA`, String), Dict{String, Any})
        @test py_res["status"] == "PASS"
        @test py_res["payloadSha256"] == manifest["integrity"]["payloadSha256"]
        @test py_res["tapsBinarySha256"] == manifest["integrity"]["tapsBinarySha256"]

        cg = export_codegen_bundle(
            manifest, tmp, "wb_out";
            targets=(CODEGEN_RUST_FIR, CODEGEN_SV_PKG, CODEGEN_SV_FIR, CODEGEN_AMARANTH_FIR),
            spdx_license="MPL-2.0",
            schema_path=WB_MANIFEST_SCHEMA,
        )
        @test success(`rustc --edition=2024 --crate-type=lib --crate-name=wb_out_fir -D warnings -o $(joinpath(tmp, "libwb.rlib")) $(cg.paths[CODEGEN_RUST_FIR])`)
        @test success(`python3 -m py_compile $(cg.paths[CODEGEN_AMARANTH_FIR])`)

        # 4. Run declarative example recipe end-to-end + validate against compiler-recipe.schema.json
        recipe_path = joinpath(WB_ROOT, "examples", "recipes", "loudspeaker_lr24_linkwitz.toml")
        recipe_dict = TOML.parsefile(recipe_path)
        rschema = JSONSchema.Schema(JSON3.read(read(WB_RECIPE_SCHEMA, String), Dict{String, Any}))
        @test JSONSchema.validate(rschema, recipe_dict) === nothing

        rec_out = joinpath(tmp, "recipe_run")
        run_res = compile_recipe(recipe_path, rec_out)
        @test run_res.workflow == "ACOUSTIC_WORKBENCH"
        @test isfile(run_res.manifest_path)
        @test isfile(only(run_res.impulse.paths[IMPULSE_WAV_F32]))
        @test run_res.codegen !== nothing && isfile(run_res.codegen.paths[CODEGEN_RUST_FIR])
    end

    @testset "Standalone ParametricPhaseEQ, Orthogonality, OperatorC Exposure & TOML Recipe" begin
        fs = 48_000.0
        ws = SpectralWorkspace(8192)
        freqs = Float64[(k - 1) * fs / ws.n_fft for k in 1:(ws.n_rfft)]

        # 1. PHASE_BELL (:raised_cosine compact support & :gaussian), PHASE_SHELF, GROUP_DELAY_BELL
        b_rc = ParametricPhaseBand(PHASE_BELL, 1000.0; phase_deg=-90.0, q=2.0, shape=:raised_cosine)
        b_ga = ParametricPhaseBand(PHASE_BELL, 1000.0; phase_deg=-90.0, q=2.0, shape=:gaussian)
        b_sh = ParametricPhaseBand(PHASE_SHELF, 800.0; phase_deg=90.0, q=1.5)
        b_gd = ParametricPhaseBand(GROUP_DELAY_BELL, 500.0; delay_ms=1.5, q=1.5, shape=:raised_cosine)

        b_oct = octave_bandwidth_from_q(2.0)
        p_rc = eval_phase_band_rad(b_rc, [0.0, 1000.0 * 2.0^(-1.05 * b_oct), 1000.0, 1000.0 * 2.0^(1.05 * b_oct)])
        @test p_rc[1] == 0.0 && p_rc[2] == 0.0 && p_rc[4] == 0.0
        @test abs(p_rc[3] - deg2rad(-90.0)) < 1e-14

        p_ga = eval_phase_band_rad(b_ga, [0.0, 1000.0 * 2.0^(-0.5 * b_oct), 1000.0, 1000.0 * 2.0^(0.5 * b_oct)])
        @test p_ga[1] == 0.0
        @test abs(p_ga[3] - deg2rad(-90.0)) < 1e-14
        @test abs(p_ga[2] - 0.5 * deg2rad(-90.0)) < 1e-12 && abs(p_ga[2] - p_ga[4]) < 1e-14

        p_sh = eval_phase_band_rad(b_sh, [0.0, 100.0, 800.0, 10_000.0])
        @test p_sh[1] == 0.0 && p_sh[2] == 0.0
        @test abs(p_sh[3] - deg2rad(45.0)) < 1e-14
        @test abs(p_sh[4] - deg2rad(90.0)) < 1e-14
        p_sh_taper = eval_phase_band_rad(b_sh, freqs; nyquist_taper_hz=20_000.0)
        @test abs(rem2pi(p_sh_taper[end], RoundNearest)) < 1e-12 || abs(abs(rem2pi(p_sh_taper[end], RoundNearest)) - π) < 1e-12

        p_gd = eval_phase_band_rad(b_gd, freqs)
        @test p_gd[1] == 0.0
        k500 = argmin(abs.(freqs .- 500.0))
        gd_num_ms = -(p_gd[k500 + 1] - p_gd[k500 - 1]) / (2π * (freqs[k500 + 1] - freqs[k500 - 1])) * 1000.0
        @test abs(gd_num_ms - 1.5) < 1e-3

        # Unit magnitude |H(w)| == 1 to < 1e-14 and exact orthogonality with :linear magnitude EQ
        H_ph = eval_phase_bank_response([b_rc, b_gd], freqs)
        @test maximum(abs.(abs.(H_ph) .- 1.0)) < 1e-14
        eq_lin = [ParametricEQBand(BAND_PEAKING, 1000.0, 5.0, 2.0; algorithm=EQ_RAISED_COSINE, phase_mode=:linear)]
        H_eq = eval_eq_bank_response(eq_lin, freqs, ws)
        H_comb = H_eq .* H_ph
        @test maximum(abs.(abs.(H_comb) .- abs.(H_eq))) < 1e-13
        @test maximum(abs.(angle.(H_comb .* conj.(H_ph)))) < 1e-12

        # 2. Pure-phase FIR synthesis in :windowed and :iterative_wls_irls (< 0.15 dB mag deviation in band)
        inb = findall(f -> 20.0 <= f <= 20_000.0, freqs)
        for (meth, N) in ((:windowed, 1025), (:iterative_wls_irls, 513))
            wb_pp = WorkbenchSpec(
                "pure_phase_$(meth)"; fs_hz=fs, n_taps=N, n_fft=8192,
                synthesis_method=meth, window_kind=:tukey, window_alpha=0.25,
                phase_bands=[b_rc, b_gd],
            )
            res_pp = compile_parametric_workbench(wb_pp)
            max_mag_dev = maximum(abs(20.0 * log10(max(abs(res_pp.H_realized[k]), 1e-12))) for k in inb)
            @test max_mag_dev < 0.15
            M_del = 0.5 * (N - 1)
            max_ph_err = maximum(
                abs(angle(res_pp.H_realized[k] * cis(2π * freqs[k] / fs * M_del) * conj(res_pp.H_target[k])))
                for k in inb
            )
            @test max_ph_err < 0.025
            gd_s = group_delay_samples!(zeros(length(freqs)), ws, res_pp.taps_f64)
            ex_gd_500 = (gd_s[k500] - M_del) * 1000.0 / fs
            @test abs(ex_gd_500 - 1.5) < 0.05
        end

        # 3. OperatorC integration: phase_bands_to_evidence_item + max_induced_gd_ms + OSM excess-phase bridge in WorkbenchSpec
        ev = phase_bands_to_evidence_item([b_rc, b_gd], freqs)
        op_lim = compute_operator_c(freqs, fs, [ev]; max_induced_gd_ms=0.5)
        dphi_max_ms = maximum(abs(op_lim.c_e_rad[i + 1] - op_lim.c_e_rad[i]) / (2π * (freqs[i + 1] - freqs[i])) for i in 1:(length(freqs) - 1)) * 1000.0
        @test dphi_max_ms <= 0.5 + 1e-9

        wb_lim = WorkbenchSpec("phase_gd_cap"; fs_hz=fs, n_taps=513, n_fft=8192, phase_bands=[b_gd], max_induced_gd_ms=0.5)
        res_lim = compile_parametric_workbench(wb_lim)
        @test maximum(abs.(abs.(res_lim.H_target) .- 1.0)) < 1e-13

        # OSM excess-phase bridge + Bendat-Piersol coherence inside WorkbenchSpec
        f_m = exp.(range(log(20.0), log(20_000.0); length=300))
        d_ms = 2.0
        ap_synth = eval_allpass_response(AllpassSection(2, 1000.0; q=1.0), f_m)
        ph_m = angle.(ap_synth .* cis.(-2π .* f_m .* (d_ms / 1000.0)))
        coh_m = Float64[150.0 <= f <= 250.0 ? 0.25 : 0.96 for f in f_m]
        meas_osm = MeasurementRecord(FrequencyResponse(f_m, zeros(length(f_m)), ph_m), coh_m, :opensoundmeter, :deg, Dict{String, String}())
        wb_osm = WorkbenchSpec(
            "wb_osm_op_c"; fs_hz=fs, n_taps=513, n_fft=4096,
            measurement=meas_osm, coherence_model=:bendat_piersol, coherence_n_averages=16,
            max_phase_std_deg=10.0, max_induced_gd_ms=1.0,
            excess_phase_bulk_delay_ms=d_ms, excess_phase_alpha=0.75, excess_phase_fdw_cycles=6.0,
        )
        res_osm = compile_parametric_workbench(wb_osm)
        @test maximum(abs.(abs.(res_osm.H_target) .- 1.0)) < 1e-13
        @test maximum(abs.(imag.(res_osm.H_target))) > 0.1

        # 4. AutoPlanner respects narrow phase_bands and compile_multirate_set preserves phase_bands
        wb_narrow = WorkbenchSpec("narrow_ph"; fs_hz=fs, phase_bands=[ParametricPhaseBand(PHASE_BELL, 100.0; phase_deg=60.0, q=5.0)])
        @test estimate_auto_f_res(wb_narrow) <= (100.0 / 5.0) / 2.5 + 1e-9
        mr_set = compile_multirate_set(wb_narrow, [48_000.0, 96_000.0]; auto_plan=AutoPlanConfig(f_res_hz=20.0))
        @test length(mr_set) == 2 && all(e -> length(e.result.spec.phase_bands) == 1, mr_set)

        # 5. Declarative TOML recipe combining [[parametric_eq]] (:linear) + [[parametric_phase]]
        tmp = mktempdir()
        rec_path = joinpath(tmp, "mag_plus_phase.toml")
        write(rec_path, """
        schemaVersion = "0.3.0"
        name = "test_mag_plus_phase_eq"
        workflow = "ACOUSTIC_WORKBENCH"

        [specification]
        fs_hz = 48000.0
        band_low_hz = 20.0
        band_high_hz = 20000.0

        [[specification.parametric_eq]]
        kind = "peaking"
        fc_hz = 1000.0
        gain_db = -3.0
        q = 2.0
        algorithm = "raised_cosine"
        phase_mode = "linear"
        enabled = true

        [[specification.parametric_phase]]
        kind = "phase_bell"
        fc_hz = 1000.0
        phase_deg = -90.0
        q = 2.0
        shape = "raised_cosine"
        enabled = true

        [[specification.parametric_phase]]
        kind = "group_delay_bell"
        fc_hz = 500.0
        delay_ms = 1.5
        q = 1.5
        shape = "raised_cosine"
        enabled = true

        [design]
        method = "windowed"
        n_taps = 1025

        [design.window]
        kind = "tukey"
        alpha = 0.25
        """)
        rschema = JSONSchema.Schema(JSON3.read(read(WB_RECIPE_SCHEMA, String), Dict{String, Any}))
        @test JSONSchema.validate(rschema, TOML.parsefile(rec_path)) === nothing
        rec_res = compile_recipe(rec_path, joinpath(tmp, "out"))
        @test rec_res.workflow == "ACOUSTIC_WORKBENCH" && rec_res.ways == 1
        @test length(rec_res.result.spec.eq_bands) == 1
        @test length(rec_res.result.spec.phase_bands) == 2
        @test rec_res.result.rms_band_err_db < 0.15
        @test isfile(rec_res.manifest_path)
    end
end
