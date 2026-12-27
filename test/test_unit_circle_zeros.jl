# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using PhaseCraft
using PhaseCraft.PhaseEngine
using PhaseCraft.Contracts: MP_AUTO_A9, MP_UNIT_CIRCLE_EXTRACTION
using PhaseCraft.FilipRemez: design_remez_lowpass, design_remez_bandstop
using PhaseCraft.TfsAndApodizing: _kaiser_sinc_lowpass

_abs_h(h, w) = abs(sum(h[n] * cis(-w * (n - 1)) for n in eachindex(h)))
_conv3(h, w0) = [sum((1.0, -2cos(w0), 1.0)[j] * get(h, i - j + 1, 0.0) for j in 1:3) for i in 1:(length(h) + 2)]

@testset "Minimum phase with zeros on the unit circle (extraction + Kolmogorov)" begin
    grid = range(0.001, 3.14; length=2000) # avoids 0, pi/2 and pi, where the depth of a zero is itself the difference
    lp = design_remez_lowpass(101, 0.3π, 0.4π; target_stopband_db=100.0).taps_f64
    even = _kaiser_sinc_lowpass(64, 0.2, 8.0)                       # type II: zero at pi
    anti_even = even .* [(-1.0)^n for n in 1:64]                     # type IV: zero at 0
    anti_odd = [sinpi(0.5 * n) * sinpi((n + 16) / 32) / max(abs(n), 1) for n in -15:15] # type III: zeros at 0 and pi
    for (name, h) in (("equiripple lowpass", lp), ("type II", even), ("type III", anti_odd), ("type IV", anti_even),
        ("highpass, double zero at DC", (g = -_kaiser_sinc_lowpass(65, 0.2, 8.0); g[33] += 1.0; g[33] -= sum(g); g)),
        ("same, rounded above zero", (g = -_kaiser_sinc_lowpass(65, 0.2, 8.0); g[33] += 1.0; g[33] -= sum(g) - 2e-16; g)),
        ("same, rounded below zero", (g = -_kaiser_sinc_lowpass(65, 0.2, 8.0); g[33] += 1.0; g[33] -= sum(g) + 2e-16; g)),
        ("deep stopband", _kaiser_sinc_lowpass(255, 0.2, 17.0)),
        ("lowpass, double zero at Nyquist", (g = -_kaiser_sinc_lowpass(65, 0.2, 8.0); g[33] += 1.0; g[33] -= sum(g); g .*= [(-1.0)^n for n in 1:65]; g)),
        ("bandstop", (d = _kaiser_sinc_lowpass(255, 0.10, 8.0) .- _kaiser_sinc_lowpass(255, 0.16, 8.0); d[128] += 1.0; d)),
        ("notch on an FFT bin (fs/4)", _conv3(lp, π / 2)))
        double = occursin("zero", name) # tap rounding moves a double zero by about 1e-8, so it needs a wider margin
        r = double ? factor_minimum_phase_zero_extraction(h; zero_margin=1e-6) : factor_minimum_phase_zero_extraction(h)
        @test r.method_used == MP_UNIT_CIRCLE_EXTRACTION
        @test length(r.taps) == length(h)
        @test r.schur_cohn.status == :strictly_minimum_phase
        @test r.autocorr_rel_residual < (double ? 1e-9 : 1e-12)
        @test maximum(abs(_abs_h(r.taps, w) - _abs_h(h, w)) for w in grid) < (double ? 1e-9 : 1e-11) # off the solver grid
    end

    # The margin sets the depth at each zero and nothing else: |1 - rho e^(j th)|^2 = rho |1 - e^(j th)|^2 + (1 - rho)^2
    notched = _conv3(lp, 0.15π)
    depth(m) = 20log10(_abs_h(factor_minimum_phase_zero_extraction(notched; zero_margin=m).taps, 0.15π))
    @test depth(1e-8) < -150.0 # in the passband, where the rest of the filter adds nothing
    @test isapprox(depth(1e-4) - depth(1e-6), 40.0; atol=0.5)
    @test factor_minimum_phase_zero_extraction(notched; zero_margin=0.0).schur_cohn.status != :strictly_minimum_phase

    # A zero exactly on an FFT bin costs no accuracy, whatever the slope of the remainder there
    wide = _kaiser_sinc_lowpass(255, 0.2, 8.0)
    for k in (410, 1475, 3686)
        @test factor_minimum_phase_zero_extraction(_conv3(wide, 2π * k / 8192)).autocorr_rel_residual < 1e-12
    end

    # The selector uses it where the plain cepstrum fails; inputs it cannot treat are refused, not approximated
    @test factor_minimum_phase_a9(lp; method=MP_AUTO_A9).method_used == MP_UNIT_CIRCLE_EXTRACTION
    @test factor_minimum_phase_a9(lp; method=MP_UNIT_CIRCLE_EXTRACTION).autocorr_rel_residual < 1e-12
    hp = -_kaiser_sinc_lowpass(65, 0.2, 8.0)
    hp[33] -= sum(hp)
    @test factor_minimum_phase_a9(hp).method_used == MP_UNIT_CIRCLE_EXTRACTION
    @test_throws ArgumentError factor_minimum_phase_zero_extraction([1.0, 0.5, 0.2])
    @test_throws ArgumentError factor_minimum_phase_zero_extraction(lp; zero_margin=0.5)
    @test_throws ArgumentError factor_minimum_phase_zero_extraction(zeros(31))
    @test_throws ErrorException factor_minimum_phase_zero_extraction(_conv3(_conv3(lp, 0.1π), 0.1π)) # double zero of h
end

@testset "Recipes: exact notch and deep stopband in minimum phase" begin
    tmp = mktempdir()
    recipe(name, body, policy, fmt; n=255) = (p = joinpath(tmp, "$name.toml"); write(p, """
        schemaVersion = "0.3.0"
        name = "$name"
        workflow = "FIR_SYNTHESIS"
        [specification]
        fs_hz = 48000.0
        $body
        [specification.phase]
        policy = "$policy"
        [design]
        n_taps = $n
        [quantization]
        coeff_format = "$fmt"
        [export]
        targets = ["manifest"]
        """); p)
    notch = "parametric_eq = [{kind = \"notch\", fc_hz = 5000.0, gain_db = 0.0, q = 2.0}, {kind = \"notch\", fc_hz = 12000.0, gain_db = 0.0, q = 2.0}]"
    for policy in ("minimum", "maximum", "natural")
        r = compile_recipe(recipe("nt_$policy", notch, policy, "Q1.31"), joinpath(tmp, "out_$policy"); render_plots=false)
        for f0 in (5000.0, 12000.0)
            @test 20log10(_abs_h(r.taps_q, 2π * f0 / 48000.0)) < -100.0 # the windowed target alone reaches about -18 dB
        end
        @test all(<(-100.0), r.gate3["notch_depth_db"])
        @test r.gate3["notch_hz"] == [5000.0, 12000.0]
        @test r.schur_status == "strictly_minimum_phase"
        @test r.gate3["pd_lift_mode"] == "zero_extraction"
        for f in (100.0, 1000.0, 8000.0, 20000.0) # away from the notches the filter follows the analog prototype
            ref = prod(abs(1 - (f / f0)^2) / hypot(1 - (f / f0)^2, f / f0 / 2.0) for f0 in (5000.0, 12000.0))
            @test abs(20log10(_abs_h(r.taps_q, 2π * f / 48000.0) / ref)) < 0.25
        end
    end
    @test all(<(-100.0), compile_recipe(recipe("nt_q23", notch, "minimum", "Q1.23"), joinpath(tmp, "out_q23"); render_plots=false).gate3["notch_depth_db"])
    windowed = compile_recipe(recipe("nt_linear", notch, "linear", "Q1.31"), joinpath(tmp, "out_linear"); render_plots=false).taps_q
    @test all(f0 -> 20log10(_abs_h(windowed, 2π * f0 / 48000.0)) > -30.0, (5000.0, 12000.0))
    crowded = "parametric_eq = [" * join(["{kind = \"notch\", fc_hz = $(f)000.0, gain_db = 0.0, q = 2.0}" for f in 1:4], ", ") * "]"
    @test_throws "4 notches need at least 9 taps" compile_recipe(recipe("nt_crowded", crowded, "minimum", "Q2.30"; n=7), joinpath(tmp, "out_crowded"); render_plots=false)
    too_long = recipe("lp_too_long", "passband_edge = 0.30\nstopband_edge = 0.40", "minimum", "Q1.31"; n=4097)
    @test_throws "certified up to 4096 taps" check_recipe(too_long)

    # Wider margins and the lift overflow this format: the factor that fits is kept instead of aborting
    h = design_remez_lowpass(63, 0.7π, 0.85π; target_stopband_db=100.0).taps_f64
    h .*= (1 - 2.0^-23) / maximum(abs, factor_minimum_phase_zero_extraction(h).taps)
    RR = PhaseCraft.RecipeRunner
    ws = PhaseCraft.SpectralFFTL.SpectralWorkspace(4096)
    freqs = [(k - 1) * 48000.0 / 4096 for k in 1:(ws.n_rfft)]
    @test RR._factor_minphase_proto(h, 63, freqs, 48000.0, ws, (0.7, 0.85), nothing, RR._parse_qformat("Q1.23"))[2].mode == "zero_extraction"

    # Above 1024 taps the zeros are too close to the circle for the argument principle: the exact step-down is used
    long, lin = map(("minimum", "linear")) do policy
        compile_recipe(recipe("lp_long_$policy", "passband_edge = 0.30\nstopband_edge = 0.40", policy, "Q1.31"; n=1201), joinpath(tmp, "out_long_$policy"); render_plots=false)
    end
    exact = factor_minimum_phase_zero_extraction(lin.taps_q)
    @test exact.schur_cohn.status == :strictly_minimum_phase
    for w in range(0.0, Float64(π); length=300) # same |H| as the prototype
        @test abs(_abs_h(exact.taps, w) - _abs_h(lin.taps_q, w)) < 1e-9
    end
    # Rounding to Q1.31 moves some of its zeros out of the circle, so the recipe keeps a lifted factor, which costs little
    @test long.gate3["pd_lift_mode"] == "auto"
    @test 0.0 <= lin.gate3["stopband_atten_db"] - long.gate3["stopband_atten_db"] < 1.0
    @test long.schur_status == "strictly_minimum_phase"
    @test long.gate3["schur_cohn_max_k"] < 1.0

    narrow = "parametric_eq = [{kind = \"notch\", fc_hz = 1000.0, gain_db = 0.0, q = 30.0}]"
    # An even length keeps all its taps, and a lifted notch is reported as such
    even = map(n -> compile_recipe(recipe("lp_even_$n", "passband_edge = 0.30\nstopband_edge = 0.90", "minimum", "Q1.31"; n=n), joinpath(tmp, "out_even_$n"); render_plots=false), (63, 64, 65))
    @test length(even[2].taps_int) == 64
    even_lin = compile_recipe(recipe("lp_even_linear", "passband_edge = 0.30\nstopband_edge = 0.90", "linear", "Q1.31"; n=64), joinpath(tmp, "out_even_linear"); render_plots=false)
    @test isapprox(even[2].gate3["stopband_atten_db"], even_lin.gate3["stopband_atten_db"]; atol=0.01) # same |H| as the prototype of 64 taps
    @test even[2].gate3["stopband_atten_db"] > even[1].gate3["stopband_atten_db"]
    lifted = compile_recipe(recipe("nt_lift", replace(narrow, "30.0" => "2.0"), "minimum\"\npd_lift_db = -100.0 #", "Q1.31"), joinpath(tmp, "out_lift"); render_plots=false)
    @test lifted.gate3["pd_lift_mode"] == "explicit"
    @test any(contains("limits the notch depth"), lifted.gate3["solver_warnings"])

    # An even length, and a notch far narrower than the filter resolves: still an exact zero, never a boost, and a warning
    r = compile_recipe(recipe("nt_narrow", narrow, "minimum", "Q2.30"; n=256), joinpath(tmp, "out_narrow"); render_plots=false)
    @test length(r.taps_int) == 256
    @test r.gate3["notch_depth_db"][1] < -100.0
    @test maximum(_abs_h(r.taps_q, w) for w in range(0.0, Float64(π); length=1001)) < 1.05
    @test any(contains("taps are needed"), r.gate3["solver_warnings"])
end
