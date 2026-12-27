# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using TOML
using PhaseCraft
using PhaseCraft.Contracts: ProductionExportBlockedError
using PhaseCraft.FilipRemez
using PhaseCraft.AutoPlanner: SOLVER_ORDER_BUDGETS, plan_solver_budget
using PhaseCraft.RecipeRunner: normalize_recipe, check_recipe, compile_recipe

function _dtft_mag(h::Vector{Float64}, w::Float64)::Float64
    re, im = 0.0, 0.0
    @inbounds for n in eachindex(h)
        s, c = sincos(-w * (n - 1))
        re += h[n] * c
        im += h[n] * s
    end
    return hypot(re, im)
end

function _dtft(h::Vector{Float64}, w::Float64)::ComplexF64
    acc = zero(ComplexF64)
    @inbounds for n in eachindex(h)
        acc += h[n] * cis(-w * (n - 1))
    end
    return acc
end

@testset "FilipRemez Types I-IV/HPF, [specification.phase] Policies & AutoPlanner Budgets" begin
    @testset "FilipRemez Types I-IV: HPF, BSF, Multiband, Diff & Hilbert" begin
        # 1. Classic Type-I HPF
        r_hp = design_remez_highpass(65, 0.25 * π, 0.35 * π)
        @test r_hp.filter_type == :type1
        @test length(r_hp.taps_f64) == 65
        @test maximum(abs.(r_hp.taps_f64 .- reverse(r_hp.taps_f64))) < 1e-13
        @test abs(_dtft_mag(r_hp.taps_f64, Float64(π)) - 1.0) < 0.02
        @test 20.0 * log10(max(_dtft_mag(r_hp.taps_f64, 0.0), 1e-15)) < -50.0
        @test r_hp.leveling_gap < 1e-3

        # 2. Aggressive audio HPF (25->45 Hz @ 48 kHz: Δω=0.00262 rad, converges cleanly in Float64)
        #    + ultra-narrow HPF (15->28 Hz @ 48 kHz: Δω=0.00170 < 2e-3 rad, triggers auto BigFloat)
        fs = 48_000.0
        ws_a = 2π * 25.0 / fs
        wp_a = 2π * 45.0 / fs
        r_audio = design_remez_highpass(257, ws_a, wp_a)
        @test r_audio.filter_type == :type1
        @test all(isfinite, r_audio.taps_f64)
        @test r_audio.precision_bits >= 53 && r_audio.leveling_gap <= 1e-3
        @test _dtft_mag(r_audio.taps_f64, 0.0) < _dtft_mag(r_audio.taps_f64, Float64(π))

        # Trigger condition min_transition_rad < 2e-3 explicitly (15 -> 28 Hz @ 48 kHz: 0.00170 rad)
        r_narrow = design_remez_highpass(129, 2π * 15.0 / fs, 2π * 28.0 / fs)
        @test r_narrow.precision_bits >= 128
        @test all(isfinite, r_narrow.taps_f64)

        # High-order audio HPF (N=1025, 25 -> 45 Hz @ 48 kHz): previously stalled at gap=0.8026 (56.42s)
        t_hp1025 = @elapsed r_hp1025 = design_remez_highpass(1025, ws_a, wp_a)
        @test r_hp1025.filter_type == :type1 && length(r_hp1025.taps_f64) == 1025
        @test all(isfinite, r_hp1025.taps_f64)
        @test r_hp1025.leveling_gap <= 1e-2
        @test r_hp1025.delta < 0.25
        @test abs(abs(_dtft_mag(r_hp1025.taps_f64, Float64(π)) - 1.0) - r_hp1025.delta) < 1e-3
        @test _dtft_mag(r_hp1025.taps_f64, 0.0) < _dtft_mag(r_hp1025.taps_f64, Float64(π))
        @info "FilipRemez HPF N=1025 (25->45 Hz @ 48 kHz)" gap=r_hp1025.leveling_gap bits=r_hp1025.precision_bits iters=r_hp1025.iterations used_single=r_hp1025.used_single_exchange elapsed_s=round(t_hp1025; digits=2)

        # Ultra-narrow HPF N=257 (15 -> 28 Hz @ 48 kHz) confirming BigFloat(128) auto-promotion and clean convergence
        t_hp257n = @elapsed r_hp257n = design_remez_highpass(257, 2π * 15.0 / fs, 2π * 28.0 / fs)
        @test r_hp257n.precision_bits >= 128
        @test all(isfinite, r_hp257n.taps_f64)
        @test r_hp257n.leveling_gap <= 1e-2
        @info "FilipRemez ultra-narrow HPF N=257 (15->28 Hz @ 48 kHz)" gap=r_hp257n.leveling_gap bits=r_hp257n.precision_bits iters=r_hp257n.iterations used_single=r_hp257n.used_single_exchange elapsed_s=round(t_hp257n; digits=2)

        # Deep stopband: the exchange must keep small lobes that sit beside much larger ones of opposite sign
        r_deep = design_remez_lowpass(255, 0.26 * π, 0.34 * π)
        @test r_deep.leveling_gap <= 1e-6 && !r_deep.used_single_exchange
        @test _dtft_mag(r_deep.taps_f64, 0.34 * π) <= 1.001 * r_deep.delta

        # A free transition band with a gain of thousands: delta must hold for the coefficients, not only for the exchange
        r_asym = design_remez_bandpass(255, 0.20π, 0.22π, 0.45π, 0.55π; w_s1=10.0, w_p=1.0, w_s2=100.0)
        @test maximum(w -> 100.0 * _dtft_mag(r_asym.taps_f64, w), range(0.55π, π; length=4001)) <= 1.01 * r_asym.delta

        # A peak between the band edge and the next grid point must not escape the exchange (it was 2.5 percent above delta)
        r_edge = design_filip_remez(61, [RemezBand(0.0, 0.1π, 1.0, 1.0), RemezBand(0.2π, 0.3π, 0.0, 1.0), RemezBand(0.5π, Float64(π), 1.0, 1.0)])
        @test maximum(w -> abs(_dtft_mag(r_edge.taps_f64, w) - 1.0), range(0.5π, 0.51π; length=2001)) <= 1.0001 * r_edge.delta
        # Taps of 1e21 in a free transition band cannot hold the error in Float64, and an exchange cut short is not a design
        wild = [RemezBand(0.0, 0.05π, 1.0, 1.0), RemezBand(0.6π, 0.62π, 0.0, 1.0), RemezBand(0.63π, Float64(π), 1.0, 1.0)]
        @test_throws "Float64 taps cannot hold it" design_filip_remez(101, wild)
        @test_throws "did not converge" design_remez_lowpass(65, 0.2π, 0.25π; precision_bits=256, max_iter=1)

        # The rounding level follows the target, so a target can be scaled at will
        scaled(g) = design_filip_remez(221, [RemezBand(0.0, 0.2π, g, 1.0), RemezBand(0.4π, Float64(π), 0.0, 1.0)]).taps_f64
        @test all(g -> isapprox(scaled(g), g .* scaled(1.0); rtol=1e-9), (1e4, 1e-15))

        # 3. Fail-closed Type-II parity rejection & auto_adjust_parity promotion (HPF & BSF)
        @test_throws ArgumentError design_remez_highpass(64, 0.25 * π, 0.35 * π)
        @test_throws ArgumentError design_remez_bandstop(64, 0.20 * π, 0.30 * π, 0.50 * π, 0.60 * π)
        r_hp_adj = design_remez_highpass(64, 0.25 * π, 0.35 * π; auto_adjust_parity=true)
        @test r_hp_adj.filter_type == :type1 && length(r_hp_adj.taps_f64) == 65
        r_bs_adj = design_remez_bandstop(64, 0.20 * π, 0.30 * π, 0.50 * π, 0.60 * π; auto_adjust_parity=true)
        @test r_bs_adj.filter_type == :type1 && length(r_bs_adj.taps_f64) == 65

        # 4. BSF Type I
        r_bs = design_remez_bandstop(65, 0.20 * π, 0.30 * π, 0.50 * π, 0.60 * π)
        @test r_bs.filter_type == :type1
        @test abs(_dtft_mag(r_bs.taps_f64, 0.0) - 1.0) < 0.05
        @test abs(_dtft_mag(r_bs.taps_f64, Float64(π)) - 1.0) < 0.05
        @test 20.0 * log10(max(_dtft_mag(r_bs.taps_f64, 0.40 * π), 1e-15)) < -35.0

        # 5. Multiband Type I (3 bands)
        r_mb = design_remez_multiband(65, [0.0, 0.2π, 0.3π, 0.5π, 0.6π, π], [0.0, 1.0, 0.0], [1.0, 1.0, 1.0])
        @test r_mb.filter_type == :type1 && all(isfinite, r_mb.taps_f64)
        @test abs(_dtft_mag(r_mb.taps_f64, 0.4π) - 1.0) < 0.05
        @test _dtft_mag(r_mb.taps_f64, 0.1π) < 0.08 && _dtft_mag(r_mb.taps_f64, 0.8π) < 0.08

        # 6. Full-band Differentiator Type IV (H_d = j * w * e^{-j w (N-1)/2})
        r_diff = design_remez_differentiator(32; w_lo=0.0, w_hi=π, slope=1.0, weight_mode=:uniform)
        @test r_diff.filter_type == :type4
        @test maximum(abs.(r_diff.taps_f64 .+ reverse(r_diff.taps_f64))) < 1e-13
        diff_errs = [abs(_dtft(r_diff.taps_f64, w) - im * w * cis(-w * 15.5)) for w in range(0.05π, 0.95π; length=64)]
        @test maximum(diff_errs) < 0.05

        # 7. Hilbert Type III (band-limited) and Type IV (wideband up to Nyquist)
        r_hil3 = design_remez_hilbert(31, 0.08 * π, 0.92 * π; sign=-1.0)
        @test r_hil3.filter_type == :type3
        @test maximum(abs.(r_hil3.taps_f64 .+ reverse(r_hil3.taps_f64))) < 1e-13
        h3_errs = [abs(_dtft(r_hil3.taps_f64, w) - (-im) * cis(-w * 15.0)) for w in range(0.10π, 0.90π; length=64)]
        @test maximum(h3_errs) < 0.08

        r_hil4 = design_remez_hilbert(32, 0.08 * π, Float64(π); sign=-1.0)
        @test r_hil4.filter_type == :type4
        h4_errs = [abs(_dtft(r_hil4.taps_f64, w) - (-im) * cis(-w * 15.5)) for w in range(0.10π, 0.98π; length=64)]
        @test maximum(h4_errs) < 0.08
    end

    @testset "FilipRemez keeps a ripple below Float64 resolution" begin
        for (n, wp, ws) in ((31, 0.01, 0.9), (255, 0.2, 0.5))
            h = PhaseCraft.FilipRemez.design_remez_lowpass(n, wp * π, ws * π).taps_f64
            @test maximum(w -> abs(sum(h[k] * cis(-w * (k - 1)) for k in 1:n)), range(ws * π, π; length=500)) < 1e-12
        end
        @test design_filip_remez(11, [RemezBand(0.0, Float64(π), 1.0, 1.0)]).taps_f64 ≈ [zeros(5); 1.0; zeros(5)]
    end

    @testset "[specification.phase] Policies via FIR_SYNTHESIS (incl. Operator C & natural)" begin
        tmp = mktempdir()
        results = Dict{String, Any}()
        policies = ["linear", "minimum", "maximum", "natural", "mixed_tfs", "apodizing", "low_delay"]
        for pol in policies
            rec_path = joinpath(tmp, "phase_$(pol).toml")
            out_dir = joinpath(tmp, "out_$(pol)")
            extra = if pol == "mixed_tfs"
                "tfs_transition_hz = [1500.0, 4000.0]\nblend_alpha = 0.85\n"
            elseif pol == "apodizing"
                "apodizing_rolloff = 0.25\n"
            else
                ""
            end
            open(rec_path, "w") do io
                write(io, """
                schemaVersion = "0.3.0"
                name = "ph_$(pol)"
                workflow = "FIR_SYNTHESIS"

                [specification]
                fs_hz = 48000.0
                passband_edge = 0.25
                stopband_edge = 0.40
                $(pol == "low_delay" ? "target_delay_samples = 24.0" : "")

                [specification.phase]
                policy = "$(pol)"
                $(extra)

                [design]
                n_taps = 127

                [quantization]
                coeff_format = "Q1.23"

                [export]
                targets = ["manifest", "wav"]
                """)
            end
            @test check_recipe(rec_path)["specification"]["phase"]["policy"] == pol
            results[pol] = compile_recipe(rec_path, out_dir; render_plots=false)
            r = results[pol]
            @test r.workflow == "FIR_SYNTHESIS"
            if !occursin("parametric_eq", read(rec_path, String)) # drawn edges: the ripple is that of the taps, not a distance to the prototype
                taps = Float64.(r.manifest["payload"]["banks"][1]["tapsInt"]) ./ 2.0^23
                pass = 20 .* log10.(_dtft_mag.(Ref(taps), range(0.0, 0.25π; length=801)))
                @test r.gate3["pb_mag_max_err_db"] ≈ maximum(abs, pass) rtol = 0.05
            end
            @test r.phase_policy == pol
            @test pol == "low_delay" || (abs(sum(r.taps_q) - 1.0) < 1e-3 && r.gate3["stopband_atten_db"] > 60.0) # no policy loses level
            @test isfile(r.manifest_path) && isfile(r.report_path)
            @test r.gate3["pb_mag_rms_err_db"] < 1.0
        end

        @test results["minimum"].schur_status == "strictly_minimum_phase"
        @test results["maximum"].schur_status == "strictly_minimum_phase"
        @test results["natural"].schur_status == "strictly_minimum_phase"
        @test results["mixed_tfs"].gate3["operator_c_max_unit_dev"] < 1e-13
        pr_lin = results["linear"].gate3["preringing_osc_db"]
        @test results["minimum"].gate3["preringing_osc_db"] < pr_lin - 10.0
        @test results["natural"].gate3["preringing_osc_db"] < pr_lin - 10.0
        @test results["mixed_tfs"].gate3["preringing_osc_db"] < pr_lin - 5.0
        @test abs(results["low_delay"].gate3["gd_mean_samples"] - 24.0) < 1.0

        # natural policy with explicit reference_iir_prototype
        rec_iir = joinpath(tmp, "phase_natural_iir.toml")
        open(rec_iir, "w") do io
            write(io, """
            schemaVersion = "0.3.0"
            name = "ph_nat_iir"
            workflow = "FIR_SYNTHESIS"

            [specification]
            fs_hz = 48000.0

            [specification.phase]
            policy = "natural"
            blend_alpha = 1.0

            [specification.phase.reference_iir_prototype]
            family = "butterworth"
            pass_type = "low_pass"
            order = 4
            fc_hz = 6000.0

            [design]
            n_taps = 127

            [export]
            targets = ["manifest", "wav"]
            """)
        end
        @test check_recipe(rec_iir)["specification"]["phase"]["reference_iir_prototype"]["family"] == "butterworth"
        r_nat_iir = compile_recipe(rec_iir, joinpath(tmp, "out_nat_iir"); render_plots=false)
        @test r_nat_iir.gate3["operator_c_max_unit_dev"] < 1e-13
        @test r_nat_iir.gate3["pb_mag_rms_err_db"] < 2.0

        # Deep stopband (-149 dB FilipRemez prototype) adaptive pd_lift_db (no silent -100 dB floor) for minimum & natural
        for deep_pol in ("minimum", "natural")
            rec_deep = joinpath(tmp, "phase_deep_$(deep_pol).toml")
            open(rec_deep, "w") do io
                write(io, """
                schemaVersion = "0.3.0"
                name = "ph_deep_$(deep_pol)"
                workflow = "FIR_SYNTHESIS"

                [specification]
                fs_hz = 48000.0
                passband_edge = 0.25
                stopband_edge = 0.40
                min_stopband_atten_db = 140.0

                [specification.phase]
                policy = "$(deep_pol)"

                [design]
                method = "remez"
                n_taps = 127

                [quantization]
                coeff_format = "Q1.31"

                [export]
                targets = ["manifest", "wav"]
                """)
            end
            @test check_recipe(rec_deep)["specification"]["phase"]["policy"] == deep_pol
            r_deep = compile_recipe(rec_deep, joinpath(tmp, "out_deep_$(deep_pol)"); render_plots=false)
            # Which of the two factorizations survives Q1.31 depends on the last bits of the taps, so on the CPU; the result does not
            @test r_deep.gate3["pd_lift_mode"] in ("zero_extraction", "auto")
            @test r_deep.gate3["stopband_atten_db"] >= 140.0
            @test r_deep.schur_status == "strictly_minimum_phase"
            @info "Deep -149 dB minimum phase ($deep_pol)" mode=r_deep.gate3["pd_lift_mode"] stopband_atten_db=r_deep.gate3["stopband_atten_db"] schur_max_k=r_deep.gate3["schur_cohn_max_k"]
        end

        # The adaptive lift itself, without the extraction in front of it
        h_deep = design_remez_lowpass(127, 0.25π, 0.40π; target_stopband_db=140.0).taps_f64
        ws_deep = PhaseCraft.SpectralFFTL.SpectralWorkspace(4096)
        f_deep = [(k - 1) * 48000.0 / 4096 for k in 1:(ws_deep.n_rfft)]
        _, lift_deep, mode_deep, sc_deep = PhaseCraft.RecipeRunner._factor_pd_adaptive(h_deep, 127, f_deep, 48000.0, ws_deep, (0.25π, 0.40π), nothing)
        @test mode_deep == "auto"
        @test lift_deep < -120.0
        @test sc_deep.status == :strictly_minimum_phase

        # Explicit pd_lift_db override (valid, fail-closed ExportGate mismatch, & invalid extreme)
        rec_ov = joinpath(tmp, "phase_ov.toml")
        open(rec_ov, "w") do io
            write(io, """
            schemaVersion = "0.3.0"
            name = "ph_pd_ov"
            workflow = "FIR_SYNTHESIS"

            [specification]
            fs_hz = 48000.0
            passband_edge = 0.25
            stopband_edge = 0.40
            min_stopband_atten_db = 120.0

            [specification.phase]
            policy = "minimum"
            pd_lift_db = -125.0

            [design]
            method = "remez"
            n_taps = 127

            [quantization]
            coeff_format = "Q1.31"

            [export]
            targets = ["manifest"]
            """)
        end
        @test check_recipe(rec_ov)["specification"]["phase"]["pd_lift_db"] == -125.0
        r_ov = compile_recipe(rec_ov, joinpath(tmp, "out_pd_ov"); render_plots=false)
        @test r_ov.gate3["pd_lift_mode"] == "explicit"
        @test r_ov.gate3["effective_pd_lift_db"] == -125.0
        @test r_ov.schur_status == "strictly_minimum_phase"

        # Fail-closed ExportGate: pd_lift_db = -125 dB floors stopband at ~124.5 dB, cannot satisfy 140 dB
        rec_ov_blocked = joinpath(tmp, "phase_ov_blocked.toml")
        out_ov_blocked = joinpath(tmp, "out_pd_ov_blocked")
        open(rec_ov_blocked, "w") do io
            write(io, """
            schemaVersion = "0.3.0"
            name = "ph_pd_ov_blocked"
            workflow = "FIR_SYNTHESIS"

            [specification]
            fs_hz = 48000.0
            passband_edge = 0.25
            stopband_edge = 0.40
            min_stopband_atten_db = 140.0

            [specification.phase]
            policy = "minimum"
            pd_lift_db = -125.0

            [design]
            method = "remez"
            n_taps = 127

            [quantization]
            coeff_format = "Q1.31"

            [export]
            targets = ["manifest"]
            """)
        end
        @test check_recipe(rec_ov_blocked)["specification"]["phase"]["pd_lift_db"] == -125.0
        @test_throws ProductionExportBlockedError compile_recipe(rec_ov_blocked, out_ov_blocked; render_plots=false)
        @test !isdir(out_ov_blocked) || isempty(readdir(out_ov_blocked))

        # Fail-closed explicit override when unit-circle equiripple factorization fails Schur-Cohn
        rec_bad_ov = joinpath(tmp, "phase_bad_ov.toml")
        open(rec_bad_ov, "w") do io
            write(io, """
            schemaVersion = "0.3.0"
            name = "ph_pd_bad"
            workflow = "FIR_SYNTHESIS"

            [specification]
            fs_hz = 48000.0
            passband_edge = 0.25
            stopband_edge = 0.40
            min_stopband_atten_db = 140.0

            [specification.phase]
            policy = "minimum"
            pd_lift_db = -260.0

            [design]
            method = "remez"
            n_taps = 127

            [quantization]
            coeff_format = "Q1.31"
            """)
        end
        @test check_recipe(rec_bad_ov)["specification"]["phase"]["pd_lift_db"] == -260.0
        @test_throws ArgumentError compile_recipe(rec_bad_ov, joinpath(tmp, "out_pd_bad"); render_plots=false)
    end

    @testset "Filter length limits of each method" begin
        budget(method, n) = plan_solver_budget(method, n).resolved_method
        @test budget("convex_socp", 1_025) == "convex_socp"
        @test budget("wls_qr", 4_097) == "wls_qr"
        @test budget("remez", 4_097) == "remez"
        @test budget("adjoint_grad", 16_385) == "adjoint_grad"
        @test budget("adjoint_grad", 65_536) == "adjoint_grad"

        p_rem_warn = plan_solver_budget("remez", 12_001)
        @test p_rem_warn.band == :explicit_warn && !isempty(p_rem_warn.warnings)

        p_milp = plan_solver_budget("milp", 151)
        @test p_milp.band == :explicit_warn && p_milp.time_limit_s == 60.0
        @test p_milp.fallback_method == "convex_lp+csd_local_search"

        # Auto routing above thresholds
        @test_throws r"refuses n_taps" plan_solver_budget("auto", 4_098; low_delay=true)
        @test plan_solver_budget("auto", 513; low_delay=true).resolved_method == "convex_socp"
        @test plan_solver_budget("auto", 4_097).resolved_method == "adjoint_grad"

        # Physical OOM guard on kyp_sdp > 320 unlocked by allow_large_order = true
        @test_throws ArgumentError plan_solver_budget("kyp_sdp", 321)
        p_kyp_ov = plan_solver_budget("kyp_sdp", 321; allow_large_order=true)
        @test p_kyp_ov.resolved_method == "kyp_sdp" && p_kyp_ov.band == :override
        @test !isempty(p_kyp_ov.warnings)

        # RecipeNormalizer propagates allow_large_order and warnings
        n_ok = normalize_recipe(Dict{String, Any}(
            "schemaVersion" => "0.3.0", "name" => "kyp_ov", "workflow" => "FIR_SYNTHESIS",
            "design" => Dict{String, Any}("n_taps" => 321, "method" => "kyp_sdp", "allow_large_order" => true),
            "specification" => Dict{String, Any}("passband_edge" => 0.2, "stopband_edge" => 0.3),
        ))
        @test n_ok["design"]["resolved_method"] == "kyp_sdp"
        @test n_ok["design"]["budget_band"] == "override"
        @test !isempty(n_ok["design"]["warnings"])
    end
end
