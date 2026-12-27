# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using PhaseCraft
using PhaseCraft.Spec
using PhaseCraft.SpectralFFTL
using PhaseCraft.Synthesis
using PhaseCraft.MCDM
using PhaseCraft.OptimizationMOO
using LinearAlgebra
using Random

function _measure_spectral_allocs(
    ws::SpectralWorkspace,
    H::Vector{ComplexF64},
    yr::Vector{Float64},
    xc::Vector{ComplexF64},
    yc::Vector{ComplexF64},
    gd::Vector{Float64},
    x::Vector{Float64},
    h64::Vector{Float64},
)
    rfft!(H, ws, x)
    irfft!(yr, ws, H)
    fft!(yc, ws, xc)
    ifft!(yc, ws, xc)
    dht!(ws.dht_buf, ws, x)
    eval_freq_response!(H, ws, x)
    group_delay_samples!(gd, ws, h64)
    a_rfft = @allocated rfft!(H, ws, x)
    a_irfft = @allocated irfft!(yr, ws, H)
    a_fft = @allocated fft!(yc, ws, xc)
    a_ifft = @allocated ifft!(yc, ws, xc)
    a_dht = @allocated dht!(ws.dht_buf, ws, x)
    a_eval = @allocated eval_freq_response!(H, ws, x)
    a_gd = @allocated group_delay_samples!(gd, ws, h64)
    return (a_rfft, a_irfft, a_fft, a_ifft, a_dht, a_eval, a_gd)
end

@testset "Core Spec, SpectralFFTL & Synthesis" begin
    @testset "Spec Contracts, TOML/JSON/CSV & Feasibility Validation" begin
        fr = synthetic_transducer_fr(48_000.0; n_points=256)
        @test length(fr.freqs_hz) == 256
        @test fr.phase_rad !== nothing

        tmp = mktempdir()
        csv_path = joinpath(tmp, "meas.csv")
        open(csv_path, "w") do io
            println(io, "freq_hz,mag_db,phase_rad")
            for i in eachindex(fr.freqs_hz)
                println(io, "$(fr.freqs_hz[i]),$(fr.mag_db[i]),$(fr.phase_rad[i])")
            end
        end
        fr2 = load_fr_csv(csv_path)
        @test maximum(abs.(fr2.mag_db .- fr.mag_db)) < 1e-12
        @test maximum(abs.(fr2.phase_rad .- fr.phase_rad)) < 1e-12

        toml_path = joinpath(tmp, "spec.toml")
        open(toml_path, "w") do io
            write(io, """
            name = "test_headphone_eq"

            [specification]
            fs_hz = 48000.0
            target = "harman"
            band_low_hz = 20.0
            band_high_hz = 20000.0
            max_erb_rms_error_db = 3.0
            min_stopband_atten_db = 30.0
            max_group_delay_ms = 6.0
            max_preringing_db = -20.0
            max_true_peak_dbtp = -1.0
            max_boost_db = 6.0
            max_cut_db = -12.0

            [specification.measurement]
            file = "meas.csv"

            [design]
            phase_classes = ["LINEAR", "MINIMUM_KOLMOGOROV", "MINIMUM_DHCT", "MIXED_KIRKEBY", "APODIZING"]
            n_min = 63
            n_max = 511
            seed = 20260401

            [design.eq_policy]
            smoothing_mode = "ERB"
            smoothing_fraction = 3.0
            fdw_cycles = 15.0
            kirkeby_beta_inband = 0.001
            kirkeby_beta_outband = 0.05
            ref_level_dbfs = -18.0
            headroom_db = 1.5

            [quantization]
            coeff_format = "Q1.23"
            """)
        end
        spec = load_spec_toml(toml_path)
        @test spec.name == "test_headphone_eq"
        @test spec.constraints.quantization == QUANT_Q1_23
        @test validate_spec(spec) === nothing
    end

    @testset "SpectralFFTL Zero-Alloc & BigFloat (>128-bit) Oracle Parity" begin
        ws = SpectralWorkspace(1024)
        rng = MersenneTwister(42)
        x = randn(rng, 1024)
        h64 = copy(x[1:64])
        H = Vector{ComplexF64}(undef, ws.n_rfft)
        yr = Vector{Float64}(undef, ws.n_fft)
        xc = ComplexF64.(x)
        yc = Vector{ComplexF64}(undef, ws.n_fft)
        gd = Vector{Float64}(undef, ws.n_rfft)
        a_rfft, a_irfft, a_fft, a_ifft, a_dht, a_eval, a_gd = _measure_spectral_allocs(ws, H, yr, xc, yc, gd, x, h64)
        @test a_rfft == 0
        @test a_irfft == 0
        @test a_fft == 0
        @test a_ifft == 0
        @test a_dht == 0
        @test a_eval == 0
        @test a_gd == 0

        oracle_fft = bigfloat_fft_oracle(x; bits=256)
        rel_err = norm(H .- ComplexF64.(oracle_fft[1:ws.n_rfft])) / norm(ComplexF64.(oracle_fft[1:ws.n_rfft]))
        @test rel_err < 1e-14
    end

    @testset "Kolmogorov FFT vs Purely Real DHCT vs BigFloat Oracle & Zero-FFT Simpson Oracle" begin
        M = 2048
        ws = SpectralWorkspace(M)
        mag_fn(w) = 1.0 + 0.45 * cos(w) + 0.15 * cos(2.0 * w)
        mag_rfft = Float64[mag_fn(2π * (k - 1) / M) for k in 1:ws.n_rfft]
        mag_full = Float64[mag_fn(2π * (k - 1) / M) for k in 1:M]

        N = 64
        h_kolm = synthesize_minphase_kolmogorov(mag_rfft, ws, N)
        h_dhct = synthesize_minphase_dhct(mag_rfft, ws, N)
        h_oracle_bf = bigfloat_kolmogorov_minphase_oracle(mag_full, N; bits=256)
        h_oracle_f64 = Float64.(h_oracle_bf)

        err_kolm_dhct = norm(h_kolm .- h_dhct) / norm(h_oracle_f64)
        err_kolm_bf = norm(h_kolm .- h_oracle_f64) / norm(h_oracle_f64)
        err_dhct_bf = norm(h_dhct .- h_oracle_f64) / norm(h_oracle_f64)
        @test err_kolm_dhct < 1e-13
        @test err_kolm_bf < 1e-13
        @test err_dhct_bf < 1e-13

        omegas = Float64[2π * (k - 1) / M for k in 1:ws.n_rfft]
        phi_simpson = kolmogorov_simpson_minphase_oracle(w -> log(mag_fn(w)), omegas; n_subdiv=512, n_harm=128)
        H_dhct = eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, h_dhct)
        phi_dhct = angle.(H_dhct)
        max_phase_err = maximum(abs.(angle.(cis.(phi_dhct .- phi_simpson))))
        @test max_phase_err < 1e-6

        status, max_k = certify_minphase_schur_cohn(h_dhct; bits=256)
        @test status == :strictly_minimum_phase
        @test max_k < 1.0
    end

    @testset "Apodizing at alpha = 0 is the minimum phase itself" begin
        zeros_inside = [1.0, 1.8, 0.81] # the first taps carry most of the energy, before the peak
        mag = [abs(evalpoly(cispi(-2k / 1024), zeros_inside)) for k in 0:512]
        h = PhaseCraft.Synthesis.synthesize_apodizing(mag, PhaseCraft.SpectralFFTL.SpectralWorkspace(1024), 33; alpha=0.0)
        @test h[1:3] ≈ zeros_inside atol = 0.01
    end
    # Near alpha = 1 the left window must still fall smoothly to its edge: a step of 1 - alpha there cost 7 dB
    let ws = PhaseCraft.SpectralFFTL.SpectralWorkspace(4096), mag = [k <= 513 ? 1.0 : 1e-6 for k in 1:2049]
        h = PhaseCraft.Synthesis.synthesize_apodizing(mag, ws, 127; alpha=0.95, kaiser_beta=12.0)
        H = PhaseCraft.SpectralFFTL.eval_freq_response!(zeros(ComplexF64, ws.n_rfft), ws, h)
        @test maximum(abs, @view H[700:end]) < 10^(-70 / 20)
    end

    @testset "All Phase Classes, Householder-QR WLS/IRLS & Quantization" begin
        fr = synthetic_transducer_fr(48_000.0; n_points=512)
        targ = FrequencyResponse(copy(fr.freqs_hz), harman_target_db(fr.freqs_hz))
        c = HardConstraints(48_000.0, 63, 511, 6.0, -20.0, 3.0, 30.0, -1.0, 20.0, 20_000.0, QUANT_Q1_23)
        eq = EQPolicy(SMOOTH_ERB, 3.0, 15.0, 6.0, -12.0, 1e-3, 5e-2, -18.0, 1.5)
        spec = FIRDesignSpec("synth_test", fr, targ, c, eq, [PHASE_LINEAR, PHASE_MINIMUM_KOLMOGOROV, PHASE_MINIMUM_DHCT, PHASE_MIXED_KIRKEBY, PHASE_APODIZING], UInt64(1234))

        ws = SpectralWorkspace(4096)
        res_lin_qr = synthesize_fir(spec, ws, PHASE_LINEAR, 127; use_wls_qr=true, irls_iters=2)
        @test res_lin_qr.n_taps == 127
        @test maximum(abs.(res_lin_qr.taps .- reverse(res_lin_qr.taps))) < 1e-13

        res_mp = synthesize_fir(spec, ws, PHASE_MINIMUM_DHCT, 255)
        res_lin = synthesize_fir(spec, ws, PHASE_LINEAR, 255)
        res_mix = synthesize_fir(spec, ws, PHASE_MIXED_KIRKEBY, 255; phase_alpha=0.25)
        res_apo = synthesize_fir(spec, ws, PHASE_APODIZING, 255; phase_alpha=0.15)

        @test compute_preringing_db(res_mp.taps) <= -80.0
        @test compute_preringing_db(res_apo.taps) < compute_preringing_db(res_lin.taps)
        @test length(res_mix.taps) == 255

        q23 = quantize_taps(res_mp.taps, QUANT_Q1_23)
        q31 = quantize_taps(res_mp.taps, QUANT_Q1_31)
        @test maximum(abs.(q23 .- res_mp.taps)) < 1e-6
        @test maximum(abs.(q31 .- res_mp.taps)) < 1e-9
        sat = quantize_taps([1.5, -1.5], QUANT_Q1_23)
        @test sat[1] > 0.9999 && sat[2] == -1.0
    end
end
