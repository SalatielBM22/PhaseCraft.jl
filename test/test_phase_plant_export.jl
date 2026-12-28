# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using LinearAlgebra
using Random
using JSON3
using WAV
using PhaseCraft
using PhaseCraft.Spec
using PhaseCraft.SpectralFFTL
using PhaseCraft.Contracts
using PhaseCraft.PhaseEngine
using PhaseCraft.AcousticImporters: MeasurementRecord
using PhaseCraft.FilipRemez: RemezBand, design_filip_remez
using PhaseCraft.PlantValidation
using PhaseCraft.ExportGate

@testset "PhaseEngine + Operator C + PlantValidation + ExportGate" begin

    @testset "Contracts: SHA-256 & CRC32 determinism" begin
        h1 = [0.5, -0.0, 0.25, -0.125]
        h2 = [0.5, +0.0, 0.25, -0.125]
        @test coefficients_fingerprint_sha256(h1) == coefficients_fingerprint_sha256(h2)
        @test length(coefficients_fingerprint_sha256(h1)) == 64
        @test coefficients_crc32(h1) == coefficients_crc32(h2)
        h3 = copy(h1); h3[3] += 1e-12
        @test coefficients_fingerprint_sha256(h1) != coefficients_fingerprint_sha256(h3)
    end

    @testset "PhaseEngine: Schur-Cohn 256-bit Certification" begin
        # Strictly minimum-phase polynomial: (1 - 0.6 z^-1)(1 - 0.5 z^-1) = 1 - 1.1 z^-1 + 0.3 z^-2
        h_min = [1.0, -1.1, 0.3]
        sc_min = certify_schur_cohn(h_min; bits=256)
        @test sc_min.status == :strictly_minimum_phase
        @test sc_min.max_reflection_coeff < 1.0
        @test sc_min.min_margin > 0.0

        # Non-minimum-phase (time reversed -> maximum phase)
        h_max = reverse(h_min)
        sc_max = certify_schur_cohn(h_max; bits=256)
        @test sc_max.status == :non_minimum_phase

        # Leading zero -> explicit delay, rejected as minimum phase
        sc_z = certify_schur_cohn([0.0, 1.0, -0.5]; bits=256)
        @test sc_z.status == :leading_zero
    end

    @testset "PhaseEngine: A9 Minimum-Phase Matrix (Pei-Lin, Mian-Nainer, Orchard-Willson PD)" begin
        # Symmetric Type-I linear-phase prototype (raised-cosine windowed sinc, N = 31)
        N = 31
        M = (N - 1) >> 1
        fc = 0.22
        h_lin = [
            begin
                n = i - 1 - M
                val = n == 0 ? 2.0 * fc : sin(2π * fc * n) / (π * n)
                w = 0.54 - 0.46 * cos(2π * (i - 1) / (N - 1))
                val * w
            end for i in 1:N
        ]
        # Build non-negative power polynomial p = h_lin * rev(h_lin)
        p_auto = zeros(Float64, 2N - 1)
        for k in 0:(N - 1)
            s = sum(h_lin[i] * h_lin[i + k] for i in 1:(N - k))
            p_auto[N + k] = s
            p_auto[N - k] = s
        end

        res_pl = factor_minimum_phase_pei_lin(h_lin; certify_bits=256)
        @test length(res_pl.taps) == N
        @test res_pl.method_used == MP_REAL_CEPSTRUM_PEI_LIN
        @test res_pl.autocorr_rel_residual < 1e-3

        res_mn = factor_minimum_phase_mian_nainer(p_auto; certify_bits=256)
        @test length(res_mn.taps) == N
        @test res_mn.method_used == MP_MIAN_NAINER_OFFCIRCLE
        @test res_mn.autocorr_rel_residual < 1e-6

        res_ow = factor_minimum_phase_orchard_willson(p_auto; gamma_eps=1e-6, certify_bits=256)
        @test length(res_ow.taps) == N
        @test res_ow.method_used == MP_ORCHARD_WILLSON_PD
        @test res_ow.schur_cohn.status == :strictly_minimum_phase
        @test res_ow.lifted_rel_residual < 1e-10
        @test res_ow.autocorr_rel_residual < 1e-5 # measured against unlifted p_auto; lift is O(gamma_eps)
        @test res_ow.regularization_gamma > 0.0

        # F09 regression: N = 129 (no Q=min(2N,128) BoundsError) and relative gamma_eps scaling
        N129 = 129
        M129 = (N129 - 1) >> 1
        h129 = Float64[(i - 1 == M129 ? 2.0 * 0.2 : sin(2π * 0.2 * (i - 1 - M129)) / (π * (i - 1 - M129))) *
            (0.54 - 0.46 * cos(2π * (i - 1) / (N129 - 1))) for i in 1:N129]
        p129 = PhaseEngine._full_autocorrelation(h129)
        res_129 = factor_minimum_phase_orchard_willson(p129; gamma_eps=1e-6, certify_bits=256)
        @test length(res_129.taps) == N129
        @test res_129.schur_cohn.status == :strictly_minimum_phase
        @test res_129.lifted_rel_residual < 1e-10

        p_tiny = p_auto .* 1e-8
        res_tiny = factor_minimum_phase_orchard_willson(p_tiny; gamma_eps=1e-6, certify_bits=256)
        @test res_tiny.schur_cohn.status == :strictly_minimum_phase
        @test isapprox(res_tiny.regularization_gamma, res_ow.regularization_gamma * 1e-8; rtol=1e-6)

        res_auto = factor_minimum_phase_a9(h_lin; method=MP_AUTO_A9, certify_bits=256)
        @test res_auto.schur_cohn.status == :strictly_minimum_phase
        @test res_auto.autocorr_rel_residual < 1e-6

        # Verify magnitude preservation (NO DC normalization assumption -> test with HPF-like zero-DC filter too)
        h_hpf = copy(h_lin)
        h_hpf .= -h_hpf
        h_hpf[M + 1] += 1.0
        res_hpf = factor_minimum_phase_a9(h_hpf; method=MP_AUTO_A9, certify_bits=256)
        @test all(isfinite, res_hpf.taps)
        @test res_hpf.schur_cohn.status == :strictly_minimum_phase
    end

    @testset "PhaseEngine: Orchard-Willson converges to the minimum-phase factor" begin
        # Zero-phase lowpass of 2n - 1 taps, used as a power spectrum: its stopband ripple dips below zero, also between FFT bins
        lowpass(n, wp, ws, weight=50.0) =
            design_filip_remez(2n - 1, [RemezBand(0.0, wp * π, 1.0, 1.0), RemezBand(ws * π, 1.0 * π, 0.0, weight)]).taps_f64
        # First half of the 25-tap filter in Table 2 of Olivier & Barnard (2022)
        half = [-0.00033409853951949, -0.002489549410806, -0.007656350824928, -0.011354989160955, -0.002981767473881,
            0.018180581093311, 0.026333770707396, -0.008295888670961, -0.062043244763120, -0.047371546549295,
            0.095349066618093, 0.295504051520742, 0.391016383693520]
        published = [half; reverse(half[1:12])]
        equiripple = design_filip_remez(63, [RemezBand(0.0, 0.20π, 1.0, 1.0), RemezBand(0.28π, 1.0 * π, 0.0, 50.0)]).taps_f64
        spectra = [
            "Olivier-Barnard, 25 taps" => published,
            "double zeros on the unit circle, N = 63" => PhaseEngine._full_autocorrelation(equiripple),
            ("N = $n, $(wp)pi to $(ws)pi" => lowpass(n, wp, ws) for (n, wp, ws) in (
                (25, 0.20, 0.28), (63, 0.20, 0.28), (63, 0.30, 0.40), (63, 0.30, 0.32),
                (127, 0.20, 0.24), (127, 0.30, 0.32), (255, 0.20, 0.24), (255, 0.30, 0.32)))...,
            # Here the FFT grid misses the lowest valley by more than 1e-5 r_0, ten times the default margin
            "N = 63, 0.25pi to 0.28pi, valley between bins" => lowpass(63, 0.25, 0.28, 1.0),
        ]
        @testset "$name, gamma_eps = $gamma_eps" for (name, p) in spectra, gamma_eps in (1e-6, 1e-8, 1e-10)
            res = factor_minimum_phase_orchard_willson(p; gamma_eps=gamma_eps)
            @test res.schur_cohn.status == :strictly_minimum_phase
            @test res.lifted_rel_residual < 1e-12
        end

        # A factor that is not reached is an error, never a result with a poor residual
        @test_throws ErrorException factor_minimum_phase_orchard_willson(published; gamma_eps=1e-8, max_iter=1)
        for gamma_eps in (0.0, -1e-6, NaN)
            @test_throws ArgumentError factor_minimum_phase_orchard_willson(published; gamma_eps=gamma_eps)
        end
        @test_throws ArgumentError factor_minimum_phase_orchard_willson([0.1, NaN, 0.1])
        @test_throws ArgumentError factor_minimum_phase_orchard_willson([0.1, 0.0, 0.1])
        # 1 + 1.8 cos(w) is -0.8 at w = pi: no factor exists, and the recursion must say so
        @test PhaseEngine._min_power_spectrum([1.0, 0.9]) ≈ -0.8
        # 1 + T_127 of a stretched cosine: its first zero lies at 0.6 of a bin, and w = 0 is a local maximum
        M, w0 = 127, 0.6 * 2π / 4096
        a = (1 + cos(π / M)) / (1 + cos(w0))
        R(w) = 1 + cos(M * acos(clamp(a * cos(w) + a - 1, -1.0, 1.0)))
        r = [sum(R(2π * j / 512) * cos(2π * j * k / 512) for j in 0:511) / 512 for k in 0:M]
        @test minimum(r[1] + 2sum(r[k + 1] * cos(2π * i * k / 4096) for k in 1:M) for i in 0:2) > 1e-6 * r[1]
        @test abs(PhaseEngine._min_power_spectrum(r)) < 1e-10 * r[1]
        @test abs(PhaseEngine._min_power_spectrum(r .* (-1.0) .^ (0:M))) < 1e-10 * r[1] # the same valley next to w = pi
        @test_throws ErrorException PhaseEngine._toeplitz_cholesky_row([1.0, 0.9], 16)
    end

    @testset "PhaseEngine: Natural Phase & Operator C Canonical Invariants" begin
        fs = 48_000.0
        n_bins = 257
        freqs = Float64[(k - 1) * fs / 512 for k in 1:n_bins]

        phi_ref = zeros(Float64, n_bins)
        phi_ana = [-0.35 * sin(2π * f / fs) for f in freqs]
        # Validity: mark DC and last 2 bins as NUM_UNDEFINED / NUM_FLOOR
        val = fill(NUM_VALID, n_bins)
        val[1] = NUM_UNDEFINED
        val[end] = NUM_FLOOR

        # Distinct confidence (0.4) vs alpha (0.85) -> confidence != alpha invariant
        item_a = PhaseEvidenceItem(
            "measured_excess",
            EVIDENCE_MEASURED,
            phi_ref,
            phi_ana;
            alpha=0.85,
            confidence=0.40,
            validity=val,
        )
        item_b = PhaseEvidenceItem(
            "measured_excess_diff_conf",
            EVIDENCE_MEASURED,
            phi_ref,
            phi_ana;
            alpha=0.85,
            confidence=0.95,
            validity=val,
        )

        op_a = compute_operator_c(freqs, fs, [item_a])
        op_b = compute_operator_c(freqs, fs, [item_b])

        # Invariant 1: |H_C(w)| == 1 everywhere
        @test op_a.max_unit_mag_dev < 1e-14
        @test all(z -> abs(abs(z) - 1.0) < 1e-14, op_a.h_c)

        # Invariant 2: confidence != alpha (changing confidence never alters C_E)
        @test op_a.c_e_rad == op_b.c_e_rad

        # Invariant 3: non-VALID bins contribute exactly 0
        @test op_a.c_e_rad[1] == 0.0
        @test op_a.c_e_rad[end] == 0.0

        # Invariant 4: REF_FRAME_OBSERVED requires explicit bulk_delay_samples
        @test_throws ArgumentError PhaseEvidenceItem(
            "missing_delay",
            EVIDENCE_MEASURED,
            phi_ref,
            phi_ana;
            reference_frame=REF_FRAME_OBSERVED,
        )
        d_bulk = 12.5
        phi_obs = [phi_ana[i] - (2π * freqs[i] / fs) * d_bulk for i in 1:n_bins]
        item_obs = PhaseEvidenceItem(
            "obs_with_delay",
            EVIDENCE_MEASURED,
            phi_ref,
            phi_obs;
            alpha=0.85,
            reference_frame=REF_FRAME_OBSERVED,
            bulk_delay_samples=d_bulk,
            validity=val,
        )
        op_obs = compute_operator_c(freqs, fs, [item_obs])
        @test norm(op_obs.c_e_rad .- op_a.c_e_rad) < 1e-11

        # Invariant 5: D_c not in C_E (causalization is strictly separate)
        phi_base = [-0.1 * (f / fs) for f in freqs]
        nat = build_natural_phase_target(freqs, fs, phi_base, [item_a])
        @test nat.intrinsic_phase_rad ≈ phi_base .+ op_a.c_e_rad
        phi_impl = apply_causalization(nat.intrinsic_phase_rad, freqs, fs, 32.0)
        @test phi_impl[100] ≈ nat.intrinsic_phase_rad[100] - (2π * freqs[100] / fs) * 32.0
    end

    @testset "PhaseEngine: validity-guided unwrapping, bounded induced group delay & OpenSoundMeter bridge" begin
        fs = 48_000.0
        ap2(x, fc) = -2 * atan((x / fc) * sqrt(2.0), 1 - (x / fc)^2) # continuous all-pass phase, 0 -> -2π
        excess(x) = ap2(x, 300.0) + ap2(x, 3000.0)                  # 4th-order all-pass (3-way crossover)
        induced_slope(c, f) = maximum(abs(c[i + 1] - c[i]) / (2π * (f[i + 1] - f[i]) / fs) for i in 1:(length(f) - 1))

        # Random ±π phase in 10-35 Hz floor bins must not shift the valid band by 2π m
        f = exp.(range(log(10.0), log(20_000.0); length=1000))
        val = [x <= 35.0 ? NUM_FLOOR : NUM_VALID for x in f]
        phi_clean = excess.(f)
        phi_noisy = copy(phi_clean)
        rng = MersenneTwister(1979)
        for i in findall(==(NUM_FLOOR), val)
            phi_noisy[i] = π * (2 * rand(rng) - 1)
        end
        mk(p) = PhaseEvidenceItem("excess", EVIDENCE_MEASURED, zeros(length(f)), p; alpha=0.75, validity=val)
        c_clean = compute_operator_c(f, fs, [mk(phi_clean)]).c_e_rad
        c_noisy = compute_operator_c(f, fs, [mk(phi_noisy)]).c_e_rad
        band = findall(x -> 50.0 <= x <= 10_000.0, f)
        @test maximum(abs.(c_noisy[band] .- c_clean[band])) < 1e-12
        # 2π level taken at the lowest valid bin: the correction equals -alpha * excess, not a branch-shifted copy
        @test maximum(abs(c_clean[i] + 0.75 * excess(f[i])) for i in band) < 1e-9

        # max_induced_gd_ms bounds |dC_E/dω| everywhere, including the step at the validity boundary
        op_lim = compute_operator_c(f, fs, [mk(phi_noisy)]; max_induced_gd_ms=0.5)
        @test induced_slope(op_lim.c_e_rad, f) <= 0.5e-3 * fs * (1 + 1e-12)
        @test op_lim.max_unit_mag_dev < 1e-14
        @test_throws ArgumentError compute_operator_c(f, fs, [mk(phi_clean)]; max_induced_gd_ms=-1.0)

        # OpenSoundMeter bridge: HP2 + 4th-order all-pass + 4.25 ms bulk delay + incoherent room reflection
        fm = exp.(range(log(20.0), log(20_000.0); length=800))
        hp2(x) = (s = im * x / 40.0; s^2 / (s^2 + sqrt(2.0) * s + 1))
        refl = [120.0 <= x <= 250.0 ? 1.2 * sin(2π * x * 7e-3) : 0.0 for x in fm]
        phase = [angle(hp2(x)) + excess(x) - 2π * x * 4.25e-3 + refl[i] for (i, x) in enumerate(fm)]
        coh = [x < 30.0 ? 0.2 : (120.0 <= x <= 250.0 ? 0.3 : 0.97) for x in fm]
        meas = MeasurementRecord(FrequencyResponse(fm, [20 * log10(abs(hp2(x))) for x in fm], phase), coh,
            :opensoundmeter, :deg, Dict{String, String}())
        freqs = [(k - 1) * fs / 8192 for k in 1:4097]
        item = osm_measurement_to_phase_evidence(meas, freqs, fs; bulk_delay_ms=4.25, alpha_policy=0.75)
        @test item.reference_frame == REF_FRAME_OBSERVED && item.bulk_delay_samples ≈ 4.25e-3 * fs
        op = compute_operator_c(freqs, fs, [item])
        coherent = findall(x -> 500.0 <= x <= 10_000.0, freqs)
        @test maximum(abs(op.c_e_rad[i] + 0.75 * excess(freqs[i])) for i in coherent) < 0.03 # crossover phase recovered
        @test all(op.c_e_rad[findall(x -> 125.0 <= x <= 245.0, freqs)] .== 0.0) # reflection band is not chased
        @test op.c_e_rad[1] == 0.0 && all(op.c_e_rad[freqs .> 20_000.0] .== 0.0) # nothing claimed outside the measurement
        c_lim = compute_operator_c(freqs, fs, [item]; max_induced_gd_ms=1.0).c_e_rad
        @test induced_slope(c_lim, freqs) <= 1e-3 * fs * (1 + 1e-12)
        @test c_lim[1] == 0.0 # DC stays real under the ramp
        item_t = osm_measurement_to_phase_evidence(meas, freqs, fs; bulk_delay_ms=4.25,
            hf_taper_start_hz=4000.0, hf_taper_end_hz=8000.0)
        @test all(item_t.alpha[freqs .>= 8000.0] .== 0.0) && all(item_t.alpha[freqs .<= 4000.0] .== 0.75)
        @test_throws ArgumentError osm_measurement_to_phase_evidence(meas, freqs, fs; bulk_delay_ms=4.25, hf_taper_start_hz=4000.0)
    end

    @testset "PhaseEngine: Arbitrary Phase (Direct Curve + Group-Delay Blend)" begin
        fs = 48_000.0
        ws = SpectralWorkspace(512)
        freqs = Float64[(k - 1) * fs / 512 for k in 1:(ws.n_rfft)]
        mag = ones(Float64, ws.n_rfft)

        # Direct group-delay curve with strict extrapolation=reject
        curve_short = ArbitraryPhaseCurve(
            [100.0, 10_000.0];
            group_delay_seconds=[0.0002, 0.0001],
            anchor_phase_rad=0.0,
        )
        @test_throws ArgumentError build_phase_target(
            PHASE_POLICY_ARBITRARY, mag, fs, ws; arbitrary_spec=curve_short
        )

        curve_full = ArbitraryPhaseCurve(
            [0.0, 1000.0, 10_000.0, 24_000.0];
            group_delay_seconds=[0.0002, 0.0002, 0.0001, 0.0001],
            anchor_phase_rad=0.0,
        )
        ut = build_phase_target(PHASE_POLICY_ARBITRARY, mag, fs, ws; arbitrary_spec=curve_full)
        @test ut.mode == PHASE_POLICY_ARBITRARY
        @test ut.intrinsic_phase_rad[1] == 0.0
        @test ut.intrinsic_phase_rad[end] < 0.0

        # Synthesize prescribed-phase FIR
        h_arb = synthesize_prescribed_phase_fir(mag, ut, 127, fs, ws; delay_samples=63.0)
        @test length(h_arb) == 127
        @test all(isfinite, h_arb)
    end

    @testset "PlantValidation + Fail-Closed ExportGate (Impulse Files, NO SMIR v2)" begin
        fs = 48_000.0
        freqs = exp.(range(log(20.0), log(20_000.0); length=256))
        flat = FrequencyResponse(freqs, zeros(Float64, 256))
        obs = PlantObservation("flat_plant", flat; weight=1.0, confidence=1.0)

        # Unity impulse (minimum phase, 0 dB error, 0 ms GD, -140 dB pre-ringing, 0 dBTP)
        h_unity = zeros(Float64, 64)
        h_unity[1] = 0.85  # -1.41 dB gain -> well under 0 dBTP
        target_minus141 = FrequencyResponse(freqs, fill(20.0 * log10(0.85), 256))

        rep_pass = validate_plant_closed_loop(
            h_unity,
            [obs],
            target_minus141,
            fs;
            limits=ValidationLimits(
                max_abs_mag_err_db=0.1,
                max_rms_mag_err_db=0.1,
                max_erb_rms_err_db=0.1,
                max_group_delay_ms=1.0,
                max_preringing_db=-40.0,
                max_true_peak_dbtp=0.0,
                require_minimum_phase=true,
            ),
        )
        @test rep_pass.status == VALIDATION_PASS
        @test rep_pass.worst_max_abs_mag_err_db < 1e-6
        @test rep_pass.phase_audit.schur_cohn.status == :strictly_minimum_phase
        @test rep_pass.time_audit.pre_ringing_peak_db <= -100.0 # F21 distinct peak ratio field
        @test rep_pass.observations[1].valid_points > 100
        @test rep_pass.observations[1].unvalidated_points > 0

        # F21 regression: max_preringing_peak_db triggers PRERINGING_PEAK_EXCEEDED independently of energy ratio
        h_pre = zeros(Float64, 64)
        h_pre[10] = 0.25
        h_pre[20] = 0.70
        rep_pre_fail = validate_plant_closed_loop(
            h_pre, [obs], flat, fs;
            limits=ValidationLimits(max_preringing_db=0.0, max_preringing_peak_db=-20.0),
        )
        @test any(d -> d.code == "PRERINGING_PEAK_EXCEEDED", rep_pre_fail.diagnostics)

        # Tampered taps MUST throw ValidationArtifactMismatchError EVEN with force=true
        h_tampered = copy(h_unity); h_tampered[2] = 1e-6
        @test_throws ValidationArtifactMismatchError assert_export_allowed(rep_pass, h_tampered; force=false)
        @test_throws ValidationArtifactMismatchError assert_export_allowed(rep_pass, h_tampered; force=true)

        # Failing realization MUST throw ProductionExportBlockedError unless force=true
        rep_fail = validate_plant_closed_loop(
            h_unity,
            [obs],
            flat,  # 1.41 dB offset > 0.1 dB limit -> FAIL
            fs;
            limits=ValidationLimits(max_abs_mag_err_db=0.1, max_rms_mag_err_db=0.1),
        )
        @test rep_fail.status == VALIDATION_FAIL
        @test_throws ProductionExportBlockedError assert_export_allowed(rep_fail, h_unity; force=false)
        @test assert_export_allowed(rep_fail, h_unity; force=true) === nothing

        # Export impulse-response bundle (NO SMIR v2)
        out_dir = mktempdir()
        all_fmts = (
            IMPULSE_WAV_F32,
            IMPULSE_WAV_F64,
            IMPULSE_WAV_PCM24,
            IMPULSE_WAV_PCM16,
            IMPULSE_TXT_ASCII,
            IMPULSE_BIN_F32,
            IMPULSE_BIN_F64,
            IMPULSE_C_HEADER,
        )
        receipt = export_impulse_bundle(h_unity, rep_pass, out_dir, "test_unity"; formats=all_fmts)
        @test receipt.gate_status == VALIDATION_PASS
        @test !receipt.forced_override
        @test isfile(receipt.manifest_path)

        # Ensure NO SMIR v2 files exist anywhere in output
        out_files = readdir(out_dir)
        @test !any(f -> occursin("smir", lowercase(f)), out_files)

        # Round-trip verification of WAV f32, f64, TXT ASCII, BIN f64
        y32, fs32 = WAV.wavread(only(receipt.paths[IMPULSE_WAV_F32]))
        @test fs32 == fs && length(y32) == length(h_unity)
        @test maximum(abs.(vec(y32) .- h_unity)) < 1e-6

        y64, fs64 = WAV.wavread(only(receipt.paths[IMPULSE_WAV_F64]))
        @test fs64 == fs && maximum(abs.(vec(y64) .- h_unity)) < 1e-14

        txt_vals = parse.(Float64, filter(!isempty, split(read(only(receipt.paths[IMPULSE_TXT_ASCII]), String), '\n')))
        @test length(txt_vals) == length(h_unity)
        @test maximum(abs.(txt_vals .- h_unity)) < 1e-14

        bin_bytes = read(only(receipt.paths[IMPULSE_BIN_F64]))
        bin_vals = reinterpret(Float64, bin_bytes)
        @test maximum(abs.(bin_vals .- h_unity)) < 1e-14

        @test occursin("FIR_SHA256", read(only(receipt.paths[IMPULSE_C_HEADER]), String))
        manifest = JSON3.read(read(receipt.manifest_path, String))
        @test manifest["format_family"] == "impulse_response_export"
        @test manifest["gate_status"] == "VALIDATION_PASS"
    end
end
