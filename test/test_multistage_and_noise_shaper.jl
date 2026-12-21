# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using Random
using Printf
using PhaseCraft
using PhaseCraft.FixedPoint: QFormatSpec
using PhaseCraft.MultistageCascade
using PhaseCraft.PsychoacousticNoiseShaper
using PhaseCraft.ManifestV0Exporter: verify_manifest_v0
using PhaseCraft.SpectralFFTL: SpectralWorkspace, rfft!

const WAVE2_SCHEMA = normpath(joinpath(@__DIR__, "..", "spec", "dsp-coeff-manifest.schema.json"))

@testset "Wave 2: Multistage Upsampling Cascade (x2..x32) & Psychoacoustic PCM Noise Shaper" begin
    @testset "1. Multistage Ultra-Rejection Cascade (x8 & x32) + BigFloat(256) Composite Audit" begin
        # 44.1 kHz -> 1411.2 kHz (x32) ultra-deep > 210 dB image rejection cascade
        spec32 = MultistageUpsamplerSpec(
            44_100.0, 32;
            f_pass_hz=20_000.0,
            f_stop_stage0_hz=22_000.0,
            target_stopband_db=215.0,
            stage0_method=:kaiser,
            halfband_method=:kaiser,
        )
        res32 = design_multistage_upsampler(spec32; oracle_bits=256)
        @test res32.fs_out_hz == 44_100.0 * 32
        @test length(res32.stages) == 6 # stage0 + 5 half-band x2 stages
        @test res32.composite_passband_ripple_db < 1e-6
        @test res32.composite_base_stopband_atten_db > 210.0
        @test res32.composite_worst_image_atten_db > 210.0
        @test length(res32.per_image_atten_db) == 16
        @test all(a -> a > 210.0, res32.per_image_atten_db)

        # Verify exact structural half-band zeros (~50%) and exact DC/Nyquist symmetry on every HB stage
        for st in res32.stages[2:end]
            N = st.n_taps
            @test mod(N + 1, 4) == 0
            center = (N + 1) >> 1
            @test st.taps_f64[center] == 0.5
            @test all(i -> (i == center) || (st.taps_f64[i] == 0.0), 2:2:N)
            @test abs(sum(st.taps_f64) - 1.0) < 1e-14
        end

        # Emit and verify multi-bank v0.1.0 manifest against JSON Schema + dual SHA-256
        m32 = cascade_to_manifest_v0(res32; manifest_id="cascade_44k1_x32_v0", schema_path=WAVE2_SCHEMA)
        @test verify_manifest_v0(m32; schema_path=WAVE2_SCHEMA) == true
        @test length(m32["payload"]["banks"]) == 6

        # Fail-closed validation
        @test_throws ArgumentError MultistageUpsamplerSpec(44_100.0, 3)
        @test_throws ArgumentError MultistageUpsamplerSpec(44_100.0, 8; f_pass_hz=23_000.0)
    end

    @testset "2. Chained Rust #![no_std] Double-Single Multistage Upsampler vs BigFloat(256) Oracle" begin
        # Compact x4 high-rejection cascade (48 -> 192 kHz, > 180 dB) for fast Rust harness verification
        spec4 = MultistageUpsamplerSpec(
            48_000.0, 4;
            f_pass_hz=20_000.0,
            f_stop_stage0_hz=23_500.0,
            target_stopband_db=185.0,
            stage0_method=:kaiser,
            halfband_method=:kaiser,
        )
        res4 = design_multistage_upsampler(spec4; oracle_bits=256)
        @test res4.composite_worst_image_atten_db > 185.0

        tmp = mktempdir()
        rs_path = export_rust_multistage_cascade_ds(
            res4, joinpath(tmp, "cascade_x4_ds.rs");
            struct_name="CascadeX4Ds", spdx_license="MPL-2.0",
        )
        rlib = joinpath(tmp, "libcascade_x4_ds.rlib")
        @test success(`rustc --edition=2024 --crate-type=lib --crate-name=cascade_x4_ds -D warnings -o $rlib $rs_path`)

        # Evaluate exact quantized f32 stimulus in BigFloat(256) vs Rust Double-Single
        rng = MersenneTwister(20261217)
        x_in = Float32[
            i == 1 ? 1.0f0 : Float32(0.5 * sin(2π * 997.0 * (i - 1) / 48_000.0) + 1e-4 * randn(rng))
            for i in 1:48
        ]
        y_oracle_bf = apply_multistage_upsampler_bigfloat(res4, x_in; bits=256)

        harness_rs = joinpath(tmp, "cascade_harness.rs")
        open(harness_rs, "w") do io
            println(io, "use cascade_x4_ds::{CascadeX4Ds, DsF32};")
            println(io, "fn main() {")
            println(io, "    let mut up = CascadeX4Ds::new();")
            println(io, "    let xs: [f32; $(length(x_in))] = [")
            for v in x_in
                @printf(io, "        f32::from_bits(0x%08x),\n", reinterpret(UInt32, v))
            end
            println(io, "    ];")
            println(io, "    for &x in &xs {")
            println(io, "        let ys = up.process_sample_ds(DsF32::from_f32(x));")
            println(io, "        for y in ys.iter() {")
            println(io, "            println!(\"{:08x} {:08x}\", y.hi.to_bits(), y.lo.to_bits());")
            println(io, "        }")
            println(io, "    }")
            println(io, "}")
        end
        hbin = joinpath(tmp, "cascade_harness")
        @test success(`rustc --edition=2024 -D warnings --extern cascade_x4_ds=$rlib -o $hbin $harness_rs`)
        lines = split(strip(read(`$hbin`, String)), '\n')
        @test length(lines) == length(y_oracle_bf)

        rms_err_db = setprecision(BigFloat, 256) do
            sq_err, sq_ref = zero(BigFloat), zero(BigFloat)
            for n in eachindex(y_oracle_bf)
                p = split(strip(lines[n]))
                hi = reinterpret(Float32, parse(UInt32, p[1]; base=16))
                lo = reinterpret(Float32, parse(UInt32, p[2]; base=16))
                d = (BigFloat(hi) + BigFloat(lo)) - y_oracle_bf[n]
                sq_err += d * d
                sq_ref += y_oracle_bf[n] * y_oracle_bf[n]
            end
            10.0 * log10(Float64(sq_err / sq_ref) + 1e-35)
        end
        @test rms_err_db < -225.0
    end

    @testset "3. Psychoacoustic PCM Noise Shaper (Clarabel SOCP + ContinuousBounds + Schur-Cohn)" begin
        # F04 regression: :terhardt_quiet & alias :psychoacoustic_f match identically, finite positive, smooth HF floor
        f_th = collect(range(20.0, 22_050.0; length=512))
        w_tq = psychoacoustic_weight_curve(f_th; profile=:terhardt_quiet)
        w_pf = psychoacoustic_weight_curve(f_th; profile=:psychoacoustic_f)
        @test w_tq == w_pf
        @test all(x -> isfinite(x) && x > 0.0, w_tq)
        @test 2_800.0 <= f_th[argmax(w_tq)] <= 3_800.0 # peak sensitivity near ~3.32 kHz
        hf_idx = findall(f -> f >= 16_000.0, f_th)
        @test maximum(w_tq[hf_idx]) - minimum(w_tq[hf_idx]) == 0.0 # smooth flat -60 dB floor above ~15.3 kHz

        # 44.1 kHz order-9 psychoacoustic shaper (with Q4.20 quantized coefficient audit)
        spec44 = NoiseShaperSpec(
            44_100.0, 9;
            max_ntf_gain_db=15.0,
            max_unweighted_noise_db=12.0,
            weight_profile=:psychoacoustic_f,
            coeff_format=QFormatSpec(4, 20),
        )
        ns44 = design_pcm_noise_shaper(spec44)
        @test ns44.ntf_taps_f64[1] == 1.0
        @test length(ns44.ntf_taps_f64) == 10
        # Continuous-frequency peak NTF gain strictly respects ceiling across ALL ω ∈ [0, π]
        @test ns44.peak_ntf_gain_continuous_db <= 15.0 + 1e-6
        @test ns44.unweighted_noise_power_db <= 12.0 + 1e-4
        # Strict minimum-phase optimality (zero excess Jensen integral) on both float & quantized NTF
        @test ns44.schur_cohn.status == :strictly_minimum_phase
        @test ns44.quantized_schur_cohn !== nothing && ns44.quantized_schur_cohn.status == :strictly_minimum_phase
        @test abs(ns44.jensen_log_integral) < 1e-3
        # Significant perceptual noise reduction in sensitive 1–6 kHz ear band vs flat TPDF (0 dB)
        @test ns44.weighted_noise_gain_db < -10.0
        @test ns44.sensitive_band_gain_db < -12.0

        # 192 kHz order-5 shaper pushing quantization noise aggressively above 20 kHz
        spec192 = NoiseShaperSpec(192_000.0, 5; max_ntf_gain_db=14.0, max_unweighted_noise_db=12.0, weight_profile=:audible_band)
        ns192 = design_pcm_noise_shaper(spec192)
        @test ns192.peak_ntf_gain_continuous_db <= 14.0 + 1e-6
        @test ns192.schur_cohn.status == :strictly_minimum_phase
        @test ns192.audible_band_gain_db < -25.0 # huge audible-band noise drop at 4× rate

        # Real time-domain 16-bit PCM requantization of AES17 -60 dBFS 997 Hz tone (2-LSB TPDF)
        N_fft = 16_384
        fs = 44_100.0
        amp = 10.0^(-60.0 / 20.0)
        x_tone = Float64[amp * sin(2π * 997.0 * (n - 1) / fs) for n in 1:N_fft]
        y_flat_i, y_flat = requantize_pcm_shaped(x_tone, Float64[], 16; seed=UInt64(20261217), dither=true)
        y_sh_i, y_sh = requantize_pcm_shaped(x_tone, ns44.feedback_coeffs_f64, 16; seed=UInt64(20261217), dither=true)

        # Measure actual 1–6 kHz noise floor reduction (excluding 997 Hz tone bins) via Hann PSD
        ws = SpectralWorkspace(N_fft)
        win = Float64[0.5 * (1.0 - cos(2π * (n - 1) / N_fft)) for n in 1:N_fft]
        ef_flat = (y_flat .- x_tone) .* win
        ef_sh = (y_sh .- x_tone) .* win
        E_flat = rfft!(Vector{ComplexF64}(undef, ws.n_rfft), ws, ef_flat)
        E_sh = rfft!(Vector{ComplexF64}(undef, ws.n_rfft), ws, ef_sh)
        f_bins = Float64[(k - 1) * fs / N_fft for k in 1:(ws.n_rfft)]
        band_idx = findall(f -> 1_100.0 <= f <= 6_000.0, f_bins)
        p_flat = sum(abs2(E_flat[k]) for k in band_idx)
        p_sh = sum(abs2(E_sh[k]) for k in band_idx)
        measured_gain_db = 10.0 * log10(p_sh / p_flat)
        @test measured_gain_db < -11.0 # real time-domain noise floor drop matches NTF prediction

        # Compile & execute Rust #![no_std] PCM noise shaper and assert 0-LSB bit-exact parity
        tmp = mktempdir()
        rs_ns = export_rust_pcm_noise_shaper(
            ns44, joinpath(tmp, "pcm_shaper44.rs");
            target_bits=16, struct_name="PcmShaper44", spdx_license="MPL-2.0",
        )
        rlib_ns = joinpath(tmp, "libpcm_shaper44.rlib")
        @test success(`rustc --edition=2024 --crate-type=lib --crate-name=pcm_shaper44 -D warnings -o $rlib_ns $rs_ns`)

        n_chk = 256
        h_rs = joinpath(tmp, "ns_harness.rs")
        open(h_rs, "w") do io
            println(io, "use pcm_shaper44::PcmShaper44;")
            println(io, "fn main() {")
            println(io, "    let mut ns = PcmShaper44::new(20261217_u64);")
            println(io, "    let xs: [f64; $n_chk] = [")
            for n in 1:n_chk
                @printf(io, "        f64::from_bits(0x%016x),\n", reinterpret(UInt64, x_tone[n]))
            end
            println(io, "    ];")
            println(io, "    let mut ys = [0_i32; $n_chk];")
            println(io, "    ns.process_block(&xs, &mut ys, true);")
            println(io, "    for y in ys.iter() { println!(\"{}\", y); }")
            println(io, "}")
        end
        hbin_ns = joinpath(tmp, "ns_harness")
        @test success(`rustc --edition=2024 -D warnings --extern pcm_shaper44=$rlib_ns -o $hbin_ns $h_rs`)
        out_ints = parse.(Int32, split(strip(read(`$hbin_ns`, String)), '\n'))
        @test length(out_ints) == n_chk
        @test maximum(abs.(out_ints .- y_sh_i[1:n_chk])) == 0 # exact 0-LSB parity!
    end
end
