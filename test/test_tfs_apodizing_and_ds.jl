# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using Random
using LinearAlgebra
using PhaseCraft
using PhaseCraft.Contracts
using PhaseCraft.FixedPoint
using PhaseCraft.TfsAndApodizing
using PhaseCraft.CodegenRustDoubleSingle
using PhaseCraft.ExportGate
using PhaseCraft.HalfBandAndCIC
using PhaseCraft.ManifestV0Exporter
using PhaseCraft.RecipeRunner
using PhaseCraft.SpectralFFTL: SpectralWorkspace, eval_freq_response!

const WAVE1_REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
const WAVE1_SCHEMA_PATH = joinpath(WAVE1_REPO_ROOT, "spec", "dsp-coeff-manifest.schema.json")

function _bigfloat_fir_conv_exact(x_bf::Vector{BigFloat}, h_bf::Vector{BigFloat})::Vector{BigFloat}
    nx = length(x_bf)
    nh = length(h_bf)
    y = Vector{BigFloat}(undef, nx)
    for n in 1:nx
        acc = zero(BigFloat)
        kmax = min(n, nh)
        for k in 1:kmax
            acc += x_bf[n - k + 1] * h_bf[k]
        end
        y[n] = acc
    end
    return y
end

@testset "Wave 1: TFS Phase Split, Minimum-Phase Apodizing & Rust Double-Single (f32+f32)" begin
    @testset "TFS (Time-Frequency Selective Linear-to-Minimum Split)" begin
        # 1. ArbitraryPhaseBlend helper invariants
        freqs = collect(range(0.0, 24_000.0; length=2049))
        bl = build_tfs_phase_blend(freqs, 1_500.0, 4_000.0; transition_shape=:smootherstep)
        @test bl.w_linear[1] == 1.0 && bl.w_minimum[1] == 0.0
        @test bl.w_linear[end] == 0.0 && bl.w_minimum[end] == 1.0
        @test all(i -> abs(bl.w_linear[i] + bl.w_minimum[i] + bl.w_natural[i] - 1.0) <= 1e-12, eachindex(freqs))
        @test_throws ArgumentError build_tfs_phase_blend(freqs, 4_000.0, 1_500.0)

        # 2. Full TFS lowpass filter synthesis & Gate 3 realization audit
        spec = TfsSpec(48_000.0, 20_000.0; f_linear_end_hz=1_500.0, f_minphase_start_hz=4_000.0, n_taps=511, kaiser_beta=12.0)
        res = design_tfs_fir(spec)
        @test length(res.taps_f64) == 511
        @test abs(sum(res.taps_f64) - 1.0) < 1e-12
        # Passband stays flat and stopband achieves deep continuous-frequency attenuation
        @test res.passband_ripple_db < 0.05
        @test res.stopband_atten_db > 75.0
        @test res.stopband_continuous_bound.continuous_stopband_atten_db == res.stopband_atten_db
        # Strictly linear phase below f_1 (constant group delay)
        @test res.linear_band_gd_std_samples < 0.05
        # High-frequency cutoff ringing pushed to post-ringing -> substantially less pre-ringing than linear prototype
        @test res.preringing_db < res.linear_prototype_preringing_db - 12.0
        @test res.preringing_db < -25.0
        @test isfinite(res.true_peak_4x_dbtp)

        # Verify magnitude parity vs linear prototype across audio passband (DC..16 kHz)
        ws = SpectralWorkspace(8192)
        H_tfs = eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, res.taps_f64)
        H_lin = eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, res.linear_prototype_f64)
        f_grid = Float64[(k - 1) * 48_000.0 / 8192 for k in 1:(ws.n_rfft)]
        pb_idx = findall(f -> f <= 16_000.0, f_grid)
        max_mag_diff_db = maximum(
            abs(20.0 * log10(max(abs(H_tfs[k]), 1e-12)) - 20.0 * log10(max(abs(H_lin[k]), 1e-12)))
            for k in pb_idx
        )
        @test max_mag_diff_db < 0.05
    end

    @testset "Minimum-Phase Apodizing FIR (Anti-Pre-Ringing, Craven 2004)" begin
        @test 18_000.0 <= apodizing_default_cutoff_hz(22_050.0) <= 20_510.0

        # 1. Native 44.1 kHz Kaiser minimum-phase apodizer
        spec44 = ApodizingSpec(44_100.0; fc_hz=19_200.0, n_taps=255, kaiser_beta=14.0, method=:kaiser_minphase)
        res44 = design_apodizing_minphase_fir(spec44)
        @test length(res44.taps_f64) == 255
        @test res44.passband_ripple_db < 0.05
        @test res44.nyquist_atten_db > 50.0
        @test res44.preringing_db <= -80.0 # minimum phase -> virtually zero pre-ringing
        @test res44.schur_cohn.status == :strictly_minimum_phase
        @test res44.schur_cohn.max_reflection_coeff < 1.0

        # 2. Upsampled 44.1-in-88.2 "fake hi-res" container apodizer targeting original 22.05 kHz Nyquist
        spec88 = ApodizingSpec(
            88_200.0;
            effective_nyquist_hz=22_050.0,
            fc_hz=19_200.0,
            n_taps=511,
            kaiser_beta=16.0,
            method=:kaiser_minphase,
        )
        res88 = design_apodizing_minphase_fir(spec88)
        @test res88.passband_ripple_db < 0.05
        @test res88.nyquist_atten_db > 55.0
        @test res88.stopband_atten_db > 55.0
        @test res88.preringing_db <= -80.0
        @test res88.schur_cohn.status == :strictly_minimum_phase

        # 3. Equiripple Remez + Pei-Lin minimum-phase apodizer
        spec_rem = ApodizingSpec(
            48_000.0;
            fc_hz=20_000.0,
            passband_edge_hz=18_000.0,
            stopband_edge_hz=22_500.0,
            n_taps=127,
            method=:remez_minphase,
        )
        res_rem = design_apodizing_minphase_fir(spec_rem)
        @test res_rem.passband_ripple_db < 0.10
        @test res_rem.stopband_atten_db > 55.0
        @test res_rem.preringing_db <= -80.0
        @test res_rem.schur_cohn.status == :strictly_minimum_phase
    end

    @testset "Rust Double-Single (f32+f32) Codegen, Real Compilation & BigFloat(256) Oracle" begin
        # 1. Split invariant check on extreme, odd-mantissa midpoint ties, and transcendental taps (F11)
        x_tie = Float64(nextfloat(1.0f0)) + 0.5 * Float64(eps(1.0f0)) + 2.0^(-60)
        for x in (0.0, 1.0, -1.0, x_tie, -x_tie, Float64(π), 1e-9 * Float64(π), -0.1234567890123456)
            hi, lo = split_f64_to_ds_f32(x)
            @test Float32(hi + lo) == hi # Fast2Sum non-overlapping IEEE binary32 invariant
            rel = x == 0.0 ? abs(Float64(hi) + Float64(lo)) : abs((Float64(hi) + Float64(lo)) - x) / abs(x)
            @test rel < 2.0^(-47)
        end
        for bad in (NaN, Inf, -Inf, 1e40, -1e40)
            @test_throws DomainError split_f64_to_ds_f32(bad)
        end

        # 2. Export both direct deep-stopband taps (Apodizer) and manifest-driven CIC comp FIR
        tmp = mktempdir()
        apo = design_apodizing_minphase_fir(ApodizingSpec(48_000.0; fc_hz=20_000.0, n_taps=63, kaiser_beta=18.0))
        rs_direct = export_rust_fir_double_single_taps(
            apo.taps_f64,
            joinpath(tmp, "apo_ds.rs");
            struct_name="ApodizerDsFir",
            fs_hz=48_000,
            spdx_license="MPL-2.0",
            label="apodizer_kaiser18",
        )

        # Manifest-driven export + ExportGate CODEGEN_RUST_FIR_DS32 + RecipeRunner parsing
        cic = CICSpec(5, 16, 1, 16)
        comp = design_cic_compensation_fir(cic, 31, 0.25 * π, 0.45 * π; method=:remez)
        q_in = QFormatSpec(1, 15)
        q_c = QFormatSpec(2, 22)
        taps_int = quantize_taps_to_int64(comp.taps, q_c)
        l1_int = sum(abs(BigInt(t)) for t in taps_int)
        q_acc = QFormatSpec(max(6, compute_l1_acc_bits(16, l1_int) - 37 + 1), 37)
        q_out = QFormatSpec(1, 23)
        prov = OracleProvenanceSpec(
            "JULIA_BIGFLOAT", "0.1.0", 256, "FILIP_REMEZ", "ROUND_HALF_TO_EVEN", 16, 20261217,
            comp.cascade_passband_ripple_db, abs(comp.cascade_stopband_atten_db), nothing, 0.5, nothing,
        )
        parhi = ParhiScheduleSpec(
            "UNFOLDED_PARALLEL", 1, 1, nothing, 2, true, false,
            ParhiFoldedEdge[], [SiliconResourceBudget("XC7A50T", 15, 0)],
        )
        m_cic = build_manifest_v0(
            manifest_id="cic_comp31_ds_test",
            project_scope="SHARED",
            provenance=prov,
            topology="FIR_SYMMETRIC_FOLDED",
            input_sample_rate_hz=768_000,
            output_sample_rate_hz=48_000,
            fabric_clock_hz=98_304_000,
            input_format=q_in,
            coeff_format=q_c,
            accumulator_format=q_acc,
            output_format=q_out,
            rounding_mode="CONVERGENT_HALF_TO_EVEN",
            overflow_policy="SYMMETRIC_SATURATE",
            parhi_schedule=parhi,
            banks=[ManifestBankSpec("comp_main", "EVEN_SYMMETRIC", taps_int)],
            schema_path=WAVE1_SCHEMA_PATH,
        )
        rs_manifest = export_codegen_artifact(
            m_cic, CODEGEN_RUST_FIR_DS32, tmp, "cic_comp31";
            spdx_license="MPL-2.0", schema_path=WAVE1_SCHEMA_PATH,
        )
        @test isfile(rs_manifest)
        tgts, _ = parse_recipe_codegen_config(Dict("export" => Dict("targets" => ["rust_ds32"])))
        @test tgts == [CODEGEN_RUST_FIR_DS32]

        # 3. Compile generated Rust crates under Edition 2024 -D warnings -C opt-level=3 and verify against BigFloat(256)
        rlib_direct = joinpath(tmp, "libapo_ds.rlib")
        rlib_mf = joinpath(tmp, "libcic_ds.rlib")
        @test success(`rustc --edition=2024 --crate-type=lib --crate-name=apo_ds -C opt-level=3 -D warnings -o $rlib_direct $rs_direct`)
        @test success(`rustc --edition=2024 --crate-type=lib --crate-name=cic_ds -C opt-level=3 -D warnings -o $rlib_mf $rs_manifest`)

        # Build BMOA-style stress stimulus: large dynamic range + catastrophic cancellation + impulse
        rng = MersenneTwister(20261217)
        n_samp = 96
        x_f64 = Float64[
            i == 1 ? 1.0 :
            (i <= 20 ? (isodd(i) ? 1.0 : -1.0 + 1e-6 * Float64(i)) :
             (0.5 * sin(2π * 997.0 * (i - 1) / 48_000.0) + 1e-5 * randn(rng)))
            for i in 1:n_samp
        ]
        x_ds = [split_f64_to_ds_f32(v) for v in x_f64]
        h_ds = [split_f64_to_ds_f32(v) for v in apo.taps_f64]

        # Exact BigFloat(256) convolution on the EXACT quantized DsF32 inputs & taps (Gate 2)
        y_oracle_bf = setprecision(BigFloat, 256) do
            x_bf = BigFloat[BigFloat(p[1]) + BigFloat(p[2]) for p in x_ds]
            h_bf = BigFloat[BigFloat(p[1]) + BigFloat(p[2]) for p in h_ds]
            _bigfloat_fir_conv_exact(x_bf, h_bf)
        end

        # Plain f32 reference convolution for quantitative comparison
        y_plain_f32 = zeros(Float32, n_samp)
        h_f32 = Float32.(apo.taps_f64)
        x_f32 = Float32[p[1] for p in x_ds]
        for n in 1:n_samp
            acc = 0.0f0
            for k in 1:min(n, length(h_f32))
                acc += x_f32[n - k + 1] * h_f32[k]
            end
            y_plain_f32[n] = acc
        end

        # Run real Rust Double-Single harness and stream exact (hi, lo) bits back as u32 hex
        harness_rs = joinpath(tmp, "ds_harness.rs")
        open(harness_rs, "w") do io
            println(io, "use apo_ds::{ApodizerDsFir, DsF32};")
            println(io, "fn main() {")
            println(io, "    let mut fir = ApodizerDsFir::new();")
            println(io, "    let xs: [DsF32; $(n_samp)] = [")
            for (hi, lo) in x_ds
                println(io, "        DsF32::new(f32::from_bits(0x$(string(reinterpret(UInt32, hi), base=16, pad=8))), f32::from_bits(0x$(string(reinterpret(UInt32, lo), base=16, pad=8)))),")
            end
            println(io, "    ];")
            println(io, "    let mut ys = [DsF32::ZERO; $(n_samp)];")
            println(io, "    fir.process_block_ds(&xs, &mut ys);")
            println(io, "    for y in ys.iter() {")
            println(io, "        println!(\"{:08x} {:08x}\", y.hi.to_bits(), y.lo.to_bits());")
            println(io, "    }")
            println(io, "    // Also smoke-test manifest-driven crate")
            println(io, "    let mut mf = cic_ds::CicComp31DsTestDs::new();")
            println(io, "    let _ = mf.process_sample_f32(0.5_f32);")
            println(io, "}")
        end
        harness_bin = joinpath(tmp, "ds_harness")
        @test success(`rustc --edition=2024 -C opt-level=3 -D warnings -o $harness_bin $harness_rs --extern apo_ds=$rlib_direct --extern cic_ds=$rlib_mf`)
        lines = split(strip(read(`$harness_bin`, String)), '\n')
        @test length(lines) == n_samp

        # Compute Double-Single vs plain-f32 error strictly in BigFloat(256) (never f64 subtraction!)
        err_ds_rms_db, err_f32_rms_db, max_ds_err_bf = setprecision(BigFloat, 256) do
            sq_ds = zero(BigFloat)
            sq_f32 = zero(BigFloat)
            sq_ref = zero(BigFloat)
            mx_ds = zero(BigFloat)
            for n in 1:n_samp
                parts = split(strip(lines[n]))
                hi = reinterpret(Float32, parse(UInt32, parts[1]; base=16))
                lo = reinterpret(Float32, parse(UInt32, parts[2]; base=16))
                y_ds_bf = BigFloat(hi) + BigFloat(lo)
                d_ds = abs(y_ds_bf - y_oracle_bf[n])
                d_f32 = abs(BigFloat(y_plain_f32[n]) - y_oracle_bf[n])
                sq_ds += d_ds * d_ds
                sq_f32 += d_f32 * d_f32
                sq_ref += y_oracle_bf[n] * y_oracle_bf[n]
                d_ds > mx_ds && (mx_ds = d_ds)
            end
            ds_db = 10.0 * log10(Float64(sq_ds / sq_ref) + 1e-35)
            f32_db = 10.0 * log10(Float64(sq_f32 / sq_ref) + 1e-35)
            (ds_db, f32_db, mx_ds)
        end
        # Double-Single must achieve < -240 dB relative RMS error (~48-bit floor) and beat plain f32 by > 100 dB
        @info "DsF32 opt-level=3 vs BigFloat(256)" err_ds_rms_db err_f32_rms_db max_ds_err = Float64(max_ds_err_bf)
        @test err_ds_rms_db < -240.0
        @test err_f32_rms_db - err_ds_rms_db > 100.0
        @test Float64(max_ds_err_bf) < 1e-12
    end
end
