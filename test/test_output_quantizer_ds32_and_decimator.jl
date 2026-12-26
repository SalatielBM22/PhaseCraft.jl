# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using JSON3
using LinearAlgebra
using Printf
using PhaseCraft
using PhaseCraft.MultistageDecimator
using PhaseCraft.PsychoacousticNoiseShaper: NoiseShaperSpec, design_pcm_noise_shaper, requantize_pcm_shaped
using PhaseCraft.ManifestV0Exporter: verify_manifest_v0
using PhaseCraft.RecipeRunner: normalize_recipe, check_recipe, compile_recipe

const OQ_ROOT = normpath(joinpath(@__DIR__, ".."))
const OQ_RECIPE_8X = joinpath(OQ_ROOT, "examples", "recipes", "multistage_decimator_8x_ds32_shaped.toml")

function _has_rustc()::Bool
    return Sys.which("rustc") !== nothing
end

function _check_rustc_lib(rs_path::AbstractString)
    tmp_lib = tempname() * ".rlib"
    cmd = `rustc --edition 2024 --crate-type lib -D warnings -o $tmp_lib $rs_path`
    @test success(cmd)
    isfile(tmp_lib) && rm(tmp_lib; force=true)
end

function _apply_decim_f64(res::MultistageDecimatorResult, x::Vector{Float64})::Vector{Float64}
    cur = copy(x)
    for st in res.stages
        if st.kind == :halfband_div2
            hb = st.taps_f64
            K = (length(hb) + 1) >> 2
            n_out = length(cur) ÷ 2
            nxt = zeros(Float64, n_out)
            for m in 1:n_out
                acc = 0.0
                for r in 1:(2 * K)
                    idx_o = 2 * (m - r + 1) - 1
                    idx_o >= 1 && (acc += cur[idx_o] * hb[2 * r - 1])
                end
                idx_e = 2 * (m - K)
                idx_e >= 1 && (acc += 0.5 * cur[idx_e])
                nxt[m] = acc
            end
            cur = nxt
        else
            hf = st.taps_f64
            nxt = zeros(Float64, length(cur))
            for n in eachindex(cur)
                acc = 0.0
                for k in 1:min(n, length(hf))
                    acc += cur[n - k + 1] * hf[k]
                end
                nxt[n] = acc
            end
            cur = nxt
        end
    end
    return cur
end

function _dft_bin_mag(x::Vector{Float64}, f_hz::Float64, fs_hz::Float64)::Float64
    # 4-term Blackman-Harris window (sidelobes < -92 dB, decays well below -130 dB at >= 20 bins)
    n = length(x)
    re, im, wsum = 0.0, 0.0, 0.0
    @inbounds for i in 1:n
        phi = 2π * (i - 1) / (n - 1)
        w = 0.35875 - 0.48829 * cos(phi) + 0.14128 * cos(2 * phi) - 0.01168 * cos(3 * phi)
        s, c = sincos(-2π * f_hz * (i - 1) / fs_hz)
        re += w * x[i] * c
        im += w * x[i] * s
        wsum += w
    end
    return 2.0 * hypot(re, im) / wsum
end

@testset "Output Quantizer, DS32 Representation Format & Multistage Decimator" begin
    @testset "quantization.output_quantizer (CLI + Rust 0 LSB + Fail-Closed)" begin
        @test_throws ArgumentError normalize_recipe(Dict{String, Any}(
            "schemaVersion" => "0.3.0", "name" => "bad_oq_bits", "workflow" => "FIR_SYNTHESIS",
            "quantization" => Dict{String, Any}("output_quantizer" => Dict{String, Any}("policy" => "psychoacoustic_noise_shaper", "target_bits" => 4)),
        ))
        @test_throws ArgumentError normalize_recipe(Dict{String, Any}(
            "schemaVersion" => "0.3.0", "name" => "bad_oq_ord", "workflow" => "FIR_SYNTHESIS",
            "quantization" => Dict{String, Any}("output_quantizer" => Dict{String, Any}("policy" => "psychoacoustic_noise_shaper", "ntf_order" => 15)),
        ))

        tmp = mktempdir()
        rec = joinpath(tmp, "fir_shaped.toml")
        open(rec, "w") do io
            write(io, """
            schemaVersion = "0.3.0"
            name = "fir_shaped_16"
            workflow = "FIR_SYNTHESIS"

            [specification]
            fs_hz = 48000.0
            passband_edge = 0.25
            stopband_edge = 0.40

            [specification.phase]
            policy = "linear"

            [design]
            n_taps = 63
            seed = 42

            [quantization]
            coeff_format = "Q1.23"

            [quantization.output_quantizer]
            policy = "psychoacoustic_noise_shaper"
            target_bits = 16
            ntf_order = 9
            max_ntf_gain_db = 14.0
            dither = true
            seed = 42

            [export]
            targets = ["manifest", "rust_no_std", "wav"]
            """)
        end
        @test check_recipe(rec)["quantization"]["output_quantizer"]["policy"] == "psychoacoustic_noise_shaper"
        res = compile_recipe(rec, joinpath(tmp, "out"); render_plots=false)
        oq = res.gate3["output_quantizer"]
        @test oq["policy"] == "psychoacoustic_noise_shaper"
        @test oq["target_bits"] == 16
        @test oq["schur_cohn_status"] == "strictly_minimum_phase"
        @test oq["psychoacoustic_snr_gain_db"] > 10.0
        @test haskey(res.global_exports, :pcm_shaper)
        rs_shaper = res.global_exports[:pcm_shaper][1]
        @test isfile(rs_shaper)
        @info "output_quantizer 16-bit @ 48 kHz" ntf_peak_db=oq["ntf_peak_db"] snr_gain_db=oq["psychoacoustic_snr_gain_db"] schur_max_k=oq["schur_cohn_max_k"]

        # the samples are requantized at the output rate, also where the class has no manifest
        shaped(name, body) = (p = joinpath(tmp, "$name.toml"); write(p, body * "\n[quantization.output_quantizer]\npolicy = \"tpdf_dither\"\n");
            compile_recipe(p, joinpath(tmp, name); render_plots=false).global_exports[:output_quantizer][1])
        cic = read(joinpath(dirname(OQ_RECIPE_8X), "cic_compensation_ddc.toml"), String)
        @test JSON3.read(read(shaped("cic_dither", cic), String))["fs_out_hz"] == 48_000.0
        @test isfile(shaped("omoms_dither", "schemaVersion = \"0.3.0\"\nname = \"om\"\nworkflow = \"FRACTIONAL_DELAY\"\n" *
            "[specification]\nfs_hz = 48000.0\n[design]\nmethod = \"omoms5\"\n"))

        if _has_rustc()
            _check_rustc_lib(rs_shaper)
            # 0 LSB bit-exact parity against requantize_pcm_shaped
            ns = design_pcm_noise_shaper(NoiseShaperSpec(48_000.0, 9; max_ntf_gain_db=14.0))
            xs = Float64[0.25 * sin(2π * 997.0 * (n - 1) / 48_000.0) for n in 1:64]
            y_jl, _ = requantize_pcm_shaped(xs, ns.feedback_coeffs_f64, 16; dither=true, seed=UInt64(42))
            drv = joinpath(tmp, "chk_shaper.rs")
            bin = joinpath(tmp, "chk_shaper")
            open(drv, "w") do io
                println(io, "#[path = ", repr(rs_shaper), "]")
                println(io, "mod shaper;")
                println(io, "fn main() {")
                println(io, "    let mut s = shaper::FirShaped16PcmShaper::new(42);")
                println(io, "    let xs: [f64; 64] = [", join((@sprintf("%.17e_f64", v) for v in xs), ", "), "];")
                println(io, "    let mut ys = [0_i32; 64];")
                println(io, "    s.process_block(&xs, &mut ys, true);")
                println(io, "    for y in ys { println!(\"{}\", y); }")
                println(io, "}")
            end
            @test success(`rustc --edition 2024 -O -o $bin $drv`)
            y_rs = parse.(Int32, filter!(!isempty, split(read(`$bin`, String), '\n')))
            @test maximum(abs.(y_rs .- y_jl)) == Int32(0)
        end
    end

    @testset "quantization.coeff_format = \"DS32\" -> auto DsF32 & fail-closed RTL" begin
        tmp = mktempdir()
        rec_ds = joinpath(tmp, "fir_ds32.toml")
        open(rec_ds, "w") do io
            write(io, """
            schemaVersion = "0.3.0"
            name = "fir_ds32_auto"
            workflow = "FIR_SYNTHESIS"

            [specification]
            fs_hz = 48000.0
            passband_edge = 0.25
            stopband_edge = 0.40

            [specification.phase]
            policy = "linear"

            [design]
            n_taps = 31

            [quantization]
            coeff_format = "DS32"

            [export]
            targets = ["manifest", "rust_no_std"]
            """)
        end
        @test check_recipe(rec_ds)["quantization"]["coeff_format"] == "DS32"
        res = compile_recipe(rec_ds, joinpath(tmp, "out_ds"); render_plots=false)
        @test res.gate3["coeff_format"] == "DS32"
        rs_ds = res.global_exports[:rust_no_std][1]
        @test occursin("DsF32", read(rs_ds, String))

        if _has_rustc()
            _check_rustc_lib(rs_ds)
            # Verify <= 1e-13 relative L2 error vs BigFloat(256)
            xs = Float64[0.3 * sin(0.37 * n) + 0.1 * cos(1.1 * n) for n in 1:64]
            h_bf = setprecision(BigFloat, 256) do
                BigFloat.(res.taps_q)
            end
            drv = joinpath(tmp, "chk_ds32.rs")
            bin = joinpath(tmp, "chk_ds32")
            mod_rs = read(rs_ds, String)
            snames = filter(!=("DsF32"), [m.captures[1] for m in eachmatch(r"pub struct (\w+)", mod_rs)])
            @test !isempty(snames)
            sname = snames[1]
            open(drv, "w") do io
                println(io, "#[path = ", repr(rs_ds), "]")
                println(io, "mod fir;")
                println(io, "fn main() {")
                println(io, "    let mut f = fir::", sname, "::new();")
                println(io, "    let xs: [f32; 64] = [", join((@sprintf("%.9e_f32", Float32(v)) for v in xs), ", "), "];")
                println(io, "    for &x in &xs { let y = f.process_sample_ds(fir::DsF32::from_f32(x)); println!(\"{:.17e}\", (y.hi as f64) + (y.lo as f64)); }")
                println(io, "}")
            end
            @test success(`rustc --edition 2024 -O -o $bin $drv`)
            y_rs = parse.(Float64, filter!(!isempty, split(read(`$bin`, String), '\n')))
            # Compare against Float32-quantized input in BigFloat(256) so we measure FIR precision, not input cast.
            y_bf_f32in = setprecision(BigFloat, 256) do
                x_bf = BigFloat.(Float32.(xs))
                Float64[Float64(sum(k <= n ? x_bf[n - k + 1] * h_bf[k] : zero(BigFloat) for k in 1:length(h_bf))) for n in 1:length(xs)]
            end
            rel_err = norm(y_rs .- y_bf_f32in) / max(norm(y_bf_f32in), 1e-30)
            @info "DS32 vs BigFloat(256) FIR parity" struct_name=sname rel_l2_err=rel_err
            @test rel_err <= 1e-13
        end

        # Fail closed when DS32 is combined with fixed-point-only RTL without explicit hardware Qm.n
        @test_throws ArgumentError normalize_recipe(Dict{String, Any}(
            "schemaVersion" => "0.3.0", "name" => "bad_ds32_sv", "workflow" => "FIR_SYNTHESIS",
            "quantization" => Dict{String, Any}("coeff_format" => "DS32"),
            "export" => Dict{String, Any}("targets" => ["systemverilog"]),
        ))
    end

    @testset "MultistageDecimator (÷2..÷32, Reversed Order, Aliasing & Rust DS32)" begin
        for M in (2, 4, 8, 16, 32)
            spec = MultistageDecimatorSpec(48_000.0 * M, M; target_stopband_db=140.0)
            res = design_multistage_decimator(spec)
            @test res.fs_out_hz == 48_000.0
            @test length(res.stages) == trailing_zeros(M) + 1
            # Strictly decreasing/non-increasing rates, non-decreasing tap counts (relaxed first -> sharpest last)
            for i in 1:(length(res.stages) - 1)
                @test res.stages[i].rate_in_hz >= res.stages[i + 1].rate_in_hz
                @test res.stages[i].n_taps <= res.stages[i + 1].n_taps
            end
            @test abs(res.total_dc_gain - 1.0) < 1e-14
            @test res.composite_worst_alias_atten_db >= 135.0
            for st in res.stages
                if st.kind == :halfband_div2
                    ctr = (st.n_taps + 1) >> 1
                    @test st.taps_f64[ctr] == 0.5
                    @test all(st.taps_f64[i] == 0.0 for i in 2:2:st.n_taps if i != ctr)
                end
            end
        end

        # Time-domain aliasing rejection (÷8, 384 kHz -> 48 kHz): 997 Hz passband + 44,500 Hz alias (folds to 3,500 Hz)
        spec8 = MultistageDecimatorSpec(384_000.0, 8; target_stopband_db=140.0)
        res8 = design_multistage_decimator(spec8)
        n_in = 8 * 1024
        x_in = Float64[0.5 * sin(2π * 997.0 * (n - 1) / 384_000.0) + 0.5 * sin(2π * 44_500.0 * (n - 1) / 384_000.0) for n in 1:n_in]
        y_out = _apply_decim_f64(res8, x_in)
        y_ss = y_out[513:end] # discard startup transient (final stage ~240 taps)
        mag_pb = _dft_bin_mag(y_ss, 997.0, 48_000.0)
        mag_al = _dft_bin_mag(y_ss, 3_500.0, 48_000.0)
        al_rej_db = 20.0 * log10(mag_pb / max(mag_al, 1e-15))
        @test abs(mag_pb - 0.5) < 0.01
        @test al_rej_db >= 115.0

        # BigFloat(256) time-domain parity with emitted Rust Double-Single decimator (÷8)
        if _has_rustc()
            tmp = mktempdir()
            rs_d8 = export_rust_multistage_decimator_ds(res8, joinpath(tmp, "decim8_ds.rs"))
            _check_rustc_lib(rs_d8)
            xs_s = Float64[0.25 * Float32(sin(0.19 * n)) for n in 1:(8 * 24)]
            y_bf = Float64.(apply_multistage_decimator_bigfloat(res8, xs_s; bits=256))
            drv = joinpath(tmp, "chk_d8.rs")
            bin = joinpath(tmp, "chk_d8")
            open(drv, "w") do io
                println(io, "#[path = ", repr(rs_d8), "]")
                println(io, "mod dm;")
                println(io, "fn main() {")
                println(io, "    let mut d = dm::MultistageDecimatorDs::new();")
                println(io, "    let xs: [f32; ", length(xs_s), "] = [", join((@sprintf("%.9e_f32", Float32(v)) for v in xs_s), ", "), "];")
                println(io, "    for chunk in xs.chunks_exact(8) {")
                println(io, "        let mut blk = [dm::DsF32::ZERO; 8];")
                println(io, "        for i in 0..8 { blk[i] = dm::DsF32::from_f32(chunk[i]); }")
                println(io, "        let y = d.process_block_ds(&blk);")
                println(io, "        println!(\"{:.17e}\", (y.hi as f64) + (y.lo as f64));")
                println(io, "    }\n}")
            end
            @test success(`rustc --edition 2024 -O -o $bin $drv`)
            y_rs = parse.(Float64, filter!(!isempty, split(read(`$bin`, String), '\n')))
            @test norm(y_rs .- y_bf) / max(norm(y_bf), 1e-30) <= 1e-13
        end
    end

    @testset "End-to-End Recipe: multistage_decimator_8x_ds32_shaped.toml" begin
        @test check_recipe(OQ_RECIPE_8X)["workflow"] == "MULTIRATE_FIR"
        tmp = mktempdir()
        r = compile_recipe(OQ_RECIPE_8X, tmp; render_plots=false)
        @test r.workflow == "MULTIRATE_FIR" && r.direction == :downsample
        @test isfile(r.manifest_path) && verify_manifest_v0(r.manifest) === true
        @test r.report["coeff_format"] == "DS32"
        @test r.report["composite_worst_alias_atten_db"] >= 210.0
        @test abs(r.report["total_dc_gain"] - 1.0) < 1e-14
        @test occursin("DsF32", read(r.global_exports[:rust_no_std][1], String))
        # the Q1.31 integers of the manifest are coarser than the double-single taps, and it says so
        ints = [Float64.(b["tapsInt"]) ./ 2.0^31 for b in r.manifest["payload"]["banks"]]
        H(f) = prod(abs(evalpoly(cis(-2π * f / s.rate_in_hz), h)) for (h, s) in zip(ints, r.design.stages))
        fs_low, fp, fs = r.design.fs_out_hz, r.design.spec.f_pass_hz, r.design.spec.f_stop_final_hz
        worst = maximum(maximum(H, range(max(fs_low / 2, m * fs_low - fp), min(4 * fs_low, m * fs_low + fp); length=20_001)) for m in 1:4)
        worst = max(worst, maximum(H, range(fs, fs_low / 2; length=20_001)))
        @test r.report["manifest_stopband_atten_db"] ≈ -20 * log10(worst) atol = 0.3
        @test r.report["manifest_stopband_atten_db"] < 210.0
        @test isfile(r.global_exports[:pcm_shaper][1])
        # Q1.23 coefficients cannot hold the 215 dB of the recipe; at 110 dB the report measures the quantized cascade
        q23(name, atten) = (p = joinpath(tmp, "$name.toml");
            write(p, replace(read(OQ_RECIPE_8X, String), "\"DS32\"" => "\"Q1.23\"", "atten_db = 215.0" => "atten_db = $atten"));
            compile_recipe(p, joinpath(tmp, name); render_plots=false))
        @test_throws r"Quantized realization stopband" q23("deep", 215.0)
        @test !isdir(joinpath(tmp, "deep"))
        rq = q23("shallow", 110.0)
        @test all(s -> s.taps_f64 == round.(s.taps_f64 .* 2^23) ./ 2^23, rq.design.stages)
        @test rq.report["composite_worst_alias_atten_db"] >= 110.0
        @info "÷8 DS32 + 16-bit shaper recipe" stage_taps=r.report["stage_taps"] alias_db=r.report["composite_worst_alias_atten_db"] pb_ripple_db=r.report["composite_passband_ripple_db"] snr_gain_db=r.report["output_quantizer"]["psychoacoustic_snr_gain_db"]
        if _has_rustc()
            _check_rustc_lib(r.global_exports[:rust_no_std][1])
            _check_rustc_lib(r.global_exports[:pcm_shaper][1])
        end
    end
end
