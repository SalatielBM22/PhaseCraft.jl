# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using JSON3
using JSONSchema
using TOML
using PhaseCraft
using PhaseCraft.Spec: FrequencyResponse, synthetic_transducer_fr
using PhaseCraft.SpectralFFTL: SpectralWorkspace, eval_freq_response!, unwrap_phase!
using PhaseCraft.Contracts
using PhaseCraft.FixedPoint: QFormatSpec
using PhaseCraft.AcousticImporters: MeasurementRecord
using PhaseCraft.CrossoversAndPhase
using PhaseCraft.ParametricWorkbench
using PhaseCraft.OracleBMOA: run_bmoa_audit
using PhaseCraft.ManifestV0Exporter: ManifestBankSpec
using PhaseCraft.CodegenCommon: extract_codegen_ir, eval_fixed_point_fir_reference
using PhaseCraft.RecipeRunner: compile_recipe, emit_manifest_v0_bundle, estimate_dsp_slices
using Random: MersenneTwister

const ADV_ROOT = normpath(joinpath(@__DIR__, ".."))
const ADV_MANIFEST_SCHEMA = joinpath(ADV_ROOT, "spec", "dsp-coeff-manifest.schema.json")
const ADV_RECIPE_SCHEMA = joinpath(ADV_ROOT, "spec", "compiler-recipe.schema.json")
const ADV_PY_VERIFIER = joinpath(ADV_ROOT, "scripts", "verify_manifest_python.py")

_adv_py_verify(path) = JSON3.read(read(`python3 $ADV_PY_VERIFIER $path $ADV_MANIFEST_SCHEMA`, String), Dict{String, Any})

# Bit-exact RTL check: simulate the generated SV with Icarus and compare every bank against the Int128 oracle.
function _adv_sim_sv(sv_path::AbstractString, manifest::AbstractDict, x::Vector{Int64}, tmp::AbstractString)
    ir = extract_codegen_ir(manifest; schema_path=ADV_MANIFEST_SCHEMA, require_fir_policy=true)
    nb = (ir.topology in ("FARROW_MODIFIED", "FARROW_TRANSPOSED") && length(ir.banks) > 1) ? length(ir.banks) : 1
    src = read(sv_path, String)
    mname = match(r"\nmodule (\w+)", src)[1]
    # shortcut: Icarus (12 and 13) lacks unpacked-array parameters and nested '{...} initializers, so the test copy
    # turns both tables into variables loaded element-by-element from the manifest IR in an `initial` block
    nt = length(ir.banks[1].taps_int)
    init = ["COEFFS[$(b - 1)][$(t - 1)] = $(v < 0 ? "-" : "")64'sd$(abs(v));" for b in 1:nb for (t, v) in enumerate(ir.banks[b].taps_int)]
    anti = ["BANK_ANTI[$(b - 1)] = 1'b$(ir.banks[b].symmetry == "ODD_ANTISYMMETRIC" ? 1 : 0);" for b in 1:nb]
    src = replace(src, r"    localparam logic signed \[COEFF_W-1:0\] COEFFS .*?\n    \};\n"s =>
        "    logic signed [COEFF_W-1:0] COEFFS [0:$(nb - 1)][0:$(nt - 1)];\n    initial begin\n        " * join(init, "\n        ") * "\n    end\n")
    src = replace(src, r"    localparam bit BANK_ANTI .*?;\n" =>
        "    bit BANK_ANTI [0:$(nb - 1)];\n    initial begin\n        " * join(anti, "\n        ") * "\n    end\n")
    occursin("localparam logic signed [COEFF_W-1:0] COEFFS", src) && error("COEFFS table rewrite failed")
    dut = joinpath(tmp, "dut_$(mname).sv")
    write(dut, src)
    in_txt, out_txt = joinpath(tmp, "in_$(mname).txt"), joinpath(tmp, "out_$(mname).txt")
    write(in_txt, join(string.(x), "\n") * "\n")
    tb = joinpath(tmp, "tb_$(mname).sv")
    write(tb, """
    module tb;
      logic clk = 1'b0, rst_n = 1'b0, in_valid = 1'b0;
      logic signed [$(ir.w_in - 1):0] in_sample = '0;
      logic out_valid;
      logic signed [$(ir.w_out - 1):0] out_sample;
      $(mname) dut(.clk(clk), .rst_n(rst_n), .in_valid(in_valid), .in_sample(in_sample), .out_valid(out_valid), .out_sample(out_sample)$(nb > 1 ? ", .out_subfilter()" : ""));
      always #5 clk = ~clk;
      integer fin, fout, v;
      initial begin
        fin = \$fopen("$(in_txt)", "r");
        fout = \$fopen("$(out_txt)", "w");
        repeat (3) @(posedge clk);
        @(negedge clk) rst_n = 1'b1;
        while (\$fscanf(fin, "%d\\n", v) == 1) begin
          @(negedge clk);
          in_valid = 1'b1;
          in_sample = v;
        end
        @(negedge clk) in_valid = 1'b0;
        repeat (6) @(posedge clk);
        \$fclose(fout);
        \$finish;
      end
      always @(posedge clk) if (out_valid) \$fdisplay(fout, "$(join(fill("%0d", nb), " "))", $(join(["dut.out_reg[$b]" for b in 0:(nb - 1)], ", ")));
    endmodule
    """)
    vvp = joinpath(tmp, "$(mname).vvp")
    run(pipeline(`iverilog -g2012 -o $vvp $tb $dut`; stderr=devnull))
    run(pipeline(`vvp -n $vvp`; stdout=devnull))
    rows = [parse.(Int64, split(l)) for l in eachline(out_txt) if !isempty(strip(l))]
    length(rows) == length(x) || return false
    return all(b -> [r[b] for r in rows] == eval_fixed_point_fir_reference(x, ir.banks[b].taps_int, ir), 1:nb)
end

function _adv_stimulus(w_in::Int, n::Int)
    lo, hi = -(Int64(1) << (w_in - 1)), (Int64(1) << (w_in - 1)) - 1
    x = rand(MersenneTwister(0x09), lo:hi, n)
    x[1:8] .= lo # full-scale negative run stresses the (W+1)-bit pre-adder and saturation
    x[9:16] .= hi
    return x
end

@testset "Adversarial Cases, Quantized-Tap Metrology & Multirate CLI" begin
    @testset "Bessel HP :minimum is causal (s -> 1/s, 1/s = -j/u)" begin
        f = exp.(range(log(1.0), log(20_000.0); length=4000))
        fc = 1000.0
        for N in 1:6
            xo_hp = CrossoverSpec(:bessel, :high_pass, N, fc; phase_mode=:minimum)
            H = eval_crossover_response(xo_hp, f)
            # Exact identity for real-coefficient prototypes: H_hp(f) = conj(H_lp(fc^2 / f))
            H_lp_ref = eval_crossover_response(CrossoverSpec(:bessel, :low_pass, N, fc; phase_mode=:minimum), fc^2 ./ f)
            @test maximum(abs.(H .- conj.(H_lp_ref))) < 1e-12
            # angle(H) -> +N*pi/2 as f -> 0+ (mod 2pi) and -> 0 as f -> inf
            @test abs(angle(H[1] * cis(-N * π / 2))) < 0.01
            @test abs(angle(eval_crossover_response(xo_hp, [1000.0 * fc])[1])) < 0.01
            # Minimum-phase causality: group delay strictly positive everywhere
            ph = unwrap_phase!(zeros(length(f)), H)
            gd = [-(ph[i + 1] - ph[i]) / (2π * (f[i + 1] - f[i])) for i in 1:(length(f) - 1)]
            @test minimum(gd) > 0.0
            # LP(fc) * HP(fc) cascade: phase sweeps +N*pi/2 -> -N*pi/2 monotonically (total -N*pi)
            f_bp = exp.(range(log(fc / 1e4), log(fc * 1e4); length=6000))
            H_bp = eval_crossover_response(CrossoverSpec(:bessel, :low_pass, N, fc; phase_mode=:minimum), f_bp) .*
                   eval_crossover_response(CrossoverSpec(:bessel, :high_pass, N, fc; phase_mode=:minimum), f_bp)
            ph_bp = unwrap_phase!(zeros(length(f_bp)), H_bp)
            @test abs((ph_bp[end] - ph_bp[1]) + N * π) < 0.02
            @test all(diff(ph_bp) .< 0.0)
        end
    end

    @testset "Horbach-Keele directivity crossover vs :hermite_c2" begin
        f = collect(range(10.0, 20_000.0; length=8000))
        fc, R, a_db = 400.0, 2.5, -6.0
        a = 10.0^(a_db / 20.0)
        H_lp = real.(eval_crossover_response(CrossoverSpec(:horbach_keele, :low_pass, 4, fc; hk_ratio=R, hk_atten_db=a_db), f))
        H_hp = real.(eval_crossover_response(CrossoverSpec(:horbach_keele, :high_pass, 4, fc; hk_ratio=R, hk_atten_db=a_db), f))
        @test maximum(abs.(H_lp .+ H_hp .- 1.0)) < 1e-15           # on-axis complementary sum
        @test all(H_lp[f .<= fc] .== 1.0) && all(H_lp[f .>= R * fc] .== 0.0)
        @test all(diff(H_lp) .<= 1e-15) && all(0.0 .<= H_lp .<= 1.0)
        # Off-axis response at the design angle is pinned to `a` across the whole transition (Part 1, slide 11)
        phi_c = acos(a)
        tr = findall(x -> fc < x < R * fc, f)
        off = [H_lp[k] * cos(phi_c * f[k] / fc) + H_hp[k] * cos(phi_c * f[k] / (R * fc)) for k in tr]
        @test maximum(abs.(off .- a)) < 1e-12
        @test_throws ArgumentError CrossoverSpec(:horbach_keele, :low_pass, 4, fc; hk_ratio=4.0, hk_atten_db=-20.0)
        @test_throws ArgumentError CrossoverSpec(:horbach_keele, :low_pass, 4, fc; hk_atten_db=0.0)
        # :hermite_c2 keeps the former symmetric quintic transition
        H2 = real.(eval_crossover_response(CrossoverSpec(:hermite_c2, :high_pass, 4, fc; hk_ratio=1.5), [fc / 1.5, fc, fc * 1.5]))
        @test H2 ≈ [0.0, 0.5, 1.0] atol = 1e-15
    end

    @testset "Windowed synthesis: exact (N-1)/2 centering for even and odd N" begin
        fs = 48_000.0
        xo_lin = CrossoverSpec(:linkwitz_riley, :low_pass, 4, 2000.0; phase_mode=:linear)
        xo_min = CrossoverSpec(:linkwitz_riley, :low_pass, 4, 2000.0; phase_mode=:minimum)
        errs = Float64[]
        for N in (1024, 1025), xo in (xo_lin, xo_min)
            res = compile_parametric_workbench(WorkbenchSpec("adv_win_$(N)"; fs_hz=fs, n_taps=N, synthesis_method=:windowed,
                window_kind=:blackman_harris_4term, crossovers=[xo]))
            pb = findall(fk -> 50.0 <= fk <= 1500.0, res.freqs_hz)
            resid = maximum(abs(angle(res.H_realized[k] * conj(res.H_target[k]) * cis(2π * res.freqs_hz[k] / fs * 0.5 * (N - 1)))) for k in pb)
            # a 0.5-sample bias would leave 2*pi*1500/48000*0.5 = 0.098 rad here
            @test resid < (xo === xo_lin ? 1e-9 : 0.02)
            xo === xo_lin && @test res.taps_f64 == reverse(res.taps_f64)
            xo === xo_lin && push!(errs, res.max_band_err_db)
        end
        @test abs(errs[1] - errs[2]) < 0.05
    end

    @testset "workbench_to_manifest_v0: metrics measured on taps_q, no hard-coded values" begin
        wb = WorkbenchSpec("adv_wb_manifest"; fs_hz=48_000.0, n_taps=255, synthesis_method=:windowed,
            window_kind=:blackman_harris_4term, crossovers=[CrossoverSpec(:linkwitz_riley, :low_pass, 4, 2000.0; phase_mode=:linear)])
        res = compile_parametric_workbench(wb)
        q = QFormatSpec(4, 20)
        m = workbench_to_manifest_v0(res; coeff_format=q, schema_path=ADV_MANIFEST_SCHEMA)
        vm = m["oracleProvenance"]["verifiedMetrics"]
        @test vm["stopbandAttenuationDb"] != 80.0 && vm["maxOracleErrorUlps"] != 0.5
        taps_q = Float64.(m["payload"]["banks"][1]["tapsInt"]) ./ exp2(q.frac_bits)
        aud = run_bmoa_audit(taps_q; n_samples=length(taps_q) + 128, bits=256)
        @test vm["maxOracleErrorUlps"] == max(aud.worst_direct_ulps, aud.worst_fma_ulps)
        ws = SpectralWorkspace(wb.n_fft)
        H_q = eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, taps_q)
        peak = maximum(abs, res.H_target)
        stop = findall(h -> abs(h) < 0.05 * peak, res.H_target)
        @test vm["stopbandAttenuationDb"] ≈ -20.0 * log10(maximum(abs.(abs.(H_q[stop]) .- abs.(res.H_target[stop]))) / peak) rtol = 1e-12
        @test m["oracleProvenance"]["realizedDenseGridFactor"] == wb.n_fft ÷ wb.n_taps
        # Budget = realized symmetric-folded multipliers on DSP48E1 (Q1.23 + pre-adder = 25 b x Q4.20 = 24 b -> 2 slices)
        ti = Int64.(m["payload"]["banks"][1]["tapsInt"])
        n_mult = count(!=(0), ti[1:cld(length(ti), 2)])
        @test m["payload"]["parhiSchedule"]["targetResourceBudgets"] ==
              [Dict{String, Any}("siliconFamily" => "XC7A50T", "maxDspSlices" => 2 * n_mult, "maxBramTiles" => 0, "syncResetRequired" => true)]
        @test estimate_dsp_slices("XC7A50T", 25, 24, n_mult) == 2 * n_mult > 4
        # A coarser coefficient grid is a new filter: the measured attenuation must degrade accordingly
        m10 = workbench_to_manifest_v0(res; coeff_format=QFormatSpec(1, 9), schema_path=ADV_MANIFEST_SCHEMA)
        @test m10["oracleProvenance"]["verifiedMetrics"]["stopbandAttenuationDb"] < vm["stopbandAttenuationDb"] - 10.0
        # Minimum-phase workbench recertifies Schur-Cohn on taps_q (was a FieldError on max_reflection)
        res_mp = compile_parametric_workbench(WorkbenchSpec("adv_wb_minphase"; fs_hz=48_000.0, n_taps=127,
            synthesis_method=:minphase_kolmogorov, crossovers=[CrossoverSpec(:linkwitz_riley, :low_pass, 4, 2000.0; phase_mode=:minimum)]))
        m_mp = workbench_to_manifest_v0(res_mp; schema_path=ADV_MANIFEST_SCHEMA)
        sc = m_mp["oracleProvenance"]["verifiedMetrics"]["schurCohnMaxReflection"]
        @test sc === nothing || 0.0 < sc < 1.0
    end

    @testset "validate_workbench_against_measurement (closed loop via PlantValidation)" begin
        fs = 48_000.0
        f = exp.(range(log(10.0), log(23_000.0); length=600))
        flat = MeasurementRecord(FrequencyResponse(f, fill(83.0, length(f))), nothing, :frd, :deg, Dict{String, String}())
        bump = MeasurementRecord(FrequencyResponse(f, [83.0 + 6.0 * exp(-log(fk / 1000.0)^2 / 0.1) for fk in f]), nothing, :frd, :deg, Dict{String, String}())
        mk(meas) = compile_parametric_workbench(WorkbenchSpec("adv_closed_loop"; fs_hz=fs, n_taps=1025, synthesis_method=:windowed,
            window_kind=:blackman_harris_4term, measurement=meas, crossovers=[CrossoverSpec(:linkwitz_riley, :low_pass, 4, 4000.0; phase_mode=:linear)]))
        res_flat = mk(flat)
        res_bump = mk(bump)
        # Crossover closed loop compared against explicit crossover target abs.(H_target)
        rep_flat = validate_workbench_against_measurement(res_flat; closed_loop_target_mag=abs.(res_flat.H_target))
        rep_bump = validate_workbench_against_measurement(res_bump; closed_loop_target_mag=abs.(res_bump.H_target))
        @test rep_flat.weighted_erb_rms_mag_err_db < 1.0
        @test rep_bump.weighted_erb_rms_mag_err_db > rep_flat.weighted_erb_rms_mag_err_db + 0.5
        # Default closed_loop_target_mag=nothing validates against flat 0 dB acoustic target
        res_unity = compile_parametric_workbench(WorkbenchSpec("adv_cl_unity"; fs_hz=fs, n_taps=63,
            synthesis_method=:windowed, window_kind=:blackman_harris_4term, measurement=flat))
        rep_unity = validate_workbench_against_measurement(res_unity)
        @test rep_unity.weighted_erb_rms_mag_err_db < 1e-6
        @test_throws ArgumentError validate_workbench_against_measurement(compile_parametric_workbench(
            WorkbenchSpec("adv_no_meas"; fs_hz=fs, n_taps=63, window_kind=:blackman_harris_4term)))
    end

    @testset "SV symmetry pre-adder folding: N_MULT = ceil(N/2) and bit-exact RTL" begin
        tmp = mktempdir()
        rec = Dict{String, Any}("seed" => 9, "projectScope" => "SHARED")
        q15, q16 = QFormatSpec(1, 15), QFormatSpec(2, 16)
        cases = [ # (name, symmetry, taps, output format -> right shift K = 31 - frac)
            ("adv_type3_odd", "ODD_ANTISYMMETRIC", Int64[1200, -3400, 0, 3400, -1200], q15),
            ("adv_type1_odd", "EVEN_SYMMETRIC", Int64[-900, 4100, 30000, 4100, -900], q15),
            ("adv_type2_even", "EVEN_SYMMETRIC", Int64[-700, 2500, 21000, 21000, 2500, -700], q15),
            ("adv_none", "NONE", Int64[16000, -8000, 4000, 1000], q15),
            ("adv_single", "EVEN_SYMMETRIC", Int64[30000], q15),
            ("adv_k1", "NONE", Int64[3000, -2000, 1000], QFormatSpec(1, 30)),
            ("adv_k0", "NONE", Int64[3000, -2000, 1000], QFormatSpec(1, 31)),
        ]
        have_iverilog = Sys.which("iverilog") !== nothing
        have_verilator = Sys.which("verilator") !== nothing
        for (name, sym, taps, q_out) in cases
            out = emit_manifest_v0_bundle(rec, tmp, name; topology=sym == "NONE" ? "FIR_TRANSPOSED" : "FIR_SYMMETRIC_FOLDED",
                synthesis="HOUSEHOLDER_QR_WLS", fs_in=48_000, fs_out=48_000, q_in=q15, q_coeff=q16, q_out=q_out,
                banks=[ManifestBankSpec("b0", sym, taps)], ripple_db=0.0, atten_db=0.0, targets=[CODEGEN_SV_FIR], spdx="MPL-2.0")
            sv = out.codegen.paths[CODEGEN_SV_FIR]
            n_mult = sym == "NONE" ? length(taps) : cld(length(taps), 2)
            @test occursin("localparam int N_MULT = $(n_mult);", read(sv, String))
            @test out.manifest["payload"]["parhiSchedule"]["symmetryPreAdderFolded"] == (sym != "NONE")
            have_iverilog && @test _adv_sim_sv(sv, out.manifest, _adv_stimulus(16, 200), tmp)
            have_verilator && @test success(pipeline(`verilator --lint-only -Wall $sv`; stdout=devnull))
        end
        # Fail-closed: a bank that lies about its symmetry (hash-valid manifest) must never be folded
        @test_throws ArgumentError emit_manifest_v0_bundle(rec, tmp, "adv_bad_sym"; topology="FIR_SYMMETRIC_FOLDED",
            synthesis="HOUSEHOLDER_QR_WLS", fs_in=48_000, fs_out=48_000, q_in=q15, q_coeff=q16, q_out=q15,
            banks=[ManifestBankSpec("b0", "EVEN_SYMMETRIC", Int64[1000, 2000, 3000])], ripple_db=0.0, atten_db=0.0,
            targets=[CODEGEN_SV_FIR], spdx="MPL-2.0")
        have_iverilog || @info "Adversarial metrology: 'iverilog' not in PATH; skipped bit-exact RTL simulation"
    end

    @testset "Native-width DSP slice budget (estimate_dsp_slices)" begin
        # <= 18-bit operands: one hard multiplier per product everywhere (CIC comp: Q1.15 + pre-adder x Q2.16)
        for fam in ("XC7A50T", "LFE5U_25F", "LFE5U_45F", "GW5A_25", "CYCLONE_V")
            @test estimate_dsp_slices(fam, 17, 18, 16) == 16
        end
        # > 18-bit operands (Farrow: Q1.23 + pre-adder = 25 b x Q5.23 = 28 b): DSP48E1 25x18 -> 2, 18x18 -> 4
        @test estimate_dsp_slices("XC7A50T", 25, 28, 30) == 60
        @test estimate_dsp_slices("LFE5U_45F", 25, 28, 30) == 120
        @test estimate_dsp_slices("XC7A50T", 18, 25, 1) == 1 # the 18 x 25 orientation is also native
        @test_throws ArgumentError estimate_dsp_slices("ICE40UP5K", 16, 16, 1)
    end

    @testset "FFTW-free: closed-form/DPSS windows and direct BigFloat DFT oracle" begin
        # (sum, sum of squares) of DSP.jl 0.8.7 DSP.Windows (peak-normalized, symmetrized) captured before its removal
        golden = [(:bartlett, 128, 64.0, 43.005291005291014), (:bartlett, 129, 64.0, 42.671875),
            (:hann, 128, 63.50971516835725, 47.63957386731342), (:hann, 129, 64.0, 48.0),
            (:hamming, 128, 68.66966413341042, 50.49041040085166), (:hamming, 129, 69.20000000000002, 50.8736),
            (:blackman, 128, 53.35338412730721, 38.70361579359922), (:blackman, 129, 53.76000000000001, 38.988800000000005),
            (:tukey, 128, 95.24992349090586, 87.3123469232323), (:tukey, 129, 96.0, 88.0),
            (:lanczos, 128, 74.870224549882, 57.340976825373886), (:lanczos, 129, 75.45209943854702, 57.7806934763136),
            (:cosine, 128, 80.85277253997698, 63.50971516835725), (:cosine, 129, 81.48324020654616, 64.0),
            (:dpss, 128, 52.2862941391944, 37.80985095178495), (:dpss, 129, 52.680617628555005, 38.084954928937265)]
        for (kind, N, s1, s2) in golden
            w = PhaseCraft.WindowCatalog.build_window(kind, N)
            @test isapprox(sum(w), s1; rtol=1e-13) && isapprox(sum(abs2, w), s2; rtol=1e-13)
        end
        @test_throws ArgumentError PhaseCraft.WindowCatalog.dpss_window(16, 8.0)
        # Butterfly-free DFT: unit impulse -> flat spectrum, and FFTL BigFloat parity on random taps
        X = PhaseCraft.OracleBMOA.direct_bigfloat_dft([1.0, 0.0, 0.0], 8; bits=256)
        @test all(x -> abs(x - 1) < big(1e-70), X)
        par = PhaseCraft.OracleBMOA.verify_fftl_bigfloat_parity(collect(range(-0.5, 0.5; length=37)) .^ 3; bits=256)
        @test par.rel_err_fftl_bf_vs_direct_dft_bf < 1e-65 && par.rel_err_f64_vs_direct_dft_bf < 1e-14
    end

    @testset "CLI multirate workflows: CIC+comp, half-band, Farrow ASRC (< -140 dB), sparse manifest" begin
        tmp = mktempdir()
        rschema = JSONSchema.Schema(JSON3.read(read(ADV_RECIPE_SCHEMA, String), Dict{String, Any}))
        have_iverilog = Sys.which("iverilog") !== nothing
        for (file, wf, n_banks) in (("cic_compensation_ddc.toml", "MULTIRATE_FIR", 1), ("farrow_asrc_140db.toml", "FRACTIONAL_DELAY", 6))
            path = joinpath(ADV_ROOT, "examples", "recipes", file)
            @test JSONSchema.validate(rschema, TOML.parsefile(path)) === nothing
            res = compile_recipe(path, joinpath(tmp, file))
            @test res.workflow == wf
            py = _adv_py_verify(res.manifest_path)
            @test py["status"] == "PASS" && py["banksCount"] == n_banks
            @test py["payloadSha256"] == res.manifest["integrity"]["payloadSha256"]
            @test py["tapsBinarySha256"] == res.manifest["integrity"]["tapsBinarySha256"]
            @test isfile(res.mem_path) && isfile(res.coe_path)
            rs = res.codegen.paths[CODEGEN_RUST_FIR]
            @test success(`rustc --edition=2024 --crate-type=lib -D warnings -o $(joinpath(tmp, "lib$(lowercase(wf)).rlib")) $rs`)
            @test success(`python3 -m py_compile $(res.codegen.paths[CODEGEN_AMARANTH_FIR])`)
            have_iverilog && @test _adv_sim_sv(res.codegen.paths[CODEGEN_SV_FIR], res.manifest, _adv_stimulus(res.manifest["payload"]["fixedPoint"]["inputFormat"]["totalBits"], 160), tmp)
            vm = res.manifest["oracleProvenance"]["verifiedMetrics"]
            budgets = Dict(b["siliconFamily"] => b["maxDspSlices"] for b in res.manifest["payload"]["parhiSchedule"]["targetResourceBudgets"])
            if wf == "FRACTIONAL_DELAY"
                @test budgets == Dict("XC7A50T" => 60, "LFE5U_45F" => 120)
                @test res.manifest["payload"]["topology"] == "FARROW_MODIFIED"
                @test vm["worstCaseImagingDb"] < -140.0 && vm["worstCaseImagingDb"] == res.realized.worst_case_imaging_db
            else
                @test budgets == Dict("LFE5U_25F" => 16, "XC7A50T" => 16, "GW5A_25" => 16)
                @test vm["stopbandAttenuationDb"] >= 40.0 && vm["stopbandAttenuationDb"] == res.realized.atten_db
            end
        end

        hb_path = joinpath(tmp, "hb.toml")
        write(hb_path, """
        schemaVersion = "0.2.0"
        name = "adv_half_band"
        workflow = "MULTIRATE_FIR"
        n_taps = 23
        [constraints]
        fs_hz = 96000.0
        [multirate]
        topology = "half_band"
        passband_edge = 0.4
        coeff_format = "Q1.17"
        input_format = "Q1.23"
        [export]
        targets = ["manifest", "systemverilog"]
        """)
        @test JSONSchema.validate(rschema, TOML.parsefile(hb_path)) === nothing
        hb = compile_recipe(hb_path, joinpath(tmp, "hb"))
        taps_hb = hb.manifest["payload"]["banks"][1]["tapsInt"]
        @test count(==(0), taps_hb) == count(==(0.0), hb.design.taps) # V-N zeros survive quantization exactly
        @test hb.manifest["payload"]["clocking"]["outputSampleRateHz"] == 48_000
        @test _adv_py_verify(hb.manifest_path)["status"] == "PASS"
        have_iverilog && @test _adv_sim_sv(hb.codegen.paths[CODEGEN_SV_FIR], hb.manifest, _adv_stimulus(24, 120), tmp)

        # Sparse FIR_SYNTHESIS honours canonical [export] targets
        fr = synthetic_transducer_fr(48_000.0; n_points=256)
        open(joinpath(tmp, "meas.csv"), "w") do io
            println(io, "freq_hz,mag_db,phase_rad")
            foreach(i -> println(io, "$(fr.freqs_hz[i]),$(fr.mag_db[i]),$(fr.phase_rad[i])"), eachindex(fr.freqs_hz))
        end
        sp_path = joinpath(tmp, "sparse.toml")
        write(sp_path, """
        schemaVersion = "0.2.0"
        name = "adv_sparse"
        workflow = "FIR_SYNTHESIS"
        seed = 7
        measured_csv = "meas.csv"
        target = "harman"
        phase_classes = ["MINIMUM_KOLMOGOROV"]
        [solver]
        method = "sobol_qmc"
        pop_size = 8
        f_calls_limit = 16
        [representation]
        format = "Q1.17"
        [representation.sparsity]
        mode = "l1_reweighted"
        [constraints]
        fs_hz = 48000.0
        n_min = 15
        n_max = 48
        max_group_delay_ms = 3.0
        max_preringing_db = -1.0
        max_band_error_db = 6.0
        min_stopband_atten_db = 0.0
        max_true_peak_dbtp = -1.0
        quantization = "Q1.17"
        [optimizer]
        pop_size = 8
        f_calls_limit = 16
        [export]
        targets = ["manifest", "rust_no_std"]
        """)
        @test JSONSchema.validate(rschema, TOML.parsefile(sp_path)) === nothing
        sp = compile_recipe(sp_path, joinpath(tmp, "sparse"); render_plots=false)
        @test sp.manifest_path !== nothing && _adv_py_verify(sp.manifest_path)["status"] == "PASS"
        @test success(`rustc --edition=2024 --crate-type=lib -D warnings -o $(joinpath(tmp, "libsparse.rlib")) $(sp.codegen.paths[CODEGEN_RUST_FIR])`)
    end
end
