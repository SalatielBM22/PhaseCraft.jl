# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# A sparse FIR takes any coefficient format; only the exporter that needs a limit checks it.
using Test
using JSON3
using Random
using TOML
using WAV: wavread
using PhaseCraft
using PhaseCraft.CodegenCommon: extract_codegen_ir, eval_fixed_point_fir_reference
using PhaseCraft.CodegenRustDoubleSingle: export_rust_fir_double_single, export_rust_fir_double_single_taps
using PhaseCraft.FixedPoint: QFormatSpec, compute_l1_acc_bits
using PhaseCraft.GlobalExporter: _build_aux_manifest_v0
using PhaseCraft.ManifestV0Exporter: ManifestBankSpec, verify_manifest_v0
using PhaseCraft.RecipeRunner: compile_recipe, normalize_recipe
using PhaseCraft.SparseConvexFIR: SparseConvexResult, export_sv_sparse_fir, export_sv_sparse_fir_tdm

const SF_ROOT = normpath(joinpath(@__DIR__, ".."))
const SF_BASE = joinpath(SF_ROOT, "examples", "recipes", "sparse_fir_rust_nostd.toml")
const SF_SOFTWARE = ["manifest", "wav", "txt", "rust_no_std", "rust_ds32"]
const SF_ROM = ["amaranth", "coe", "mem"]

# The published sparse example with another [quantization] and [export]
function _sf_recipe(fmt; input=nothing, exports=Dict{String, Any}())
    d = TOML.parsefile(SF_BASE)
    d["quantization"]["coeff_format"] = fmt
    input === nothing || (d["quantization"]["input_format"] = input)
    d["export"] = exports
    return d
end
_sf_targets(t...) = Dict{String, Any}("targets" => collect(String, t))

function _sf_compile(tmp, name, recipe)
    path = joinpath(tmp, "$name.toml")
    open(io -> TOML.print(io, recipe), path, "w")
    return compile_recipe(path, joinpath(tmp, name); render_plots=false)
end

function _sf_result(ints::Vector{Int64}, q::QFormatSpec)
    taps, n, k = ints ./ exp2(q.frac_bits), length(ints), count(!iszero, ints)
    return SparseConvexResult(taps, taps, ints, q, findall(!iszero, ints) .- 1, n, n, k, 1 - k / n, 0.0, 0.0, 0.0, sum(abs, taps))
end

# Convolution in exact arithmetic, one rounding half to even, then symmetric saturation
function _sf_reference(ints, x, frac, width)
    top = big(2)^(width - 1) - 1
    return [clamp(round(BigInt, sum(big(ints[k]) * x[n - k + 1] for k in 1:min(n, length(ints))) // big(2)^frac, RoundNearest), -top, top) for n in eachindex(x)]
end

# Noise, small values that make ties, the largest output of each sign, and the most negative sample
function _sf_stimulus(ints, width, rng)
    top = 2^(width - 1) - 1
    return Int64[rand(rng, -top:top, 120); rand(rng, -3:3, 120); -top .* sign.(reverse(ints)); top .* sign.(reverse(ints));
        fill(-top - 1, length(ints))]
end

function _sf_simulate(tmp, sv, mod, x, width; tdm_cycles=0, params="")
    haskey(ENV, "CI") && @test Sys.which("iverilog") !== nothing
    Sys.which("iverilog") === nothing && return nothing
    tb, vvp = joinpath(tmp, "tb.sv"), joinpath(tmp, "tb.vvp")
    write(tb, """
    module tb;
      logic clk = 0, rst_n = 0, in_valid = 0, out_valid;
      logic signed [$(width - 1):0] in_sample = 0, out_sample;
      logic signed [$(width - 1):0] xs [0:$(length(x) - 1)];
      $mod $(isempty(params) ? "" : "#($params) ")u (.clk, .rst_n, .in_valid, .in_sample, .out_valid, .out_sample$(tdm_cycles > 0 ? ", .busy()" : ""));
      always #5 clk = ~clk;
      always @(posedge clk) if (out_valid) \$display("%0d", out_sample);
      initial begin
    $(join(("    xs[$(i - 1)] = $(v < 0 ? "-" : "")$width'sd$(abs(v));" for (i, v) in enumerate(x)), "\n"))
        repeat (300) @(negedge clk);
        rst_n = 1;
        for (int i = 0; i < $(length(x)); i++) begin
          @(negedge clk) begin in_sample = xs[i]; in_valid = 1; end
          @(negedge clk) in_valid = 0;
          repeat ($tdm_cycles) @(negedge clk);
        end
        repeat (10) @(negedge clk);
        \$finish;
      end
    endmodule
    """)
    run(pipeline(`iverilog -g2012 -o $vvp $tb $sv`; stderr=devnull))
    return tryparse.(Int64, readlines(`vvp -n $vvp`))[1:length(x)]
end

@testset "Sparse FIR in every coefficient format" begin
    @testset "check: a format is refused only by what cannot hold it" begin
        for fmt in ("Q1.31", "Q2.1", "Q2.0", "FLOAT32", "FLOAT64", "DS32"), exports in (Dict{String, Any}(), _sf_targets(SF_SOFTWARE...))
            @test normalize_recipe(_sf_recipe(fmt; exports))["quantization"]["coeff_format"] == fmt
        end
        for fmt in ("Q1.31", "Q2.1", "Q2.0")
            @test normalize_recipe(_sf_recipe(fmt; exports=_sf_targets("systemverilog", SF_ROM...))) isa Dict
        end
        for fmt in ("FLOAT32", "FLOAT64", "DS32"), target in ("systemverilog", SF_ROM...)
            @test_throws r"incompatible with the fixed-point target" normalize_recipe(_sf_recipe(fmt; exports=_sf_targets("manifest", target)))
        end
        @test_throws r"not FLOAT16" normalize_recipe(_sf_recipe("FLOAT16"))
        # 48 bits per coefficient, always; 47 fractional bits in the accumulator, only where a manifest is written
        @test_throws r"48 bits" normalize_recipe(_sf_recipe("Q2.47"))
        @test normalize_recipe(_sf_recipe("Q1.33")) isa Dict
        @test_throws r"47 fractional bits" normalize_recipe(_sf_recipe("Q1.33"; exports=_sf_targets("manifest")))
        with_oq = _sf_recipe("Q1.33")
        with_oq["quantization"]["output_quantizer"] = Dict{String, Any}("policy" => "tpdf_dither", "target_bits" => 16)
        @test_throws r"47 fractional bits" normalize_recipe(with_oq)
        @test normalize_recipe(_sf_recipe("Q1.30"; input="Q1.17", exports=_sf_targets("manifest"))) isa Dict
        for fmt in ("Q1.31", "FLOAT64", "DS32")
            @test_throws r"47 fractional bits" normalize_recipe(_sf_recipe(fmt; input="Q1.17", exports=_sf_targets("manifest")))
        end
        # The same accumulator limit used to reach [specification.phase] only while compiling
        phase(fmt) = Dict{String, Any}("schemaVersion" => "0.3.0", "name" => "pp", "workflow" => "FIR_SYNTHESIS",
            "specification" => Dict{String, Any}("fs_hz" => 48000.0, "passband_edge" => 0.2, "stopband_edge" => 0.4,
                "phase" => Dict{String, Any}("policy" => "linear")),
            "design" => Dict{String, Any}("n_taps" => 63), "quantization" => Dict{String, Any}("coeff_format" => fmt))
        @test_throws r"47 fractional bits" normalize_recipe(phase("Q1.33"))
        @test_throws r"samples 20 \(Q4\.20\)" normalize_recipe(_sf_recipe("Q1.31"; input="Q4.20", exports=_sf_targets("manifest")))
        @test all(normalize_recipe(phase(f)) isa Dict for f in ("Q1.32", "FLOAT32", "FLOAT64", "DS32"))
    end

    tmp = mktempdir()
    # Requested format, integer format of the manifest, samples
    @testset "compile $fmt: the files hold the filter that was judged" for (fmt, held, sample, input) in (
        ("Q1.17", "Q1.17", "Q1.23", nothing), ("Q1.17", "Q1.17", "Q1.17", "Q1.17"), ("Q1.31", "Q1.31", "Q1.15", nothing),
        ("FLOAT32", "Q1.23", "Q1.23", nothing), ("FLOAT64", "Q1.31", "Q1.15", nothing), ("DS32", "Q1.31", "Q1.15", nothing))
        rom = startswith(fmt, "Q") ? SF_ROM : String[]
        name = "c_$(replace(fmt, "." => "_"))_$(something(input, "default")[end-1:end])"
        res = _sf_compile(tmp, name, _sf_recipe(fmt; input, exports=_sf_targets(SF_SOFTWARE..., rom..., "latex")))
        sp, p = res.moo.winner.sparse, res.manifest["payload"]
        ints = Int64.(p["banks"][1]["tapsInt"])
        label(k) = "Q$(p["fixedPoint"][k]["intBits"]).$(p["fixedPoint"][k]["fracBits"])"
        @test verify_manifest_v0(res.manifest)
        @test label("coeffFormat") == held && label("inputFormat") == label("outputFormat") == sample
        @test ints == sp.coeffs_int && sp.zero_fraction == count(iszero, ints) / length(ints) >= 0.25
        @test vec(wavread(res.wav_f64; format="native")[1]) == sp.taps_q == ints ./ exp2(sp.coeff_format.frac_bits)
        @test res.summary["coeff_format"] == fmt && res.summary["manifest_coeff_format"] == held && res.summary["sample_format"] == sample
        @test res.summary["acc_bits_required"] == p["bitGrowthAndGain"]["minAccBitsL1Bound"]
        @test all(t -> !isempty(res.global_exports[t]) && all(isfile, res.global_exports[t]), Symbol.([SF_SOFTWARE; rom; "latex"]))

        ir = extract_codegen_ir(res.manifest; require_fir_policy=true)
        x = _sf_stimulus(ints, ir.w_in, Xoshiro(1))
        y = eval_fixed_point_fir_reference(x, ints, ir)
        @test y == _sf_reference(ints, x, sp.coeff_format.frac_bits, ir.w_out)
        if !isempty(rom) && success(`python3 -c "import amaranth"`) # present in CI: test_codegen_rust_sv_amaranth.jl insists on it
            design = only(res.global_exports[:amaranth])
            class = match(r"class (\w+)\(wiring\.Component\)", read(design, String))[1]
            rows = JSON3.read(read(`python3 $(joinpath(@__DIR__, "simulate_amaranth.py")) $design $class $(JSON3.write(["out_sample"])) $(JSON3.write(x))`, String), Vector{Vector{Int64}})
            @test only.(rows) == y
        end
        if Sys.which("rustc") !== nothing
            ds = only(res.global_exports[:rust_ds32])
            fixed = joinpath(dirname(ds), "$(res.spec.name)_fir.rs") # with DS32, the rust_no_std entry names the Double-Single file
            driver, bin = joinpath(tmp, "$name.rs"), joinpath(tmp, "$(name)_bin")
            type(path) = match(r"impl Default for (\w+)", read(path, String))[1]
            bank = match(r"const (BANK_\w+_DS):", read(ds, String))[1]
            # Fixed point against the Julia integers; Double-Single against a loop over all the taps
            write(driver, """
            #[path = $(repr(fixed))] mod fixed;
            #[path = $(repr(ds))] mod ds;
            fn main() {
                let xs: [i32; $(length(x))] = [$(join(x, ", "))];
                let ys: [i32; $(length(y))] = [$(join(y, ", "))];
                let (mut a, mut b) = (fixed::$(type(fixed))::new(), ds::$(type(ds))::new());
                let mut past = [ds::DsF32::ZERO; ds::N_TAPS];
                for i in 0..xs.len() {
                    assert_eq!(a.process_sample_fixed(xs[i]), ys[i], "fixed {i}");
                    let x = ds::DsF32::from_f32(xs[i] as f32 / $(2^(ir.w_in - 1)).0);
                    past.rotate_right(1);
                    past[0] = x;
                    let all = past.iter().zip(ds::$bank.iter()).fold(ds::DsF32::ZERO, |s, (&d, &c)| ds::ds_add(s, ds::ds_mul(d, c)));
                    let y = b.process_sample_ds(x);
                    assert_eq!((y.hi.to_bits(), y.lo.to_bits()), (all.hi.to_bits(), all.lo.to_bits()), "double-single {i}");
                }
            }
            """)
            @test success(`rustc --edition=2024 -O -A dead_code -A unused_attributes -o $bin $driver`)
            @test success(`$bin`)
        end
    end

    param(sv, name) = parse(Int, match(Regex("parameter int $name\\s*= (\\d+)"), sv)[1])
    acc_bits(sv, data_w) = data_w + param(sv, "COEFF_W") + parse(Int, match(r"ACC_W\s*= DATA_W \+ COEFF_W \+ (\d+)", sv)[1])
    warm(y, n) = y[(n + 1):end] # the TDM sample RAM has no reset: compare once the delay line is full

    @testset "samples too wide for the accumulator of the manifest" begin
        for wide in ("Q14.23", "Q32.16")
            mktempdir(tmp -> @test_throws r"input_format" _sf_compile(tmp, "wide", _sf_recipe("Q1.23"; input=wide, exports=_sf_targets("manifest"))))
        end
    end

    @testset "RTL $arch: 0 LSB for any coefficient and sample format" for (arch, emit) in (("PARALLEL", export_sv_sparse_fir), ("TDM", export_sv_sparse_fir_tdm))
        rng = Xoshiro(2)
        for (q, sample, full) in ((QFormatSpec(2, 0), QFormatSpec(1, 17), false), (QFormatSpec(2, 1), QFormatSpec(1, 17), false),
            (QFormatSpec(1, 15), QFormatSpec(1, 23), false), (QFormatSpec(1, 17), QFormatSpec(1, 17), false), (QFormatSpec(20, 3), QFormatSpec(8, 8), false),
            (QFormatSpec(1, 31), QFormatSpec(1, 15), false), (QFormatSpec(1, 47), QFormatSpec(1, 17), false), (QFormatSpec(1, 31), QFormatSpec(1, 23), true))
            low = -(Int64(1) << (q.total_bits - 1))
            # `full` makes the L1 bound as wide as the bound on the number of taps
            ints = full ? fill(low, 8) : Int64[low; -low - 1; [rand(rng) < 0.4 ? 0 : rand(rng, low:(-low - 1)) for _ in 1:9]; 1]
            sv = joinpath(tmp, "rtl.sv")
            emit(_sf_result(ints, q), sv; module_name="dut", sample_format=sample)
            text = read(sv, String)
            @test param(text, "DATA_W") == sample.total_bits && param(text, "FRAC_BITS") == q.frac_bits
            # Wider samples, and one fractional bit less, which doubles the gain
            for (w, f) in unique(((sample.total_bits, q.frac_bits), (sample.total_bits + 5, q.frac_bits), (sample.total_bits, max(q.frac_bits - 1, 0))))
                @test acc_bits(text, w) >= compute_l1_acc_bits(w, sum(abs ∘ big, ints))
                x = _sf_stimulus(ints, w, rng)
                y = _sf_simulate(tmp, sv, "dut", x, w; tdm_cycles=arch == "TDM" ? 2 * length(ints) + 4 : 0, params=".DATA_W($w), .FRAC_BITS($f)")
                y === nothing || @test warm(y, length(ints)) == warm(_sf_reference(ints, x, f, w), length(ints))
            end
        end
        # One tap, with a product already wider than the minimum: the sign extension must not be an empty replication
        emit(_sf_result(Int64[1 << 22], QFormatSpec(1, 23)), joinpath(tmp, "one.sv"); sample_format=QFormatSpec(1, 23))
        @test acc_bits(read(joinpath(tmp, "one.sv"), String), 24) > 48
    end

    @testset "compile $fmt to $arch RTL with the samples of the manifest" for (fmt, input, arch) in (
        ("Q1.15", nothing, "PARALLEL"), ("Q1.31", nothing, "PARALLEL"), ("Q1.31", nothing, "TDM"), ("Q1.30", "Q1.17", "TDM"))
        recipe = _sf_recipe(fmt; input, exports=merge(_sf_targets("manifest", "systemverilog"), Dict("rtl_architecture" => arch)))
        res = _sf_compile(tmp, "rtl_$(arch)_$(fmt[4:5])", merge(recipe, Dict("name" => lowercase("sparse-$fmt")))) # "-" and "." are not valid in a module name
        ir, sp, text = extract_codegen_ir(res.manifest; require_fir_policy=true), res.moo.winner.sparse, read(res.sv_path, String)
        @test res.global_exports[:systemverilog] == [res.sv_path] && count(endswith(".sv"), readdir(dirname(res.sv_path))) == 1
        @test param(text, "DATA_W") == ir.w_in == ir.w_out == (input === nothing ? (fmt == "Q1.31" ? 16 : 24) : 18)
        @test acc_bits(text, ir.w_in) >= res.manifest["payload"]["bitGrowthAndGain"]["minAccBitsL1Bound"]
        x = _sf_stimulus(sp.coeffs_int, ir.w_in, Xoshiro(3))
        y = _sf_simulate(tmp, res.sv_path, splitext(basename(res.sv_path))[1], x, ir.w_in; tdm_cycles=arch == "TDM" ? 2 * sp.n_active_taps + 4 : 0)
        y === nothing || @test warm(y, length(sp.coeffs_int)) == warm(eval_fixed_point_fir_reference(x, sp.coeffs_int, ir), length(sp.coeffs_int))
    end

    @testset "Double-Single Rust skips zero taps without changing one bit" begin
        rng = Xoshiro(4)
        noise = (rand(rng, 64) .- 0.5) .* exp10.(-9 .* rand(rng, 64))
        half = [isodd(i) ? noise[i] : 0.0 for i in 1:64]
        few = [i % 4 == 0 ? 0.0 : noise[i] for i in 1:64] # 25 % zeros: below the threshold of the integer layouts
        source(taps) = read(export_rust_fir_double_single_taps(taps, joinpath(tmp, "ds.rs"); struct_name="Fir"), String)
        @test occursin("BANK_0_MAIN_DS_ACTIVE: [u16; 32]", source(half)) && !occursin("_ACTIVE", source(few))
        # A modified Farrow structure decides for each subfilter: half zeros, all zeros, no zeros
        ints(taps) = round.(Int64, taps .* 2^23)
        farrow = _build_aux_manifest_v0("farrow", "SHARED", "FARROW_MODIFIED", "HOUSEHOLDER_QR_WLS", 48000.0, QFormatSpec(1, 23),
            [ManifestBankSpec("c$i", "NONE", ints(taps)) for (i, taps) in enumerate((half, zeros(64), noise .+ 0.01))])
        horner = export_rust_fir_double_single(farrow, joinpath(tmp, "horner.rs"))
        @test [m[1] for m in eachmatch(r"pub const BANK_(\d)_\w+_ACTIVE:", read(horner, String))] == ["0", "1"]
        if Sys.which("rustc") !== nothing
            files = map(((nm, taps),) -> export_rust_fir_double_single_taps(taps, joinpath(tmp, "$nm.rs"); struct_name="Fir"),
                (("half", half), ("few", few), ("none", zeros(5))))
            banks = [m[1] for m in eachmatch(r"pub const (BANK_\w+_DS):", read(horner, String))]
            type = match(r"impl Default for (\w+)", read(horner, String))[1]
            write(joinpath(tmp, "skip.rs"), """
            $(join(("#[path = $(repr(f))] mod $m;" for (f, m) in zip(files, ("half", "few", "none"))), "\n"))
            #[path = $(repr(horner))] mod farrow;
            macro_rules! parity { (\$m:ident, \$t:ident, \$banks:expr, \$run:expr) => {{
                let (mut f, mut seed) = (\$m::\$t::new(), 1u64);
                let mut past = [\$m::DsF32::ZERO; \$m::N_TAPS];
                for i in 0..20000 {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    let u = (seed >> 40) as f32 / 8388608.0 - 1.0;
                    let x = [u, u * 1e30, u * 1e-38, 0.0, -0.0][i % 5]; // up to 2^128 / 4097 the split of a product is exact
                    let x = \$m::DsF32::new(x, x * 1e-8);
                    past.rotate_right(1);
                    past[0] = x;
                    let mu = \$m::DsF32::from_f32(0.3);
                    let mut all = \$m::DsF32::ZERO;
                    for bank in \$banks.iter().rev() {
                        let sub = past.iter().zip(bank.iter()).fold(\$m::DsF32::ZERO, |s, (&d, &c)| \$m::ds_add(s, \$m::ds_mul(d, c)));
                        all = if \$banks.len() > 1 { \$m::ds_add(\$m::ds_mul(all, mu), sub) } else { sub };
                    }
                    let y: \$m::DsF32 = \$run(&mut f, x, mu);
                    assert_eq!((y.hi.to_bits(), y.lo.to_bits()), (all.hi.to_bits(), all.lo.to_bits()), "{} at {i}", stringify!(\$m));
                }
            }}; }
            fn main() {
                $(join(("parity!($m, Fir, [$m::BANK_0_MAIN_DS], |f: &mut $m::Fir, x, _| f.process_sample_ds(x));" for m in ("half", "few", "none")), "\n    "))
                parity!(farrow, $type, [$(join("farrow::" .* banks, ", "))], |f: &mut farrow::$type, x, mu| f.eval_horner_ds(x, mu));
            }
            """)
            @test success(pipeline(`rustc --edition=2024 -O -A dead_code -A unused_attributes -o $(joinpath(tmp, "skip")) $(joinpath(tmp, "skip.rs"))`; stderr))
            @test success(pipeline(`$(joinpath(tmp, "skip"))`; stderr))
            @test all(f -> success(`rustc --edition=2024 --crate-type=lib -D warnings -o $(joinpath(tmp, "lib.rlib")) $f`), [files...; horner])
        end
    end
end
