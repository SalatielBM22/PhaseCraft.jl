# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using JSON3
using PhaseCraft
using PhaseCraft.Contracts
using PhaseCraft.FixedPoint
using PhaseCraft.ManifestV0Exporter
using PhaseCraft.ExportGate
using PhaseCraft.ImpulseWriters

# Reads the file from its bytes, without WAV.jl, which also wrote it
function _parse_wav(path)
    b = read(path)
    u16(i) = Int(only(reinterpret(UInt16, b[i:i+1])))
    u32(i) = Int(only(reinterpret(UInt32, b[i:i+3])))
    @assert String(b[1:4]) == "RIFF" && String(b[9:12]) == "WAVE" && u32(5) == length(b) - 8
    pos, fmt = 13, nothing
    while pos < length(b)
        id, n, body = String(b[pos:pos+3]), u32(pos + 4), pos + 8
        if id == "fmt "
            tag = u16(body)
            # 0xFFFE (WAVE_FORMAT_EXTENSIBLE) keeps the real tag in the first two bytes of the sub-format GUID
            fmt = (tag=tag == 0xFFFE ? u16(body + 24) : tag, channels=u16(body + 2), fs=u32(body + 4), bits=u16(body + 14))
        elseif id == "data"
            T = Dict((1, 16) => Int16, (1, 32) => Int32, (3, 32) => Float32, (3, 64) => Float64)
            raw = b[body:body+n-1]
            x = if fmt.bits == 24
                Int32[reinterpret(Int32, UInt32(raw[k]) << 8 | UInt32(raw[k+1]) << 16 | UInt32(raw[k+2]) << 24) >> 8 for k in 1:3:n]
            else
                collect(reinterpret(T[(fmt.tag, fmt.bits)], raw))
            end
            return merge(fmt, (x=permutedims(reshape(x, fmt.channels, :)),))
        end
        pos = body + n + isodd(n)
    end
    error("no data chunk")
end

function _impulse_manifest(words::Vector{Int64}, q::QFormatSpec; symmetry="EVEN_SYMMETRIC", banks=nothing)
    bs = something(banks, [ManifestBankSpec("b0", symmetry, words)])
    l1 = maximum(sum(abs(BigInt(t)) for t in b.taps_int) for b in bs)
    frac = 15 + q.frac_bits
    fold = symmetry == "EVEN_SYMMETRIC"
    return build_manifest_v0(
        manifest_id="impulse_roundtrip_v0", project_scope="SHARED",
        provenance=OracleProvenanceSpec("JULIA_BIGFLOAT", "0.1.0", 256, "FILIP_REMEZ", "ROUND_HALF_TO_EVEN", 16, 7, 0.01, 80.0, nothing, 0.5, nothing),
        topology=fold ? "FIR_SYMMETRIC_FOLDED" : "FIR_TRANSPOSED", input_sample_rate_hz=48_000, output_sample_rate_hz=48_000,
        fabric_clock_hz=98_304_000, input_format=QFormatSpec(1, 15), coeff_format=q,
        accumulator_format=QFormatSpec(max(2, compute_l1_acc_bits(16, l1) - frac + 1), frac), output_format=QFormatSpec(1, 23),
        rounding_mode="CONVERGENT_HALF_TO_EVEN", overflow_policy="SYMMETRIC_SATURATE",
        parhi_schedule=ParhiScheduleSpec("UNFOLDED_PARALLEL", 1, 1, nothing, 2, fold, false, ParhiFoldedEdge[], [SiliconResourceBudget("LFE5U_25F", 2, 1)]),
        banks=bs,
    )
end

# Compiles the header and prints the arrays as exact hexadecimal floats or integers
function _run_c_header(path, names, ctype, tmp)
    src, exe = joinpath(tmp, "h.c"), joinpath(tmp, "h")
    out(n) = ctype in ("float", "double") ? "printf(\"%a\\n\", (double)$n[i]);" : "printf(\"%lld\\n\", (long long)$n[i]);"
    write(src, "#include <stdio.h>\n#include \"$path\"\nint main(void){for(int i=0;i<FIR_N_TAPS;i++){$(join(out.(names)))}return 0;}\n")
    run(`cc -std=c99 -Wall -Wextra -Werror -pedantic -o $exe $src`)
    vals = parse.(ctype in ("float", "double") ? Float64 : Int64, readlines(`$exe`))
    return permutedims(reshape(vals, length(names), :))
end

const ALL_IMPULSE_FORMATS = instances(ImpulseExportFormat)

@testset "Impulse files hold exactly the certified coefficients" begin
    n = 63
    proto = [0.5 * sinc(0.5 * (k - 31)) * (0.54 + 0.46 * cospi((k - 31) / 31)) for k in 0:n-1]
    words(frac, h=proto) = Int64[round(Int64, v * exp2(frac), RoundNearest) for v in h]

    @testset "Q1.$frac, $(stereo ? "stereo" : "mono")" for frac in (15, 23, 31), stereo in (false, true)
        tmp = mktempdir()
        q = QFormatSpec(1, frac)
        w = words(frac)
        m = _impulse_manifest(w, q)
        h = w ./ exp2(frac)
        wr = words(frac, circshift(proto, 3) .* 0.25) # a different and asymmetric right channel
        hr = wr ./ exp2(frac)
        ref = stereo ? hcat(h, hr) : reshape(h, :, 1)
        r = export_impulse_bundle(m, tmp, "t"; formats=ALL_IMPULSE_FORMATS, taps_right=stereo ? hr : nothing)
        @test Set(keys(r.paths)) == Set(ALL_IMPULSE_FORMATS)
        rec = JSON3.read(read(r.manifest_path, String)).artifacts
        nearest(bits) = round.(ref .* exp2(bits - 1), RoundNearest)

        for (fmt, tag, bits) in ((IMPULSE_WAV_F32, 3, 32), (IMPULSE_WAV_F64, 3, 64), (IMPULSE_WAV_PCM16, 1, 16), (IMPULSE_WAV_PCM24, 1, 24), (IMPULSE_WAV_PCM32, 1, 32))
            f = _parse_wav(only(r.paths[fmt]))
            @test (f.tag, f.bits, f.fs, f.channels) == (tag, bits, 48_000, size(ref, 2))
            @test f.x == (tag == 1 ? nearest(bits) : bits == 32 ? Float32.(ref) : ref)
            exact = tag == 1 ? frac <= bits - 1 : Float32.(ref) == ref || bits == 64
            @test rec[string(fmt)].exact == exact
            exact && @test (tag == 1 ? f.x ./ exp2(bits - 1) : f.x) == ref
        end
        for (fmt, T, val) in ((IMPULSE_BIN_F32, Float32, Float32.(ref)), (IMPULSE_BIN_F64, Float64, ref), (IMPULSE_BIN_INT16, Int16, nearest(16)), (IMPULSE_BIN_INT32, Int32, nearest(32)))
            @test permutedims(reshape(reinterpret(T, read(only(r.paths[fmt]))), size(ref, 2), :)) == val
        end
        txt = r.paths[IMPULSE_TXT_ASCII]
        @test basename.(txt) == (stereo ? ["t_impulse_L.txt", "t_impulse_R.txt"] : ["t_impulse.txt"])
        @test reduce(hcat, [parse.(Float64, readlines(p)) for p in txt]) == ref

        names = stereo ? ["fir_coefficients_l", "fir_coefficients_r"] : ["fir_coefficients"]
        header = only(r.paths[IMPULSE_C_HEADER])
        @test occursin("static const $(frac == 15 ? "int16_t" : "int32_t") ", read(header, String))
        @test occursin("#define FIR_COEFF_FRAC_BITS $frac\n", read(header, String))
        @test _run_c_header(header, names, "int", tmp) == (stereo ? hcat(w, wr) : reshape(w, :, 1))
        for ct in ("float", "double")
            hp = only(export_impulse_bundle(m, tmp, "t_$ct"; formats=(IMPULSE_C_HEADER,), c_type=ct, taps_right=stereo ? hr : nothing).paths[IMPULSE_C_HEADER])
            @test _run_c_header(hp, names, ct, tmp) == (ct == "float" ? Float64.(Float32.(ref)) : ref)
        end

        # The stated bound covers the real response error on a dense grid
        w_grid = range(0, π; length=2001)
        for (fmt, bits) in ((IMPULSE_WAV_PCM16, 16), (IMPULSE_WAV_PCM24, 24))
            b = rec[string(fmt)].response_error_bound_db
            err = nearest(bits)[:, 1] ./ exp2(bits - 1) .- h
            dev = maximum(abs(sum(err[k+1] * cis(-ωi * k) for k in 0:n-1)) for ωi in w_grid)
            @test b === nothing ? all(iszero, err) : (dev <= exp10(b / 20) * (1 + 1e-12))
        end
    end

    @testset "Dither is asked for, bounded and reported" begin
        tmp = mktempdir()
        w = words(23)
        m = _impulse_manifest(w, QFormatSpec(1, 23))
        read16(stem; kw...) = begin
            r = export_impulse_bundle(m, tmp, stem; formats=(IMPULSE_WAV_PCM16,), kw...)
            (_parse_wav(only(r.paths[IMPULSE_WAV_PCM16])).x[:, 1], JSON3.read(read(r.manifest_path, String)).artifacts.IMPULSE_WAV_PCM16)
        end
        plain, rec0 = read16("plain")
        dith, rec1 = read16("dith"; dither=true)
        @test plain == reverse(plain) && !rec0.dither # linear phase survives
        @test dith != reverse(dith) && rec1.dither
        @test maximum(abs, dith .- w ./ 256) <= 1.5
        @test rec1.response_error_bound_db ≈ 20 * log10(sum(abs, dith ./ 0x1p15 .- w ./ 0x1p23))
        @test_throws ArgumentError export_impulse_bundle(m, tmp, "x"; formats=(IMPULSE_WAV_F32,), dither=true)

        # The limit is judged again on the coefficients of the file
        band, lim = [(0.8π, 1.0π)], -45.0
        fits = export_impulse_bundle(m, tmp, "lim"; formats=(IMPULSE_WAV_PCM24,), stopbands_rad=band, max_stopband_db=lim)
        @test isfile(only(fits.paths[IMPULSE_WAV_PCM24]))
        tight = certify_manifest_continuous_stopband(m, band).worst_upper_bound_db + 1e-6
        @test_throws ProductionExportBlockedError export_impulse_bundle(m, tmp, "blocked"; formats=(IMPULSE_WAV_PCM16,),
            dither=true, stopbands_rad=band, max_stopband_db=tight)
        @test !ispath(joinpath(tmp, "blocked_impulse_pcm16.wav"))
    end

    @testset "Nothing is clipped, dropped or rounded in silence" begin
        tmp = mktempdir()
        q = QFormatSpec(2, 22)
        big = words(22, proto .* 2.5) # centre tap 1.25
        m = _impulse_manifest(big, q)
        for fmt in (IMPULSE_WAV_PCM16, IMPULSE_WAV_PCM24, IMPULSE_WAV_PCM32, IMPULSE_BIN_INT16, IMPULSE_BIN_INT32)
            @test_throws ArgumentError export_impulse_bundle(m, tmp, "clip"; formats=(IMPULSE_WAV_F64, fmt))
        end
        full = _impulse_manifest(Int64[-2^22, 5, 7], q; symmetry="NONE") # -1.0 fits PCM16, but not with dither below it
        for seed in UInt64.(1:8)
            try
                export_impulse_bundle(full, mktempdir(tmp; prefix="x"), "d"; formats=(IMPULSE_WAV_F64, IMPULSE_WAV_PCM16), dither=true, seed=seed)
            catch e
                e isa ArgumentError || rethrow()
            end
        end
        @test sort(unique(length.(readdir.(filter(isdir, readdir(tmp; join=true)))))) == [0, 3] # all files or none
        foreach(d -> rm(d; recursive=true), readdir(tmp; join=true))
        @test_throws ArgumentError export_impulse_bundle(m, tmp, "grid"; formats=(IMPULSE_WAV_F64, IMPULSE_C_HEADER), taps_right=fill(exp2(-40), length(big)))
        @test_throws ArgumentError export_impulse_bundle(m, tmp, "nan"; formats=(IMPULSE_C_HEADER,), c_type="double", taps_right=fill(NaN, length(big)))
        @test isempty(readdir(tmp)) # nothing left behind
        @test length(export_impulse_bundle(m, mktempdir(), "twice"; formats=(IMPULSE_WAV_F64, IMPULSE_WAV_F64)).paths) == 1
        @test isfile(only(export_impulse_bundle(m, tmp, "ok"; formats=(IMPULSE_C_HEADER,)).paths[IMPULSE_C_HEADER]))
        off_grid = fill(exp2(-40), length(big))
        @test_throws ArgumentError export_impulse_bundle(m, tmp, "grid"; formats=(IMPULSE_C_HEADER,), taps_right=off_grid)
        @test_throws ArgumentError write_impulse_file([[0.5]], 44_099.5, IMPULSE_WAV_F32, tmp, "fs")
        @test_throws ArgumentError realize_impulse_taps([NaN], IMPULSE_WAV_F64)
        @test realize_impulse_taps([-1.0, 0.5 * 0x1p-15, 1.5 * 0x1p-15], IMPULSE_WAV_PCM16) == [-1.0, 0.0, 0x1p-14] # half to even
        lowest = _impulse_manifest(Int64[typemin(Int32), 5, 7], QFormatSpec(1, 31); symmetry="NONE")
        hp = only(export_impulse_bundle(lowest, tmp, "min"; formats=(IMPULSE_C_HEADER,)).paths[IMPULSE_C_HEADER])
        @test vec(_run_c_header(hp, ["fir_coefficients"], "int", tmp)) == [typemin(Int32), 5, 7]
        wide = PhaseCraft.ImpulseWriters.write_c_header([Int64[typemin(Int64), -42, 42]], "int64_t", joinpath(tmp, "wide.h"); array_name="w", fs_hz=48_000, sha256="0"^64, crc32_hex="0x0")
        @test occursin("(-INT64_C(9223372036854775807) - 1), -INT64_C(42), INT64_C(42)", read(wide, String))
    end

    @testset "Every bank of a multi-bank filter is exported" begin
        tmp = mktempdir()
        a, b = words(23), words(23, proto .* 0.5)
        m = _impulse_manifest(a, QFormatSpec(1, 23); banks=[ManifestBankSpec("low", "EVEN_SYMMETRIC", a), ManifestBankSpec("high", "EVEN_SYMMETRIC", b)])
        em = PhaseCraft.GlobalExporter.export_global_targets(nothing, ["wav", "txt"], tmp; stem="mb", ir_class=:fir_multibank, manifest=m)
        @test Set(basename.(em[:txt])) == Set(["mb_low_impulse.txt", "mb_high_impulse.txt"])
        @test parse.(Float64, readlines(joinpath(tmp, "mb_high_impulse.txt"))) == b ./ 0x1p23
        @test length(em[:wav]) == 4
    end

    @testset "A WAV states the rate at which its taps run" begin
        head = "schemaVersion = \"0.3.0\"\nname = \"rate\"\nworkflow = \"MULTIRATE_FIR\"\n"
        tail = "[quantization]\ncoeff_format = \"Q1.23\"\n[export]\ntargets = [\"manifest\", \"wav\"]\n"
        rates(body) = mktempdir() do tmp
            path = joinpath(tmp, "r.toml")
            write(path, head * body * tail)
            r = compile_recipe(path, joinpath(tmp, "o"); render_plots=false)
            proto = PhaseCraft.RealizedDatasets.manifest_prototype(JSON3.read(read(r.manifest_path, String), Dict{String, Any}))
            ([_parse_wav(f).fs for f in readdir(joinpath(tmp, "o"); join=true) if endswith(f, "f64.wav")], proto.fs_hz)
        end
        stages(dir) = "[specification]\nfs_hz = $(dir == "upsample" ? 48000.0 : 192000.0)\ndirection = \"$dir\"\nrate_factor = 4\nmin_stopband_atten_db = 60.0\n[design]\ntopology = \"multistage\"\n"
        up, top = rates(stages("upsample"))
        @test up == [48_000, 96_000, 192_000] && top == 192_000
        down, top = rates(stages("downsample"))
        @test issorted(down; rev=true) && down[1] == 192_000 && top == 192_000
        hb(out) = "[specification]\nfs_hz = 48000.0\noutput_sample_rate_hz = $out\npassband_edge = 0.4\n[design]\ntopology = \"half_band\"\nn_taps = 31\n"
        @test rates(hb(96_000.0)) == ([96_000], 96_000.0)
        @test rates(hb(24_000.0)) == ([48_000], 48_000.0)
    end
end
