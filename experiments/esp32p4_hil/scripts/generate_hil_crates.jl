#!/usr/bin/env julia
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Generate unmodified PhaseCraft.jl `#![no_std]` Rust Edition 2024 crates and the
# exact BigFloat(256) + Int128 reference bundle for ESP32-P4 Phase 1 HIL testing.
#
# Usage:
#   julia --project=. experiments/esp32p4_hil/scripts/generate_hil_crates.jl [out_dir]

using JSON3
using PhaseCraft
using PhaseCraft.CodegenRust: export_rust_fir
using PhaseCraft.CodegenRustDoubleSingle: export_rust_fir_double_single
using PhaseCraft.FixedPoint: QFormatSpec, compute_l1_acc_bits
using PhaseCraft.HalfBandAndCIC: design_halfband_vaidyanathan_nguyen
using PhaseCraft.ManifestV0Exporter:
    ManifestBankSpec,
    OracleProvenanceSpec,
    ParhiFoldedEdge,
    ParhiScheduleSpec,
    SiliconResourceBudget,
    build_manifest_v0,
    quantize_taps_to_int64,
    write_manifest_v0
using PhaseCraft.OracleBMOA: BMOA_STRESS_FAMILIES, bigfloat_fir_oracle, bmoa_stress_family, run_bmoa_audit
using PhaseCraft.PsychoacousticNoiseShaper: NoiseShaperSpec, design_pcm_noise_shaper, export_rust_pcm_noise_shaper, requantize_pcm_shaped

const DEFAULT_OUT = normpath(joinpath(@__DIR__, "..", "generated"))
const FS_HZ = 48_000
const N_TAPS = 63
const BLOCK_LEN = 48
const N_BLOCKS = 4 # 192 samples per stimulus (> 3x filter length for full steady-state coverage)
const N_SAMPLES = BLOCK_LEN * N_BLOCKS
const SHAPER_ORDER = 9
const SHAPER_BITS = 16
const SHAPER_SEED = UInt64(2026_1217)

function _write_crate_toml(crate_dir::AbstractString, pkg_name::AbstractString, desc::AbstractString)
    mkpath(joinpath(crate_dir, "src"))
    write(
        joinpath(crate_dir, "Cargo.toml"),
        """
        # SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
        # SPDX-License-Identifier: MPL-2.0

        [package]
        name = "$pkg_name"
        version = "0.1.0"
        edition = "2024"
        license = "MPL-2.0"
        description = "$desc"

        [lib]
        path = "src/lib.rs"
        """,
    )
end

function _round_half_to_even_shift(acc::Int128, k::Int)::Int128
    k == 0 && return acc
    shifted = acc >> k
    guard = shifted & Int128(1)
    round_bit = (acc >> (k - 1)) & Int128(1)
    sticky_mask = (Int128(1) << (k - 1)) - Int128(1)
    sticky = (acc & sticky_mask) != Int128(0) ? Int128(1) : Int128(0)
    return shifted + (round_bit & (sticky | guard))
end

function _eval_fixed_fir_exact(x_i32::Vector{Int32}, taps_int::Vector{Int64}, right_shift::Int, q_max::Int32, q_min::Int32)::Vector{Int32}
    n = length(x_i32)
    m = length(taps_int)
    y = Vector{Int32}(undef, n)
    @inbounds for i in 1:n
        acc = Int128(0)
        kmax = min(i, m)
        for k in 1:kmax
            acc += Int128(x_i32[i - k + 1]) * Int128(taps_int[k])
        end
        r = _round_half_to_even_shift(acc, right_shift)
        y[i] = Int32(clamp(r, Int128(q_min), Int128(q_max)))
    end
    return y
end

function _measure_hb_db(h::Vector{Float64}, wp::Float64, ws::Float64)
    n_dense = max(16 * length(h), 2048)
    lo, hi, sb = Inf, 0.0, 0.0
    for k in 0:n_dense
        w = π * k / n_dense
        a = abs(sum(h[n + 1] * cis(-w * n) for n in 0:(length(h) - 1)))
        if w <= wp
            lo, hi = min(lo, a), max(hi, a)
        elseif w >= ws
            sb = max(sb, a)
        end
    end
    return (ripple_db=20.0 * log10(hi / max(lo, 1e-15)), atten_db=-20.0 * log10(max(sb, 1e-15)))
end

function _build_stimuli(q_in::QFormatSpec)::Vector{Dict{String, Any}}
    q_scale = exp2(q_in.frac_bits)
    q_max_i = Int32((Int64(1) << (q_in.total_bits - 1)) - 1)
    q_min_i = Int32(-(Int64(1) << (q_in.total_bits - 1)))

    to_q23_i32(x::Vector{Float64}) = begin
        pk = maximum(abs, x)
        s = pk > 0.90 ? (0.90 / pk) : 1.0
        Int32[clamp(round(Int32, v * s * q_scale, RoundNearest), q_min_i, q_max_i) for v in x]
    end
    to_shaper_f64(x::Vector{Float64}) = begin
        pk = maximum(abs, x)
        s = pk > 0.90 ? (0.90 / pk) : 1.0
        Float64[v * s for v in x]
    end

    stims = Tuple{String, Vector{Float64}}[]
    imp = zeros(Float64, N_SAMPLES); imp[1] = 0.5
    push!(stims, ("impulse", imp))

    amp_m60 = 10.0^(-60.0 / 20.0)
    tone = Float64[amp_m60 * sin(2π * 997.0 * (n - 1) / FS_HZ) for n in 1:N_SAMPLES]
    push!(stims, ("aes17_997hz_m60dbfs", tone))

    for (idx, fam) in enumerate(BMOA_STRESS_FAMILIES)
        push!(stims, (String(fam), bmoa_stress_family(fam, N_SAMPLES; seed=UInt64(20260401 + idx - 1))))
    end

    return [
        Dict{String, Any}(
            "name" => name,
            "raw_f64" => x,
            "x_q23_i32" => to_q23_i32(x),
            "x_f32" => Float32.(x),
            "x_shaper_f64" => to_shaper_f64(x),
        ) for (name, x) in stims
    ]
end

function main(out_dir::AbstractString=DEFAULT_OUT)
    mkpath(out_dir)

    # 1. Synthesize 63-tap Vaidyanathan-Nguyen half-band FIR (48 kHz, Q1.23)
    wp = 0.38π
    ws = π - wp
    hb = design_halfband_vaidyanathan_nguyen(N_TAPS, wp)
    q_in = QFormatSpec(1, 23)
    q_coeff = QFormatSpec(1, 23)
    q_out = QFormatSpec(1, 23)
    taps_int = quantize_taps_to_int64(hb.taps, q_coeff)
    h_q = Float64.(taps_int) ./ exp2(q_coeff.frac_bits)

    metrics = _measure_hb_db(h_q, wp, ws)
    bmoa = run_bmoa_audit(h_q; n_samples=N_SAMPLES, bits=256)
    max_l1 = sum(abs(BigInt(t)) for t in taps_int)
    acc_frac = q_in.frac_bits + q_coeff.frac_bits
    q_acc = QFormatSpec(max(2, compute_l1_acc_bits(q_in.total_bits, max_l1) - acc_frac + 1), acc_frac)
    right_shift = q_acc.frac_bits - q_out.frac_bits
    q_max_i = Int32((Int64(1) << (q_out.total_bits - 1)) - 1)
    q_min_i = Int32(-(Int64(1) << (q_out.total_bits - 1)))

    parhi = ParhiScheduleSpec(
        "UNFOLDED_PARALLEL", 1, 1, nothing, 2, true, false, ParhiFoldedEdge[],
        [SiliconResourceBudget("XC7A50T", 32, 0)],
    )
    prov = OracleProvenanceSpec(
        "JULIA_BIGFLOAT", "PhaseCraft 0.1.0", 256, "FILIP_REMEZ", "ROUND_HALF_TO_EVEN", 16,
        20260401, metrics.ripple_db, metrics.atten_db, nothing,
        max(bmoa.worst_direct_ulps, bmoa.worst_fma_ulps), nothing,
    )
    manifest = build_manifest_v0(
        manifest_id="phasecraft_hil_fir_v0",
        project_scope="SHARED",
        provenance=prov,
        topology="FIR_HALF_BAND",
        input_sample_rate_hz=FS_HZ,
        output_sample_rate_hz=FS_HZ,
        fabric_clock_hz=360_000_000,
        input_format=q_in,
        coeff_format=q_coeff,
        accumulator_format=q_acc,
        output_format=q_out,
        rounding_mode="CONVERGENT_HALF_TO_EVEN",
        overflow_policy="SYMMETRIC_SATURATE",
        parhi_schedule=parhi,
        banks=[ManifestBankSpec("main", "HALF_BAND_SYMMETRIC", taps_int)],
    )
    manifest_path = write_manifest_v0(joinpath(out_dir, "phasecraft_hil_fir.manifest.json"), manifest)

    # 2. Synthesize 9th-order convex psychoacoustic PCM noise shaper (48 kHz, 16-bit + 2-LSB TPDF)
    sh_spec = NoiseShaperSpec(
        FS_HZ, SHAPER_ORDER;
        max_ntf_gain_db=14.0,
        weight_profile=:psychoacoustic_f,
        coeff_format=QFormatSpec(4, 20),
    )
    sh_res = design_pcm_noise_shaper(sh_spec)

    # 3. Emit the 3 unmodified `#![no_std]` Rust Edition 2024 crates
    fir_dir = joinpath(out_dir, "phasecraft_fir")
    ds_dir = joinpath(out_dir, "phasecraft_fir_ds32")
    sh_dir = joinpath(out_dir, "phasecraft_pcm_shaper")
    _write_crate_toml(fir_dir, "phasecraft_fir", "Generated PhaseCraft Q1.23 half-band FIR (ESP32-P4 HIL)")
    _write_crate_toml(ds_dir, "phasecraft_fir_ds32", "Generated PhaseCraft Double-Single f32+f32 FIR (ESP32-P4 HIL)")
    _write_crate_toml(sh_dir, "phasecraft_pcm_shaper", "Generated PhaseCraft 16-bit PCM noise shaper (ESP32-P4 HIL)")

    fir_rs = export_rust_fir(manifest, joinpath(fir_dir, "src", "lib.rs"); struct_name="PhaseCraftHilFir")
    ds_rs = export_rust_fir_double_single(manifest, joinpath(ds_dir, "src", "lib.rs"); struct_name="PhaseCraftHilFirDs32")
    sh_rs = export_rust_pcm_noise_shaper(sh_res, joinpath(sh_dir, "src", "lib.rs"); target_bits=SHAPER_BITS, struct_name="PhaseCraftHilShaper")

    if Sys.which("rustc") !== nothing
        for rs in (fir_rs, ds_rs, sh_rs)
            rlib = joinpath(out_dir, basename(dirname(dirname(rs))) * ".rlib")
            run(`rustc --edition=2024 --crate-type=lib -D warnings -o $rlib $rs`)
        end
        println("rustc --edition=2024 -D warnings: PASS (3/3 crates)")
    end

    # 4. Build deterministic BigFloat(256) + Int128 reference bundle
    raw_stims = _build_stimuli(q_in)
    stim_entries = Dict{String, Any}[]
    for st in raw_stims
        x_i32 = st["x_q23_i32"]::Vector{Int32}
        x_f32 = st["x_f32"]::Vector{Float32}
        x_f64 = st["raw_f64"]::Vector{Float64}
        x_sh = st["x_shaper_f64"]::Vector{Float64}

        y_fixed = _eval_fixed_fir_exact(x_i32, taps_int, right_shift, q_max_i, q_min_i)
        y_sh_d, _ = requantize_pcm_shaped(x_sh, sh_res.feedback_coeffs_f64, SHAPER_BITS; seed=SHAPER_SEED, dither=true)
        y_sh_nd, _ = requantize_pcm_shaped(x_sh, sh_res.feedback_coeffs_f64, SHAPER_BITS; seed=SHAPER_SEED, dither=false)

        y_bf_f32in = bigfloat_fir_oracle(Float64.(x_f32), h_q; bits=256)
        y_bf_f64in = bigfloat_fir_oracle(x_f64, h_q; bits=256)

        push!(stim_entries, Dict{String, Any}(
            "name" => st["name"],
            "x_q23_i32" => Int.(x_i32),
            "x_f32_bits" => Int.(reinterpret(UInt32, x_f32)),
            "x_f64_bits" => string.(reinterpret(UInt64, x_f64)),
            "x_shaper_f64_bits" => string.(reinterpret(UInt64, x_sh)),
            "y_ref_fixed_i32" => Int.(y_fixed),
            "y_ref_shaper_dither_i32" => Int.(y_sh_d),
            "y_ref_shaper_nodither_i32" => Int.(y_sh_nd),
            "y_ref_bf256_f32in_f64" => Float64.(y_bf_f32in),
            "y_ref_bf256_f32in_str" => string.(y_bf_f32in),
            "y_ref_bf256_f64in_f64" => Float64.(y_bf_f64in),
            "y_ref_bf256_f64in_str" => string.(y_bf_f64in),
        ))
    end

    bundle = Dict{String, Any}(
        "schema" => "PhaseCraft.ESP32P4.HILReference.v1",
        "fs_hz" => FS_HZ,
        "block_len" => BLOCK_LEN,
        "n_blocks" => N_BLOCKS,
        "n_samples" => N_SAMPLES,
        "n_taps" => N_TAPS,
        "acc_format" => "Q$(q_acc.int_bits).$(q_acc.frac_bits)",
        "acc_total_bits" => q_acc.total_bits,
        "right_shift" => right_shift,
        "manifest_id" => manifest["manifestId"],
        "manifest_sha256" => manifest["integrity"]["payloadSha256"],
        "taps_binary_sha256" => manifest["integrity"]["tapsBinarySha256"],
        "stopband_atten_db" => metrics.atten_db,
        "passband_ripple_db" => metrics.ripple_db,
        "shaper_order" => SHAPER_ORDER,
        "shaper_bits" => SHAPER_BITS,
        "shaper_seed" => string(SHAPER_SEED),
        "shaper_peak_ntf_continuous_db" => sh_res.peak_ntf_gain_continuous_db,
        "shaper_schur_status" => String(sh_res.schur_cohn.status),
        "taps_q23_f64" => h_q,
        "stimuli" => stim_entries,
    )
    bundle_path = joinpath(out_dir, "hil_reference_bundle.json")
    open(io -> JSON3.pretty(io, bundle), bundle_path, "w")

    println("Generated ESP32-P4 HIL artifacts in $out_dir:")
    println("  manifest: $manifest_path (Q$(q_acc.int_bits).$(q_acc.frac_bits), acc_bits=$(q_acc.total_bits), shift=$right_shift)")
    println("  payloadSha256:    $(manifest["integrity"]["payloadSha256"])")
    println("  tapsBinarySha256: $(manifest["integrity"]["tapsBinarySha256"])")
    println("  shaper: ord=$SHAPER_ORDER, peak_ntf=$(round(sh_res.peak_ntf_gain_continuous_db; digits=2)) dB, schur=$(sh_res.schur_cohn.status)")
    println("  bundle: $bundle_path ($(length(stim_entries)) stimuli x $N_SAMPLES samples)")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(isempty(ARGS) ? DEFAULT_OUT : ARGS[1])
end
