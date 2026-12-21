# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Included by GlobalExporter: orthogonal [representation.output_quantizer] synthesis,
# certification, companion Rust #![no_std] emission, and optional 16-bit shaped WAV export.

using ..PsychoacousticNoiseShaper: NoiseShaperSpec, design_pcm_noise_shaper,
    requantize_pcm_shaped, export_rust_pcm_noise_shaper

function _apply_output_quantizer!(
    emitted::Dict{Symbol, Vector{String}},
    oq_cfg::AbstractDict,
    fs_out_hz::Float64,
    out_dir::AbstractString,
    stem::AbstractString,
    targets::Vector{Symbol},
    spdx::String;
    sampled_ir::Union{Nothing, Vector{Float64}}=nothing,
)::Dict{String, Any}
    policy = lowercase(String(get(oq_cfg, "policy", "round_half_to_even")))
    target_bits = Int(get(oq_cfg, "target_bits", policy == "psychoacoustic_noise_shaper" ? 16 : 24))
    dither = Bool(get(oq_cfg, "dither", true))
    seed = UInt64(get(oq_cfg, "seed", 20260401))

    if policy == "psychoacoustic_noise_shaper"
        ntf_order = Int(get(oq_cfg, "ntf_order", 9))
        gmax = Float64(get(oq_cfg, "max_ntf_gain_db", 14.0))
        ns = design_pcm_noise_shaper(NoiseShaperSpec(fs_out_hz, ntf_order; max_ntf_gain_db=gmax))
        ns.schur_cohn.status == :strictly_minimum_phase || throw(ArgumentError(
            "Output noise shaper NTF failed Schur-Cohn stability certification (status=$(ns.schur_cohn.status), max_k=$(ns.schur_cohn.max_reflection_coeff))"
        ))
        if :rust_no_std in targets || :rust_ds32 in targets
            rs_path = joinpath(out_dir, "$(sanitize_snake_ident(stem))_pcm_shaper.rs")
            emitted[:pcm_shaper] = [export_rust_pcm_noise_shaper(
                ns, rs_path;
                target_bits=target_bits,
                struct_name="$(sanitize_pascal_ident(stem))PcmShaper",
                spdx_license=spdx,
            )]
        end
        wav_emitted = false
        if :wav in targets && target_bits == 16 && sampled_ir !== nothing
            y_i32, _ = requantize_pcm_shaped(sampled_ir, ns.feedback_coeffs_f64, target_bits; dither=dither, seed=seed)
            wav_p = joinpath(out_dir, "$(stem)_shaped_16bit.wav")
            wavwrite(reshape(Int16.(y_i32), :, 1), wav_p; Fs=max(1, round(Int, fs_out_hz)), nbits=16)
            push!(get!(emitted, :wav, String[]), wav_p)
            wav_emitted = true
        end
        summary = Dict{String, Any}(
            "policy" => policy,
            "target_bits" => target_bits,
            "ntf_order" => ntf_order,
            "max_ntf_gain_db" => gmax,
            "dither" => dither,
            "seed" => seed,
            "fs_out_hz" => fs_out_hz,
            "wav_emitted" => wav_emitted,
            "ntf_peak_db" => ns.peak_ntf_gain_continuous_db,
            "psychoacoustic_snr_gain_db" => -ns.sensitive_band_gain_db,
            "schur_cohn_status" => String(ns.schur_cohn.status),
            "schur_cohn_max_k" => ns.schur_cohn.max_reflection_coeff,
            "feedback_coeffs" => ns.feedback_coeffs_f64,
        )
        jp = joinpath(out_dir, "$(stem)_output_quantizer.json")
        open(io -> JSON3.pretty(io, summary), jp, "w")
        emitted[:output_quantizer] = [jp]
        return summary
    end

    use_dither = policy == "tpdf_dither" && dither
    lsb_step = exp2(-(target_bits - 1))
    ideal_sqnr_db = 6.020599913279624 * target_bits + 1.7609125905568124 - (use_dither ? 4.771212547196624 : 0.0)
    wav_emitted = false
    measured_sqnr_db::Union{Nothing, Float64} = nothing
    if :wav in targets && target_bits in (16, 24) && sampled_ir !== nothing && !isempty(sampled_ir)
        scale = exp2(target_bits - 1)
        q_min = -(Int64(1) << (target_bits - 1))
        q_max = (Int64(1) << (target_bits - 1)) - 1
        y_int = Vector{Int64}(undef, length(sampled_ir))
        # SplitMix64 deterministic TPDF dither matching PsychoacousticNoiseShaper.jl
        st = seed
        next_u() = (st += 0x9e3779b97f4a7c15; z = st; z = (z ⊻ (z >> 30)) * 0xbf58476d1ce4e5b9; z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb; Float64((z ⊻ (z >> 31)) >> 11) * exp2(-53))
        sig_p = 0.0; err_p = 0.0
        for i in eachindex(sampled_ir)
            x = Float64(sampled_ir[i])
            tpdf = use_dither ? (next_u() - next_u()) : 0.0
            qi = clamp(round(Int64, x * scale + tpdf, RoundNearest), q_min, q_max)
            y_int[i] = qi
            sig_p += x * x
            d_e = Float64(qi) / scale - x
            err_p += d_e * d_e
        end
        measured_sqnr_db = err_p > 0.0 ? 10.0 * log10(max(sig_p, 1e-30) / err_p) : Inf
        wav_p = joinpath(out_dir, "$(stem)_q$(target_bits).wav")
        if target_bits == 16
            wavwrite(reshape(Int16.(y_int), :, 1), wav_p; Fs=max(1, round(Int, fs_out_hz)), nbits=16)
        else
            wavwrite(reshape(Float64.(y_int) ./ scale, :, 1), wav_p; Fs=max(1, round(Int, fs_out_hz)), nbits=24, compression=WAVE_FORMAT_PCM)
        end
        push!(get!(emitted, :wav, String[]), wav_p)
        wav_emitted = true
    end
    summary = Dict{String, Any}(
        "policy" => policy,
        "artifact_kind" => wav_emitted ? "requantized_wav_and_policy" : "quantizer_policy_metadata",
        "target_bits" => target_bits,
        "lsb_step" => lsb_step,
        "ideal_full_scale_sine_sqnr_db" => ideal_sqnr_db,
        "dither" => use_dither,
        "seed" => seed,
        "fs_out_hz" => fs_out_hz,
        "wav_emitted" => wav_emitted,
        "measured_ir_sqnr_db" => (measured_sqnr_db !== nothing && isfinite(measured_sqnr_db)) ? measured_sqnr_db : nothing,
        "note" => wav_emitted ? "Requantized using ABNT NBR 5891:2014 round-half-to-even." :
            "Policy metadata only; no PCM WAV emitted without sampled_ir and :wav target (16/24-bit).",
    )
    jp = joinpath(out_dir, "$(stem)_output_quantizer.json")
    open(io -> JSON3.pretty(io, summary), jp, "w")
    emitted[:output_quantizer] = [jp]
    return summary
end
