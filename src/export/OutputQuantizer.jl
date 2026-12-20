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
        if :wav in targets && target_bits == 16 && sampled_ir !== nothing
            y_i32, _ = requantize_pcm_shaped(sampled_ir, ns.feedback_coeffs_f64, target_bits; dither=dither, seed=seed)
            wav_p = joinpath(out_dir, "$(stem)_shaped_16bit.wav")
            wavwrite(reshape(Int16.(y_i32), :, 1), wav_p; Fs=max(1, round(Int, fs_out_hz)), nbits=16)
            push!(get!(emitted, :wav, String[]), wav_p)
        end
        summary = Dict{String, Any}(
            "policy" => policy,
            "target_bits" => target_bits,
            "ntf_order" => ntf_order,
            "max_ntf_gain_db" => gmax,
            "dither" => dither,
            "seed" => seed,
            "fs_out_hz" => fs_out_hz,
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

    summary = Dict{String, Any}(
        "policy" => policy,
        "target_bits" => target_bits,
        "dither" => policy == "tpdf_dither" ? dither : false,
        "seed" => seed,
        "fs_out_hz" => fs_out_hz,
    )
    jp = joinpath(out_dir, "$(stem)_output_quantizer.json")
    open(io -> JSON3.pretty(io, summary), jp, "w")
    emitted[:output_quantizer] = [jp]
    return summary
end
