# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module MetrologyExport

using Dates
using JSON3
using LinearAlgebra
using Printf
using Random
using Statistics
using WAV
using ..Spec
using ..SpectralFFTL
using ..Synthesis
using ..MCDM
using ..OptimizationMOO

export QuantizationAudit,
    abnt_round,
    fmt_ptbr,
    audit_quantization,
    export_wav_artifacts,
    export_coefficients_csv,
    export_metadata_json,
    export_ibge_tables,
    export_all_artifacts

struct QuantizationAudit
    mode::QuantizationMode
    max_tap_abs_err::Float64
    rms_tap_err::Float64
    max_band_mag_dev_db::Float64
    sqnr_db::Float64
    true_peak_dbtp::Float64
end

"""
    abnt_round(x::Real, digits::Int) -> Float64

Single-pass ABNT NBR 5891:2014 rounding (round-half-to-even / `RoundNearest`).
Never chain-round intermediate values; call only at final reporting/export boundaries.
"""
@inline function abnt_round(x::Real, digits::Int)::Float64
    xf = Float64(x)
    !isfinite(xf) && return xf
    r = round(xf, RoundNearest; digits=digits)
    return r == 0.0 ? 0.0 : r
end

"""
    fmt_ptbr(x::Real, digits::Int; unicode_minus::Bool=false) -> String

Format a number rounded via ABNT NBR 5891:2014 using Brazilian Portuguese decimal comma.
"""
function fmt_ptbr(x::Real, digits::Int; unicode_minus::Bool=false)::String
    val = abnt_round(x, digits)
    s = Printf.format(Printf.Format("%.$(digits)f"), val)
    s = replace(s, "." => ",")
    if unicode_minus && startswith(s, "-")
        s = "−" * s[2:end]
    end
    return s
end

"""
    audit_quantization(taps_f64, spec, buf) -> Vector{QuantizationAudit}

Audit finite word-length degradation of `taps_f64` across `Float64`, `Float32`, `Q1.23`, and `Q1.31`,
including max in-band spectral deviation (dB), tap SQNR (dB), and 4× True Peak (dBTP).
"""
function audit_quantization(
    taps_f64::AbstractVector{Float64},
    spec::FIRDesignSpec,
    buf::EvalWorkerBuffer,
)::Vector{QuantizationAudit}
    ws = buf.ws
    c = spec.constraints
    freqs = Float64[(k - 1) * c.fs_hz / ws.n_fft for k in 1:(ws.n_rfft)]
    band_idx = findall(f -> c.band_low_hz <= f <= c.band_high_hz, freqs)

    H_ref = copy(eval_freq_response!(buf.H_buf, ws, taps_f64))
    mag_ref_db = Float64[20.0 * log10(max(abs(H_ref[k]), 1e-12)) for k in 1:(ws.n_rfft)]
    sig_pow = sum(abs2, taps_f64)

    audits = QuantizationAudit[]
    for mode in (QUANT_FLOAT64, QUANT_FLOAT32, QUANT_Q1_23, QUANT_Q1_31)
        tq = quantize_taps(taps_f64, mode)
        diff = tq .- taps_f64
        max_err = maximum(abs.(diff))
        rms_err = sqrt(mean(abs2, diff))
        err_pow = sum(abs2, diff)
        sqnr = err_pow > 1e-30 ? 10.0 * log10(sig_pow / err_pow) : 300.0

        eval_freq_response!(buf.H_buf, ws, tq)
        max_mag_dev = 0.0
        max_gain_db = -140.0
        for k in 1:(ws.n_rfft)
            mdb = 20.0 * log10(max(abs(buf.H_buf[k]), 1e-12))
            if mdb > max_gain_db
                max_gain_db = mdb
            end
        end
        for k in band_idx
            mdb = 20.0 * log10(max(abs(buf.H_buf[k]), 1e-12))
            d = abs(mdb - mag_ref_db[k])
            if d > max_mag_dev
                max_mag_dev = d
            end
        end
        tp_dbtp = compute_true_peak_4x_dbtp!(buf, tq, max_gain_db)
        push!(audits, QuantizationAudit(mode, max_err, rms_err, max_mag_dev, sqnr, tp_dbtp))
    end
    return audits
end

"""
    export_wav_artifacts(taps_f64, fs_hz, out_dir, stem; seed=UInt64(20260401)) -> (wav64_path, wav24_path)

Export impulse response as both IEEE Float64 WAV (64-bit) and PCM24 WAV (24-bit integer with
2 LSB TPDF dither for AES17-2020 linearity and zero harmonic distortion at low levels).
"""
function export_wav_artifacts(
    taps_f64::AbstractVector{Float64},
    fs_hz::Float64,
    out_dir::AbstractString,
    stem::AbstractString;
    seed::UInt64=UInt64(20260401),
)::Tuple{String, String}
    mkpath(out_dir)
    wav64_path = joinpath(out_dir, "$(stem)_f64.wav")
    wav24_path = joinpath(out_dir, "$(stem)_pcm24.wav")

    # 64-bit IEEE float WAV
    WAV.wavwrite(reshape(Float64.(taps_f64), :, 1), wav64_path; Fs=fs_hz, nbits=64, compression=WAV.WAVE_FORMAT_IEEE_FLOAT)

    # 24-bit PCM WAV with TPDF dither (amplitude +/- 1 LSB = 2^-23)
    rng = MersenneTwister(seed)
    lsb = 2.0^(-23)
    dithered = Vector{Float64}(undef, length(taps_f64))
    @inbounds for i in eachindex(taps_f64)
        tpdf = (rand(rng) - rand(rng)) * lsb
        dithered[i] = clamp(taps_f64[i] + tpdf, -1.0, 1.0 - lsb)
    end
    WAV.wavwrite(reshape(dithered, :, 1), wav24_path; Fs=fs_hz, nbits=24, compression=WAV.WAVE_FORMAT_PCM)
    return (wav64_path, wav24_path)
end

"""
    export_coefficients_csv(taps_f64, taps_q, mode, out_path) -> String

Export quantized FIR coefficient table with Float64 reference, quantized value, absolute error,
and signed fixed-point integer representation (`Q1.23` / `Q1.31` where applicable).
"""
function export_coefficients_csv(
    taps_f64::AbstractVector{Float64},
    taps_q::AbstractVector{Float64},
    mode::QuantizationMode,
    out_path::AbstractString,
)::String
    mkpath(dirname(out_path))
    open(out_path, "w") do io
        println(io, "tap_index,h_float64,h_quantized,abs_error,fixed_point_int")
        scale = mode == QUANT_Q1_23 ? Float64(1 << 23) : (mode == QUANT_Q1_31 ? Float64(Int64(1) << 31) : 0.0)
        for i in eachindex(taps_f64)
            hf = taps_f64[i]
            hq = taps_q[i]
            err = abs(hq - hf)
            qint = scale > 0.0 ? string(round(Int64, hq * scale, RoundNearest)) : "NA"
            @printf(io, "%d,%.17g,%.17g,%.6e,%s\n", i - 1, hf, hq, err, qint)
        end
    end
    return String(out_path)
end

"""
    export_metadata_json(spec, moo, audits, out_path; bigfloat_rel_err=NaN) -> String

Export comprehensive metrological JSON metadata with ABNT NBR 5891:2014 rounded metrics,
seed, HV reference point, MCDM consensus, GUM expanded uncertainty, constraint status, and FWL audits.
"""
function export_metadata_json(
    spec::FIRDesignSpec,
    moo::MOOResult,
    audits::Vector{QuantizationAudit},
    out_path::AbstractString;
    bigfloat_rel_err::Float64=NaN,
    continuous_bound::Union{Nothing,AbstractDict}=nothing,
)::String
    mkpath(dirname(out_path))
    w = moo.winner
    c = spec.constraints

    constraint_checks = [
        Dict(
            "name" => "erro_perceptual_erb_db",
            "measured" => abnt_round(w.erb_rms_err_db, 3),
            "limit" => abnt_round(c.max_band_error_db, 3),
            "margin" => abnt_round(c.max_band_error_db - w.erb_rms_err_db, 3),
            "status" => w.constraints[1] <= 0.0 ? "PASS" : "FAIL",
        ),
        Dict(
            "name" => "atraso_grupo_max_ms",
            "measured" => abnt_round(w.max_gd_ms, 3),
            "limit" => abnt_round(c.max_group_delay_ms, 3),
            "margin" => abnt_round(c.max_group_delay_ms - w.max_gd_ms, 3),
            "status" => w.constraints[2] <= 0.0 ? "PASS" : "FAIL",
        ),
        Dict(
            "name" => "pre_ringing_db",
            "measured" => abnt_round(w.preringing_db, 2),
            "limit" => abnt_round(c.max_preringing_db, 2),
            "margin" => abnt_round(c.max_preringing_db - w.preringing_db, 2),
            "status" => w.constraints[3] <= 0.0 ? "PASS" : "FAIL",
        ),
        Dict(
            "name" => "true_peak_dbtp_itu_bs1770_5",
            "measured" => abnt_round(w.true_peak_dbtp, 2),
            "limit" => abnt_round(c.max_true_peak_dbtp, 2),
            "margin" => abnt_round(c.max_true_peak_dbtp - w.true_peak_dbtp, 2),
            "status" => w.constraints[4] <= 0.0 ? "PASS" : "FAIL",
        ),
        Dict(
            "name" => "atenuacao_stopband_db",
            "measured" => abnt_round(w.stopband_atten_db, 2),
            "limit" => abnt_round(c.min_stopband_atten_db, 2),
            "margin" => abnt_round(w.stopband_atten_db - c.min_stopband_atten_db, 2),
            "status" => w.constraints[5] <= 0.0 ? "PASS" : "FAIL",
        ),
    ]

    fwl_list = [
        Dict(
            "mode" => string(a.mode),
            "max_tap_abs_err" => a.max_tap_abs_err,
            "rms_tap_err" => a.rms_tap_err,
            "max_band_mag_dev_db" => abnt_round(a.max_band_mag_dev_db, 6),
            "sqnr_db" => abnt_round(a.sqnr_db, 2),
            "true_peak_dbtp" => abnt_round(a.true_peak_dbtp, 2),
        )
        for a in audits
    ]

    payload = Dict(
        "schema" => "PhaseCraft.MetrologyReport.v1",
        "rounding_standard" => "ABNT NBR 5891:2014 (half-to-even)",
        "audio_standards" => ["AES17-2020", "ITU-R BS.1770-5", "IEC 61260-1 (nominal center-frequency grid reference)", "JCGM 100:2008 (GUM)"],
        "timestamp_utc" => string(Dates.now(Dates.UTC)),
        "spec_name" => spec.name,
        "fs_hz" => c.fs_hz,
        "quantization_target" => string(c.quantization),
        "optimization" => Dict(
            "algorithm" => string(moo.algorithm),
            "seed" => string(moo.seed),
            "n_objectives" => moo.n_objectives,
            "blas_threads_in_worker" => moo.blas_threads_in_worker,
            "fftl_threads_in_worker" => moo.fftl_threads_in_worker,
            "n_population" => size(moo.all_F, 1),
            "n_feasible" => count(moo.feasible_mask),
            "n_pareto" => length(moo.pareto_indices),
            "hv_reference_point" => [abnt_round(v, 4) for v in moo.hv_ref_point],
            "hypervolume" => abnt_round(moo.hypervolume, 4),
            "igd_plus" => abnt_round(moo.igd_plus, 4),
            "elapsed_s" => abnt_round(moo.elapsed_s, 3),
        ),
        "mcdm" => Dict(
            "consensus_method" => string(moo.mcdm.consensus_method),
            "consensus_pareto_index" => moo.mcdm.consensus_idx,
            "knee_index" => moo.mcdm.knee_idx,
            "topsis_index" => moo.mcdm.topsis_idx,
            "vikor_index" => moo.mcdm.vikor_idx,
            "vikor_acceptable_advantage" => moo.mcdm.vikor_acceptable_advantage,
            "asf_index" => moo.mcdm.asf_idx,
            "utopia" => [abnt_round(v, 4) for v in moo.mcdm.utopia],
            "nadir" => [abnt_round(v, 4) for v in moo.mcdm.nadir],
            "gum_asf_u_c" => abnt_round(moo.mcdm.winner_asf_u_c, 6),
            "gum_asf_U_k2" => abnt_round(moo.mcdm.winner_asf_U_k2, 6),
        ),
        "winner" => Dict(
            "phase_class" => string(w.phase_class),
            "n_taps" => w.n_taps,
            "phase_alpha" => abnt_round(w.phase_alpha, 4),
            "kaiser_beta" => abnt_round(w.kaiser_beta, 3),
            "kirkeby_beta_scale" => abnt_round(w.beta_scale, 4),
            "hf_rolloff_db" => abnt_round(w.hf_rolloff_db, 2),
            "gain_trim_db" => abnt_round(w.gain_trim_db, 2),
            "all_constraints_satisfied" => w.feasible,
            "baseline_erb_rms_db" => abnt_round(w.baseline_erb_rms_db, 3),
            "erb_rms_err_db" => abnt_round(w.erb_rms_err_db, 3),
            "erb_improvement_db" => abnt_round(w.erb_improvement_db, 3),
            "max_band_err_db" => abnt_round(w.max_band_err_db, 3),
            "max_group_delay_ms" => abnt_round(w.max_gd_ms, 3),
            "preringing_db" => abnt_round(w.preringing_db, 2),
            "true_peak_dbtp" => abnt_round(w.true_peak_dbtp, 2),
            "stopband_atten_db" => abnt_round(w.stopband_atten_db, 2),
        ),
        "continuous_post_quantization_bound" => continuous_bound,
        "bigfloat_oracle_rel_err" => isnan(bigfloat_rel_err) ? nothing : bigfloat_rel_err,
        "constraints" => constraint_checks,
        "quantization_audit" => fwl_list,
    )

    open(out_path, "w") do io
        JSON3.pretty(io, payload)
    end
    return String(out_path)
end

"""
    export_ibge_tables(spec, moo, audits, out_dir, stem) -> (md_path, tex_path)

Generate IBGE (1993) compliant summary tables in Markdown and LaTeX (`booktabs`, open sides,
Brazilian Portuguese decimal comma, SI units, title above, `Fonte:` below).
"""
function export_ibge_tables(
    spec::FIRDesignSpec,
    moo::MOOResult,
    audits::Vector{QuantizationAudit},
    out_dir::AbstractString,
    stem::AbstractString,
)::Tuple{String, String}
    mkpath(out_dir)
    md_path = joinpath(out_dir, "$(stem)_ibge_summary.md")
    tex_path = joinpath(out_dir, "$(stem)_ibge_summary.tex")

    # Select up to 6 representative Pareto candidates (always including consensus winner, knee, topsis, vikor, asf)
    key_idx = unique([
        moo.mcdm.consensus_idx,
        moo.mcdm.knee_idx,
        moo.mcdm.topsis_idx,
        moo.mcdm.vikor_idx,
        moo.mcdm.asf_idx,
    ])
    for i in eachindex(moo.pareto_candidates)
        length(key_idx) >= 6 && break
        !(i in key_idx) && push!(key_idx, i)
    end

    # Markdown IBGE-style table
    open(md_path, "w") do io
        println(io, "Tabela 1 — Comparação metrológica de candidatos da fronteira de Pareto e vencedor MCDM ($(spec.name), fs = $(fmt_ptbr(spec.constraints.fs_hz / 1000.0, 1)) kHz)")
        println(io)
        println(io, "| Candidato | Classe de Fase | N (taps) | Erro ERB (dB) | Atraso máx. (ms) | Pré-ringing (dB) | True Peak (dBTP) | Restrições |")
        println(io, "| :--- | :--- | ---: | ---: | ---: | ---: | ---: | :---: |")
        for idx in key_idx
            cand = moo.pareto_candidates[idx]
            tag = idx == moo.mcdm.consensus_idx ? "P$(idx) (Vencedor)" : "P$(idx)"
            st = cand.feasible ? "APROVADO" : "REPROVADO"
            println(
                io,
                "| $(tag) | $(cand.phase_class) | $(cand.n_taps) | $(fmt_ptbr(cand.erb_rms_err_db, 2)) | $(fmt_ptbr(cand.max_gd_ms, 2)) | $(fmt_ptbr(cand.preringing_db, 1)) | $(fmt_ptbr(cand.true_peak_dbtp, 2)) | $(st) |",
            )
        end
        println(io)
        println(io, "Fonte: Elaborado pelo autor (PhaseCraft, FFTL.jl + Sobol QMC determinístico, arredondamento ABNT NBR 5891:2014).")
        println(io)
        println(io, "Tabela 2 — Auditoria de quantização em palavra finita (FWL) do filtro vencedor")
        println(io)
        println(io, "| Formato | Desvio máx. em banda (dB) | SQNR coeficientes (dB) | True Peak (dBTP) |")
        println(io, "| :--- | ---: | ---: | ---: |")
        for a in audits
            println(
                io,
                "| $(a.mode) | $(fmt_ptbr(a.max_band_mag_dev_db, 5)) | $(fmt_ptbr(a.sqnr_db, 1)) | $(fmt_ptbr(a.true_peak_dbtp, 2)) |",
            )
        end
        println(io)
        println(io, "Fonte: Elaborado pelo autor (auditoria AES17-2020 e ITU-R BS.1770-5).")
    end

    # LaTeX IBGE (1993) booktabs table (open sides, decimal comma, SI units)
    open(tex_path, "w") do io
        println(io, "% Tabela conforme Normas de Apresentação Tabular do IBGE (1993) e ABNT NBR 14724:2024")
        println(io, "\\begin{table}[htbp]")
        println(io, "\\centering")
        println(io, "\\caption{Comparação metrológica de candidatos da fronteira de Pareto e vencedor MCDM (\\textit{fs} = $(fmt_ptbr(spec.constraints.fs_hz / 1000.0, 1))~kHz).}")
        println(io, "\\begin{tabular}{llrrrrrc}")
        println(io, "\\toprule")
        println(io, "Candidato & Classe de fase & \$N\$ (taps) & Erro ERB (dB) & Atraso máx. (ms) & Pré-ringing (dB) & True Peak (dBTP) & Status \\\\")
        println(io, "\\midrule")
        for idx in key_idx
            cand = moo.pareto_candidates[idx]
            tag = idx == moo.mcdm.consensus_idx ? "\\textbf{P$(idx)*}" : "P$(idx)"
            pc_str = replace(string(cand.phase_class), "_" => "\\_")
            st = cand.feasible ? "PASS" : "FAIL"
            println(
                io,
                "$(tag) & $(pc_str) & $(cand.n_taps) & $(fmt_ptbr(cand.erb_rms_err_db, 2)) & $(fmt_ptbr(cand.max_gd_ms, 2)) & $(fmt_ptbr(cand.preringing_db, 1)) & $(fmt_ptbr(cand.true_peak_dbtp, 2)) & $(st) \\\\",
            )
        end
        println(io, "\\bottomrule")
        println(io, "\\end{tabular}")
        println(io, "\\\\[4pt]{\\footnotesize Fonte: Elaborado pelo autor (PhaseCraft, FFTL.jl + Sobol QMC determinístico, ABNT NBR 5891:2014). *Vencedor consenso MCDM.}")
        println(io, "\\end{table}")
    end

    return (md_path, tex_path)
end

"""
    export_all_artifacts(spec, moo, out_dir; stem=spec.name, bigfloat_rel_err=NaN) -> NamedTuple

Export all metrological deliverables (WAV Float64 & PCM24, JSON metadata, quantized CSV,
and IBGE Markdown/LaTeX summary tables) into `out_dir`.
"""
function export_all_artifacts(
    spec::FIRDesignSpec,
    moo::MOOResult,
    out_dir::AbstractString;
    stem::AbstractString=spec.name,
    bigfloat_rel_err::Float64=NaN,
    continuous_bound::Union{Nothing,AbstractDict}=nothing,
)
    mkpath(out_dir)
    n_fft = max(2048, next_pow2(4 * spec.constraints.n_max))
    buf = EvalWorkerBuffer(n_fft, 4 * n_fft)
    audits = audit_quantization(moo.winner.taps, spec, buf)

    wav64, wav24 = export_wav_artifacts(moo.winner.taps, spec.constraints.fs_hz, out_dir, stem; seed=moo.seed)
    csv_path = export_coefficients_csv(
        moo.winner.taps,
        moo.winner.taps_q,
        spec.constraints.quantization,
        joinpath(out_dir, "$(stem)_coefficients.csv"),
    )
    json_path = export_metadata_json(
        spec,
        moo,
        audits,
        joinpath(out_dir, "$(stem)_metrology.json");
        bigfloat_rel_err=bigfloat_rel_err,
        continuous_bound=continuous_bound,
    )
    md_path, tex_path = export_ibge_tables(spec, moo, audits, out_dir, stem)

    return (
        wav64=wav64,
        wav24=wav24,
        csv=csv_path,
        json=json_path,
        ibge_md=md_path,
        ibge_tex=tex_path,
        audits=audits,
    )
end

end # module MetrologyExport
