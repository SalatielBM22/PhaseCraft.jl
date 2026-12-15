#!/usr/bin/env julia
using LinearAlgebra
using Printf
using Random
using Statistics
using JSON3
using WAV

using ScientificFIRCompiler
using ScientificFIRCompiler.Spec
using ScientificFIRCompiler.SpectralFFTL
using ScientificFIRCompiler.Synthesis
using ScientificFIRCompiler.MCDM
using ScientificFIRCompiler.SparseConvexFIR
using ScientificFIRCompiler.MetrologyExport

function load_kz_and_harman(kz_csv::AbstractString, harman_csv::AbstractString)
    # KZ CSV has 3 columns: Frequency_Hz, Magnitude_dB, Phase_deg
    kz_raw = load_fr_csv(kz_csv)
    # Convert Phase_deg -> radians
    kz_phase_rad = kz_raw.phase_rad === nothing ? nothing : kz_raw.phase_rad .* (π / 180.0)
    kz_fr = FrequencyResponse(kz_raw.freqs_hz, kz_raw.mag_db, kz_phase_rad)
    harman_fr = load_fr_csv(harman_csv)
    return kz_fr, harman_fr
end

function write_ibge_sparse_tables(out_dir::AbstractString, stem::AbstractString, m::Dict{String, Any})
    md_path = joinpath(out_dir, "$(stem)_ibge_summary.md")
    tex_path = joinpath(out_dir, "$(stem)_ibge_summary.tex")
    f_pt(x, d) = replace(@sprintf("%.*f", d, abnt_round(Float64(x), d)), "." => ",")

    rows = [
        ("Erro perceptual ERB RMS (antes da EQ)", f_pt(m["baseline_erb_rms_db"], 2), "dB"),
        ("Erro perceptual ERB RMS (após FIR Q1.17)", f_pt(m["erb_rms_db"], 2), "dB"),
        ("Ganho de precisão perceptual", f_pt(m["erb_improvement_db"], 2), "dB"),
        ("Atraso de grupo médio (20 Hz–20 kHz)", f_pt(m["mean_gd_ms"], 3), "ms"),
        ("Atraso de grupo máximo (20 Hz–20 kHz)", f_pt(m["max_gd_ms"], 3), "ms"),
        ("Comprimento efetivo (N_eff)", string(m["n_eff"]), "amostras"),
        ("Ordem polinomial / Polos e Zeros", "$(m["n_zeros"]) zeros / $(m["n_poles_origin"]) polos", "—"),
        ("Taps ativos não-nulos (K_active)", string(m["n_active"]), "taps"),
        ("Esparsidade em relação a N_nom = $(m["n_nominal"])", f_pt(m["mac_reduction_pct"], 1), "%"),
        ("Custo computacional FPGA (@ 48 kHz)", f_pt(m["mmacs_per_sec"], 3), "MMAC/s"),
        ("Largura exata do acumulador (Q1.17)", string(m["acc_bits_required"]), "bits"),
        ("Pré-ringing máximo (antes do pico)", f_pt(m["preringing_db"], 2), "dB"),
        ("True Peak 4× (ITU-R BS.1770-5)", f_pt(m["true_peak_dbtp"], 2), "dBTP"),
        ("Degradação quantização Float64 → Q1.17", f_pt(m["q17_max_err_db"], 4), "dB"),
        ("Erro relativo vs. oráculo BigFloat 256-bit", @sprintf("%.2e", m["bigfloat_rel_err"]), "adim."),
    ]

    open(md_path, "w") do io
        println(io, "**Tabela 1 — Métricas metrológicas e de síntese FPGA do filtro FIR esparso vencedor (KZ EDX Pro → Harman IE 2019)**")
        println(io)
        println(io, "| Métrica | Valor (ABNT NBR 5891) | Unidade |")
        println(io, "| :--- | ---: | :--- |")
        for (k, v, u) in rows
            println(io, "| $k | $v | $u |")
        end
        println(io)
        println(io, "*Fonte: Elaborado pelo autor via ScientificFIRCompiler (FFTL.jl + Reweighted-L1 FISTA + Metaheuristics.jl NSGA-II; semente = $(m["seed"])).*")
    end

    open(tex_path, "w") do io
        println(io, "% Tabela conforme normas IBGE (1993) — laterais abertas")
        println(io, "\\begin{table}[htbp]")
        println(io, "\\centering")
        println(io, "\\caption{Métricas metrológicas e de síntese FPGA do filtro FIR esparso vencedor (KZ EDX Pro \$\\rightarrow\$ Harman IE 2019)}")
        println(io, "\\begin{tabular}{lrl}")
        println(io, "\\toprule")
        println(io, "Métrica & Valor (ABNT NBR 5891) & Unidade \\\\")
        println(io, "\\midrule")
        for (k, v, u) in rows
            k_esc = replace(k, "_" => "\\_", "%" => "\\%", "→" => "\$\\rightarrow\$")
            u_esc = replace(u, "%" => "\\%")
            println(io, "$k_esc & $v & $u_esc \\\\")
        end
        println(io, "\\bottomrule")
        println(io, "\\end{tabular}")
        println(io, "\\\\ \\footnotesize\\textit{Fonte: Elaborado pelo autor via ScientificFIRCompiler (fs = 48 kHz; Q1.17 Gowin MULT18x18).}")
        println(io, "\\end{table}")
    end
    return md_path, tex_path
end

function main()
    kz_csv = "/working_dir/c_cf9d5e8a51adafce/user_uploaded_files/ttl=63d/user_uploaded/KZ_EDX_Pro_EQ_Response_48k.csv"
    harman_csv = "/working_dir/c_cf9d5e8a51adafce/user_uploaded_files/ttl=63d/user_uploaded/Harman in-ear 2019.csv"
    out_dir = "/working_dir/c_cf9d5e8a51adafce/artifacts/file_generation/ttl=63d/output/kz_edx_pro_sparse_fpga"
    stem = "kz_edx_pro_sparse"
    mkpath(out_dir)

    kz_fr, harman_fr = load_kz_and_harman(kz_csv, harman_csv)

    # Align Harman target mean level to KZ in [100 Hz, 4000 Hz] so the filter minimizes excess DC/broadband offset
    ws_tmp = SpectralWorkspace(4096)
    f_ref = exp.(range(log(100.0), log(4000.0); length=128))
    kz_ref = makima_interp(kz_fr.freqs_hz, kz_fr.mag_db, f_ref)
    hm_ref = makima_interp(harman_fr.freqs_hz, harman_fr.mag_db, f_ref)
    level_offset_db = mean(hm_ref .- kz_ref)
    # Shift target down by level_offset_db so relative target shape is preserved with centered gain
    harman_centered = FrequencyResponse(harman_fr.freqs_hz, harman_fr.mag_db .- level_offset_db, nothing)

    constraints = HardConstraints(
        48000.0,
        15,
        96,
        2.5,
        -1.0,
        3.5,
        0.0,
        -1.0,
        20.0,
        20000.0,
        QUANT_Q1_23,
    )
    eq_policy = EQPolicy(
        SMOOTH_ERB,
        6.0,
        15.0,
        16.0,
        -22.0,
        1e-4,
        0.08,
        -18.0,
        1.5,
    )
    spec = FIRDesignSpec(
        stem,
        kz_fr,
        harman_centered,
        constraints,
        eq_policy,
        [PHASE_MINIMUM_KOLMOGOROV],
        UInt64(20260401),
    )

    println("=== Running Sparse Convex FPGA MOO (NSGA-II + Reweighted-L1 FISTA + FFTL.jl) ===")
    moo = run_sparse_fpga_moo(
        spec;
        pop_size=48,
        f_calls_limit=528,
        seed=spec.seed,
        mcdm_weights=[0.28, 0.30, 0.27, 0.15], # prioritize low GD, low MAC/s, accuracy, low taps
    )
    w = moo.winner
    sp = w.sparse

    # Pole-zero analysis & 256-bit BigFloat Schur-Cohn certification
    pz = compute_fir_zeros_and_poles(sp.taps_q17)
    @assert length(pz.zeros) >= 8 "Expected >= 8 finite zeros, got $(length(pz.zeros))"
    @assert pz.n_poles_origin >= 8 "Expected >= 8 poles at origin, got $(pz.n_poles_origin)"

    # 256-bit BigFloat FFTL.jl oracle verification
    n_fft_bf = next_pow2(max(sp.n_taps_effective, 256))
    ws_bf = SpectralWorkspace(n_fft_bf)
    padded = zeros(Float64, n_fft_bf)
    padded[1:length(sp.taps_q17)] .= sp.taps_q17
    H_f64_bf = eval_freq_response!(Vector{ComplexF64}(undef, ws_bf.n_rfft), ws_bf, sp.taps_q17)
    H_bf = bigfloat_fft_oracle(padded; bits=256)
    H_ref = ComplexF64.(H_bf[1:(ws_bf.n_rfft)])
    bf_rel_err = norm(H_f64_bf .- H_ref) / max(norm(H_ref), 1e-30)

    # High-resolution frequency, phase, group delay, ETC, and quantization audit
    n_fft_hi = 8192
    ws_hi = SpectralWorkspace(n_fft_hi)
    freqs_hi = Float64[(k - 1) * constraints.fs_hz / n_fft_hi for k in 1:(ws_hi.n_rfft)]
    H_q17 = eval_freq_response!(Vector{ComplexF64}(undef, ws_hi.n_rfft), ws_hi, sp.taps_q17)
    H_flt = eval_freq_response!(Vector{ComplexF64}(undef, ws_hi.n_rfft), ws_hi, sp.taps_f64)
    filt_mag_db = 20.0 .* log10.(max.(abs.(H_q17), 1e-12))
    flt_mag_db = 20.0 .* log10.(max.(abs.(H_flt), 1e-12))
    band_hi = [20.0 <= f <= 20000.0 for f in freqs_hi]
    q17_max_err_db = maximum(abs.(filt_mag_db[band_hi] .- flt_mag_db[band_hi]))

    # Unwrapped phase in degrees
    raw_phase = angle.(H_q17)
    unwrapped = similar(raw_phase)
    unwrapped[1] = raw_phase[1]
    for k in 2:length(raw_phase)
        d = raw_phase[k] - raw_phase[k - 1]
        while d > π; d -= 2π; end
        while d < -π; d += 2π; end
        unwrapped[k] = unwrapped[k - 1] + d
    end
    phase_deg = unwrapped .* (180.0 / π)

    gd_samps = group_delay_samples!(Vector{Float64}(undef, ws_hi.n_rfft), ws_hi, sp.taps_q17)
    gd_ms = (gd_samps ./ constraints.fs_hz) .* 1000.0

    # Curves aligned to Harman IE 2019 (original dB scale)
    meas_hi = makima_interp(kz_fr.freqs_hz, kz_fr.mag_db, freqs_hi)
    targ_hi = makima_interp(harman_fr.freqs_hz, harman_fr.mag_db, freqs_hi)
    erb_w_hi = compute_erb_weights(freqs_hi, 20.0, 20000.0)
    w_sum_hi = sum(erb_w_hi[k] for k in eachindex(freqs_hi) if band_hi[k])
    off_meas = sum(erb_w_hi[k] * (meas_hi[k] - targ_hi[k]) for k in eachindex(freqs_hi) if band_hi[k]) / w_sum_hi
    meas_aligned = meas_hi .- off_meas
    corr_raw = meas_hi .+ filt_mag_db
    off_corr = sum(erb_w_hi[k] * (corr_raw[k] - targ_hi[k]) for k in eachindex(freqs_hi) if band_hi[k]) / w_sum_hi
    corr_aligned = corr_raw .- off_corr

    # Hilbert ETC
    analytic = Vector{ComplexF64}(undef, ws_hi.n_fft)
    hilbert_analytic!(analytic, ws_hi, sp.taps_q17)
    env = abs.(analytic[1:length(sp.taps_q17)])
    env_pk = max(maximum(env), 1e-15)
    etc = 20.0 .* log10.(max.(env ./ env_pk, 1e-6))

    # Export WAVs (Float64 + PCM24 with TPDF dither)
    wav_f64 = joinpath(out_dir, "$(stem)_f64.wav")
    wav_pcm24 = joinpath(out_dir, "$(stem)_pcm24.wav")
    wavwrite(reshape(sp.taps_q17, :, 1), wav_f64; Fs=Int(constraints.fs_hz), nbits=64, compression=WAVE_FORMAT_IEEE_FLOAT)
    rng = MersenneTwister(spec.seed)
    lsb24 = 1.0 / Float64(1 << 23)
    dithered = clamp.(sp.taps_q17 .+ (rand(rng, length(sp.taps_q17)) .- rand(rng, length(sp.taps_q17))) .* lsb24, -1.0, 1.0 - lsb24)
    wavwrite(reshape(dithered, :, 1), wav_pcm24; Fs=Int(constraints.fs_hz), nbits=24, compression=WAVE_FORMAT_PCM)

    # Export Coefficients CSV
    coeff_csv = joinpath(out_dir, "$(stem)_coefficients.csv")
    open(coeff_csv, "w") do io
        println(io, "tap_index,h_f64,h_q17,q17_int,active_fpga_mac")
        for i in 1:sp.n_taps_effective
            act = sp.q17_ints[i] != Int32(0) ? 1 : 0
            @printf(io, "%d,%.15e,%.15e,%d,%d\n", i - 1, sp.taps_f64[i], sp.taps_q17[i], sp.q17_ints[i], act)
        end
    end

    # Export Synthesizable Gowin SystemVerilog RTL
    sv_path = joinpath(out_dir, "fir_sparse_kz_edx_pro.sv")
    export_fpga_sv_sparse_fir(sp, sv_path; module_name="fir_sparse_kz_edx_pro")

    # Summary dictionary & Metrology JSON
    summary = Dict{String, Any}(
        "name" => stem,
        "measured_source" => basename(kz_csv),
        "target_source" => basename(harman_csv),
        "fs_hz" => constraints.fs_hz,
        "seed" => Int(spec.seed),
        "blas_threads_in_worker" => moo.blas_threads_in_worker,
        "fftl_threads_in_worker" => moo.fftl_threads_in_worker,
        "feasible" => w.feasible,
        "baseline_erb_rms_db" => abnt_round(w.baseline_erb_rms_db, 4),
        "erb_rms_db" => abnt_round(w.erb_rms_err_db, 4),
        "erb_improvement_db" => abnt_round(w.erb_improvement_db, 4),
        "max_band_err_db" => abnt_round(w.max_band_err_db, 4),
        "mean_gd_ms" => abnt_round(w.mean_gd_ms, 4),
        "max_gd_ms" => abnt_round(w.max_gd_ms, 4),
        "preringing_db" => abnt_round(w.preringing_db, 2),
        "true_peak_dbtp" => abnt_round(w.true_peak_dbtp, 3),
        "n_nominal" => sp.n_taps_nominal,
        "n_eff" => sp.n_taps_effective,
        "n_active" => sp.n_active_taps,
        "sparsity_ratio" => abnt_round(sp.sparsity_ratio, 4),
        "macs_per_sec" => sp.macs_per_sec,
        "mmacs_per_sec" => abnt_round(sp.macs_per_sec / 1e6, 4),
        "dense_mmacs_per_sec" => abnt_round(sp.dense_macs_per_sec / 1e6, 4),
        "mac_reduction_pct" => abnt_round(sp.mac_reduction_pct, 2),
        "l1_norm" => abnt_round(sp.l1_norm, 5),
        "acc_bits_required" => sp.acc_bits_required,
        "q17_max_err_db" => abnt_round(q17_max_err_db, 5),
        "bigfloat_rel_err" => bf_rel_err,
        "n_zeros" => length(pz.zeros),
        "n_poles_origin" => pz.n_poles_origin,
        "n_zeros_inside" => pz.n_zeros_inside,
        "n_zeros_on" => pz.n_zeros_on,
        "n_zeros_outside" => pz.n_zeros_outside,
        "max_zero_radius" => abnt_round(pz.max_zero_radius, 5),
        "schur_status" => String(pz.schur_status),
        "schur_max_k" => abnt_round(pz.schur_max_k, 5),
        "hypervolume" => abnt_round(moo.hypervolume, 4),
        "hv_ref_point" => moo.hv_ref_point,
        "pareto_count" => length(moo.pareto_candidates),
        "mcdm_winner_idx" => moo.mcdm.consensus_idx,
        "mcdm_knee_idx" => moo.mcdm.knee_idx,
        "mcdm_topsis_idx" => moo.mcdm.topsis_idx,
        "mcdm_vikor_idx" => moo.mcdm.vikor_idx,
        "mcdm_asf_idx" => moo.mcdm.asf_idx,
        "elapsed_s" => abnt_round(moo.elapsed_s, 2),
    )

    json_path = joinpath(out_dir, "$(stem)_metrology.json")
    open(json_path, "w") do io
        JSON3.pretty(io, summary)
    end
    write_ibge_sparse_tables(out_dir, stem, summary)

    # Save plot payload and render all 6 ABNT figures
    payload_path = joinpath(out_dir, "plot_payload_sparse_fpga.json")
    payload = Dict{String, Any}(
        "fs_hz" => constraints.fs_hz,
        "freqs_hz" => freqs_hi,
        "meas_aligned_db" => meas_aligned,
        "targ_db" => targ_hi,
        "filt_mag_db" => filt_mag_db,
        "corr_aligned_db" => corr_aligned,
        "phase_unwrapped_deg" => phase_deg,
        "gd_ms" => gd_ms,
        "taps_q17" => sp.taps_q17,
        "active_indices" => sp.active_indices,
        "etc_db" => etc,
        "zeros_real" => real.(pz.zeros),
        "zeros_imag" => imag.(pz.zeros),
        "n_poles_origin" => pz.n_poles_origin,
        "all_F" => [vec(moo.all_F[i, :]) for i in 1:size(moo.all_F, 1)],
        "pareto_F" => [vec(moo.pareto_F[i, :]) for i in 1:size(moo.pareto_F, 1)],
        "winner_F" => w.objectives,
        "summary" => summary,
    )
    open(payload_path, "w") do io
        JSON3.write(io, payload)
    end

    script = joinpath(dirname(@__DIR__), "scripts", "render_abnt_sparse_fpga_plots.py")
    run(`python3 $script $payload_path $out_dir kz`)

    println("\n=== WINNER METRICS ===")
    for k in sort(collect(keys(summary)))
        println("  ", k, " = ", summary[k])
    end
end

main()
