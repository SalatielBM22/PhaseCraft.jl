#!/usr/bin/env julia
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Reproducible PhaseCraft.jl baseline benchmark & external-tap auditor.
# Usage:
#   julia --project=. experiments/baselines/run_phasecraft_baselines.jl
#   julia --project=. experiments/baselines/run_phasecraft_baselines.jl --audit-external scipy_baselines.json matlab_baselines.json

using JSON3
using LinearAlgebra: eigvals
using Statistics
using PhaseCraft
using PhaseCraft.ContinuousBounds: bound_fir_band_continuous, certify_fir_stopband_continuous, summarize_continuous_bound
using PhaseCraft.FilipRemez: design_remez_lowpass, design_remez_highpass
using PhaseCraft.FixedPoint: QFormatSpec, compute_l1_acc_bits
using PhaseCraft.HalfBandAndCIC: design_halfband_vaidyanathan_nguyen
using PhaseCraft.ManifestV0Exporter: quantize_taps_to_int64
using PhaseCraft.PhaseEngine: certify_minphase_auto
using PhaseCraft.Synthesis: synthesize_linear_wls_qr
using PhaseCraft.TfsAndApodizing: _factor_pd_minphase_kolmogorov

const Q_REF = QFormatSpec(1, 23)
const RESULTS_DIR = normpath(joinpath(@__DIR__, "results"))

function _median_ms(f::Function; warmup::Int=1, reps::Int=5)::Float64
    for _ in 1:warmup
        f()
    end
    ts = Float64[]
    for _ in 1:reps
        t0 = time_ns()
        f()
        push!(ts, (time_ns() - t0) / 1e6)
    end
    return median(ts)
end

# Largest zero modulus of H(z): eigenvalues of the companion matrix of h normalized by its leading tap
function _max_zero_radius(h::Vector{Float64})::Float64
    p = h[findfirst(!iszero, h):end]
    n = length(p) - 1
    C = zeros(n, n)
    C[1, :] .= .-p[2:end] ./ p[1]
    for i in 2:n
        C[i, i - 1] = 1.0
    end
    return maximum(abs, eigvals(C))
end

function _audit_taps_q23(
    name::AbstractString,
    taps_f64::Vector{Float64},
    sb_rad::Tuple{Float64, Float64},
    pb_rad::Tuple{Float64, Float64};
    check_minphase::Bool=false,
    check_halfband_zeros::Bool=false,
    synth_median_ms::Union{Nothing, Float64}=nothing,
    taps_already_int::Union{Nothing, Vector{Int64}}=nothing,
)::Dict{String, Any}
    taps_int = taps_already_int === nothing ? quantize_taps_to_int64(taps_f64, Q_REF) : taps_already_int
    h_q = Float64.(taps_int) ./ exp2(Q_REF.frac_bits)
    l1_int = sum(abs(BigInt(t)) for t in taps_int; init=BigInt(0))
    min_acc = compute_l1_acc_bits(24, l1_int) # Q1.23 input * Q1.23 coeff

    b_sb0 = bound_fir_band_continuous(h_q, sb_rad[1], sb_rad[2])
    g0_db = b_sb0.grid_max_mag > 1e-15 ? 20.0 * log10(b_sb0.grid_max_mag) : -300.0
    b_sb = certify_fir_stopband_continuous(h_q, sb_rad[1], sb_rad[2], clamp(-g0_db, 40.0, 180.0)).bound
    nom_sb_db = b_sb.grid_max_mag > 1e-15 ? 20.0 * log10(b_sb.grid_max_mag) : -300.0
    up_sb_db = b_sb.continuous_upper_db
    b_pb = bound_fir_band_continuous(h_q, pb_rad[1], pb_rad[2]; n_fft=b_sb.n_fft)

    d = Dict{String, Any}(
        "case" => String(name),
        "n_taps" => length(taps_int),
        "coeff_format" => "Q1.23",
        "quantized_l1_norm" => sum(abs, h_q),
        "min_acc_bits_l1_bound" => min_acc,
        "stopband_rad" => [sb_rad[1], sb_rad[2]],
        "passband_rad" => [pb_rad[1], pb_rad[2]],
        "n_fft_cert" => b_sb.n_fft,
        "stopband_nominal_db" => nom_sb_db,
        "stopband_upper_bound_db" => up_sb_db,
        "inter_sample_margin_db" => max(0.0, up_sb_db - nom_sb_db),
        "stopband_atten_lower_db" => summarize_continuous_bound(b_sb; digits=4).continuous_stopband_atten_db,
        "passband_ripple_upper_db" => b_pb.continuous_passband_ripple_db,
        "taps_q1_23_int" => taps_int,
    )
    synth_median_ms !== nothing && (d["synth_median_ms"] = synth_median_ms)
    if check_minphase
        sc = certify_minphase_auto(h_q; bits=256)
        d["schur_cohn_status"] = String(sc.status)
        d["schur_cohn_max_k"] = sc.max_reflection_coeff
        d["schur_cohn_bits"] = sc.bits
        length(h_q) <= 128 && (d["max_zero_radius"] = _max_zero_radius(h_q))
    end
    if check_halfband_zeros
        mid = (length(taps_int) + 1) ÷ 2
        even_offsets = [i for i in eachindex(taps_int) if i != mid && iseven(i - mid)]
        d["exact_structural_zeros"] = count(i -> taps_int[i] == Int64(0), even_offsets)
        d["expected_structural_zeros"] = length(even_offsets)
    end
    return d
end

const _CASE_SPECS = Dict{String, NamedTuple}(
    "lpf_minimax_65" => (sb=(0.52 * π, Float64(π)), pb=(0.0, 0.40 * π), mp=false, hb=false),
    # External only: designfilt instead of firpm, compared with lpf_minimax_65
    "lpf_minimax_65_designfilt" => (sb=(0.52 * π, Float64(π)), pb=(0.0, 0.40 * π), mp=false, hb=false),
    "lpf_ls_65" => (sb=(0.52 * π, Float64(π)), pb=(0.0, 0.40 * π), mp=false, hb=false),
    "hpf_narrow_257" => (sb=(0.0, 2π * 25.0 / 48_000.0), pb=(2π * 45.0 / 48_000.0, Float64(π)), mp=false, hb=false),
    "hpf_narrow_1025" => (sb=(0.0, 2π * 25.0 / 48_000.0), pb=(2π * 45.0 / 48_000.0, Float64(π)), mp=false, hb=false),
    "minphase_pd_63" => (sb=(0.56 * π, Float64(π)), pb=(0.0, 0.40 * π), mp=true, hb=false),
    # Same bands as minphase_pd_63; the external tool also applies the -100 dB positive-definite lift
    "minphase_pd_63_lifted" => (sb=(0.56 * π, Float64(π)), pb=(0.0, 0.40 * π), mp=true, hb=false),
    # External only: minimax design of the minimum-phase magnitude itself, not of a 63-tap linear-phase prototype
    "minphase_pd_63_direct" => (sb=(0.56 * π, Float64(π)), pb=(0.0, 0.40 * π), mp=true, hb=false),
    "halfband_decim_31" => (sb=(0.60 * π, Float64(π)), pb=(0.0, 0.40 * π), mp=false, hb=true),
)

function run_phasecraft_suite()
    mkpath(RESULTS_DIR)
    cases = Dict{String, Any}[]

    # 1. Classical minimax LPF (N=65, fp=0.20*fs, fs_stop=0.26*fs)
    t_lp = _median_ms(() -> design_remez_lowpass(65, 0.40 * π, 0.52 * π); reps=7)
    r_lp = design_remez_lowpass(65, 0.40 * π, 0.52 * π)
    push!(cases, _audit_taps_q23("lpf_minimax_65", r_lp.taps_f64, _CASE_SPECS["lpf_minimax_65"].sb, _CASE_SPECS["lpf_minimax_65"].pb; synth_median_ms=t_lp))

    # 1b. Least-squares LPF, same bands. firls integrates the squared error over the bands; this is the trapezoidal rule
    trap(lo, hi, n) = (f=collect(range(lo, hi; length=n)), w=[(i in (1, n) ? 0.5 : 1.0) * (hi - lo) / (n - 1) for i in 1:n])
    pb, sb = trap(0.0, 0.20, 800), trap(0.26, 0.5, 960)
    synth_ls() = synthesize_linear_wls_qr([pb.f; sb.f], [ones(800); zeros(960)], [pb.w; sb.w], 1.0, 65)
    t_ls = _median_ms(synth_ls; reps=7)
    push!(cases, _audit_taps_q23("lpf_ls_65", synth_ls(), _CASE_SPECS["lpf_ls_65"].sb, _CASE_SPECS["lpf_ls_65"].pb; synth_median_ms=t_ls))

    # 2. Narrow audio HPF (25 -> 45 Hz @ 48 kHz; N=257 and N=1025)
    ws_hp, wp_hp = _CASE_SPECS["hpf_narrow_257"].sb[2], _CASE_SPECS["hpf_narrow_257"].pb[1]
    for N in (257, 1025)
        nm = "hpf_narrow_$(N)"
        t_hp = _median_ms(() -> design_remez_highpass(N, ws_hp, wp_hp); warmup=1, reps=3)
        r_hp = design_remez_highpass(N, ws_hp, wp_hp)
        c = _audit_taps_q23(nm, r_hp.taps_f64, _CASE_SPECS[nm].sb, _CASE_SPECS[nm].pb; synth_median_ms=t_hp)
        c["remez_precision_bits"] = r_hp.precision_bits
        c["remez_iters"] = r_hp.iterations
        push!(cases, c)
    end

    # 3. Direct / PD-regularized minimum-phase LPF (N=63, 0.20/0.28, >= 60 dB stopband)
    synth_mp() = begin
        hp = design_remez_lowpass(63, 0.40 * π, 0.56 * π; sb_weight=10.0)
        _factor_pd_minphase_kolmogorov(hp.taps_f64, 63; pd_lift_db=-100.0)
    end
    t_mp = _median_ms(synth_mp; warmup=1, reps=5)
    h_mp = synth_mp()
    push!(cases, _audit_taps_q23("minphase_pd_63", h_mp, _CASE_SPECS["minphase_pd_63"].sb, _CASE_SPECS["minphase_pd_63"].pb; check_minphase=true, synth_median_ms=t_mp))

    # 4. Half-band decimator (N=31, fp=0.20*fs, exact structural zeros)
    t_hb = _median_ms(() -> design_halfband_vaidyanathan_nguyen(31, 0.40 * π); reps=7)
    r_hb = design_halfband_vaidyanathan_nguyen(31, 0.40 * π)
    push!(cases, _audit_taps_q23("halfband_decim_31", r_hb.taps, _CASE_SPECS["halfband_decim_31"].sb, _CASE_SPECS["halfband_decim_31"].pb; check_halfband_zeros=true, synth_median_ms=t_hb))

    out = Dict{String, Any}(
        "tool" => "PhaseCraft.jl",
        "version" => "0.1.0",
        "julia_version" => string(VERSION),
        "os" => string(Sys.KERNEL),
        "arch" => string(Sys.ARCH),
        "coeff_format" => "Q1.23",
        "cases" => cases,
    )
    out_path = joinpath(RESULTS_DIR, "phasecraft_baselines.json")
    open(io -> JSON3.pretty(io, out), out_path, "w")
    println("Wrote $out_path")
    for c in cases
        println("  $(rpad(c["case"], 19)) nom=$(round(c["stopband_nominal_db"]; digits=2)) dB | cont_up=$(round(c["stopband_upper_bound_db"]; digits=2)) dB | margin=$(round(c["inter_sample_margin_db"]; digits=4)) dB | minAcc=$(c["min_acc_bits_l1_bound"]) | t=$(round(c["synth_median_ms"]; digits=2)) ms")
    end
    return out_path
end

function _audit_external(path::AbstractString)::Dict{String, Any}
    isfile(path) || throw(ArgumentError("External baseline file not found: $path"))
    data = JSON3.read(read(path, String), Dict{String, Any})
    audited = Dict{String, Any}[]
    for raw in data["cases"]
        nm = String(raw["case"])
        haskey(_CASE_SPECS, nm) || throw(ArgumentError("Unknown case '$nm' in $path"))
        if haskey(raw, "error") || !haskey(raw, "taps_f64")
            push!(audited, Dict{String, Any}(
                "case" => nm,
                "status" => "external_solver_error",
                "error" => String(get(raw, "error", "missing taps_f64")),
            ))
            continue
        end
        spec = _CASE_SPECS[nm]
        taps_int = haskey(raw, "taps_q1_23_int") ? Int64.(raw["taps_q1_23_int"]) : nothing
        taps_f64 = Float64.(raw["taps_f64"])
        c = _audit_taps_q23(nm, taps_f64, spec.sb, spec.pb;
            check_minphase=spec.mp, check_halfband_zeros=spec.hb,
            synth_median_ms=haskey(raw, "synth_median_ms") ? Float64(raw["synth_median_ms"]) : nothing,
            taps_already_int=taps_int)
        # A passband with a zero in it has an infinite ripple: the tool returned taps, but no filter for these bands
        all(v -> !(v isa AbstractFloat) || isfinite(v), values(c)) || (c = Dict{String, Any}(
            "case" => nm, "status" => "external_solver_error", "error" => "the taps are not a filter for these bands"))
        push!(audited, c)
    end
    return Dict{String, Any}(
        "source_tool" => String(get(data, "tool", "external")),
        "source_version" => String(get(data, "version", "unknown")),
        "cases" => audited,
    )
end

function audit_external_json(paths::AbstractVector{<:AbstractString})
    mkpath(RESULTS_DIR)
    out = (audited_by="PhaseCraft.jl ContinuousBounds + BigFloat(256) Schur-Cohn", tools=_audit_external.(paths))
    out_path = joinpath(RESULTS_DIR, "external_audit.json")
    open(io -> JSON3.pretty(io, out), out_path, "w")
    println("Wrote $out_path ($(join(("$(t["source_tool"]): $(length(t["cases"])) cases" for t in out.tools), ", ")))")
    return out_path
end

function main()
    if length(ARGS) >= 2 && ARGS[1] == "--audit-external"
        audit_external_json(ARGS[2:end])
    elseif isempty(ARGS)
        run_phasecraft_suite()
    else
        error("Usage: run_phasecraft_baselines.jl [--audit-external <tool.json>...]")
    end
end

main()
