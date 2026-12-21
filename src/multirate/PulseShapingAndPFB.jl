# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module PulseShapingAndPFB

using FFTL
using LinearAlgebra
using ..SpectralFFTL: SpectralWorkspace, next_pow2, eval_freq_response!
using ..WindowCatalog: build_window, kaiser_window
using ..FilipRemez: RemezBand, design_filip_remez
using ..FixedPoint: QFormatSpec, quantize_qmn, compute_l1_acc_bits, estimate_dsp_slices
using ..OracleBMOA: BMOAAuditSummary, run_bmoa_audit
using ..ManifestV0Exporter: ParhiScheduleSpec, ParhiFoldedEdge, SiliconResourceBudget, ManifestBankSpec,
    OracleProvenanceSpec, build_manifest_v0

export PulseShapingMetrics, PulseShapingResult, PFBChannelizerResult,
    measure_pulse_shaping_isi, design_rrc_filter, design_nyquist_m_filter,
    design_pfb_channelizer, run_pfb_analysis, pfb_to_manifest_v0

"""Explicit Inter-Symbol Interference (ISI), eye opening, and spectral leakage metrics."""
struct PulseShapingMetrics
    peak_isi_linear::Float64
    peak_isi_db::Float64
    rms_isi_db::Float64
    eye_opening_ratio::Float64
    stopband_atten_db::Float64
    aclr_db::Float64
    passband_ripple_db::Float64
end

"""Pulse-shaping FIR design (RRC, RC, or Nyquist M-th band) with pre/post-quantization ISI metrology."""
struct PulseShapingResult
    kind::Symbol
    sps::Int
    rolloff::Float64
    span_symbols::Int
    taps_f64::Vector{Float64}
    taps_q::Vector{Float64}
    taps_int::Vector{Int64}
    coeff_format::QFormatSpec
    metrics_f64::PulseShapingMetrics
    metrics_q::PulseShapingMetrics
end

"""DFT-Polyphase Filter Bank (PFB) channelizer realization audited on quantized polyphase branches."""
struct PFBChannelizerResult
    n_channels::Int
    taps_per_channel::Int
    oversample_factor::Int
    prototype_taps_f64::Vector{Float64}
    prototype_taps_q::Vector{Float64}
    branches_int::Vector{Vector{Int64}}
    coeff_format::QFormatSpec
    channel_ripple_db::Float64
    adjacent_channel_rejection_db::Float64
    alias_isolation_db::Float64
    analysis_sum_ripple_db::Float64
    bmoa::BMOAAuditSummary
end

function _convolve_matched(h::Vector{Float64})::Vector{Float64}
    N = length(h)
    g = zeros(Float64, 2N - 1)
    @inbounds for i in 1:N
        hi = h[i]
        for j in 1:N
            g[i + j - 1] += hi * h[N - j + 1]
        end
    end
    return g
end

"""
    measure_pulse_shaping_isi(taps, sps, rolloff; matched_cascade=true) -> PulseShapingMetrics

Measure peak/RMS ISI at symbol instants `D + k*sps` (`k != 0`), eye opening `max(0, 1 - peak_isi)`,
passband ripple, stopband attenuation above `(1 + α)/(2*sps)`, and ACLR.
"""
function measure_pulse_shaping_isi(
    taps::AbstractVector{<:Real}, sps::Int, rolloff::Real; matched_cascade::Bool=true,
)::PulseShapingMetrics
    h = Float64[Float64(v) for v in taps]
    a = Float64(rolloff)
    (!isempty(h) && all(isfinite, h) && sps >= 2 && isfinite(a) && 0.0 <= a <= 1.0) ||
        throw(ArgumentError("measure_pulse_shaping_isi requires finite taps, sps >= 2 and rolloff in [0, 1]"))
    g = matched_cascade ? _convolve_matched(h) : h
    D = argmax(abs.(g))
    g0 = abs(g[D])
    g0 > 0.0 || throw(ArgumentError("Pulse-shaping filter impulse is identically zero"))

    isi_sum, isi_sq, n_isi = 0.0, 0.0, 0
    @inbounds for idx in eachindex(g)
        (idx == D || (idx - D) % sps != 0) && continue
        r = abs(g[idx]) / g0
        isi_sum += r; isi_sq += r * r; n_isi += 1
    end
    peak_isi = isi_sum
    peak_isi_db = peak_isi > 0.0 ? 20.0 * log10(peak_isi) : -200.0
    rms_isi = n_isi > 0 ? sqrt(isi_sq) : 0.0
    rms_isi_db = rms_isi > 0.0 ? 20.0 * log10(rms_isi) : -200.0

    n_fft = next_pow2(max(16 * length(h), 4096))
    ws = SpectralWorkspace(n_fft)
    H = eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, h)
    f_pb, f_sb = max(0.0, (1.0 - a) / (2.0 * sps)), min(0.5, (1.0 + a) / (2.0 * sps))
    f_adj_lo, f_adj_hi = min(0.5, max(f_sb, (1.0 / sps) - f_sb)), min(0.5, (1.0 / sps) + f_sb)
    pb_lo, pb_hi, sb_max, p_main, p_adj = Inf, 0.0, 0.0, 0.0, 0.0
    dc_mag = max(abs(H[1]), 1e-12)
    @inbounds for k in 1:(ws.n_rfft)
        fn = (k - 1) / n_fft
        m = abs(H[k]) / dc_mag; m2 = m * m
        fn <= f_pb && (pb_lo = min(pb_lo, m); pb_hi = max(pb_hi, m))
        fn <= f_sb ? (p_main += m2) : (sb_max = max(sb_max, m))
        (f_adj_lo <= fn <= f_adj_hi) && (p_adj += m2)
    end
    rip_db = (isfinite(pb_lo) && pb_hi > 0.0) ? 20.0 * log10(pb_hi / max(pb_lo, 1e-12)) : 0.0
    sb_db = -20.0 * log10(max(sb_max, 1e-12))
    aclr_db = 10.0 * log10(max(p_main, 1e-30) / max(p_adj, 1e-30))
    return PulseShapingMetrics(peak_isi, peak_isi_db, rms_isi_db, max(0.0, 1.0 - peak_isi), sb_db, aclr_db, rip_db)
end

"""
    design_rrc_filter(sps, rolloff, span_symbols; window_kind=:rectangular, window_beta=0.0,
                      coeff_format=QFormatSpec(1, 23)) -> PulseShapingResult

Closed-form Root-Raised Cosine (RRC; Proakis & Salehi 2008) pulse-shaping FIR with exact handling
of both singularities (`t = 0` and `|t| = 1 / (4α)`), unit energy (`∑ h² = 1`), and post-quantization audit.
"""
function design_rrc_filter(
    sps::Int, rolloff::Real, span_symbols::Int;
    window_kind::Symbol=:rectangular, window_beta::Real=0.0, coeff_format::QFormatSpec=QFormatSpec(1, 23),
)::PulseShapingResult
    a = Float64(rolloff)
    (sps >= 2 && span_symbols >= 2 && iseven(span_symbols * sps) && isfinite(a) && 0.0 <= a <= 1.0) ||
        throw(ArgumentError("design_rrc_filter requires sps >= 2, span_symbols >= 2, even span*sps, rolloff in [0, 1]"))
    N = span_symbols * sps + 1
    D = (N - 1) >> 1
    h = Vector{Float64}(undef, N)
    inv_sq = 1.0 / sqrt(Float64(sps))
    @inbounds for idx in 1:N
        t = Float64(idx - 1 - D) / Float64(sps)
        if abs(t) < 1e-12
            h[idx] = (1.0 - a + 4.0 * a / π) * inv_sq
        elseif a > 0.0 && abs(4.0 * a * abs(t) - 1.0) < 1e-10
            h[idx] = (a / sqrt(2.0 * sps)) * ((1.0 + 2.0 / π) * sin(π / (4.0 * a)) + (1.0 - 2.0 / π) * cos(π / (4.0 * a)))
        elseif a == 0.0
            h[idx] = sin(π * t) / (π * t) * inv_sq
        else
            h[idx] = ((sin(π * t * (1.0 - a)) + 4.0 * a * t * cos(π * t * (1.0 + a))) / (π * t * (1.0 - (4.0 * a * t)^2))) * inv_sq
        end
    end
    window_kind != :rectangular && (h .*= build_window(window_kind, N; beta=Float64(window_beta)))
    h = 0.5 .* (h .+ reverse(h))
    h ./= norm(h)
    tq, ti = quantize_qmn(h, coeff_format)
    return PulseShapingResult(:rrc, sps, a, span_symbols, h, tq, ti, coeff_format,
        measure_pulse_shaping_isi(h, sps, a; matched_cascade=true),
        measure_pulse_shaping_isi(tq, sps, a; matched_cascade=true))
end

"""
    design_nyquist_m_filter(M, rolloff, span_symbols; coeff_format=QFormatSpec(1, 23)) -> PulseShapingResult

Nyquist `M`-th band FIR (`N = span_symbols * M + 1` odd) preserving exact structural zeros
`h[D + k*M] = 0` (`k != 0`) and `h[D] = 1/M` before and after quantization (`peak_isi_linear == 0.0`).
"""
function design_nyquist_m_filter(
    M::Int, rolloff::Real, span_symbols::Int; coeff_format::QFormatSpec=QFormatSpec(1, 23),
)::PulseShapingResult
    a = Float64(rolloff)
    (M >= 2 && span_symbols >= 2 && iseven(span_symbols * M) && isfinite(a) && 0.0 <= a <= 1.0) ||
        throw(ArgumentError("design_nyquist_m_filter requires M >= 2, span_symbols >= 2, even span*M, rolloff in [0, 1]"))
    N = span_symbols * M + 1
    D = (N - 1) >> 1
    win = kaiser_window(N, 5.0)
    h = Vector{Float64}(undef, N)
    @inbounds for idx in 1:N
        k_off = idx - 1 - D
        if k_off == 0
            h[idx] = 1.0 / Float64(M)
        elseif k_off % M == 0
            h[idx] = 0.0
        else
            t = Float64(k_off) / Float64(M)
            rc = (a > 0.0 && abs(2.0 * a * abs(t) - 1.0) < 1e-10) ? (π / 4.0) : (cos(π * a * t) / (1.0 - (2.0 * a * t)^2))
            h[idx] = (sin(π * t) / (π * t)) * rc * win[idx] / Float64(M)
        end
    end
    h = 0.5 .* (h .+ reverse(h))
    h[D + 1] = 1.0 / Float64(M)
    @inbounds for idx in 1:N
        k_off = idx - 1 - D
        (k_off != 0 && k_off % M == 0) && (h[idx] = 0.0)
    end
    tq, ti = quantize_qmn(h, coeff_format)
    return PulseShapingResult(:nyquist_m, M, a, span_symbols, h, tq, ti, coeff_format,
        measure_pulse_shaping_isi(h, M, a; matched_cascade=false),
        measure_pulse_shaping_isi(tq, M, a; matched_cascade=false))
end

_kaiser_beta_for_atten(att::Float64) = att > 50.0 ? 0.1102 * (att - 8.7) :
    (att >= 21.0 ? 0.5842 * (att - 21.0)^0.4 + 0.07886 * (att - 21.0) : 0.0)

"""
    run_pfb_analysis(branches_f64, x; oversample_factor=1) -> Matrix{ComplexF64}

Execute an `M`-channel DFT-polyphase analysis filter bank (`FFTL.jl`; Harris, Dick & Rice 2003):
commutator + `M` subfilters `E_m[r] = p[r*M + m]` + `M`-point inverse DFT (`M * ifft`).
"""
function run_pfb_analysis(
    branches_f64::AbstractVector{<:AbstractVector{<:Real}}, x::AbstractVector{<:Real}; oversample_factor::Int=1,
)::Matrix{ComplexF64}
    M = length(branches_f64)
    (M >= 2 && oversample_factor in (1, 2) && M % oversample_factor == 0) ||
        throw(ArgumentError("run_pfb_analysis requires M >= 2 and oversample_factor in (1, 2) dividing M"))
    K = length(branches_f64[1])
    all(b -> length(b) == K, branches_f64) || throw(ArgumentError("All PFB branches must share length K"))
    R = M ÷ oversample_factor
    Nx = length(x)
    n_frames = fld(Nx, R)
    n_frames >= 1 || throw(ArgumentError("Input length $Nx shorter than hop size $R"))

    u = Vector{ComplexF64}(undef, M)
    p_ifft = FFTL.plan_ifft(u; threads=1)
    Y = Matrix{ComplexF64}(undef, M, n_frames)
    scale_m = Float64(M)
    @inbounds for frame in 1:n_frames
        n0 = frame * R
        for ell in 0:(M - 1)
            br = branches_f64[ell + 1]
            acc = 0.0
            for r in 0:(K - 1)
                idx = n0 - r * M - ell
                (1 <= idx <= Nx) && (acc += Float64(br[r + 1]) * Float64(x[idx]))
            end
            u[ell + 1] = ComplexF64(acc, 0.0)
        end
        spec = p_ifft * u
        for k in 0:(M - 1)
            sgn = (oversample_factor == 2 && isodd(k) && isodd(frame)) ? -1.0 : 1.0
            Y[k + 1, frame] = sgn * scale_m * spec[k + 1]
        end
    end
    return Y
end

"""
    design_pfb_channelizer(n_channels, taps_per_channel; passband_frac=0.80, stopband_atten_db=70.0,
                           oversample_factor=1, coeff_format=QFormatSpec(1, 23)) -> PFBChannelizerResult

Design an `M`-channel DFT-polyphase prototype (`N = M * K`), decompose into `M` quantized branches
`E_m[r] = p_q[r*M + m]`, and audit channel ripple, adjacent rejection, tone alias isolation, and BMOA.
"""
function design_pfb_channelizer(
    n_channels::Int, taps_per_channel::Int;
    passband_frac::Real=0.80, stopband_atten_db::Real=70.0, oversample_factor::Int=1,
    coeff_format::QFormatSpec=QFormatSpec(1, 23),
)::PFBChannelizerResult
    M, K = n_channels, taps_per_channel
    pbf, att = Float64(passband_frac), Float64(stopband_atten_db)
    (M >= 2 && K >= 2 && oversample_factor in (1, 2) && M % oversample_factor == 0) ||
        throw(ArgumentError("need M >= 2, K >= 2, oversample_factor in (1, 2) dividing M"))
    (isfinite(pbf) && 0.1 <= pbf <= 0.98 && isfinite(att) && att >= 20.0) ||
        throw(ArgumentError("need passband_frac in [0.1, 0.98] and stopband_atten_db >= 20"))

    Np = M * K
    wp = pbf * π / Float64(M)
    dw_k = (att - 7.95) / (2.285 * max(Np - 1, 1))
    ws_edge = min(0.98 * π, max((2.0 - pbf) * π / Float64(M), min(1.95 * π / Float64(M), wp + dw_k)))
    p_f64 = try
        w_sb = max(1.0, 10.0^((att - 40.0) / 40.0))
        copy(design_filip_remez(Np, [RemezBand(0.0, wp, 1.0, 1.0), RemezBand(ws_edge, π, 0.0, w_sb)]; symmetry=:even).taps_f64)
    catch
        D = 0.5 * (Np - 1); wc = 0.5 * (wp + ws_edge); win = kaiser_window(Np, _kaiser_beta_for_atten(att))
        Float64[(t = (i - 1) - D; (abs(t) < 1e-12 ? wc / π : sin(wc * t) / (π * t)) * win[i]) for i in 1:Np]
    end
    p_f64 = 0.5 .* (p_f64 .+ reverse(p_f64))
    p_f64 ./= sum(p_f64)

    pq, pi_all = quantize_qmn(p_f64, coeff_format)
    branches_int = [Int64[pi_all[r * M + m] for r in 0:(K - 1)] for m in 1:M]
    branches_f64 = [Float64[pq[r * M + m] for r in 0:(K - 1)] for m in 1:M]

    n_fft = next_pow2(max(16 * Np, 4096))
    ws_sp = SpectralWorkspace(n_fft)
    H = eval_freq_response!(Vector{ComplexF64}(undef, ws_sp.n_rfft), ws_sp, pq)
    pb_lo, pb_hi, adj_max = Inf, 0.0, 0.0
    @inbounds for k in 1:(ws_sp.n_rfft)
        w = 2.0 * π * (k - 1) / n_fft; a = abs(H[k])
        w <= wp && (pb_lo = min(pb_lo, a); pb_hi = max(pb_hi, a))
        w >= ws_edge && (adj_max = max(adj_max, a))
    end
    ch_rip = 20.0 * log10(pb_hi / max(pb_lo, 1e-12))
    adj_rej = -20.0 * log10(max(adj_max, 1e-12))

    k_test = min(3, M - 1)
    x_tone = Float64[cos(2.0 * π * k_test * (n - 1) / M) for n in 1:max(4 * Np, 16 * M)]
    Y = run_pfb_analysis(branches_f64, x_tone; oversample_factor=oversample_factor)
    steady = max(1, cld(Np, M ÷ oversample_factor) + 2):size(Y, 2)
    ch_rms = Float64[sqrt(sum(abs2, @view Y[ch, steady]) / length(steady)) for ch in 1:M]
    k_img = (M - k_test) % M
    leak_max = maximum((ch_rms[c] for c in 1:M if (c - 1) != k_test && (c - 1) != k_img); init=1e-12)
    alias_iso = 20.0 * log10(max(ch_rms[k_test + 1], 1e-12) / max(leak_max, 1e-12))

    sum_lo, sum_hi = Inf, 0.0
    @inbounds for k in 1:(ws_sp.n_rfft)
        w = 2.0 * π * (k - 1) / n_fft; p_sum = 0.0
        for m in 0:(M - 1)
            dw = abs(mod(w - 2.0 * π * m / M + π, 2.0 * π) - π)
            p_sum += abs2(H[clamp(round(Int, dw / (2.0 * π) * n_fft) + 1, 1, ws_sp.n_rfft)])
        end
        sum_lo = min(sum_lo, p_sum); sum_hi = max(sum_hi, p_sum)
    end
    sum_rip = 10.0 * log10(sum_hi / max(sum_lo, 1e-12))
    bmoa = run_bmoa_audit(pq; n_samples=max(128, Np + 128), bits=256)
    return PFBChannelizerResult(M, K, oversample_factor, p_f64, pq, branches_int, coeff_format,
        ch_rip, adj_rej, alias_iso, sum_rip, bmoa)
end

"""Emit a verified `v0.1.0` manifest with `topology = "FIR_POLYPHASE"` and `M` named polyphase banks."""
function pfb_to_manifest_v0(
    res::PFBChannelizerResult; fs_hz::Real=48_000.0, manifest_id::AbstractString="pfb_$(res.n_channels)ch_v0",
    project_scope::AbstractString="SHARED", input_format::QFormatSpec=QFormatSpec(1, 15),
    output_format::QFormatSpec=QFormatSpec(1, 23), fabric_clock_hz::Int=98_304_000,
    silicon_families::Vector{String}=String["XC7A50T"], seed::Int=20260401,
)
    fs_in = round(Int, Float64(fs_hz))
    fs_out = max(1, round(Int, Float64(fs_hz) * res.oversample_factor / res.n_channels))
    q_c = res.coeff_format
    banks = [ManifestBankSpec("pfb_ch_$(m - 1)",
        res.branches_int[m] == reverse(res.branches_int[m]) ? "EVEN_SYMMETRIC" : "NONE", res.branches_int[m])
        for m in 1:(res.n_channels)]
    max_l1 = maximum(sum(abs(BigInt(t)) for t in b.taps_int; init=BigInt(0)) for b in banks)
    acc_frac = input_format.frac_bits + q_c.frac_bits
    q_acc = QFormatSpec(max(6, compute_l1_acc_bits(input_format.total_bits, max_l1) - acc_frac + 1), acc_frac)
    n_mult = sum(count(!=(0), b.taps_int) for b in banks)
    budgets = [SiliconResourceBudget(f, estimate_dsp_slices(f, input_format.total_bits, q_c.total_bits, n_mult), 0)
        for f in silicon_families]
    parhi = ParhiScheduleSpec("UNFOLDED_PARALLEL", 1, 1, nothing, 2, false, false, ParhiFoldedEdge[], budgets)
    ulps = max(res.bmoa.worst_direct_ulps, res.bmoa.worst_fma_ulps)
    # Frozen v0.1.0 enum (see spec/README.md); falls back to Kaiser window if Remez fails.
    prov = OracleProvenanceSpec("JULIA_BIGFLOAT", "PhaseCraft 0.1.0", 256, "FILIP_REMEZ", "ROUND_HALF_TO_EVEN", 16,
        seed, res.channel_ripple_db, res.adjacent_channel_rejection_db, nothing, ulps, nothing)
    return build_manifest_v0(
        manifest_id=String(manifest_id), project_scope=String(project_scope), provenance=prov,
        topology="FIR_POLYPHASE", input_sample_rate_hz=fs_in, output_sample_rate_hz=fs_out,
        fabric_clock_hz=fabric_clock_hz, input_format=input_format, coeff_format=q_c,
        accumulator_format=q_acc, output_format=output_format,
        rounding_mode="CONVERGENT_HALF_TO_EVEN", overflow_policy="SYMMETRIC_SATURATE",
        parhi_schedule=parhi, banks=banks,
    )
end

end # module PulseShapingAndPFB
