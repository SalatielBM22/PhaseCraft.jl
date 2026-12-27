# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module DiffFIRMultiPoint

using Optim
using ..Spec: QuantizationMode, QUANT_Q1_23, FrequencyResponse, HardConstraints, EQPolicy, FIRDesignSpec,
    PHASE_LINEAR, PHASE_MINIMUM_DHCT, PHASE_MIXED_KIRKEBY, SMOOTH_ERB
using ..SpectralFFTL: SpectralWorkspace, eval_freq_response!, group_delay_samples!, next_pow2
using ..FixedPoint: QFormatSpec, quantize_taps, compute_preringing_db, compute_l1_acc_bits, estimate_dsp_slices
using ..PhaseEngine: certify_minphase_auto, factor_minimum_phase_mian_nainer, _full_autocorrelation
using ..Synthesis: synthesize_fir, synthesize_minphase_kolmogorov, compute_erb_weights, makima_interp
using ..OptimizationMOO: EvalWorkerBuffer, compute_true_peak_4x_dbtp!
using ..OracleBMOA: BMOAAuditSummary, run_bmoa_audit
using ..PlantValidation: PlantObservation, ValidationLimits, PlantValidationReport, validate_plant_closed_loop
using ..ManifestV0Exporter: DEFAULT_MANIFEST_SCHEMA_PATH, OracleProvenanceSpec, ParhiScheduleSpec, ParhiFoldedEdge,
    SiliconResourceBudget, ManifestBankSpec, build_manifest_v0, quantize_taps_to_int64
using ..AdjointFFTL

export SpatialObservation, DiffFIRContract, DiffFIRCertification, DiffFIRResult,
    optimize_fir_multipoint_ddsp, certify_diff_fir, diff_fir_to_manifest_v0

"""One measured position (Spinorama / listening-area / room point) with optional MSC `γ²(f)`."""
struct SpatialObservation
    id::String
    freqs_hz::Vector{Float64}
    mag_db::Vector{Float64}
    phase_rad::Union{Nothing, Vector{Float64}}
    coherence::Union{Nothing, Vector{Float64}}
    weight::Float64

    function SpatialObservation(
        id::AbstractString, freqs_hz::AbstractVector{<:Real}, mag_db::AbstractVector{<:Real},
        phase_rad::Union{Nothing, AbstractVector{<:Real}}, coherence::Union{Nothing, AbstractVector{<:Real}}, weight::Real,
    )
        f, m, w = Float64.(freqs_hz), Float64.(mag_db), Float64(weight)
        length(f) == length(m) >= 2 && all(isfinite, f) && all(isfinite, m) ||
            throw(ArgumentError("SpatialObservation '$id': finite matching freqs_hz/mag_db (>= 2 points) required"))
        p = phase_rad === nothing ? nothing : Float64.(phase_rad)
        c = coherence === nothing ? nothing : Float64.(coherence)
        (p === nothing || (length(p) == length(f) && all(isfinite, p))) ||
            throw(ArgumentError("SpatialObservation '$id': phase_rad length mismatch or non-finite"))
        (c === nothing || (length(c) == length(f) && all(isfinite, c))) ||
            throw(ArgumentError("SpatialObservation '$id': coherence length mismatch or non-finite"))
        (isfinite(w) && w > 0.0) || throw(ArgumentError("SpatialObservation '$id': weight must be finite and > 0"))
        return new(String(id), f, m, p, c, w)
    end
end

"""
    DiffFIRContract(; fs_hz, n_taps, n_fft, observations, target_freqs_hz, target_mag_db, kwargs...)

Multi-point FIR correction contract. Bins with `γ² < min_coherence` retain `γ² × 1e-3` of their weight
(spatial / modal cancellations are not chased); below `schroeder_hz` the gain ceiling
drops to `max_modal_boost_db`; below `excursion_hpf_hz` it falls at 12 dB/oct (40 dB/dec, vented-box
excursion guard). `max_preringing_db` is a peak-ratio limit (`20 log10(max_pre / peak)`).
"""
Base.@kwdef struct DiffFIRContract
    fs_hz::Float64
    n_taps::Int
    n_fft::Int
    observations::Vector{SpatialObservation}
    target_freqs_hz::Vector{Float64}
    target_mag_db::Vector{Float64}
    band_low_hz::Float64 = 20.0
    band_high_hz::Float64 = 20_000.0
    min_coherence::Float64 = 0.80
    schroeder_hz::Union{Nothing, Float64} = nothing
    max_modal_boost_db::Float64 = 0.0
    spatial_variance_weight::Float64 = 0.25
    max_boost_db::Float64 = 6.0
    max_cut_db::Float64 = -12.0
    max_group_delay_ms::Float64 = 10.0
    max_preringing_db::Float64 = -30.0
    max_true_peak_dbtp::Float64 = -1.0
    peak_anchor_index::Int = 1
    excursion_hpf_hz::Union{Nothing, Float64} = nothing
    quantization::QuantizationMode = QUANT_Q1_23
    seed::UInt64 = UInt64(20260401)

    function DiffFIRContract(
        fs_hz::Float64, n_taps::Int, n_fft::Int, observations::Vector{SpatialObservation},
        target_freqs_hz::Vector{Float64}, target_mag_db::Vector{Float64},
        band_low_hz::Float64, band_high_hz::Float64, min_coherence::Float64,
        schroeder_hz::Union{Nothing, Float64}, max_modal_boost_db::Float64,
        spatial_variance_weight::Float64, max_boost_db::Float64, max_cut_db::Float64,
        max_group_delay_ms::Float64, max_preringing_db::Float64, max_true_peak_dbtp::Float64,
        peak_anchor_index::Int, excursion_hpf_hz::Union{Nothing, Float64},
        quantization::QuantizationMode, seed::UInt64,
    )
        (isfinite(fs_hz) && fs_hz > 0.0) || throw(ArgumentError("fs_hz must be finite and > 0"))
        all(isfinite, (band_low_hz, band_high_hz, min_coherence, max_modal_boost_db, spatial_variance_weight,
            max_boost_db, max_cut_db, max_group_delay_ms, max_preringing_db, max_true_peak_dbtp)) ||
            throw(ArgumentError("DiffFIRContract numeric limits must be finite"))
        (schroeder_hz === nothing || (isfinite(schroeder_hz) && schroeder_hz > 0.0)) ||
            throw(ArgumentError("schroeder_hz must be finite and > 0"))
        (excursion_hpf_hz === nothing || (isfinite(excursion_hpf_hz) && excursion_hpf_hz > 0.0)) ||
            throw(ArgumentError("excursion_hpf_hz must be finite and > 0"))
        (all(isfinite, target_freqs_hz) && all(isfinite, target_mag_db)) ||
            throw(ArgumentError("target_freqs_hz and target_mag_db must contain only finite values"))
        return new(fs_hz, n_taps, n_fft, observations, target_freqs_hz, target_mag_db,
            band_low_hz, band_high_hz, min_coherence, schroeder_hz, max_modal_boost_db,
            spatial_variance_weight, max_boost_db, max_cut_db, max_group_delay_ms, max_preringing_db,
            max_true_peak_dbtp, peak_anchor_index, excursion_hpf_hz, quantization, seed)
    end
end

"""Exact (non-smoothed) metrics of the quantized taps `taps_q`; `violation` sums the dB / ms excesses."""
struct DiffFIRCertification
    taps_q::Vector{Float64}
    erb_multipoint_db::Float64
    spatial_variance_db2::Float64
    true_peak_dbtp::Float64
    max_group_delay_ms::Float64
    preringing_db::Float64
    max_gain_excess_db::Float64
    minphase_status::Symbol
    violation::Float64
    feasible::Bool
end

struct DiffFIRResult
    contract::DiffFIRContract
    phase::Symbol
    accepted::Bool
    taps::Vector{Float64}
    taps_q::Vector{Float64}
    warm::DiffFIRCertification
    opt::DiffFIRCertification
    h_warm::Vector{Float64}
    h_opt::Vector{Float64}
    lambdas::Vector{Float64} # (true peak, gain ceiling, group delay, pre-ringing)
    rho::Float64
    objective_history::Vector{Float64}
    bmoa::BMOAAuditSummary
    plant::PlantValidationReport
    diagnostics::Vector{String}
end

const _DB = 10.0 / log(10.0)
const _H_FLOOR2 = 1e-12 # -120 dB floor inside log|H|²
const _AL_MARGIN = (gain_db=0.1, gd_frac=0.02, pre_db=1.0) # smooth constraints aim inside the exact limits

function _validate(c::DiffFIRContract, phase::Symbol)
    phase in (:linear, :minimum, :mixed) || throw(ArgumentError("phase must be :linear, :minimum or :mixed"))
    ispow2(c.n_fft) && 2 <= c.n_taps <= c.n_fft || throw(ArgumentError("need power-of-two n_fft >= n_taps >= 2"))
    phase == :linear && iseven(c.n_taps) && throw(ArgumentError(":linear warm start needs odd n_taps"))
    1 <= c.peak_anchor_index <= c.n_taps || throw(ArgumentError("peak_anchor_index outside 1..n_taps"))
    !isempty(c.observations) && length(c.target_freqs_hz) == length(c.target_mag_db) ||
        throw(ArgumentError("need >= 1 SpatialObservation and matching target grid lengths"))
    for o in c.observations
        n = length(o.freqs_hz)
        length(o.mag_db) == n && (o.coherence === nothing || length(o.coherence) == n) && o.weight > 0 ||
            throw(ArgumentError("observation $(o.id): length mismatch or non-positive weight"))
    end
    return nothing
end

_coh2(o, f) = o.coherence === nothing ? ones(length(f)) : clamp.(makima_interp(o.freqs_hz, o.coherence, f), 0.0, 1.0)
_gate(c, g2) = g2 .* ifelse.(g2 .>= c.min_coherence, 1.0, 1e-3)

# Analysis bins, per-position coherence x ERB weights P (columns sum to 1) and the per-bin gain ceiling
function _prepare(c::DiffFIRContract)
    freqs = [(k - 1) * c.fs_hz / c.n_fft for k in 1:(c.n_fft ÷ 2 + 1)]
    lo = maximum([c.band_low_hz, c.target_freqs_hz[1], (o.freqs_hz[1] for o in c.observations)...])
    hi = minimum([c.band_high_hz, 0.49 * c.fs_hz, c.target_freqs_hz[end], (o.freqs_hz[end] for o in c.observations)...])
    band = findall(f -> lo <= f <= hi, freqs)
    length(band) >= 4 || throw(ArgumentError("fewer than 4 FFT bins inside the common band; raise n_fft"))
    fb = freqs[band]
    tgt = makima_interp(c.target_freqs_hz, c.target_mag_db, fb)
    erb = compute_erb_weights(fb, lo, hi)
    M = length(c.observations)
    C, P = zeros(length(band), M), zeros(length(band), M)
    for (m, o) in enumerate(c.observations)
        C[:, m] .= makima_interp(o.freqs_hz, o.mag_db, fb) .- tgt
        w = erb .* _gate(c, _coh2(o, fb))
        P[:, m] .= w ./ sum(w)
    end
    ceil_db = fill(c.max_boost_db, length(freqs))
    for (k, f) in enumerate(freqs)
        c.schroeder_hz !== nothing && f < c.schroeder_hz && (ceil_db[k] = min(ceil_db[k], c.max_modal_boost_db))
        c.excursion_hpf_hz !== nothing && f < c.excursion_hpf_hz &&
            (ceil_db[k] = min(ceil_db[k], max(c.max_cut_db, 40.0 * log10(f / c.excursion_hpf_hz))))
    end
    ω = [o.weight for o in c.observations]
    return (freqs=freqs, band=band, lo=lo, hi=hi, C=C, P=P, ω=ω ./ sum(ω), ceil_db=ceil_db, e=similar(C), A=zeros(M))
end

# E = Σ_m ω_m Σ_f P_fm e_fm² with per-position SPL offset removed analytically (envelope theorem:
# ∂E/∂offset = 0); V = Σ_f Σ_m v_fm (e_fm - ē_f)². A shared filter shifts every position by the same
# dB, so V only reacts through the offsets: dV/dL_f = -Σ_m P_fm A_m. Writes dJ/dL (J = E + κV) into gL.
function _spatial_terms!(gL, pr, L, κ::Float64)
    B, M = size(pr.C)
    fill!(gL, 0.0)
    E = 0.0
    @inbounds for m in 1:M
        off = sum(f -> pr.P[f, m] * (L[f] + pr.C[f, m]), 1:B)
        for f in 1:B
            e = L[f] + pr.C[f, m] - off
            pr.e[f, m] = e
            E += pr.ω[m] * pr.P[f, m] * e^2
            gL[f] += 2.0 * pr.ω[m] * pr.P[f, m] * e
        end
    end
    V = 0.0
    fill!(pr.A, 0.0)
    @inbounds for f in 1:B
        sv = se = 0.0
        for m in 1:M
            v = pr.ω[m] * pr.P[f, m]
            sv += v
            se += v * pr.e[f, m]
        end
        sv == 0.0 && continue
        inv_sv = 1.0 / sv
        for m in 1:M
            v = pr.ω[m] * pr.P[f, m]
            d = pr.e[f, m] - se * inv_sv
            V += v * d^2
            pr.A[m] += 2.0 * v * d
        end
    end
    @inbounds for f in 1:B, m in 1:M
        gL[f] -= κ * pr.P[f, m] * pr.A[m]
    end
    return E, V
end

# PHR inequality Augmented Lagrangian (Nocedal & Wright, 2006) for g <= 0
_al(λ, ρ, g) = (max(0.0, λ + ρ * g)^2 - λ^2) / (2.0 * ρ)
_al_slope(λ, ρ, g) = max(0.0, λ + ρ * g)

# Smooth augmented-Lagrangian objective and its exact gradient (AdjointFFTL VJPs, no autodiff)
function _objective!(grad, h, st)
    c, pr, aw = st.c, st.pr, st.aw
    N, H = length(h), forward_spectra!(aw, h).H
    @views st.L .= _DB .* log.(abs2.(H[pr.band]) .+ _H_FLOOR2)
    E, V = _spatial_terms!(st.gL, pr, st.L, c.spatial_variance_weight)
    λ, ρ, g = st.λ, st.ρ[], st.g
    xg(k) = _DB * log(abs2(H[k]) + _H_FLOOR2) - (pr.ceil_db[k] - _AL_MARGIN.gain_db)
    g[2] = sum(k -> max(0.0, xg(k))^2, eachindex(H)) # gain ceiling: Σ hinge² over all bins (dB²)
    s_gain = _al_slope(λ[2], ρ, g[2])
    fill!(st.dJdL, 0.0)
    st.dJdL[pr.band] .= st.gL
    for k in eachindex(H)
        a2 = abs2(H[k]) + _H_FLOOR2
        st.dJdL[k] += s_gain * 2.0 * max(0.0, xg(k))
        st.G[k] = st.dJdL[k] * 2.0 * _DB * H[k] / a2 # ∂(10 log10(|H|²+δ²))/∂(Re H + j Im H)
    end
    fill!(aw.G_H, zero(ComplexF64))
    p = smooth_true_peak_4x_and_adjoint!(aw.G_H, aw, H; beta=st.beta)
    g[1] = 20.0 * log10(p) - c.max_true_peak_dbtp
    s_tp = _al_slope(λ[1], ρ, g[1]) * 2.0 * _DB / p
    st.G .+= s_tp .* aw.G_H
    group_delay_smooth!(aw.gd, H, aw.D)
    ms, gd_lim = 1000.0 / c.fs_hz, c.max_group_delay_ms * (1.0 - _AL_MARGIN.gd_frac)
    g[3] = sum(k -> max(0.0, aw.gd[k] * ms - gd_lim)^2, pr.band)
    s_gd = _al_slope(λ[3], ρ, g[3])
    fill!(st.u, 0.0)
    @views st.u[pr.band] .= s_gd .* 2.0 .* max.(0.0, aw.gd[pr.band] .* ms .- gd_lim) .* ms
    group_delay_forward_and_adjoint!(aw.gd, st.G, aw.G_D, H, aw.D, st.u)
    fill!(grad, 0.0)
    rfft_adjoint!(grad, aw.ws, st.G, N)
    rfft_adjoint!(grad, aw.ws, aw.G_D, N, true)
    a = c.peak_anchor_index # pre-ringing: Σ hinge² of tap level (dB re anchor) before the anchor
    la = _DB * log(h[a]^2 + 1e-24)
    xp(n) = _DB * log(h[n]^2 + 1e-24) - la - (c.max_preringing_db - _AL_MARGIN.pre_db)
    g[4] = sum(n -> max(0.0, xp(n))^2, 1:(a - 1); init=0.0)
    s_pre = _al_slope(λ[4], ρ, g[4])
    for n in 1:(a - 1)
        x = xp(n)
        x > 0 || continue
        grad[n] += s_pre * 2.0 * x * 2.0 * _DB * h[n] / (h[n]^2 + 1e-24)
        grad[a] -= s_pre * 2.0 * x * 2.0 * _DB * h[a] / (h[a]^2 + 1e-24)
    end
    return E + c.spatial_variance_weight * V + sum(i -> _al(λ[i], ρ, g[i]), 1:4)
end

"""
    certify_diff_fir(c, taps; phase=:minimum, pr=_prepare(c)) -> DiffFIRCertification

Quantize `taps` to `c.quantization` and evaluate every hard constraint exactly on `taps_q`: 4x true
peak (`HotMetrics`), peak pre-ringing, in-band group delay, gain ceilings, multi-point ERB error
and, for `phase == :minimum`, `certify_minphase_auto` (`BigFloat(256)` Schur-Cohn).
"""
function certify_diff_fir(c::DiffFIRContract, taps::AbstractVector{Float64}; phase::Symbol=:minimum, pr=_prepare(c))
    hq = quantize_taps(collect(taps), c.quantization)
    buf = EvalWorkerBuffer(c.n_fft, 4 * c.n_fft)
    H = eval_freq_response!(buf.H_buf, buf.ws, hq)
    L = _DB .* log.(abs2.(H) .+ 1e-300)
    E, V = _spatial_terms!(zeros(length(pr.band)), pr, L[pr.band], 0.0)
    tp = compute_true_peak_4x_dbtp!(buf, hq, -Inf)
    gd_ms = maximum(group_delay_samples!(zeros(length(H)), SpectralWorkspace(c.n_fft), hq)[pr.band]) * 1000.0 / c.fs_hz
    pre, gx = compute_preringing_db(hq), maximum(L .- pr.ceil_db)
    mp = phase == :minimum ? certify_minphase_auto(hq).status : :not_required
    mp_ok = mp in (:not_required, :strictly_minimum_phase, :argument_principle_minphase)
    viol = max(0.0, tp - c.max_true_peak_dbtp) + max(0.0, gd_ms - c.max_group_delay_ms) +
        max(0.0, pre - c.max_preringing_db) + max(0.0, gx) + (mp_ok ? 0.0 : 1.0)
    return DiffFIRCertification(hq, sqrt(E), V, tp, gd_ms, pre, gx, mp, viol, viol == 0.0)
end

const _MINPHASE_GAMMA_LADDER = (1e-8, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2)
const _MINPHASE_MID_GAMMA = 1e-6
const _MINPHASE_MN_ALPHAS = (0.01, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 4.0, 6.0, 8.0)

# PD-lifted Fejér-Riesz projection P_γ(ω) = |H(e^{jω})|² + γ (γ = γ_rel * r_0; Olivier & Barnard, 2022)
# replaces hard clipping max(|H|, floor): P_γ > 0 is an analytic trigonometric polynomial of degree N - 1,
# so its causal spectral factor has exact finite support N (tail beyond tap N vanishes with FFT size).
# Intermediate cycles use γ_rel = 1e-6 on >= 16N; certify=true uses >= 32N, checks quantized taps via
# certify_minphase_auto across the γ_rel ladder, then falls back to Mian-Nainer on lifted autocorrelation.
function _minphase_project(h, aw; quant::QuantizationMode=QUANT_Q1_23, certify::Bool=false)
    hv = collect(Float64, h)
    N = length(hv)
    r0 = sum(abs2, hv)
    (isfinite(r0) && r0 > 0.0) || return hv
    min_nfft = (certify ? 32 : 16) * N
    ws = aw.ws.n_fft >= min_nfft ? aw.ws : SpectralWorkspace(next_pow2(max(aw.ws.n_fft, min_nfft)))
    H2 = ws === aw.ws ? abs2.(forward_spectra!(aw, hv).H) : abs2.(eval_freq_response!(ws.spec_buf, ws, hv))
    !certify && return synthesize_minphase_kolmogorov(sqrt.(H2 .+ _MINPHASE_MID_GAMMA * r0), ws, N; mag_floor=1e-300)
    is_mp(x) = all(isfinite, x) &&
        certify_minphase_auto(quantize_taps(x, quant)).status in (:strictly_minimum_phase, :argument_principle_minphase)
    last_h = hv
    for grel in _MINPHASE_GAMMA_LADDER
        hp = synthesize_minphase_kolmogorov(sqrt.(H2 .+ grel * r0), ws, N; mag_floor=1e-300)
        all(isfinite, hp) && (last_h = hp; is_mp(hp) && return hp)
    end
    if 2 <= N <= 1024
        p_raw = _full_autocorrelation(hv)
        for grel in (1e-6, 1e-4, 1e-3, 1e-2)
            p = copy(p_raw)
            p[N] += grel * r0
            try
                hp = factor_minimum_phase_mian_nainer(p; alpha_grid=_MINPHASE_MN_ALPHAS, certify_bits=256).taps
                all(isfinite, hp) && (last_h = hp; is_mp(hp) && return hp)
            catch
            end
        end
    end
    return last_h
end

# Deterministic baseline: coherence-weighted mean of offset-free positions, Kirkeby-regularized inverse
function _warm_start(c::DiffFIRContract, pr, phase::Symbol)
    tf = c.target_freqs_hz
    inb = (tf .>= pr.lo) .& (tf .<= pr.hi)
    avg, wsum = zeros(length(tf)), zeros(length(tf))
    for o in c.observations
        m = makima_interp(o.freqs_hz, o.mag_db, tf)
        v = o.weight .* _gate(c, _coh2(o, tf))
        avg .+= v .* (m .- sum(v[inb] .* m[inb]) / sum(v[inb]))
        wsum .+= v
    end
    t0 = sum(c.target_mag_db[inb]) / count(inb)
    pc = phase == :linear ? PHASE_LINEAR : phase == :minimum ? PHASE_MINIMUM_DHCT : PHASE_MIXED_KIRKEBY
    hc = HardConstraints(c.fs_hz, c.n_taps, c.n_taps, c.max_group_delay_ms, c.max_preringing_db, 3.0, 0.0,
        c.max_true_peak_dbtp, pr.lo, pr.hi, c.quantization)
    eq = EQPolicy(SMOOTH_ERB, 3.0, 15.0, c.max_boost_db, c.max_cut_db, 1e-3, 5e-2, -18.0, 1.5)
    spec = FIRDesignSpec("diff_fir_warm_start", FrequencyResponse(collect(tf), avg ./ wsum),
        FrequencyResponse(collect(tf), c.target_mag_db .- t0), hc, eq, [pc], c.seed)
    return synthesize_fir(spec, SpectralWorkspace(c.n_fft), pc, c.n_taps).taps
end

"""
    optimize_fir_multipoint_ddsp(c; phase=:minimum, h_init=nothing, n_outer=4, iterations=150,
                                 rho0=1.0, beta=40.0) -> DiffFIRResult

Direct DDSP: L-BFGS (`Optim.jl`, `m = 15`) on the coherence-weighted multi-point ERB error +
spatial variance + PHR augmented-Lagrangian terms `(max(0, λ + ρ g)² - λ²) / (2ρ)`
(Nocedal & Wright, 2006) for the smooth 4x true peak,
group delay, gain ceilings and pre-ringing, with exact gradients from `AdjointFFTL`. Multipliers
`λ ← max(0, λ + ρ g)`, `ρ ← 2.5 ρ` per outer cycle. The proposal replaces the deterministic warm
start only if its quantized taps keep the hard constraints satisfied (or strictly reduce the
violation) and lower the exact multi-point ERB error.
"""
function optimize_fir_multipoint_ddsp(c::DiffFIRContract; phase::Symbol=:minimum, h_init=nothing,
        n_outer::Int=4, iterations::Int=150, rho0::Float64=1.0, beta::Float64=40.0)
    _validate(c, phase)
    (isfinite(rho0) && rho0 > 0.0) || throw(ArgumentError("rho0 must be finite and > 0"))
    pr, diag = _prepare(c), String[]
    h0 = h_init === nothing ? _warm_start(c, pr, phase) : collect(Float64, h_init)
    length(h0) == c.n_taps || throw(ArgumentError("h_init must have n_taps = $(c.n_taps) taps"))
    nr = length(pr.freqs)
    st = (c=c, pr=pr, aw=AdjointWorkspace(c.n_fft), L=zeros(length(pr.band)), gL=zeros(length(pr.band)),
        dJdL=zeros(nr), G=zeros(ComplexF64, nr), u=zeros(nr), λ=zeros(4), ρ=Ref(rho0), g=zeros(4), beta=beta)
    # :linear keeps the gradient (hence every L-BFGS iterate) in the type-I symmetric subspace
    sym!(g) = phase == :linear ? (g .= 0.5 .* (g .+ reverse(g))) : g
    fg! = (F, G, x) -> (v = _objective!(G === nothing ? similar(x) : G, x, st); G === nothing || sym!(G); F === nothing ? nothing : v)
    h = phase == :linear ? 0.5 .* (h0 .+ reverse(h0)) : copy(h0)
    hist = Float64[]
    for cyc in 1:n_outer
        r = Optim.optimize(Optim.NLSolversBase.only_fg!(fg!), h, LBFGS(m=15), Optim.Options(iterations=iterations, g_abstol=1e-10))
        h = Optim.minimizer(r)
        all(isfinite, h) || (push!(diag, "non-finite L-BFGS iterate; proposal discarded"); h = copy(h0); break)
        phase == :minimum && (h = _minphase_project(h, st.aw; quant=c.quantization, certify=(cyc == n_outer)))
        push!(hist, _objective!(similar(h), h, st)) # refreshes st.g at h
        st.λ .= max.(0.0, st.λ .+ st.ρ[] .* st.g)
        st.ρ[] *= 2.5
    end
    cw, co = certify_diff_fir(c, h0; phase=phase, pr=pr), certify_diff_fir(c, h; phase=phase, pr=pr)
    ok_c, ok_e = co.feasible || co.violation < cw.violation, co.erb_multipoint_db < cw.erb_multipoint_db
    accepted = ok_c && ok_e
    ok_c || push!(diag, "rejected: quantized proposal violation $(co.violation) >= warm start $(cw.violation)")
    ok_e || push!(diag, "rejected: multi-point ERB $(co.erb_multipoint_db) dB not below warm start $(cw.erb_multipoint_db) dB")
    sel = accepted ? co : cw
    over(name, x, limit, unit) = x > limit ? ["$name is $(round(x; digits=2)) $unit (limit $(round(limit; digits=2)))"] : String[]
    sel.feasible || push!(diag, "selected taps violate hard constraints: " * join(vcat(
        over("true peak", sel.true_peak_dbtp, c.max_true_peak_dbtp, "dBTP"), over("group delay", sel.max_group_delay_ms, c.max_group_delay_ms, "ms"),
        over("pre-ringing", sel.preringing_db, c.max_preringing_db, "dB"), over("gain above its ceiling", sel.max_gain_excess_db, 0.0, "dB"),
        sel.minphase_status in (:not_required, :strictly_minimum_phase, :argument_principle_minphase) ? String[] : ["phase is not minimum"]), ", "))
    bmoa = run_bmoa_audit(sel.taps_q; n_samples=max(128, c.n_taps + 128), bits=256)
    return DiffFIRResult(c, phase, accepted, accepted ? h : h0, sel.taps_q, cw, co, h0, h, copy(st.λ), st.ρ[],
        hist, bmoa, _plant_report(c, pr, sel.taps_q, phase), diag)
end

# Independent closed-loop audit (PlantValidation), each position and the target shifted to 0 dB in-band mean
function _plant_report(c::DiffFIRContract, pr, taps_q, phase::Symbol)
    shift(f, m) = (inb = (f .>= pr.lo) .& (f .<= pr.hi); m .- sum(m[inb]) / max(count(inb), 1))
    obs = [PlantObservation(o.id, FrequencyResponse(o.freqs_hz, shift(o.freqs_hz, o.mag_db), o.phase_rad);
        weight=o.weight, confidence=sum(_coh2(o, o.freqs_hz)) / length(o.freqs_hz)) for o in c.observations]
    lim = ValidationLimits(max_group_delay_ms=c.max_group_delay_ms, max_preringing_db=0.0,
        max_preringing_peak_db=c.max_preringing_db,
        max_true_peak_dbtp=c.max_true_peak_dbtp, require_minimum_phase=phase == :minimum)
    return validate_plant_closed_loop(taps_q, obs, FrequencyResponse(c.target_freqs_hz, shift(c.target_freqs_hz, c.target_mag_db)),
        c.fs_hz; limits=lim, band_low_hz=pr.lo, band_high_hz=pr.hi)
end

"""
    diff_fir_to_manifest_v0(res; manifest_id="diff_fir_multipoint_v0", project_scope="SHARED",
                            input_format=QFormatSpec(1, 23), coeff_format=QFormatSpec(1, 23), ...) -> Dict

v0.1.0 manifest (`ManifestV0Exporter.build_manifest_v0`) for the selected taps. When `coeff_format`
differs from `contract.quantization`, the BMOA audit and PlantValidation report are re-run on the
manifest's own quantized taps. Schema v0.1.0 has
no Direct-DDSP enum, so `synthesisMethod` is `IRLS_PCLS` (the same peak-constrained least-squares problem class).
"""
function diff_fir_to_manifest_v0(res::DiffFIRResult; manifest_id::AbstractString="diff_fir_multipoint_v0",
        project_scope::AbstractString="SHARED", input_format::QFormatSpec=QFormatSpec(1, 23),
        coeff_format::QFormatSpec=QFormatSpec(1, 23), output_format::QFormatSpec=QFormatSpec(1, 23),
        fabric_clock_hz::Int=98_304_000, overflow_policy::AbstractString="SYMMETRIC_SATURATE",
        schema_path::AbstractString=DEFAULT_MANIFEST_SCHEMA_PATH)
    c = res.contract
    taps_int = quantize_taps_to_int64(res.taps, coeff_format)
    taps_q = Float64.(taps_int) ./ exp2(coeff_format.frac_bits) # exact: |taps_int| < 2^48
    same = taps_q == res.taps_q # another coefficient format is re-audited: never report foreign metrics
    bmoa = same ? res.bmoa : run_bmoa_audit(taps_q; n_samples=max(128, c.n_taps + 128), bits=256)
    pv = same ? res.plant : _plant_report(c, _prepare(c), taps_q, res.phase)
    l1 = sum(abs(BigInt(t)) for t in taps_int; init=BigInt(0))
    acc_frac = input_format.frac_bits + coeff_format.frac_bits
    q_acc = QFormatSpec(max(6, compute_l1_acc_bits(input_format.total_bits, l1) - acc_frac + 1), acc_frac)
    fold = taps_int == reverse(taps_int)
    sc = pv.phase_audit.schur_cohn # pv: closed-loop worst |error| as ripple, on next_pow2(max(n_eval, 8N)) >= 8N bins
    grid_factor = next_pow2(max(ValidationLimits().n_eval, 8 * c.n_taps)) ÷ c.n_taps
    prov = OracleProvenanceSpec("JULIA_BIGFLOAT", "PhaseCraft 0.1.0", bmoa.oracle_bits, "IRLS_PCLS",
        "ROUND_HALF_TO_EVEN", grid_factor, Int(c.seed), pv.worst_max_abs_mag_err_db, 0.0, nothing,
        max(bmoa.worst_direct_ulps, bmoa.worst_fma_ulps),
        sc.status == :strictly_minimum_phase ? sc.max_reflection_coeff : nothing)
    n_mult = count(!=(0), fold ? taps_int[1:cld(length(taps_int), 2)] : taps_int)
    dsp = estimate_dsp_slices("XC7A50T", input_format.total_bits + (fold ? 1 : 0), coeff_format.total_bits, n_mult)
    parhi = ParhiScheduleSpec("UNFOLDED_PARALLEL", 1, 1, nothing, 2, fold, false, ParhiFoldedEdge[],
        [SiliconResourceBudget("XC7A50T", dsp, 0)])
    fs = round(Int, c.fs_hz)
    return build_manifest_v0(; manifest_id=manifest_id, project_scope=project_scope, provenance=prov,
        topology=fold ? "FIR_SYMMETRIC_FOLDED" : "FIR_TRANSPOSED", input_sample_rate_hz=fs, output_sample_rate_hz=fs,
        fabric_clock_hz=fabric_clock_hz, input_format=input_format, coeff_format=coeff_format,
        accumulator_format=q_acc, output_format=output_format, rounding_mode="CONVERGENT_HALF_TO_EVEN",
        overflow_policy=overflow_policy, parhi_schedule=parhi,
        banks=[ManifestBankSpec("diff_fir_main", fold ? "EVEN_SYMMETRIC" : "NONE", taps_int)], schema_path=schema_path)
end

end # module DiffFIRMultiPoint
