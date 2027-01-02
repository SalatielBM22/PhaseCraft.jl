# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module ParametricWorkbench

using LinearAlgebra
using ..Contracts: EVIDENCE_USER_PRESCRIBED
using ..Spec: FrequencyResponse, default_band_high_hz
using ..SpectralFFTL: SpectralWorkspace, eval_freq_response!, irfft!, group_delay_samples!, next_pow2
using ..FixedPoint: QFormatSpec, compute_preringing_db, compute_l1_acc_bits, estimate_dsp_slices
using ..PhaseEngine: SchurCohnCertification, PhaseEvidenceItem, ArbitraryPhaseCurve,
    certify_schur_cohn, compute_operator_c, certify_minphase_auto,
    osm_measurement_to_phase_evidence, build_arbitrary_phase_target
using ..WindowCatalog: build_window
using ..Synthesis: synthesize_linear_wls_qr, synthesize_minphase_kolmogorov, synthesize_minphase_dhct, minphase_response,
    compute_erb_weights
using ..AcousticImporters: MeasurementRecord, REWFilterBank, coherence_to_operator_c_support
using ..ParametricEQ: EQGainAlgorithm, EQ_CONSTANT_Q, ParametricEQBand, from_rew_filter_bank, eval_eq_bank_response
using ..ParametricPhaseEQ: ParametricPhaseBand, eval_phase_bank_response, phase_bands_to_evidence_item
using ..CrossoversAndPhase: CrossoverSpec, AllpassSection, LinkwitzTransformSpec,
    eval_crossover_response, eval_allpass_response, eval_linkwitz_transform, crossover_phase_linearizer
using ..ManifestV0Exporter: DEFAULT_MANIFEST_SCHEMA_PATH, ParhiFoldedEdge, SiliconResourceBudget,
    ParhiScheduleSpec, ManifestBankSpec, OracleProvenanceSpec, quantize_taps_to_int64, build_manifest_v0
using ..OracleBMOA: run_bmoa_audit
using ..PlantValidation: PlantObservation, ValidationLimits, PlantValidationReport, validate_plant_closed_loop

export WorkbenchSpec,
    WorkbenchResult,
    compile_parametric_workbench,
    workbench_to_manifest_v0,
    validate_workbench_against_measurement

struct WorkbenchSpec
    name::String
    fs_hz::Float64
    n_taps::Int
    n_fft::Int
    synthesis_method::Symbol
    window_kind::Symbol
    window_beta::Float64
    window_atten_db::Float64
    window_alpha::Float64
    window_nw::Float64
    irls_iters::Int
    irls_lp::Float64
    preamp_db::Float64
    measurement::Union{Nothing, MeasurementRecord}
    rew_filters::Union{Nothing, REWFilterBank}
    rew_eq_algorithm::EQGainAlgorithm
    rew_eq_phase_mode::Symbol
    eq_bands::Vector{ParametricEQBand}
    phase_bands::Vector{ParametricPhaseBand}
    arbitrary_phase::Union{Nothing, ArbitraryPhaseCurve}
    crossovers::Vector{CrossoverSpec}
    linkwitz_transforms::Vector{LinkwitzTransformSpec}
    allpass_sections::Vector{AllpassSection}
    phase_linearizers::Vector{CrossoverSpec}
    min_coherence::Float64
    coherence_transition::Float64
    coherence_model::Symbol
    coherence_n_averages::Int
    max_phase_std_deg::Float64
    max_induced_gd_ms::Union{Nothing, Float64}
    excess_phase_bulk_delay_ms::Union{Nothing, Float64}
    excess_phase_alpha::Float64
    excess_phase_fdw_cycles::Union{Nothing, Float64}
    band_low_hz::Float64
    band_high_hz::Float64
    seed::UInt64

    function WorkbenchSpec(
        name::AbstractString;
        fs_hz::Real=48_000.0, n_taps::Int=1025, n_fft::Int=0,
        synthesis_method::Symbol=:windowed, window_kind::Symbol=:albrecht_6,
        window_beta::Real=6.5, window_atten_db::Real=70.0, window_alpha::Real=0.5, window_nw::Real=3.0,
        irls_iters::Int=4, irls_lp::Real=4.0, preamp_db::Real=0.0,
        measurement::Union{Nothing, MeasurementRecord}=nothing, rew_filters::Union{Nothing, REWFilterBank}=nothing,
        rew_eq_algorithm::EQGainAlgorithm=EQ_CONSTANT_Q, rew_eq_phase_mode::Symbol=:minimum,
        eq_bands::AbstractVector{ParametricEQBand}=ParametricEQBand[],
        phase_bands::AbstractVector{ParametricPhaseBand}=ParametricPhaseBand[],
        arbitrary_phase::Union{Nothing, ArbitraryPhaseCurve}=nothing,
        crossovers::AbstractVector{CrossoverSpec}=CrossoverSpec[],
        linkwitz_transforms::AbstractVector{LinkwitzTransformSpec}=LinkwitzTransformSpec[],
        allpass_sections::AbstractVector{AllpassSection}=AllpassSection[],
        phase_linearizers::AbstractVector{CrossoverSpec}=CrossoverSpec[],
        min_coherence::Real=0.80, coherence_transition::Real=0.10,
        coherence_model::Symbol=:raised_cosine, coherence_n_averages::Int=16, max_phase_std_deg::Real=10.0,
        max_induced_gd_ms::Union{Nothing, Real}=nothing, excess_phase_bulk_delay_ms::Union{Nothing, Real}=nothing,
        excess_phase_alpha::Real=0.75, excess_phase_fdw_cycles::Union{Nothing, Real}=6.0,
        band_low_hz::Real=20.0, band_high_hz::Union{Nothing, Real}=nothing, seed::UInt64=UInt64(20260401),
    )
        fs, mpsd, epal = Float64(fs_hz), Float64(max_phase_std_deg), Float64(excess_phase_alpha)
        (isfinite(fs) && fs > 0.0) || throw(ArgumentError("fs_hz must be finite and > 0"))
        n_taps >= 7 || throw(ArgumentError("n_taps must be >= 7"))
        synthesis_method in (:windowed, :iterative_wls_irls, :minphase_kolmogorov, :minphase_dhct) ||
            throw(ArgumentError("Unsupported synthesis_method :$synthesis_method"))
        coherence_model in (:raised_cosine, :bendat_piersol) ||
            throw(ArgumentError("coherence_model must be :raised_cosine or :bendat_piersol"))
        (coherence_n_averages >= 1 && isfinite(mpsd) && mpsd > 0.0) ||
            throw(ArgumentError("coherence_n_averages must be >= 1 and max_phase_std_deg finite > 0"))
        migd = max_induced_gd_ms === nothing ? nothing : Float64(max_induced_gd_ms)
        epbd = excess_phase_bulk_delay_ms === nothing ? nothing : Float64(excess_phase_bulk_delay_ms)
        epfdw = excess_phase_fdw_cycles === nothing ? nothing : Float64(excess_phase_fdw_cycles)
        (migd === nothing || (isfinite(migd) && migd > 0.0)) || throw(ArgumentError("max_induced_gd_ms must be finite > 0"))
        (epbd === nothing || isfinite(epbd)) && isfinite(epal) || throw(ArgumentError("excess_phase parameters must be finite"))
        (epfdw === nothing || (isfinite(epfdw) && epfdw > 0.0)) || throw(ArgumentError("excess_phase_fdw_cycles must be finite > 0"))
        blo, bhi = Float64(band_low_hz), band_high_hz === nothing ? default_band_high_hz(fs) : Float64(band_high_hz)
        (isfinite(blo) && isfinite(bhi) && 0.0 <= blo < bhi) ||
            throw(ArgumentError("band_low_hz and band_high_hz must be finite with 0 <= band_low_hz < band_high_hz"))
        all(isfinite, (Float64(preamp_db), Float64(min_coherence), Float64(coherence_transition), Float64(irls_lp))) ||
            throw(ArgumentError("WorkbenchSpec numeric parameters must be finite"))
        m_fft = n_fft > 0 ? next_pow2(max(n_fft, 4 * n_taps)) : next_pow2(max(8 * n_taps, 4096))
        return new(
            String(name), fs, n_taps, m_fft, synthesis_method, window_kind,
            Float64(window_beta), Float64(window_atten_db), Float64(window_alpha), Float64(window_nw),
            irls_iters, Float64(irls_lp), Float64(preamp_db),
            measurement, rew_filters, rew_eq_algorithm, rew_eq_phase_mode,
            Vector{ParametricEQBand}(eq_bands), Vector{ParametricPhaseBand}(phase_bands), arbitrary_phase,
            Vector{CrossoverSpec}(crossovers), Vector{LinkwitzTransformSpec}(linkwitz_transforms),
            Vector{AllpassSection}(allpass_sections), Vector{CrossoverSpec}(phase_linearizers),
            Float64(min_coherence), Float64(coherence_transition),
            coherence_model, coherence_n_averages, mpsd, migd, epbd, epal, epfdw, blo, bhi, seed,
        )
    end
end

struct WorkbenchResult
    spec::WorkbenchSpec
    taps_f64::Vector{Float64}
    freqs_hz::Vector{Float64}
    H_target::Vector{ComplexF64}
    H_realized::Vector{ComplexF64}
    rms_band_err_db::Float64
    erb_rms_err_db::Float64
    max_band_err_db::Float64
    max_group_delay_ms::Float64
    preringing_db::Float64
    true_peak_4x_dbtp::Float64
    schur_cohn::SchurCohnCertification
end

function _synthesize_complex_wls_irls_qr(
    freqs_hz::Vector{Float64},
    H_des::Vector{ComplexF64},
    weights::Vector{Float64},
    fs_hz::Float64,
    N::Int;
    irls_iters::Int=4,
    lp::Float64=4.0,
    delay::Float64=0.5 * (N - 1),
)::Vector{Float64}
    K = length(freqs_hz)
    A = Matrix{Float64}(undef, 2K, N)
    b = Vector{Float64}(undef, 2K)
    @inbounds for k in 1:K
        w = 2π * freqs_hz[k] / fs_hz
        H_c = H_des[k] * cis(-w * delay)
        b[k] = real(H_c)
        b[K + k] = imag(H_c)
        for n in 0:(N - 1)
            s, c = sincos(w * n)
            A[k, n + 1] = c
            A[K + k, n + 1] = -s
        end
    end

    w_cur = Float64[max(wi, 1e-12) for wi in weights]
    h = zeros(Float64, N)
    n_passes = max(1, 1 + irls_iters)
    sw2 = Vector{Float64}(undef, 2K)
    for iter in 1:n_passes
        @inbounds for k in 1:K
            s = sqrt(w_cur[k])
            sw2[k] = s
            sw2[K + k] = s
        end
        h_new = qr(A .* sw2) \ (b .* sw2)
        if iter > 1 && lp > 2.0 # Burrus-Barreto-Selesnick IRLS damping
            tau = 1.0 / (lp - 1.0)
            h .= tau .* h_new .+ (1.0 - tau) .* h
        else
            h = h_new
        end
        if iter < n_passes
            res = A * h .- b
            @inbounds for k in 1:K
                r = hypot(res[k], res[K + k])
                w_cur[k] = max(weights[k] * (r + 1e-6)^(lp - 2.0), 1e-12)
            end
        end
    end
    return h
end

function _compute_true_peak_4x_dbtp(taps::Vector{Float64})::Float64
    n_fft = next_pow2(max(length(taps), 128))
    ws1 = SpectralWorkspace(n_fft)
    ws4 = SpectralWorkspace(4 * n_fft)
    H1 = eval_freq_response!(Vector{ComplexF64}(undef, ws1.n_rfft), ws1, taps)
    H4 = zeros(ComplexF64, ws4.n_rfft)
    H4[1:(ws1.n_rfft)] .= H1 .* 4.0
    H4[ws1.n_rfft] *= 0.5 # split Nyquist bin symmetrically for exact bandlimited 4x sinc interpolation
    y4 = Vector{Float64}(undef, ws4.n_fft)
    irfft!(y4, ws4, H4)
    pk = maximum(abs, y4)
    return 20.0 * log10(max(pk, 1e-12))
end

# Bins scored for band error: inside [band_low_hz, min(band_high_hz, 0.49 fs)] with |H_target| >= 5% of its peak
function _active_band_mask(wb::WorkbenchSpec, freqs::Vector{Float64}, H_target::Vector{ComplexF64})::BitVector
    f_hi = min(wb.band_high_hz, 0.49 * wb.fs_hz)
    floor_t = max(0.05 * maximum(abs, H_target), 1e-3)
    return BitVector([wb.band_low_hz <= freqs[k] <= f_hi && abs(H_target[k]) >= floor_t for k in eachindex(freqs)])
end

# (rms, erb-weighted rms, max) |dB(H) - dB(H_target)| over `mask`
function _band_error_db(H::Vector{ComplexF64}, H_target::Vector{ComplexF64}, erb_w::Vector{Float64}, mask::BitVector)
    sq = 0.0; erb_sq = 0.0; erb_sum = 0.0; mx = 0.0; n = 0
    @inbounds for k in eachindex(H)
        mask[k] || continue
        e = abs(20.0 * log10(max(abs(H[k]), 1e-12)) - 20.0 * log10(max(abs(H_target[k]), 1e-12)))
        sq += e * e; erb_sq += erb_w[k] * e * e; erb_sum += erb_w[k]; mx = max(mx, e); n += 1
    end
    return (rms=n > 0 ? sqrt(sq / n) : 0.0, erb=erb_sum > 0.0 ? sqrt(erb_sq / erb_sum) : 0.0, max=mx)
end

# Stopband attenuation generalized to shaped targets: peak-relative magnitude error floor max||H| - |H_target||
# (the realization carries the causal delay) where the target is below 5% of its peak; equals classical
# attenuation when the target is zero there; 0.0 if the target has no stopband
function _stopband_atten_db(H::Vector{ComplexF64}, H_target::Vector{ComplexF64})::Float64
    peak_t = maximum(abs, H_target)
    stop = findall(h -> abs(h) < max(0.05 * peak_t, 1e-3), H_target)
    isempty(stop) && return 0.0 # no stopband in the target: claim no attenuation
    return -20.0 * log10(max(maximum(k -> abs(abs(H[k]) - abs(H_target[k])), stop), 1e-15) / peak_t)
end

# Every block is minimum phase, so the target has a causal discrete form and needs no centring delay.
# The :minphase_* routes are magnitude-only, never had that delay, and keep the analog magnitude.
function _is_minimum_phase_design(wb::WorkbenchSpec)::Bool
    is_min(x) = x.phase_mode == :minimum
    has_block = !isempty(wb.crossovers) || any(b -> b.enabled, wb.eq_bands) || !isempty(wb.linkwitz_transforms) ||
        wb.rew_filters !== nothing
    return wb.synthesis_method in (:windowed, :iterative_wls_irls) && has_block &&
        all(x -> is_min(x) && max(x.fc_hz, something(x.fc_high_hz, 0.0)) < 0.5 * wb.fs_hz, wb.crossovers) &&
        all(b -> !b.enabled || is_min(b), wb.eq_bands) && all(is_min, wb.linkwitz_transforms) &&
        (wb.rew_filters === nothing || wb.rew_eq_phase_mode == :minimum) &&
        isempty(wb.allpass_sections) && isempty(wb.phase_linearizers) && !any(b -> b.enabled, wb.phase_bands) &&
        wb.arbitrary_phase === nothing && wb.excess_phase_bulk_delay_ms === nothing
end

"""
    compile_parametric_workbench(wb::WorkbenchSpec) -> WorkbenchResult

End-to-end deterministic parametric acoustic workbench: assembles REW/OSM/FRD measurements,
REW AutoEQ banks, parametric EQ/shelving, crossovers, Linkwitz transforms, allpass sections, and
coherence-gated `OperatorC` crossover phase linearizers into an `N`-tap FIR with full metrology.
"""
function compile_parametric_workbench(wb::WorkbenchSpec)::WorkbenchResult
    ws = SpectralWorkspace(wb.n_fft)
    n_rfft = ws.n_rfft
    freqs = Float64[(k - 1) * wb.fs_hz / wb.n_fft for k in 1:n_rfft]

    # 1. Assemble complex target response H_target(w). A pure minimum-phase design is targeted as a causal digital
    # filter: EQ/LT keep their analog magnitude with the discrete minimum phase, crossovers are bilinear.
    min_phase = _is_minimum_phase_design(wb)
    causal(H) = min_phase ? minphase_response(H, ws) : H
    H_target = fill(ComplexF64(10.0^(wb.preamp_db / 20.0), 0.0), n_rfft)
    if wb.rew_filters !== nothing
        rew_bands = from_rew_filter_bank(wb.rew_filters; algorithm=wb.rew_eq_algorithm, phase_mode=wb.rew_eq_phase_mode)
        H_rew = eval_eq_bank_response(rew_bands, freqs, ws; preamp_db=wb.rew_filters.preamp_db)
        H_target .*= causal(H_rew)
    end
    if !isempty(wb.eq_bands)
        H_target .*= causal(eval_eq_bank_response(wb.eq_bands, freqs, ws))
    end
    for xo in wb.crossovers
        H_target .*= eval_crossover_response(xo, freqs; bilinear_fs_hz=min_phase ? wb.fs_hz : nothing)
    end
    for lt in wb.linkwitz_transforms
        H_target .*= causal(eval_linkwitz_transform(lt, freqs))
    end
    for ap in wb.allpass_sections
        H_target .*= eval_allpass_response(ap, freqs)
    end
    items = PhaseEvidenceItem[]
    if !isempty(wb.phase_linearizers)
        supp, val = wb.measurement === nothing ? (nothing, nothing) : coherence_to_operator_c_support(
            wb.measurement, freqs;
            min_coherence=wb.min_coherence, transition_width=wb.coherence_transition,
            coherence_model=wb.coherence_model, n_averages=wb.coherence_n_averages,
            max_phase_std_deg=wb.max_phase_std_deg,
        )
        for (i, xo) in enumerate(wb.phase_linearizers)
            push!(items, crossover_phase_linearizer(xo, freqs; label="xo_lin_$(i)", support=supp, validity=val))
        end
    end
    if wb.measurement !== nothing && wb.excess_phase_bulk_delay_ms !== nothing
        push!(items, osm_measurement_to_phase_evidence(
            wb.measurement, freqs, wb.fs_hz;
            bulk_delay_ms=wb.excess_phase_bulk_delay_ms, fdw_cycles=wb.excess_phase_fdw_cycles,
            min_coherence=wb.min_coherence, transition_width=wb.coherence_transition,
            alpha_policy=wb.excess_phase_alpha, coherence_model=wb.coherence_model,
            n_averages=wb.coherence_n_averages, max_phase_std_deg=wb.max_phase_std_deg,
        ))
    end
    if !isempty(wb.phase_bands)
        if wb.max_induced_gd_ms !== nothing
            push!(items, phase_bands_to_evidence_item(wb.phase_bands, freqs))
        else
            H_target .*= eval_phase_bank_response(wb.phase_bands, freqs)
        end
    end
    if wb.arbitrary_phase !== nothing
        arb = build_arbitrary_phase_target(freqs, wb.fs_hz, wb.arbitrary_phase)
        if wb.max_induced_gd_ms !== nothing
            push!(items, PhaseEvidenceItem("arbitrary_phase", EVIDENCE_USER_PRESCRIBED, arb.intrinsic_phase_rad, zeros(Float64, n_rfft)))
        else
            H_target .*= cis.(arb.intrinsic_phase_rad)
        end
    end
    if !isempty(items)
        op_c = compute_operator_c(freqs, wb.fs_hz, items; max_induced_gd_ms=wb.max_induced_gd_ms)
        H_target .*= op_c.h_c
    end

    # 2. Synthesize N-tap FIR via requested synthesis_method
    N = wb.n_taps
    is_zero_phase = !min_phase && maximum(abs.(imag.(H_target))) < 1e-11
    taps = if wb.synthesis_method == :windowed && min_phase
        # Causal impulse response from n = 0, tapered by the right half of the window
        H_w = copy(H_target)
        H_w[1] = ComplexF64(real(H_w[1]), 0.0)
        H_w[end] = ComplexF64(real(H_w[end]), 0.0)
        irfft!(ws.real_buf, ws, H_w)
        win = build_window(
            wb.window_kind, 2N - 1;
            beta=wb.window_beta, atten_db=wb.window_atten_db, alpha=wb.window_alpha, nw=wb.window_nw,
        )
        ws.real_buf[1:N] .* win[N:end]
    elseif wb.synthesis_method == :windowed
        H_w = copy(H_target)
        if iseven(N)
            # Exact half-sample centering at (N-1)/2: an integer index shift would leave a 0.5-sample bias
            @inbounds for k in 1:n_rfft
                H_w[k] *= cis(-2π * (k - 1) / wb.n_fft * 0.5 * (N - 1))
            end
        end
        H_w[1] = ComplexF64(real(H_w[1]), 0.0)
        H_w[end] = ComplexF64(real(H_w[end]), 0.0) # C2R DC and Nyquist bins must be real
        irfft!(ws.real_buf, ws, H_w)
        M = iseven(N) ? 0 : (N - 1) >> 1
        win = build_window(
            wb.window_kind, N;
            beta=wb.window_beta, atten_db=wb.window_atten_db, alpha=wb.window_alpha, nw=wb.window_nw,
        )
        h = Vector{Float64}(undef, N)
        @inbounds for i in 1:N
            src = mod(i - 1 - M, wb.n_fft) + 1
            h[i] = ws.real_buf[src] * win[i]
        end
        if is_zero_phase
            @inbounds for i in 1:(N ÷ 2)
                avg = 0.5 * (h[i] + h[N - i + 1])
                h[i] = avg
                h[N - i + 1] = avg
            end
        end
        h
    elseif wb.synthesis_method == :iterative_wls_irls
        # Hybrid log-frequency + uniform subsampling: dense bass coverage + full-band conditioning
        n_sub = min(n_rfft, max(4 * N, 512))
        idxs = if n_sub >= n_rfft
            collect(1:n_rfft)
        else
            n_log = n_sub ÷ 2
            f_min_bin = wb.fs_hz / wb.n_fft
            f_lo = max(wb.band_low_hz, f_min_bin)
            f_hi = min(wb.band_high_hz, 0.49 * wb.fs_hz)
            f_lo < f_hi || ((f_lo, f_hi) = (f_min_bin, 0.49 * wb.fs_hz))
            idx_log = Int[clamp(round(Int, f * wb.n_fft / wb.fs_hz) + 1, 1, n_rfft) for f in exp.(range(log(f_lo), log(f_hi); length=n_log))]
            idx_uni = round.(Int, range(1, n_rfft; length=n_sub - n_log))
            sort!(unique(vcat(1, idx_log, idx_uni, n_rfft)))
        end
        f_sub = freqs[idxs]
        H_sub = H_target[idxs]
        w_erb = compute_erb_weights(f_sub, wb.band_low_hz, min(wb.band_high_hz, 0.49 * wb.fs_hz))
        peak_sub = max(maximum(abs, H_sub), 1e-6)
        w_rel = Float64[max(w_erb[k], 1e-4) / max(abs(H_sub[k]) / peak_sub, 0.05)^2 for k in eachindex(f_sub)]
        if is_zero_phase && isodd(N)
            synthesize_linear_wls_qr(f_sub, real.(H_sub), w_rel, wb.fs_hz, N; irls_iters=wb.irls_iters, lp=wb.irls_lp)
        else
            h_c = _synthesize_complex_wls_irls_qr(f_sub, H_sub, w_rel, wb.fs_hz, N; irls_iters=wb.irls_iters, lp=wb.irls_lp,
                delay=min_phase ? 0.0 : 0.5 * (N - 1))
            is_zero_phase ? 0.5 .* (h_c .+ reverse(h_c)) : h_c
        end
    elseif wb.synthesis_method == :minphase_kolmogorov
        synthesize_minphase_kolmogorov(abs.(H_target), ws, N)
    else # :minphase_dhct
        synthesize_minphase_dhct(abs.(H_target), ws, N)
    end

    # 3. Realized response & acoustic metrology
    H_real = eval_freq_response!(Vector{ComplexF64}(undef, n_rfft), ws, taps)
    gd_samps = group_delay_samples!(Vector{Float64}(undef, n_rfft), ws, taps)
    erb_w = compute_erb_weights(freqs, wb.band_low_hz, min(wb.band_high_hz, 0.49 * wb.fs_hz))
    mask = _active_band_mask(wb, freqs, H_target)
    band = _band_error_db(H_real, H_target, erb_w, mask)
    max_gd_ms = maximum((abs(gd_samps[k]) * 1000.0 / wb.fs_hz for k in eachindex(gd_samps) if mask[k]); init=0.0)
    pre_db = compute_preringing_db(taps)
    tp_dbtp = _compute_true_peak_4x_dbtp(taps)
    sc = certify_minphase_auto(taps)

    return WorkbenchResult(wb, taps, freqs, H_target, H_real, band.rms, band.erb, band.max, max_gd_ms, pre_db, tp_dbtp, sc)
end

"""
    workbench_to_manifest_v0(res::WorkbenchResult; kwargs...) -> Dict{String, Any}

Quantize a compiled `WorkbenchResult` and emit a schema-verified `spec/dsp-coeff-manifest.schema.json`
(v0.1.0) manifest ready for `ExportGate` (WAV/TXT/BIN/C header) and `Codegen*` (Rust/SV/Amaranth).
Every `verifiedMetrics` entry is measured on the quantized taps `taps_q`: band error and stopband
attenuation on the workbench grid, `maxOracleErrorUlps` from a 256-bit `run_bmoa_audit`, and the
Schur-Cohn reflection bound recertified (`null` if quantization breaks minimum phase or the exact step-down
was not run, see `certify_minphase_auto`).
"""
function workbench_to_manifest_v0(
    res::WorkbenchResult;
    manifest_id::AbstractString="$(res.spec.name)_v0",
    project_scope::AbstractString="SHARED",
    input_format::QFormatSpec=QFormatSpec(1, 23),
    coeff_format::QFormatSpec=QFormatSpec(4, 20),
    output_format::QFormatSpec=QFormatSpec(1, 23),
    fabric_clock_hz::Int=98_304_000,
    overflow_policy::AbstractString="SYMMETRIC_SATURATE",
    silicon_budgets::Union{Nothing, Vector{SiliconResourceBudget}}=nothing,
    schema_path::AbstractString=DEFAULT_MANIFEST_SCHEMA_PATH,
)::Dict{String, Any}
    taps_int = quantize_taps_to_int64(res.taps_f64, coeff_format)
    taps_q = Float64.(taps_int) ./ exp2(coeff_format.frac_bits) # exact: |taps_int| < 2^48
    ws = SpectralWorkspace(res.spec.n_fft)
    H_q = eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, taps_q)
    erb_w = compute_erb_weights(res.freqs_hz, res.spec.band_low_hz, min(res.spec.band_high_hz, 0.49 * res.spec.fs_hz))
    band_q = _band_error_db(H_q, res.H_target, erb_w, _active_band_mask(res.spec, res.freqs_hz, res.H_target))
    # >= N + 128 samples so the stimulus reaches every tap; above 512 taps the audit switches to the O(N) steady-state window
    audit = run_bmoa_audit(taps_q; n_samples=max(128, length(taps_q) + 128), bits=256)
    sc_q = res.schur_cohn.status == :strictly_minimum_phase ? certify_schur_cohn(taps_q; bits=256) : nothing
    l1_int = sum(abs(BigInt(t)) for t in taps_int; init=BigInt(0))
    min_l1 = compute_l1_acc_bits(input_format.total_bits, l1_int)
    acc_frac = input_format.frac_bits + coeff_format.frac_bits
    acc_int = max(6, min_l1 - acc_frac + 1)
    q_acc = QFormatSpec(acc_int, acc_frac)

    sym = taps_int == reverse(taps_int) ? "EVEN_SYMMETRIC" : "NONE"
    topo = sym == "EVEN_SYMMETRIC" ? "FIR_SYMMETRIC_FOLDED" : "FIR_TRANSPOSED"
    # Frozen v0.1.0 schema enum mapping (see spec/README.md); true method lives in res.spec.synthesis_method.
    synth_str = res.spec.synthesis_method == :iterative_wls_irls ? "IRLS_PCLS" : "HOUSEHOLDER_QR_WLS"
    sc_ref = (sc_q !== nothing && sc_q.status == :strictly_minimum_phase) ? sc_q.max_reflection_coeff : nothing

    prov = OracleProvenanceSpec(
        "JULIA_BIGFLOAT", "PhaseCraft 0.1.0", audit.oracle_bits,
        synth_str, "ROUND_HALF_TO_EVEN", res.spec.n_fft ÷ length(taps_q), Int(res.spec.seed),
        band_q.max, _stopband_atten_db(H_q, res.H_target), nothing,
        max(audit.worst_direct_ulps, audit.worst_fma_ulps), sc_ref,
    )
    fold = sym == "EVEN_SYMMETRIC"
    if silicon_budgets === nothing # realized multipliers on XC7A50T DSP48E1 (pre-adder widens the input by 1 bit)
        n_mult = count(!=(0), fold ? taps_int[1:cld(length(taps_int), 2)] : taps_int)
        dsp = estimate_dsp_slices("XC7A50T", input_format.total_bits + (fold ? 1 : 0), coeff_format.total_bits, n_mult)
        silicon_budgets = [SiliconResourceBudget("XC7A50T", dsp, 0)]
    end
    parhi = ParhiScheduleSpec("UNFOLDED_PARALLEL", 1, 1, nothing, 2, fold, false, ParhiFoldedEdge[], silicon_budgets)
    fs_int = round(Int, res.spec.fs_hz)
    return build_manifest_v0(
        manifest_id=manifest_id,
        project_scope=project_scope,
        provenance=prov,
        topology=topo,
        input_sample_rate_hz=fs_int,
        output_sample_rate_hz=fs_int,
        fabric_clock_hz=fabric_clock_hz,
        input_format=input_format,
        coeff_format=coeff_format,
        accumulator_format=q_acc,
        output_format=output_format,
        rounding_mode="CONVERGENT_HALF_TO_EVEN",
        overflow_policy=overflow_policy,
        parhi_schedule=parhi,
        banks=[ManifestBankSpec("wb_main", sym, taps_int)],
        schema_path=schema_path,
    )
end

"""
    validate_workbench_against_measurement(res; closed_loop_target_mag=nothing, limits=ValidationLimits(), compare_phase=false)

Closed-loop validation of `measurement * H_realized` against `closed_loop_target_mag`
(default: flat `ones(length(res.freqs_hz))`, 0 dB acoustic target) via `validate_plant_closed_loop`.
The measurement is shifted to 0 dB mean over the validation band.
"""
function validate_workbench_against_measurement(
    res::WorkbenchResult;
    closed_loop_target_mag::Union{Nothing, AbstractVector{<:Real}}=nothing,
    limits::ValidationLimits=ValidationLimits(),
    compare_phase::Bool=false,
)::PlantValidationReport
    meas = res.spec.measurement
    meas === nothing && throw(ArgumentError("WorkbenchSpec.measurement is required for closed-loop validation"))
    r = meas.response
    f_hi = min(res.spec.band_high_hz, 0.49 * res.spec.fs_hz)
    in_band = [res.spec.band_low_hz <= f <= f_hi for f in r.freqs_hz]
    any(in_band) || throw(ArgumentError("Measurement has no points inside [band_low_hz, band_high_hz]"))
    offset_db = sum(r.mag_db[in_band]) / count(in_band)
    obs = PlantObservation("measurement", FrequencyResponse(r.freqs_hz, r.mag_db .- offset_db, r.phase_rad))
    tgt_mag = closed_loop_target_mag === nothing ? ones(Float64, length(res.freqs_hz)) : Float64.(closed_loop_target_mag)
    length(tgt_mag) == length(res.freqs_hz) || throw(ArgumentError("closed_loop_target_mag length mismatch"))
    desired = FrequencyResponse(res.freqs_hz, [20.0 * log10(max(abs(m), 1e-12)) for m in tgt_mag])
    return validate_plant_closed_loop(
        res.taps_f64, [obs], desired, res.spec.fs_hz;
        limits=limits, compare_phase=compare_phase, band_low_hz=res.spec.band_low_hz, band_high_hz=f_hi,
    )
end

end # module ParametricWorkbench
