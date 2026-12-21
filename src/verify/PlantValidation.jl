# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module PlantValidation

using LinearAlgebra
using Statistics
using ..Spec
using ..SpectralFFTL
using ..Contracts
using ..PhaseEngine

export PlantObservation,
    ValidationLimits,
    ObservationValidationResult,
    TimeDomainAudit,
    PhaseDomainAudit,
    ImplementationAudit,
    PlantValidationReport,
    validate_plant_closed_loop

"""
    PlantObservation

Single measured or modeled plant response used for closed-loop (`plant × FIR`) validation.
"""
struct PlantObservation
    observation_id::String
    response::FrequencyResponse
    weight::Float64
    confidence::Float64
    provenance::PhaseEvidenceKind
    bulk_delay_samples::Union{Nothing, Float64}

    function PlantObservation(
        observation_id::AbstractString,
        response::FrequencyResponse;
        weight::Real=1.0,
        confidence::Real=1.0,
        provenance::PhaseEvidenceKind=EVIDENCE_MEASURED,
        bulk_delay_samples::Union{Nothing, Real}=nothing,
    )
        w = Float64(weight)
        c = Float64(confidence)
        w > 0.0 && isfinite(w) || throw(ArgumentError("PlantObservation weight must be positive and finite"))
        0.0 <= c <= 1.0 || throw(ArgumentError("PlantObservation confidence must lie in [0, 1]"))
        bd = bulk_delay_samples === nothing ? nothing : Float64(bulk_delay_samples)
        return new(String(observation_id), response, w, c, provenance, bd)
    end
end

"""
    ValidationLimits

Quantitative pass/warn/fail thresholds for `validate_plant_closed_loop`.
All fields have sensible engineering defaults and may be extended additively.
"""
Base.@kwdef struct ValidationLimits
    max_abs_mag_err_db::Float64 = 3.0
    max_rms_mag_err_db::Float64 = 1.5
    max_erb_rms_err_db::Float64 = 1.5
    max_group_delay_ms::Float64 = 8.0
    max_preringing_db::Float64 = -20.0 # energy ratio: 10 log10(E_pre / E_tot)
    max_preringing_peak_db::Union{Nothing, Float64} = nothing # peak ratio: 20 log10(max_pre / peak)
    max_true_peak_dbtp::Float64 = 0.0
    min_headroom_db::Float64 = -18.0
    require_minimum_phase::Bool = false
    certify_bits::Int = 256
    n_eval::Int = 16384
end

struct ObservationValidationResult
    observation_id::String
    max_abs_magnitude_error_db::Float64
    rms_magnitude_error_db::Float64
    erb_rms_magnitude_error_db::Float64
    max_abs_phase_error_rad::Union{Nothing, Float64}
    rms_phase_error_rad::Union{Nothing, Float64}
    confidence::Float64
    weight::Float64
    valid_points::Int
    unvalidated_points::Int
    valid_frequency_min_hz::Float64
    valid_frequency_max_hz::Float64
    phase_compared::Bool
end

struct TimeDomainAudit
    peak_value::Float64
    peak_index::Int
    energy_total::Float64
    energy_centroid_ms::Float64
    pre_ringing_db::Float64      # energy ratio: 10 log10(E_pre / E_tot)
    pre_ringing_peak_db::Float64 # peak ratio: 20 log10(max_{n < n_peak} |h[n]| / |h[n_peak]|)
    main_lobe_width_samples::Int
end

struct PhaseDomainAudit
    gd_mean_ms::Float64
    gd_max_ms::Float64
    gd_variation_ms::Float64
    schur_cohn::SchurCohnCertification
end

struct ImplementationAudit
    n_taps::Int
    n_nonzero::Int
    fs_hz::Float64
    l1_norm::Float64
    headroom_db::Float64
    true_peak_4x_dbtp::Float64
    max_abs_coeff::Float64
    dynamic_range_db::Float64
    coefficients_fingerprint_sha256::String
    coefficients_crc32::UInt32
end

struct PlantValidationReport
    status::ValidationStatus
    observations::Vector{ObservationValidationResult}
    worst_max_abs_mag_err_db::Float64
    weighted_rms_mag_err_db::Float64
    weighted_erb_rms_mag_err_db::Float64
    time_audit::TimeDomainAudit
    phase_audit::PhaseDomainAudit
    implementation::ImplementationAudit
    diagnostics::Vector{ValidationDiagnostic}
    phase_frame::FinalSystemPhaseFrame
end

# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

function _interp_linear_on_grid(
    x_src::AbstractVector{Float64},
    y_src::AbstractVector{Float64},
    x_dst::AbstractVector{Float64},
)::Vector{Float64}
    n_src = length(x_src)
    out = Vector{Float64}(undef, length(x_dst))
    j = 1
    @inbounds for i in eachindex(x_dst)
        x = x_dst[i]
        if x <= x_src[1]
            out[i] = y_src[1]
        elseif x >= x_src[end]
            out[i] = y_src[end]
        else
            while j < n_src - 1 && x_src[j + 1] < x
                j += 1
            end
            x0 = x_src[j]
            x1 = x_src[j + 1]
            t = (x1 > x0) ? (x - x0) / (x1 - x0) : 0.0
            out[i] = y_src[j] + t * (y_src[j + 1] - y_src[j])
        end
    end
    return out
end

@inline function _erb_weight(f_hz::Float64)::Float64
    # Glasberg & Moore (1990) ERB(f) = 24.7 * (4.37 * f/1000 + 1)
    return 1.0 / (24.7 * (0.00437 * max(f_hz, 1.0) + 1.0))
end

function _compute_4x_true_peak_dbtp(taps::AbstractVector{Float64})::Float64
    N = length(taps)
    n_fft = next_pow2(max(256, 4 * N))
    ws_base = SpectralWorkspace(n_fft)
    H = eval_freq_response!(ws_base.spec_buf, ws_base, taps)
    # 4x zero-padded frequency-domain oversampling for impulse peak + worst-case peak spectral gain
    n_up = 4 * n_fft
    ws_up = SpectralWorkspace(n_up)
    fill!(ws_up.spec_buf, zero(ComplexF64))
    @inbounds for k in 1:(ws_base.n_rfft)
        ws_up.spec_buf[k] = H[k] * 4.0
    end
    @inbounds ws_up.spec_buf[ws_base.n_rfft] *= 0.5
    y_up = irfft!(ws_up.real_buf2, ws_up, ws_up.spec_buf)
    peak_time = maximum(abs, y_up)
    # Report peak impulse true-peak in dBTP via ideal 4x FFT bandlimited sinc oversampling
    # (offline bandlimited counterpart to ITU-R BS.1770-5 Annex 2 4x oversampling, not the 48-tap Table 2 FIR)
    return 20.0 * log10(max(peak_time, 1e-12))
end

function _audit_time_domain(taps::AbstractVector{Float64}, fs_hz::Float64)::TimeDomainAudit
    N = length(taps)
    energy = abs2.(taps)
    e_total = sum(energy)
    peak_val, peak_idx = findmax(abs.(taps))

    centroid_s = 0.0
    if e_total > 0.0
        @inbounds for i in 1:N
            centroid_s += (Float64(i - 1) / fs_hz) * energy[i]
        end
        centroid_s /= e_total
    end

    # Pre-ringing energy (10 log10 E_pre/E_tot) and peak (20 log10 max_pre/peak) strictly before peak_idx
    e_pre = peak_idx > 1 ? sum(@view energy[1:(peak_idx - 1)]) : 0.0
    pre_db = (e_total > 0.0 && e_pre > 0.0) ? 10.0 * log10(e_pre / e_total) : -140.0
    pre_max = peak_idx > 1 ? maximum(abs, @view taps[1:(peak_idx - 1)]) : 0.0
    pre_peak_db = (peak_val > 0.0 && pre_max > 0.0) ? 20.0 * log10(max(pre_max / peak_val, 1e-7)) : -140.0

    # 95% cumulative energy main-lobe width
    csum = cumsum(energy)
    i5 = findfirst(x -> x >= 0.025 * e_total, csum)
    i95 = findfirst(x -> x >= 0.975 * e_total, csum)
    width = (i5 !== nothing && i95 !== nothing) ? (i95 - i5 + 1) : N

    return TimeDomainAudit(
        Float64(peak_val),
        Int(peak_idx),
        Float64(e_total),
        1000.0 * centroid_s,
        Float64(pre_db),
        Float64(pre_peak_db),
        Int(width),
    )
end

"""
    validate_plant_closed_loop(taps, observations, desired, fs_hz; limits=ValidationLimits(),
                               compare_phase=false, phase_frame=FINAL_FRAME_INTRINSIC,
                               band_low_hz=20.0, band_high_hz=20_000.0) -> PlantValidationReport

Independent dense closed-loop validation of `plant × FIR` against `desired`.
Metrics are computed only where the plant observation, the desired response and
`[band_low_hz, band_high_hz]` overlap. Records the SHA-256 and CRC32
fingerprints of `taps` for fail-closed `ExportGate` verification.
"""
function validate_plant_closed_loop(
    taps::AbstractVector{<:Real},
    observations::AbstractVector{PlantObservation},
    desired::FrequencyResponse,
    fs_hz::Float64;
    limits::ValidationLimits=ValidationLimits(),
    compare_phase::Bool=false,
    phase_frame::FinalSystemPhaseFrame=FINAL_FRAME_INTRINSIC,
    band_low_hz::Float64=20.0,
    band_high_hz::Float64=20_000.0,
)::PlantValidationReport
    h = Float64.(taps)
    !isempty(h) || throw(ArgumentError("taps must be non-empty"))
    all(isfinite, h) || throw(ArgumentError("taps contains non-finite values"))
    !isempty(observations) || throw(ArgumentError("At least one PlantObservation is required"))
    fs_hz > 0.0 || throw(ArgumentError("fs_hz must be positive"))

    n_fft = next_pow2(max(limits.n_eval, 8 * length(h)))
    ws = SpectralWorkspace(n_fft)
    freqs = Float64[(k - 1) * fs_hz / n_fft for k in 1:(ws.n_rfft)]
    H_fir = copy(eval_freq_response!(ws.spec_buf, ws, h))
    fir_mag_db = Float64[20.0 * log10(max(abs(H_fir[k]), 1e-12)) for k in 1:(ws.n_rfft)]
    fir_phase_rad = Vector{Float64}(undef, ws.n_rfft)
    unwrap_phase!(fir_phase_rad, H_fir)

    des_mag_db = _interp_linear_on_grid(desired.freqs_hz, desired.mag_db, freqs)
    des_phase_rad = desired.phase_rad === nothing ? nothing :
        _interp_linear_on_grid(desired.freqs_hz, desired.phase_rad, freqs)

    des_fmin = desired.freqs_hz[1]
    des_fmax = desired.freqs_hz[end]

    obs_results = ObservationValidationResult[]
    worst_max_err = 0.0
    w_sum = 0.0
    w_rms_acc = 0.0
    w_erb_acc = 0.0

    for obs in observations
        p = obs.response
        p_fmin = p.freqs_hz[1]
        p_fmax = p.freqs_hz[end]
        lo = max(band_low_hz, p_fmin, des_fmin)
        hi = min(band_high_hz, p_fmax, des_fmax, 0.499 * fs_hz)

        valid_idx = findall(f -> lo <= f <= hi, freqs)
        !isempty(valid_idx) || throw(ArgumentError(
            "Observation '$(obs.observation_id)' has no authoritative overlap with desired response in [$band_low_hz, $band_high_hz] Hz",
        ))
        n_valid = length(valid_idx)
        n_unval = length(freqs) - n_valid

        p_mag_db = _interp_linear_on_grid(p.freqs_hz, p.mag_db, freqs)
        errs_db = Float64[(p_mag_db[k] + fir_mag_db[k]) - des_mag_db[k] for k in valid_idx]
        max_abs_err = maximum(abs, errs_db)
        rms_err = sqrt(mean(abs2, errs_db))

        # ERB-weighted RMS error
        erb_num = 0.0
        erb_den = 0.0
        @inbounds for (j, k) in enumerate(valid_idx)
            wt = _erb_weight(freqs[k])
            erb_num += wt * errs_db[j]^2
            erb_den += wt
        end
        erb_rms = sqrt(erb_num / max(erb_den, 1e-30))

        # Optional closed-loop phase comparison
        ph_compared = false
        max_ph_err = nothing
        rms_ph_err = nothing
        if compare_phase && p.phase_rad !== nothing && des_phase_rad !== nothing
            p_ph = _interp_linear_on_grid(p.freqs_hz, p.phase_rad, freqs)
            ph_errs = Vector{Float64}(undef, n_valid)
            d_bulk = (phase_frame == FINAL_FRAME_INTRINSIC && obs.bulk_delay_samples !== nothing) ?
                obs.bulk_delay_samples : 0.0
            @inbounds for (j, k) in enumerate(valid_idx)
                w = 2π * freqs[k] / fs_hz
                phi_final = (p_ph[k] + w * d_bulk) + fir_phase_rad[k]
                # Branch-invariant phase error in [-pi, pi]
                ph_errs[j] = angle(cis(phi_final - des_phase_rad[k]))
            end
            max_ph_err = maximum(abs, ph_errs)
            rms_ph_err = sqrt(mean(abs2, ph_errs))
            ph_compared = true
        end

        push!(
            obs_results,
            ObservationValidationResult(
                obs.observation_id,
                max_abs_err,
                rms_err,
                erb_rms,
                max_ph_err,
                rms_ph_err,
                obs.confidence,
                obs.weight,
                n_valid,
                n_unval,
                freqs[valid_idx[1]],
                freqs[valid_idx[end]],
                ph_compared,
            ),
        )
        if max_abs_err > worst_max_err
            worst_max_err = max_abs_err
        end
        w_sum += obs.weight
        w_rms_acc += obs.weight * rms_err^2
        w_erb_acc += obs.weight * erb_rms^2
    end

    weighted_rms = sqrt(w_rms_acc / max(w_sum, 1e-30))
    weighted_erb_rms = sqrt(w_erb_acc / max(w_sum, 1e-30))

    # Time-domain audit
    time_audit = _audit_time_domain(h, fs_hz)

    # Phase & group-delay audit
    gd_samples = Vector{Float64}(undef, ws.n_rfft)
    group_delay_samples!(gd_samples, ws, h)
    band_idx = findall(f -> band_low_hz <= f <= min(band_high_hz, 0.499 * fs_hz), freqs)
    gd_band_ms = Float64[1000.0 * gd_samples[k] / fs_hz for k in band_idx]
    gd_mean_ms = isempty(gd_band_ms) ? 0.0 : mean(gd_band_ms)
    gd_max_ms = isempty(gd_band_ms) ? 0.0 : maximum(gd_band_ms)
    gd_var_ms = isempty(gd_band_ms) ? 0.0 : (maximum(gd_band_ms) - minimum(gd_band_ms))
    sc = certify_minphase_auto(h; bits=limits.certify_bits)
    phase_audit = PhaseDomainAudit(gd_mean_ms, gd_max_ms, gd_var_ms, sc)

    # Implementation & fingerprint audit
    l1_norm = sum(abs, h)
    headroom_db = l1_norm > 0.0 ? 20.0 * log10(1.0 / l1_norm) : Inf
    tp_dbtp = _compute_4x_true_peak_dbtp(h)
    nz_abs = Float64[abs(x) for x in h if abs(x) > 0.0]
    max_c = isempty(nz_abs) ? 0.0 : maximum(nz_abs)
    min_c = isempty(nz_abs) ? 0.0 : minimum(nz_abs)
    dyn_db = (max_c > 0.0 && min_c > 0.0) ? 20.0 * log10(max_c / min_c) : Inf
    sha_fp = coefficients_fingerprint_sha256(h)
    crc32_val = coefficients_crc32(h)

    impl_audit = ImplementationAudit(
        length(h),
        length(nz_abs),
        fs_hz,
        l1_norm,
        headroom_db,
        tp_dbtp,
        max_c,
        dyn_db,
        sha_fp,
        crc32_val,
    )

    # Structured diagnostics & gate decision
    diags = ValidationDiagnostic[]
    if worst_max_err > limits.max_abs_mag_err_db
        push!(diags, ValidationDiagnostic(
            "MAG_MAX_ERROR_EXCEEDED",
            DIAG_ERROR,
            "Closed-loop max |error| $(round(worst_max_err; digits=3)) dB > limit $(limits.max_abs_mag_err_db) dB",
            worst_max_err,
            limits.max_abs_mag_err_db,
        ))
    end
    if weighted_rms > limits.max_rms_mag_err_db
        push!(diags, ValidationDiagnostic(
            "MAG_RMS_ERROR_EXCEEDED",
            DIAG_ERROR,
            "Closed-loop RMS error $(round(weighted_rms; digits=3)) dB > limit $(limits.max_rms_mag_err_db) dB",
            weighted_rms,
            limits.max_rms_mag_err_db,
        ))
    end
    if weighted_erb_rms > limits.max_erb_rms_err_db
        push!(diags, ValidationDiagnostic(
            "MAG_ERB_RMS_EXCEEDED",
            DIAG_ERROR,
            "Closed-loop ERB RMS error $(round(weighted_erb_rms; digits=3)) dB > limit $(limits.max_erb_rms_err_db) dB",
            weighted_erb_rms,
            limits.max_erb_rms_err_db,
        ))
    end
    if gd_max_ms > limits.max_group_delay_ms
        push!(diags, ValidationDiagnostic(
            "GROUP_DELAY_EXCEEDED",
            DIAG_ERROR,
            "In-band max group delay $(round(gd_max_ms; digits=3)) ms > limit $(limits.max_group_delay_ms) ms",
            gd_max_ms,
            limits.max_group_delay_ms,
        ))
    end
    if time_audit.pre_ringing_db > limits.max_preringing_db
        push!(diags, ValidationDiagnostic(
            "PRERINGING_EXCEEDED",
            DIAG_ERROR,
            "Pre-ringing energy $(round(time_audit.pre_ringing_db; digits=2)) dB > limit $(limits.max_preringing_db) dB",
            time_audit.pre_ringing_db,
            limits.max_preringing_db,
        ))
    end
    if limits.max_preringing_peak_db !== nothing && time_audit.pre_ringing_peak_db > limits.max_preringing_peak_db
        push!(diags, ValidationDiagnostic(
            "PRERINGING_PEAK_EXCEEDED", DIAG_ERROR,
            "Pre-ringing peak $(round(time_audit.pre_ringing_peak_db; digits=2)) dB > limit $(limits.max_preringing_peak_db) dB",
            time_audit.pre_ringing_peak_db, limits.max_preringing_peak_db))
    end
    if tp_dbtp > limits.max_true_peak_dbtp
        push!(diags, ValidationDiagnostic(
            "TRUE_PEAK_EXCEEDED",
            DIAG_ERROR,
            "4x True Peak $(round(tp_dbtp; digits=2)) dBTP > limit $(limits.max_true_peak_dbtp) dBTP",
            tp_dbtp,
            limits.max_true_peak_dbtp,
        ))
    end
    if limits.require_minimum_phase && sc.status ∉ (:strictly_minimum_phase, :argument_principle_minphase)
        push!(diags, ValidationDiagnostic(
            "MINIMUM_PHASE_NOT_CERTIFIED",
            DIAG_ERROR,
            "Schur-Cohn $(sc.bits)-bit status is $(sc.status) (max |k_m| = $(round(sc.max_reflection_coeff; digits=6)))",
            sc.max_reflection_coeff,
            1.0,
        ))
    end
    if headroom_db < limits.min_headroom_db
        push!(diags, ValidationDiagnostic(
            "LOW_L1_HEADROOM",
            DIAG_WARN,
            "Worst-case L1 headroom $(round(headroom_db; digits=2)) dB < warning threshold $(limits.min_headroom_db) dB",
            headroom_db,
            limits.min_headroom_db,
        ))
    end

    has_err = any(d -> d.severity == DIAG_ERROR, diags)
    has_warn = any(d -> d.severity == DIAG_WARN, diags)
    status = has_err ? VALIDATION_FAIL : (has_warn ? VALIDATION_WARN : VALIDATION_PASS)

    return PlantValidationReport(
        status,
        obs_results,
        worst_max_err,
        weighted_rms,
        weighted_erb_rms,
        time_audit,
        phase_audit,
        impl_audit,
        diags,
        phase_frame,
    )
end

end # module PlantValidation
