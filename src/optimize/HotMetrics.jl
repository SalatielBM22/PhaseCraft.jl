# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Zero-Allocation Hot-Loop Metric Kernel & 4x Bandlimited Sinc True Peak Evaluator

"""
    EvalWorkerBuffer

Per-thread pre-allocated evaluation buffers with `FFTL` `threads=1` plans.
Eliminates nested thread oversubscription and hot-loop spectral allocations.
"""
struct EvalWorkerBuffer{W1, W4}
    ws::W1
    ws_4x::W4
    H_buf::Vector{ComplexF64}
    gd_buf::Vector{Float64}
    tp_spec_buf::Vector{ComplexF64}
    tp_time_buf::Vector{Float64}
    metrics_buf::Vector{Float64}
end

function EvalWorkerBuffer(n_fft::Int, n_fft_tp::Int)
    ws = SpectralWorkspace(n_fft)
    ws_4x = SpectralWorkspace(n_fft_tp)
    return EvalWorkerBuffer(
        ws,
        ws_4x,
        zeros(ComplexF64, ws.n_rfft),
        zeros(Float64, ws.n_rfft),
        zeros(ComplexF64, ws_4x.n_rfft),
        zeros(Float64, ws_4x.n_fft),
        zeros(Float64, 6),
    )
end

"""
    compute_metrics_hot!(out_metrics, H_spec, gd_samples, h_taps, meas_db, targ_db, erb_weights, band_mask, stop_mask, fs_hz)

Zero-allocation hot-loop metric kernel (static `AllocCheck.@check_allocs` proof in `verify_compute_metrics_hot!`).
Writes 6 metrics into `out_metrics`:
1. `erb_rms_err_db`, 2. `max_band_err_db`, 3. `max_gd_ms`, 4. `preringing_db`,
5. `max_gain_db`, 6. `stopband_atten_db`.
"""
function compute_metrics_hot!(
    out_metrics::Vector{Float64},
    H_spec::Vector{ComplexF64},
    gd_samples::Vector{Float64},
    h_taps::Vector{Float64},
    meas_db::Vector{Float64},
    targ_db::Vector{Float64},
    erb_weights::Vector{Float64},
    band_mask::Vector{Bool},
    stop_mask::Vector{Bool},
    fs_hz::Float64,
)::Nothing
    length(out_metrics) >= 6 || return nothing
    n_bins = min(
        length(H_spec),
        length(gd_samples),
        length(meas_db),
        length(targ_db),
        length(erb_weights),
        length(band_mask),
        length(stop_mask),
    )

    w_sum = 0.0
    offset_num = 0.0
    pb_gain_sum = 0.0
    pb_count = 0
    max_mag2 = 1e-24
    max_gd_samp = 0.0

    @inbounds for k in 1:n_bins
        c = H_spec[k]
        m2 = real(c) * real(c) + imag(c) * imag(c)
        if m2 > max_mag2
            max_mag2 = m2
        end
        m2_safe = ifelse(m2 > 1e-24, m2, 1e-24)
        h_db = 10.0 * @fastmath log10(m2_safe)
        if band_mask[k]
            w = erb_weights[k]
            res_raw = (meas_db[k] + h_db) - targ_db[k]
            offset_num += w * res_raw
            w_sum += w
            pb_gain_sum += h_db
            pb_count += 1
            gd = abs(gd_samples[k])
            if gd > max_gd_samp
                max_gd_samp = gd
            end
        end
    end

    mean_offset = w_sum > 0.0 ? (offset_num / w_sum) : 0.0
    mean_pb_gain = pb_count > 0 ? (pb_gain_sum / Float64(pb_count)) : 0.0

    err2_sum = 0.0
    max_abs_err = 0.0
    max_stop_db = -140.0
    has_stop = false

    @inbounds for k in 1:n_bins
        c = H_spec[k]
        m2 = real(c) * real(c) + imag(c) * imag(c)
        m2_safe = ifelse(m2 > 1e-24, m2, 1e-24)
        h_db = 10.0 * @fastmath log10(m2_safe)
        if band_mask[k]
            w = erb_weights[k]
            e = (meas_db[k] + h_db - mean_offset) - targ_db[k]
            ae = abs(e)
            if ae > max_abs_err
                max_abs_err = ae
            end
            err2_sum += w * e * e
        elseif stop_mask[k]
            has_stop = true
            if h_db > max_stop_db
                max_stop_db = h_db
            end
        end
    end

    erb_rms = w_sum > 0.0 ? (@fastmath sqrt(err2_sum / w_sum)) : 0.0
    max_gd_ms = (max_gd_samp / fs_hz) * 1000.0
    max_gain_db = 10.0 * @fastmath log10(max_mag2)
    stop_atten_db = has_stop ? (mean_pb_gain - max_stop_db) : 140.0

    peak_val = 0.0
    peak_idx = 1
    n_taps = length(h_taps)
    @inbounds for i in 1:n_taps
        a = abs(h_taps[i])
        if a > peak_val
            peak_val = a
            peak_idx = i
        end
    end
    pre_db = -140.0
    if peak_val > 0.0 && peak_idx > 1
        pre_max = 0.0
        n_pre = min(peak_idx - 1, n_taps)
        @inbounds for i in 1:n_pre
            a = abs(h_taps[i])
            if a > pre_max
                pre_max = a
            end
        end
        if pre_max > 0.0
            ratio = pre_max / peak_val
            ratio_safe = ifelse(ratio > 1e-7, ratio, 1e-7)
            pre_db = 20.0 * @fastmath log10(ratio_safe)
        end
    end

    @inbounds begin
        out_metrics[1] = erb_rms
        out_metrics[2] = max_abs_err
        out_metrics[3] = max_gd_ms
        out_metrics[4] = pre_db
        out_metrics[5] = max_gain_db
        out_metrics[6] = stop_atten_db
    end
    return nothing
end

@check_allocs function verify_compute_metrics_hot!(
    out_metrics::Vector{Float64},
    H_spec::Vector{ComplexF64},
    gd_samples::Vector{Float64},
    h_taps::Vector{Float64},
    meas_db::Vector{Float64},
    targ_db::Vector{Float64},
    erb_weights::Vector{Float64},
    band_mask::Vector{Bool},
    stop_mask::Vector{Bool},
    fs_hz::Float64,
)::Nothing
    return compute_metrics_hot!(
        out_metrics, H_spec, gd_samples, h_taps, meas_db, targ_db, erb_weights, band_mask, stop_mask, fs_hz
    )
end

"""
    compute_true_peak_4x_dbtp!(buf::EvalWorkerBuffer, h::AbstractVector{Float64}, max_gain_db::Float64) -> Float64

Compute worst-case 4x oversampled impulse True Peak (dBTP) via ideal 4x FFT zero-padded bandlimited
sinc oversampling using pre-allocated `FFTL` `threads=1` plans (offline bandlimited counterpart to the
4x oversampling floor of ITU-R BS.1770-5 Annex 2; does not substitute the 48-tap Table 2 real-time FIR).
"""
function compute_true_peak_4x_dbtp!(
    buf::EvalWorkerBuffer,
    h::AbstractVector{Float64},
    max_gain_db::Float64,
)::Float64
    ws = buf.ws
    ws4 = buf.ws_4x
    n_r1 = ws.n_rfft
    n_r4 = ws4.n_rfft
    tp_spec = buf.tp_spec_buf
    @inbounds for k in 1:n_r1
        tp_spec[k] = buf.H_buf[k]
    end
    @inbounds tp_spec[n_r1] *= 0.5
    @inbounds for k in (n_r1 + 1):n_r4
        tp_spec[k] = zero(ComplexF64)
    end
    irfft!(buf.tp_time_buf, ws4, tp_spec)
    scale = Float64(ws4.n_fft) / Float64(ws.n_fft)
    pk = 1e-12
    @inbounds for i in 1:(ws4.n_fft)
        a = abs(buf.tp_time_buf[i]) * scale
        if a > pk
            pk = a
        end
    end
    tp_impulse_db = 20.0 * log10(pk)
    return max(tp_impulse_db, max_gain_db)
end
