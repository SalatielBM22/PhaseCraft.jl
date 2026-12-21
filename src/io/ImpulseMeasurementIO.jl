# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# WAV impulse-response import, quasi-anechoic gating, and Keele (1974) near-field/far-field splicing.
# Included and re-exported by AcousticImporters.

"""Detected direct-sound peak of a measured impulse response."""
struct IRPeakInfo
    peak_index::Int
    peak_time_ms::Float64
    fractional_index::Float64
    peak_value::Float64
    polarity::Int
end

"""Metrology report for an asymmetric raised-cosine quasi-anechoic time gate."""
struct QuasiAnechoicGateReport
    gate_left_ms::Float64
    gate_right_ms::Float64
    left_taper_frac::Float64
    right_taper_frac::Float64
    t_gate_ms::Float64
    f_min_valid_hz::Float64
    window_samples::Int
    energy_retained_ratio::Float64
end

"""Loaded WAV impulse response, optional quasi-anechoic gate, and resulting `MeasurementRecord`."""
struct GatedImpulseRecord
    record::MeasurementRecord
    fs_hz::Float64
    raw_ir::Vector{Float64}
    gated_ir::Vector{Float64}
    window::Vector{Float64}
    peak::IRPeakInfo
    gate::Union{Nothing, QuasiAnechoicGateReport}
end

"""
    detect_ir_peak(ir, fs_hz) -> IRPeakInfo

Locate the direct-sound peak sample with 3-point parabolic fractional refinement (fail-closed).
"""
function detect_ir_peak(ir::AbstractVector{<:Real}, fs_hz::Real)::IRPeakInfo
    fs = Float64(fs_hz)
    (!isempty(ir) && isfinite(fs) && fs > 0.0 && all(isfinite, ir)) ||
        throw(ArgumentError("detect_ir_peak requires non-empty finite ir and finite fs_hz > 0"))
    h = Float64[Float64(v) for v in ir]
    p = argmax(abs.(h))
    pv = h[p]
    abs(pv) > 0.0 || throw(ArgumentError("detect_ir_peak: impulse response is identically zero"))
    frac = Float64(p)
    if 1 < p < length(h)
        ym, y0, yp = h[p - 1], h[p], h[p + 1]
        denom = ym - 2.0 * y0 + yp
        abs(denom) > 1e-30 && (frac = Float64(p) + clamp(0.5 * (ym - yp) / denom, -0.5, 0.5))
    end
    return IRPeakInfo(p, (p - 1) * 1000.0 / fs, frac, pv, pv >= 0.0 ? 1 : -1)
end

"""
    apply_quasi_anechoic_gate(ir, fs_hz, peak_index; gate_left_ms=2.0, gate_right_ms=5.0,
                              left_taper_frac=0.25, right_taper_frac=0.25) -> (gated_ir, window, report)

Apply an asymmetric raised-cosine quasi-anechoic window around `peak_index` ending strictly at
`peak_index + round(Int, gate_right_ms * fs_hz / 1000)`, imposing `f_min_valid_hz = 1000 / gate_right_ms`.
"""
function apply_quasi_anechoic_gate(
    ir::AbstractVector{<:Real}, fs_hz::Real, peak_index::Int;
    gate_left_ms::Real=2.0, gate_right_ms::Real=5.0,
    left_taper_frac::Real=0.25, right_taper_frac::Real=0.25,
)::Tuple{Vector{Float64}, Vector{Float64}, QuasiAnechoicGateReport}
    fs, gl, gr = Float64(fs_hz), Float64(gate_left_ms), Float64(gate_right_ms)
    ltf, rtf = Float64(left_taper_frac), Float64(right_taper_frac)
    (!isempty(ir) && all(isfinite, ir) && isfinite(fs) && fs > 0.0 && 1 <= peak_index <= length(ir)) ||
        throw(ArgumentError("apply_quasi_anechoic_gate: invalid ir, fs_hz, or peak_index"))
    (isfinite(gl) && gl >= 0.0 && isfinite(gr) && gr > 0.0 && 0.0 <= ltf <= 1.0 && 0.0 <= rtf <= 1.0) ||
        throw(ArgumentError("require gate_left_ms >= 0, gate_right_ms > 0 and taper fractions in [0, 1]"))

    h = Float64[Float64(v) for v in ir]
    N = length(h)
    n_left, n_right = round(Int, gl * fs / 1000.0), round(Int, gr * fs / 1000.0)
    i_start, i_end = max(1, peak_index - n_left), min(N, peak_index + n_right)
    l_taper = min(round(Int, ltf * n_left), max(0, peak_index - i_start))
    r_taper = min(round(Int, rtf * n_right), max(0, i_end - peak_index))
    l_plat, r_plat = i_start + l_taper, i_end - r_taper

    w = zeros(Float64, N)
    @inbounds for i in i_start:i_end
        w[i] = (i < l_plat && l_taper > 0) ? 0.5 * (1.0 - cos(π * (i - i_start) / l_taper)) :
               (i > r_plat && r_taper > 0) ? 0.5 * (1.0 + cos(π * (i - r_plat) / r_taper)) : 1.0
    end
    w[peak_index] = 1.0
    i_end > peak_index && r_taper > 0 && (w[i_end] = 0.0)
    gated = h .* w
    e_raw = sum(abs2, h)
    actual_right_ms = Float64(i_end - peak_index) * 1000.0 / fs
    t_gate_eff = max(actual_right_ms, 1000.0 / fs)
    rep = QuasiAnechoicGateReport(gl, gr, ltf, rtf, t_gate_eff, 1000.0 / t_gate_eff, count(>(0.0), w), e_raw > 0.0 ? sum(abs2, gated) / e_raw : 0.0)
    return (gated, w, rep)
end

"""
    load_wav_measurement(path; channel=1, gate_left_ms=nothing, gate_right_ms=nothing,
                         left_taper_frac=0.25, right_taper_frac=0.25, align_to_peak=true,
                         n_fft=0, f_min_hz=nothing, f_max_hz=nothing) -> GatedImpulseRecord

Load a measured impulse response from `.wav`, optionally apply a quasi-anechoic gate, circularly align
the direct peak to `t = 0` when `align_to_peak=true`, and evaluate its FFTL frequency response.
"""
function load_wav_measurement(
    path::AbstractString; channel::Int=1, gate_left_ms::Union{Nothing, Real}=nothing,
    gate_right_ms::Union{Nothing, Real}=nothing, left_taper_frac::Real=0.25, right_taper_frac::Real=0.25,
    align_to_peak::Bool=true, n_fft::Int=0, f_min_hz::Union{Nothing, Real}=nothing, f_max_hz::Union{Nothing, Real}=nothing,
)::GatedImpulseRecord
    isfile(path) || throw(ArgumentError("WAV measurement file not found: $path"))
    samples, fs_raw = WAV.wavread(path)
    fs = Float64(fs_raw)
    n_ch = ndims(samples) == 1 ? 1 : size(samples, 2)
    (1 <= channel <= n_ch) || throw(ArgumentError("WAV channel $channel out of range 1:$n_ch"))
    raw_ir = ndims(samples) == 1 ? Float64.(samples) : Float64.(vec(samples[:, channel]))
    pk = detect_ir_peak(raw_ir, fs)

    gated_ir, win, greport = if gate_left_ms !== nothing || gate_right_ms !== nothing
        apply_quasi_anechoic_gate(raw_ir, fs, pk.peak_index;
            gate_left_ms=gate_left_ms === nothing ? 2.0 : Float64(gate_left_ms),
            gate_right_ms=gate_right_ms === nothing ? 5.0 : Float64(gate_right_ms),
            left_taper_frac=left_taper_frac, right_taper_frac=right_taper_frac)
    else
        (copy(raw_ir), ones(Float64, length(raw_ir)), nothing)
    end

    n_fft_eff = n_fft > 0 ? next_pow2(max(n_fft, length(gated_ir), 64)) : next_pow2(max(length(gated_ir), 4096))
    ws = SpectralWorkspace(n_fft_eff)
    buf = zeros(Float64, n_fft_eff)
    buf[1:length(gated_ir)] .= gated_ir
    align_to_peak && pk.peak_index > 1 && (buf = circshift(buf, -(pk.peak_index - 1)))
    H = eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, buf)

    f_lo = f_min_hz === nothing ? (fs / n_fft_eff) : Float64(f_min_hz)
    f_hi = f_max_hz === nothing ? (0.49 * fs) : min(Float64(f_max_hz), 0.5 * fs)
    (isfinite(f_lo) && isfinite(f_hi) && 0.0 < f_lo < f_hi) || throw(ArgumentError("Invalid frequency range [$f_lo, $f_hi]"))

    freqs, mags, phases = Float64[], Float64[], Float64[]
    @inbounds for k in 2:(ws.n_rfft)
        fk = (k - 1) * fs / n_fft_eff
        if f_lo <= fk <= f_hi
            push!(freqs, fk); push!(mags, 20.0 * log10(max(abs(H[k]), 1e-12))); push!(phases, angle(H[k]))
        end
    end
    length(freqs) >= 2 || throw(ArgumentError("Fewer than 2 FFT bins inside [$f_lo, $f_hi] Hz"))

    meta = Dict{String, String}(
        "source_path" => String(path), "fs_hz" => string(fs), "channel" => string(channel),
        "n_fft" => string(n_fft_eff), "peak_index" => string(pk.peak_index), "polarity" => string(pk.polarity),
    )
    align_to_peak && (meta["bulk_delay_ms"] = string(pk.peak_time_ms))
    if greport !== nothing
        meta["t_gate_ms"] = string(greport.t_gate_ms)
        meta["f_min_valid_hz"] = string(greport.f_min_valid_hz)
    end
    return GatedImpulseRecord(MeasurementRecord(FrequencyResponse(freqs, mags, phases), nothing, :wav_ir, :rad, meta),
        fs, raw_ir, gated_ir, win, pk, greport)
end

function _interp_complex_logf(fr::FrequencyResponse, fq::Vector{Float64})::Tuple{Vector{Float64}, Union{Nothing, Vector{ComplexF64}}}
    fx, lx = fr.freqs_hz, log.(fr.freqs_hz)
    mag_db = Vector{Float64}(undef, length(fq))
    has_ph = fr.phase_rad !== nothing
    u_ph = has_ph ? cis.(fr.phase_rad) : ComplexF64[]
    ph_out = has_ph ? Vector{ComplexF64}(undef, length(fq)) : nothing
    @inbounds for i in eachindex(fq)
        f = fq[i]
        if f <= fx[1]
            mag_db[i] = fr.mag_db[1]; has_ph && (ph_out[i] = u_ph[1])
        elseif f >= fx[end]
            mag_db[i] = fr.mag_db[end]; has_ph && (ph_out[i] = u_ph[end])
        else
            k = searchsortedlast(fx, f)
            t = (log(f) - lx[k]) / max(lx[k + 1] - lx[k], 1e-30)
            mag_db[i] = (1.0 - t) * fr.mag_db[k] + t * fr.mag_db[k + 1]
            if has_ph
                z = (1.0 - t) * u_ph[k] + t * u_ph[k + 1]
                ph_out[i] = abs(z) > 0.0 ? z / abs(z) : u_ph[k]
            end
        end
    end
    return (mag_db, ph_out)
end

"""
    splice_nearfield_farfield(nearfield_cone, farfield_gated, splice_hz; nearfield_port=nothing,
                              cone_area_cm2=nothing, port_area_cm2=nothing, transition_oct=0.25) -> MeasurementRecord

Keele (1974) near-field/far-field acoustic splice: sums the complex port response scaled by
`sqrt(S_port / S_d)`, rejects `splice_hz < f_min_valid_hz`, aligns level at `splice_hz`, and
blends smoothly via a log-frequency raised cosine over `transition_oct` octaves.
Note: when phase is present, the far-field phase is blended as provided (caller should align
bulk delay prior to splicing if acoustic path-length phase offset is non-zero).
"""
function splice_nearfield_farfield(
    nearfield_cone::MeasurementRecord, farfield_gated::MeasurementRecord, splice_hz::Real;
    nearfield_port::Union{Nothing, MeasurementRecord}=nothing, cone_area_cm2::Union{Nothing, Real}=nothing,
    port_area_cm2::Union{Nothing, Real}=nothing, transition_oct::Real=0.25,
)::MeasurementRecord
    fspl, toct = Float64(splice_hz), Float64(transition_oct)
    (isfinite(fspl) && fspl > 0.0 && isfinite(toct) && toct > 0.0) ||
        throw(ArgumentError("splice_hz and transition_oct must be finite and positive"))
    if haskey(farfield_gated.metadata, "f_min_valid_hz")
        fmin_valid = tryparse(Float64, farfield_gated.metadata["f_min_valid_hz"])
        fmin_valid !== nothing && fspl < fmin_valid - 1e-9 &&
            throw(ArgumentError("splice_hz ($fspl Hz) < far-field gate validity floor f_min_valid_hz ($fmin_valid Hz)"))
    end

    port_scale = 0.0
    if nearfield_port !== nothing
        (cone_area_cm2 !== nothing && port_area_cm2 !== nothing) ||
            throw(ArgumentError("nearfield_port requires both cone_area_cm2 and port_area_cm2"))
        sd, sp = Float64(cone_area_cm2), Float64(port_area_cm2)
        (isfinite(sd) && sd > 0.0 && isfinite(sp) && sp > 0.0) ||
            throw(ArgumentError("cone_area_cm2 and port_area_cm2 must be finite and > 0"))
        port_scale = sqrt(sp / sd)
    end

    f_lo = min(nearfield_cone.response.freqs_hz[1], farfield_gated.response.freqs_hz[1])
    f_hi = farfield_gated.response.freqs_hz[end]
    grid = sort!(unique!(vcat(
        filter(f -> f_lo <= f <= fspl * 2.0^(0.5 * toct), nearfield_cone.response.freqs_hz),
        filter(f -> fspl * 2.0^(-0.5 * toct) <= f <= f_hi, farfield_gated.response.freqs_hz),
        exp.(range(log(max(f_lo, 1.0)), log(f_hi); length=512)),
    )))
    nf_db, nf_ph = _interp_complex_logf(nearfield_cone.response, grid)
    ff_db, ff_ph = _interp_complex_logf(farfield_gated.response, grid)

    if nearfield_port !== nothing
        p_db, p_ph = _interp_complex_logf(nearfield_port.response, grid)
        for i in eachindex(grid)
            zt = 10.0^(nf_db[i] / 20.0) * (nf_ph === nothing ? one(ComplexF64) : nf_ph[i]) +
                 port_scale * 10.0^(p_db[i] / 20.0) * (p_ph === nothing ? one(ComplexF64) : p_ph[i])
            nf_db[i] = 20.0 * log10(max(abs(zt), 1e-12))
            nf_ph !== nothing && (nf_ph[i] = abs(zt) > 0.0 ? zt / abs(zt) : one(ComplexF64))
        end
    end

    ref_idxs = findall(f -> fspl * 2.0^(-0.1) <= f <= fspl * 2.0^(0.1), grid)
    isempty(ref_idxs) && (ref_idxs = [argmin(abs.(grid .- fspl))])
    offset_db = sum(ff_db[i] - nf_db[i] for i in ref_idxs) / length(ref_idxs)
    nf_db .+= offset_db

    half_oct = 0.5 * toct
    out_db = Vector{Float64}(undef, length(grid))
    has_ph = nf_ph !== nothing && ff_ph !== nothing
    out_ph = has_ph ? Vector{Float64}(undef, length(grid)) : nothing
    @inbounds for i in eachindex(grid)
        d_oct = log2(grid[i] / fspl)
        w_ff = d_oct <= -half_oct ? 0.0 : d_oct >= half_oct ? 1.0 : 0.5 * (1.0 - cos(π * (d_oct + half_oct) / toct))
        out_db[i] = (1.0 - w_ff) * nf_db[i] + w_ff * ff_db[i]
        if has_ph
            z = (1.0 - w_ff) * nf_ph[i] + w_ff * ff_ph[i]
            out_ph[i] = angle(abs(z) > 0.0 ? z : ff_ph[i])
        end
    end

    meta = copy(farfield_gated.metadata)
    meta["splice_hz"] = string(fspl)
    meta["splice_offset_db"] = string(offset_db)
    nearfield_port !== nothing && (meta["keele_port_scale"] = string(port_scale))
    return MeasurementRecord(FrequencyResponse(grid, out_db, out_ph), nothing, :keele_spliced, has_ph ? :rad : :none, meta)
end
