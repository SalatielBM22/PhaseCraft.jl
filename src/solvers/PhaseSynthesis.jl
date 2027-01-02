# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Phase-Class Synthesis Engines (Kolmogorov, Purely Real DHCT/DHT, Mixed Kirkeby, Apodizing, Unified Dispatcher)

"""
    synthesize_minphase_kolmogorov(mag_rfft, ws, N; mag_floor=1e-12) -> Vector{Float64}

Problem A: Real minimum-phase FIR synthesis via Kolmogorov spectral factorization
on `FFTL.jl` (`threads=1`) with strict positive floor `mag_floor > 0` and zero DC normalization.
"""
function synthesize_minphase_kolmogorov(
    mag_rfft::AbstractVector{Float64},
    ws::SpectralWorkspace,
    N::Int;
    mag_floor::Float64=1e-12,
)::Vector{Float64}
    M = ws.n_fft
    half = M >> 1
    @inbounds for k in 1:(ws.n_rfft)
        ws.spec_buf[k] = ComplexF64(log(max(mag_rfft[k], mag_floor)), 0.0)
    end
    irfft!(ws.real_buf, ws, ws.spec_buf)
    @inbounds begin
        ws.real_buf2[1] = ws.real_buf[1]
        for k in 2:half
            ws.real_buf2[k] = 2.0 * ws.real_buf[k]
        end
        ws.real_buf2[half + 1] = ws.real_buf[half + 1]
        for k in (half + 2):M
            ws.real_buf2[k] = 0.0
        end
    end
    rfft!(ws.spec_buf, ws, ws.real_buf2)
    @inbounds for k in 1:(ws.n_rfft)
        ws.spec_buf2[k] = exp(ws.spec_buf[k])
    end
    irfft!(ws.real_buf, ws, ws.spec_buf2)
    h = Vector{Float64}(undef, N)
    @inbounds for i in 1:N
        h[i] = ws.real_buf[i]
    end
    return h
end

"""
    minphase_response(H, ws) -> Vector{ComplexF64}

Discrete minimum-phase spectrum with the magnitude of `H` (Kolmogorov factorization on the `ws` grid).
"""
minphase_response(H::AbstractVector{ComplexF64}, ws::SpectralWorkspace)::Vector{ComplexF64} =
    eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, synthesize_minphase_kolmogorov(abs.(H), ws, ws.n_fft))

"""
    synthesize_minphase_dhct(mag_rfft, ws, N; mag_floor=1e-12) -> Vector{Float64}

Problem A: Purely real minimum-phase FIR synthesis via Bracewell's Discrete Hartley / Cosine Transform
using `FFTL.plan_r2r(..., FFTL.DHT; threads=1)` with zero complex arithmetic.
"""
function synthesize_minphase_dhct(
    mag_rfft::AbstractVector{Float64},
    ws::SpectralWorkspace,
    N::Int;
    mag_floor::Float64=1e-12,
)::Vector{Float64}
    M = ws.n_fft
    half = M >> 1
    inv_M = 1.0 / Float64(M)

    @inbounds begin
        ws.real_buf[1] = log(max(mag_rfft[1], mag_floor))
        ws.real_buf[half + 1] = log(max(mag_rfft[half + 1], mag_floor))
        for k in 2:half
            v = log(max(mag_rfft[k], mag_floor))
            ws.real_buf[k] = v
            ws.real_buf[M - k + 2] = v
        end
    end

    dht!(ws.dht_buf, ws, ws.real_buf)

    @inbounds begin
        ws.real_buf2[1] = ws.dht_buf[1] * inv_M
        for k in 2:half
            ws.real_buf2[k] = 2.0 * ws.dht_buf[k] * inv_M
        end
        ws.real_buf2[half + 1] = ws.dht_buf[half + 1] * inv_M
        for k in (half + 2):M
            ws.real_buf2[k] = 0.0
        end
    end

    dht!(ws.dht_buf, ws, ws.real_buf2)

    @inbounds begin
        ws.real_buf[1] = exp(ws.dht_buf[1])
        ws.real_buf[half + 1] = exp(ws.dht_buf[half + 1])
        for k in 2:half
            km = M - k + 2
            xh_p = ws.dht_buf[k]
            xh_m = ws.dht_buf[km]
            re_log = 0.5 * (xh_p + xh_m)
            phi = -0.5 * (xh_p - xh_m)
            amp = exp(re_log)
            s, c = sincos(phi)
            ws.real_buf[k] = amp * (c - s)
            ws.real_buf[km] = amp * (c + s)
        end
    end

    dht!(ws.dht_buf, ws, ws.real_buf)
    h = Vector{Float64}(undef, N)
    @inbounds for i in 1:N
        h[i] = ws.dht_buf[i] * inv_M
    end
    return h
end

"""
    synthesize_mixed_kirkeby(mag_rfft, excess_phase_rfft, ws, N; excess_weight=0.5, kaiser_beta=5.5) -> Vector{Float64}

Mixed-phase perceptual FIR (Kirkeby regularized excess-phase inversion + asymmetric temporal envelope).
"""
function synthesize_mixed_kirkeby(
    mag_rfft::AbstractVector{Float64},
    excess_phase_rfft::AbstractVector{Float64},
    ws::SpectralWorkspace,
    N::Int;
    excess_weight::Float64=0.5,
    kaiser_beta::Float64=5.5,
    mag_floor::Float64=1e-12,
)::Vector{Float64}
    M = ws.n_fft
    half = M >> 1
    @inbounds for k in 1:(ws.n_rfft)
        ws.spec_buf[k] = ComplexF64(log(max(mag_rfft[k], mag_floor)), 0.0)
    end
    irfft!(ws.real_buf, ws, ws.spec_buf)
    @inbounds begin
        ws.real_buf2[1] = ws.real_buf[1]
        for k in 2:half
            ws.real_buf2[k] = 2.0 * ws.real_buf[k]
        end
        ws.real_buf2[half + 1] = ws.real_buf[half + 1]
        for k in (half + 2):M
            ws.real_buf2[k] = 0.0
        end
    end
    rfft!(ws.spec_buf, ws, ws.real_buf2)

    pre_delay = max(1, round(Int, 0.15 * (N - 1) * clamp(excess_weight, 0.0, 1.0)))
    @inbounds for k in 1:(ws.n_rfft)
        w = 2π * (k - 1) / M
        phi_min = imag(ws.spec_buf[k])
        phi_ex = -excess_weight * excess_phase_rfft[k]
        phi_tot = phi_min + phi_ex - w * pre_delay
        amp = exp(real(ws.spec_buf[k]))
        ws.spec_buf2[k] = (k == 1 || k == ws.n_rfft) ? ComplexF64(amp * cos(phi_tot), 0.0) : amp * cis(phi_tot)
    end
    irfft!(ws.real_buf, ws, ws.spec_buf2)

    win = kaiser_window(N, kaiser_beta)
    h = Vector{Float64}(undef, N)
    @inbounds for i in 1:N
        w_env = i <= pre_delay ? (0.5 * (1.0 - cos(π * (i - 1) / max(pre_delay, 1)))) :
                                 win[min(N, (N >> 1) + 1 + round(Int, (i - pre_delay) * ((N >> 1) / max(N - pre_delay, 1))))]
        h[i] = ws.real_buf[i] * w_env
    end
    return h
end

"""
    synthesize_apodizing(mag_rfft, ws, N; alpha=0.2, kaiser_beta=6.0, mag_floor=1e-12) -> Vector{Float64}

Original intermediate-phase blend (see `TfsAndApodizing.jl` for the PD-lifted
minimum-phase apodizing formulation with the lifting of Olivier & Barnard 2022): continuous
interpolation `alpha in [0, 1]` between minimum phase (`alpha = 0`) and linear phase (`alpha = 1`).
"""
function synthesize_apodizing(
    mag_rfft::AbstractVector{Float64},
    ws::SpectralWorkspace,
    N::Int;
    alpha::Float64=0.2,
    kaiser_beta::Float64=6.0,
    mag_floor::Float64=1e-12,
)::Vector{Float64}
    a = clamp(alpha, 0.0, 1.0)
    M = ws.n_fft
    half = M >> 1
    @inbounds for k in 1:(ws.n_rfft)
        ws.spec_buf[k] = ComplexF64(log(max(mag_rfft[k], mag_floor)), 0.0)
    end
    irfft!(ws.real_buf, ws, ws.spec_buf)
    @inbounds begin
        ws.real_buf2[1] = ws.real_buf[1]
        for k in 2:half
            ws.real_buf2[k] = 2.0 * ws.real_buf[k]
        end
        ws.real_buf2[half + 1] = ws.real_buf[half + 1]
        for k in (half + 2):M
            ws.real_buf2[k] = 0.0
        end
    end
    rfft!(ws.spec_buf, ws, ws.real_buf2)

    delay_lin = 0.5 * (N - 1)
    @inbounds for k in 1:(ws.n_rfft)
        w = 2π * (k - 1) / M
        phi_min = imag(ws.spec_buf[k])
        phi_lin = -w * delay_lin
        phi = (1.0 - a) * phi_min + a * phi_lin
        amp = exp(real(ws.spec_buf[k]))
        ws.spec_buf2[k] = (k == 1 || k == ws.n_rfft) ? ComplexF64(amp * cos(phi), 0.0) : amp * cis(phi)
    end
    irfft!(ws.real_buf, ws, ws.spec_buf2)

    # The window is centred on the pulse, which the delay of the minimum phase puts later than `a * delay_lin`
    peak_idx = argmax(i -> abs(ws.real_buf[i]), 1:N)
    left_len = peak_idx - 1
    right_len = N - peak_idx
    w_left = left_len > 0 ? kaiser_window(2 * left_len + 1, kaiser_beta) : Float64[]
    w_right = right_len > 0 ? kaiser_window(2 * right_len + 1, kaiser_beta) : Float64[]
    h = Vector{Float64}(undef, N)
    @inbounds for i in 1:N
        # A minimum phase starts at full height, so the fade before the peak grows with the linear part of the phase
        wi = i < peak_idx ? w_left[i]^a : (i == peak_idx ? 1.0 : w_right[right_len + 1 + (i - peak_idx)])
        h[i] = ws.real_buf[i] * wi
    end
    return h
end

"""
    synthesize_fir(spec, ws, phase_class, N; ...) -> SynthesisResult

Unified dispatcher across all 5 phase classes using `FFTL.jl` and `FIRDesignSpec`.
"""
function synthesize_fir(
    spec::FIRDesignSpec,
    ws::SpectralWorkspace,
    phase_class::PhaseClass,
    N::Int;
    smoothing_fraction::Union{Nothing, Float64}=nothing,
    beta_scale::Float64=1.0,
    phase_alpha::Float64=0.2,
    kaiser_beta::Float64=6.0,
    hf_rolloff_db::Float64=0.0,
    use_wls_qr::Bool=false,
    irls_iters::Int=0,
)::SynthesisResult
    grid = build_target_grid(
        spec,
        ws;
        smoothing_fraction=smoothing_fraction,
        beta_scale=beta_scale,
        hf_rolloff_db=hf_rolloff_db,
    )

    h = if phase_class == PHASE_LINEAR
        if use_wls_qr && N <= 255
            stride = max(1, length(grid.freqs) ÷ (4 * N))
            idx = 1:stride:length(grid.freqs)
            c = spec.constraints
            f, D = grid.freqs[idx], grid.eq_mag_lin[idx]
            in_band = Bool[c.band_low_hz <= fi <= c.band_high_hz for fi in f]
            w_erb = compute_erb_weights(f, c.band_low_hz, c.band_high_hz)
            s_in = sum(w_erb[in_band]; init=0.0)
            # Mean in-band ERB weight 1 (sum-normalized ERB gave ~1/K), out of band 20x lighter; no grid point in
            # band -> uniform weights. Relative 1/D^2 weights degraded the ERB error by 0-0.3 dB on Kirkeby targets.
            w_tot = s_in > 0.0 ? Float64[in_band[j] ? w_erb[j] * count(in_band) / s_in : 0.05 for j in eachindex(f)] :
                ones(Float64, length(f))
            synthesize_linear_wls_qr(f, D, w_tot, c.fs_hz, N; irls_iters=irls_iters)
        else
            synthesize_linear_windowed(grid.eq_mag_lin, ws, N; window_type=:kaiser, kaiser_beta=kaiser_beta)
        end
    elseif phase_class == PHASE_MINIMUM_KOLMOGOROV
        synthesize_minphase_kolmogorov(grid.eq_mag_lin, ws, N)
    elseif phase_class == PHASE_MINIMUM_DHCT
        synthesize_minphase_dhct(grid.eq_mag_lin, ws, N)
    elseif phase_class == PHASE_MIXED_KIRKEBY
        ex_phase = if spec.measured.phase_rad !== nothing
            ph_raw = spec.measured.phase_rad
            ph_unw = similar(ph_raw)
            ph_unw[1] = ph_raw[1]
            off = 0.0
            @inbounds for i in 2:length(ph_raw)
                d = ph_raw[i] - ph_raw[i - 1]
                d > π ? (off -= 2π) : (d < -π && (off += 2π))
                ph_unw[i] = ph_raw[i] + off
            end
            phi_meas = makima_interp(spec.measured.freqs_hz, ph_unw, grid.freqs)
            meas_db = makima_interp(spec.measured.freqs_hz, spec.measured.mag_db, grid.freqs)
            M = ws.n_fft; half = M >> 1
            @inbounds for k in 1:(ws.n_rfft)
                ws.spec_buf[k] = ComplexF64((log(10.0) / 20.0) * max(meas_db[k], -240.0), 0.0)
            end
            irfft!(ws.real_buf, ws, ws.spec_buf)
            @inbounds begin
                ws.real_buf2[1] = ws.real_buf[1]
                for k in 2:half; ws.real_buf2[k] = 2.0 * ws.real_buf[k]; end
                ws.real_buf2[half + 1] = ws.real_buf[half + 1]
                for k in (half + 2):M; ws.real_buf2[k] = 0.0; end
            end
            rfft!(ws.spec_buf, ws, ws.real_buf2)
            phi_ex = Float64[phi_meas[k] - imag(ws.spec_buf[k]) for k in 1:(ws.n_rfft)]
            # Remove linear bulk delay (least-squares slope over design band) so only dispersion is inverted.
            c = spec.constraints
            num_s = 0.0; den_s = 0.0
            @inbounds for k in 1:(ws.n_rfft)
                if c.band_low_hz <= grid.freqs[k] <= c.band_high_hz
                    wk = 2π * grid.freqs[k] / c.fs_hz
                    num_s += wk * phi_ex[k]
                    den_s += wk * wk
                end
            end
            d_bulk = den_s > 0.0 ? num_s / den_s : 0.0
            @inbounds for k in 1:(ws.n_rfft)
                phi_ex[k] -= d_bulk * (2π * grid.freqs[k] / c.fs_hz)
            end
            phi_ex[1] = 0.0; phi_ex[end] = 0.0
            phi_ex
        else
            zeros(Float64, length(grid.freqs))
        end
        synthesize_mixed_kirkeby(
            grid.eq_mag_lin,
            ex_phase,
            ws,
            N;
            excess_weight=clamp(phase_alpha, 0.0, 0.6),
            kaiser_beta=kaiser_beta,
        )
    else # PHASE_APODIZING
        synthesize_apodizing(grid.eq_mag_lin, ws, N; alpha=phase_alpha, kaiser_beta=kaiser_beta)
    end

    headroom_lin = 10.0^(-spec.eq_policy.headroom_db / 20.0)
    eval_freq_response!(ws.spec_buf, ws, h)
    max_mag = 0.0
    @inbounds for k in 1:(ws.n_rfft)
        m = abs(ws.spec_buf[k])
        if m > max_mag
            max_mag = m
        end
    end
    if max_mag > headroom_lin && max_mag > 0.0
        scale = headroom_lin / max_mag
        h .*= scale
    end

    method_name = string(phase_class) * (phase_class == PHASE_LINEAR && use_wls_qr ? "_WLS_QR" : "")
    return SynthesisResult(h, phase_class, length(h), spec.constraints.fs_hz, method_name)
end
