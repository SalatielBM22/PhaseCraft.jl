# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module HalfBandAndCIC

using LinearAlgebra
using ..FilipRemez: RemezBand, design_filip_remez
using ..Synthesis: synthesize_linear_wls_qr

export HalfBandResult,
    CICSpec,
    CICCompResult,
    design_halfband_vaidyanathan_nguyen,
    cic_exact_width,
    cic_magnitude_response,
    cic_cascade_taps,
    cic_inverse_sinc_target,
    design_cic_compensation_fir

struct HalfBandResult
    taps::Vector{Float64}
    prototype_type2::Vector{Float64}
    n_taps::Int
    wp::Float64
    ws::Float64
    passband_ripple_db::Float64
    stopband_atten_db::Float64
    exact_zero_count::Int
end

"""
    CICSpec(n_stages, rate_change_R, diff_delay_M, input_bits)

Hogenauer (1981) Cascaded Integrator-Comb (CIC) specification.
Strictly preserves `R` = rate change factor and `M` in `{1, 2}` = differential delay.
"""
struct CICSpec
    n_stages::Int
    rate_change_R::Int
    diff_delay_M::Int
    input_bits::Int

    function CICSpec(n_stages::Int, rate_change_R::Int, diff_delay_M::Int=1, input_bits::Int=16)
        n_stages >= 1 || throw(ArgumentError("n_stages must be >= 1"))
        rate_change_R >= 2 || throw(ArgumentError("rate_change_R must be >= 2"))
        diff_delay_M in (1, 2) || throw(ArgumentError("diff_delay_M must be 1 or 2"))
        input_bits >= 2 || throw(ArgumentError("input_bits must be >= 2"))
        return new(n_stages, rate_change_R, diff_delay_M, input_bits)
    end
end

struct CICCompResult
    cic::CICSpec
    cic_exact_width_bits::Int
    taps::Vector{Float64}
    n_taps::Int
    wp_low::Float64
    ws_low::Float64
    cascade_passband_ripple_db::Float64
    cascade_stopband_atten_db::Float64
    method::Symbol
end

function _eval_type1_response(h::AbstractVector{Float64}, w::Float64)::Float64
    N = length(h)
    M = (N - 1) >> 1
    acc = h[M + 1]
    @inbounds for k in 1:M
        acc += 2.0 * h[M + 1 - k] * cos(k * w)
    end
    return acc
end

"""
    design_halfband_vaidyanathan_nguyen(n_taps, wp; precision_bits=0) -> HalfBandResult

Vaidyanathan & Nguyen (1987, IEEE TCAS) exact Half-Band FIR design trick for `n_taps = 4K - 1`:
1. Synthesizes an even-length Type-II prototype `g[n]` of length `2K = (n_taps + 1) / 2` on `[0, 2*wp]`
   with target `1.0` via Filip (2016) Improved Remez.
2. Stretches by 2 to form `H(z) = 0.5 * (z^{-D} + G(z^2))` (`D = 2K - 1`), guaranteeing exact
   `0.0` taps at all even non-zero offsets from center (`~50%` zero taps, zero numerical drift).
"""
function design_halfband_vaidyanathan_nguyen(
    n_taps::Int,
    wp::Float64;
    precision_bits::Int=0,
)::HalfBandResult
    (n_taps >= 3 && mod(n_taps + 1, 4) == 0) ||
        throw(ArgumentError("Half-Band FIR length must satisfy N = 4K - 1 (got $n_taps)"))
    0.0 < wp < 0.5 * π || throw(ArgumentError("Half-Band passband edge wp must lie in (0, pi/2)"))

    K = (n_taps + 1) >> 2
    len_g = 2 * K
    D = 2 * K - 1

    # Single-band Type-II Remez prototype on [0, 2*wp] (target 1.0, weight 1.0)
    g = if K == 1
        Float64[0.5, 0.5]
    else
        res_g = design_filip_remez(
            len_g,
            [RemezBand(0.0, 2.0 * wp, 1.0, 1.0)];
            symmetry=:even,
            precision_bits=precision_bits,
        )
        res_g.taps_f64
    end

    # Exact Vaidyanathan-Nguyen stretch: h[D+1] = 0.5, h[2m-1] = 0.5*g[m], all other even-offset taps = 0.0
    h = zeros(Float64, n_taps)
    h[D + 1] = 0.5
    @inbounds for m in 1:len_g
        h[2 * m - 1] = 0.5 * g[m]
    end

    # Independent dense-grid verification (>= 16N)
    ws = π - wp
    n_dense = max(16 * n_taps, 2048)
    pb_max_dev = 0.0
    sb_max = 0.0
    @inbounds for k in 0:n_dense
        w = π * k / n_dense
        a = abs(_eval_type1_response(h, w))
        if w <= wp
            d = abs(a - 1.0)
            d > pb_max_dev && (pb_max_dev = d)
        elseif w >= ws
            a > sb_max && (sb_max = a)
        end
    end
    pb_ripple_db = 20.0 * log10((1.0 + pb_max_dev) / max(1.0 - pb_max_dev, 1e-12))
    sb_atten_db = -20.0 * log10(max(sb_max, 1e-15))
    n_zeros = count(==(0.0), h)

    return HalfBandResult(h, g, n_taps, wp, ws, pb_ripple_db, sb_atten_db, n_zeros)
end

"""
    cic_exact_width(cic::CICSpec) -> Int

Hogenauer (1981) exact overflow-free internal CIC register width:
`W_cic = W_in + ceil(N_cic * log2(R * M))`.
"""
function cic_exact_width(cic::CICSpec)::Int
    return cic.input_bits + ceil(Int, cic.n_stages * log2(Float64(cic.rate_change_R * cic.diff_delay_M)))
end

"""
    cic_magnitude_response(cic::CICSpec, w_low::Float64) -> Float64

Normalized CIC magnitude response `|H_CIC(w_low)|` at low-rate angular frequency `w_low in [0, pi]`
(with DC gain normalized to `1.0`).
"""
function cic_magnitude_response(cic::CICSpec, w_low::Float64)::Float64
    abs(w_low) < 1e-12 && return 1.0
    R = Float64(cic.rate_change_R)
    M = Float64(cic.diff_delay_M)
    num = sin(0.5 * M * w_low)
    den = R * M * sin(w_low / (2.0 * R))
    abs(den) < 1e-15 && return 1.0
    return abs(num / den)^cic.n_stages
end

"""
    cic_cascade_taps(cic::CICSpec, taps::Vector{Float64}) -> Vector{Float64}

The CIC followed by the low-rate FIR `taps`, written as one FIR at the CIC input rate (noble identity), with the CIC
DC gain normalized to `1.0`. Low-rate frequency `w` is `w / R` here. Fixed-point taps are summed exactly in
`BigFloat(256)`; only the result is rounded to `Float64`.
"""
function cic_cascade_taps(cic::CICSpec, taps::Vector{Float64})::Vector{Float64}
    R, L = cic.rate_change_R, cic.rate_change_R * cic.diff_delay_M
    return setprecision(BigFloat, 256) do
        h = zeros(BigFloat, (length(taps) - 1) * R + 1)
        h[1:R:end] .= taps
        for _ in 1:cic.n_stages # integrator, then comb: a moving sum of L samples
            s = cumsum(vcat(h, zeros(BigFloat, L - 1)))
            h = s .- vcat(zeros(BigFloat, L), s[1:(end - L)])
        end
        Float64.(h ./ BigFloat(L)^cic.n_stages)
    end
end

"""
    cic_inverse_sinc_target(cic::CICSpec, w_low::Float64) -> Float64

Exact low-rate inverse-sinc passband compensation target:
`D_comp(w_low) = (R * M * sin(w_low / (2R)) / sin(M * w_low / 2))^N_cic`.
"""
function cic_inverse_sinc_target(cic::CICSpec, w_low::Float64)::Float64
    mag = cic_magnitude_response(cic, w_low)
    return 1.0 / max(mag, 1e-6)
end

"""
    design_cic_compensation_fir(cic::CICSpec, n_taps, wp_low, ws_low;
                                method=:remez, pb_weight=1.0, sb_weight=1.0,
                                irls_iters=4, precision_bits=0) -> CICCompResult

Synthesize a low-rate Type-I linear-phase inverse-sinc compensation FIR `H_comp(z)` matching
`D_comp(w_low)` over `[0, wp_low]` with stopband `[ws_low, pi]`, and independently certify the
realized `H_CIC * H_comp` cascade on a dense grid (`>= 16N`).
"""
function design_cic_compensation_fir(
    cic::CICSpec,
    n_taps::Int,
    wp_low::Float64,
    ws_low::Float64;
    method::Symbol=:remez,
    pb_weight::Float64=1.0,
    sb_weight::Float64=1.0,
    irls_iters::Int=4,
    precision_bits::Int=0,
)::CICCompResult
    isodd(n_taps) && n_taps >= 5 || throw(ArgumentError("CIC compensation FIR requires odd n_taps >= 5"))
    0.0 < wp_low < ws_low < π || throw(ArgumentError("Require 0 < wp_low < ws_low < pi"))
    # Avoid CIC first spectral null at w_low = 2*pi/M inside passband
    wp_low < 0.95 * (2π / cic.diff_delay_M) ||
        throw(ArgumentError("Passband edge wp_low reaches CIC null at 2*pi/M"))

    h = if method == :remez
        # Weight passband by |H_CIC(w)| so cascade error |H_CIC * H_comp - 1| is equiripple
        pb = RemezBand(
            0.0,
            wp_low,
            w -> cic_inverse_sinc_target(cic, w),
            w -> pb_weight * cic_magnitude_response(cic, w),
        )
        sb = RemezBand(
            ws_low,
            π,
            _ -> 0.0,
            w -> sb_weight * max(cic_magnitude_response(cic, w), 0.1),
        )
        design_filip_remez(n_taps, [pb, sb]; symmetry=:even, precision_bits=precision_bits).taps_f64
    elseif method == :wls_qr
        n_g = max(12 * n_taps, 512)
        ws_pb = collect(range(0.0, wp_low; length=n_g ÷ 2))
        ws_sb = collect(range(ws_low, π; length=n_g ÷ 2))
        omegas = vcat(ws_pb, ws_sb)
        freqs = omegas ./ (2π) # normalized to fs = 1.0
        des = vcat([cic_inverse_sinc_target(cic, w) for w in ws_pb], zeros(Float64, length(ws_sb)))
        wts = vcat([pb_weight * cic_magnitude_response(cic, w)^2 for w in ws_pb], fill(sb_weight, length(ws_sb)))
        synthesize_linear_wls_qr(freqs, des, wts, 1.0, n_taps; irls_iters=irls_iters)
    else
        throw(ArgumentError("Unsupported method: $method (use :remez or :wls_qr)"))
    end

    # Independent dense-grid verification of full cascade H_CIC(w) * H_comp(w)
    n_dense = max(16 * n_taps, 2048)
    pb_lo = Inf
    pb_hi = 0.0
    sb_max = 0.0
    @inbounds for k in 0:n_dense
        w = π * k / n_dense
        casc = abs(_eval_type1_response(h, w)) * cic_magnitude_response(cic, w)
        if w <= wp_low
            casc < pb_lo && (pb_lo = casc)
            casc > pb_hi && (pb_hi = casc)
        elseif w >= ws_low
            casc > sb_max && (sb_max = casc)
        end
    end
    pb_ripple_db = 20.0 * log10(max(pb_hi, 1e-12) / max(pb_lo, 1e-12))
    sb_atten_db = -20.0 * log10(max(sb_max, 1e-15))

    return CICCompResult(
        cic,
        cic_exact_width(cic),
        h,
        n_taps,
        wp_low,
        ws_low,
        pb_ripple_db,
        sb_atten_db,
        method,
    )
end

end # module HalfBandAndCIC
