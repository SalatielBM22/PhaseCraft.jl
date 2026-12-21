# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module IfirAndFrm

using ..SpectralFFTL: SpectralWorkspace, eval_freq_response!, next_pow2
using ..FilipRemez: RemezBand, design_filip_remez

export IFIRResult,
    FRMResult,
    select_narrowband_topology,
    design_ifir,
    design_frm,
    kaiser_fir_length

"""
    select_narrowband_topology(wp, ws; mode=:auto) -> Symbol

Deterministic topology selector for `MULTIRATE_FIR` narrowband lowpass synthesis (edges in rad/sample):
- `mode = :ifir` forces Neuvo, Dong & Mitra (1984) Interpolated FIR (`design_ifir`), failing closed if
  `floor(pi/ws) - 1 < 2`;
- `mode = :frm` forces Lim (1986) Frequency-Response Masking (`design_frm`);
- `mode = :auto` selects `:ifir` when the passband is narrow near DC (`ws <= 0.25*pi` and `L_max >= 2`)
  and `:frm` for general sharp transitions anywhere in `(0, pi)`.
"""
function select_narrowband_topology(
    wp::Real,
    ws::Real;
    mode::Union{Symbol, AbstractString}=:auto,
)::Symbol
    wp_f, ws_f = Float64(wp), Float64(ws)
    all(isfinite, (wp_f, ws_f)) && 0.0 < wp_f < ws_f < π ||
        throw(ArgumentError("Require finite 0 < wp < ws < pi (got wp=$wp_f, ws=$ws_f)"))
    m = mode isa Symbol ? Symbol(lowercase(String(mode))) : Symbol(lowercase(strip(mode)))
    L_max = floor(Int, π / ws_f) - 1
    if m === :ifir
        L_max >= 2 && (π - ws_f > wp_f) ||
            throw(ArgumentError("ws = $ws_f rad/sample is too wide for IFIR (requires L_max >= 2)"))
        return :ifir
    elseif m === :frm
        return :frm
    elseif m === :auto
        return (ws_f <= 0.25π && L_max >= 2 && (π - ws_f > wp_f)) ? :ifir : :frm
    else
        throw(ArgumentError("Unsupported narrowband mode '$mode'. Use :auto, :ifir, or :frm."))
    end
end

"""
    kaiser_fir_length(dp, ds, transition_rad) -> Int

Kaiser (1974) length estimate `N = (-20 log10 sqrt(dp ds) - 13) / (14.6 dw / 2pi) + 1`, rounded up to odd.
"""
function kaiser_fir_length(dp::Real, ds::Real, transition_rad::Real)::Int
    n = ceil(Int, (-20 * log10(sqrt(dp * ds)) - 13) / (14.6 * transition_rad / (2π)) + 1)
    return max(isodd(n) ? n : n + 1, 3)
end

_mults(n::Int) = cld(n, 2) # Type-I symmetric multipliers

# Odd-length Type-I Remez lowpass grown from the Kaiser estimate until its own minimax error meets (dp, ds)
function _lowpass(wp::Float64, ws::Float64, dp::Float64, ds::Float64, precision_bits::Int)::Vector{Float64}
    0.0 < wp < ws < π || throw(ArgumentError("internal lowpass edges must satisfy 0 < wp < ws < pi (got $wp, $ws)"))
    bands = [RemezBand(0.0, wp, 1.0, 1.0), RemezBand(ws, π, 0.0, dp / ds)]
    n = max(kaiser_fir_length(dp, ds, ws - wp) - 2, 3)
    for _ in 1:40 # bounded: past ~estimate + 80 taps Float64 Remez stops converging, so fail fast
        r = design_filip_remez(n, bands; precision_bits=precision_bits)
        r.max_error <= dp && return (r.taps_f64 .+ reverse(r.taps_f64)) ./ 2 # bit-exact symmetry
        n += 2
    end
    throw(ErrorException("Remez lowpass ($wp, $ws, $dp, $ds) did not reach its tolerance"))
end

_upsample(h::Vector{Float64}, L::Int) = (u = zeros(Float64, L * (length(h) - 1) + 1); u[1:L:end] .= h; u)

function _conv(a::Vector{Float64}, b::Vector{Float64})::Vector{Float64}
    y = zeros(Float64, length(a) + length(b) - 1)
    for i in eachindex(a), j in eachindex(b)
        y[i + j - 1] += a[i] * b[j]
    end
    return y
end

# |H| on >= 16 N_eq points over [0, pi]: (pb ripple dB, sb attenuation dB, max |1 - |H|| in pb, max |H| in sb)
function _certify(h::Vector{Float64}, wp::Float64, ws::Float64)
    ws_fft = SpectralWorkspace(next_pow2(32 * length(h)))
    mag = abs.(eval_freq_response!(Vector{ComplexF64}(undef, ws_fft.n_rfft), ws_fft, h))
    w = [π * (k - 1) / (ws_fft.n_rfft - 1) for k in eachindex(mag)]
    pbm, sbm = mag[w .<= wp], mag[w .>= ws]
    return 20 * log10(maximum(pbm) / minimum(pbm)), -20 * log10(maximum(sbm)), maximum(abs.(pbm .- 1)), maximum(sbm)
end

_spec_ok(c, dp, ds) = c[3] <= dp && c[4] <= ds

struct IFIRResult
    model_taps::Vector{Float64} # F(z), expanded to F(z^L) in the cascade
    mask_taps::Vector{Float64}  # G(z), image suppressor
    taps_eq::Vector{Float64}    # conv(F(z^L), G(z))
    L::Int
    taps_model::Int
    taps_mask::Int
    equivalent_taps::Int
    n_multipliers_ifir::Int
    n_multipliers_single_stage_est::Int
    multiplier_savings_ratio::Float64
    realized_pb_ripple_db::Float64
    realized_sb_atten_db::Float64
end

"""
    design_ifir(wp, ws, delta_p, delta_s; L=nothing, precision_bits=0) -> IFIRResult

Interpolated FIR (Neuvo, Dong & Mitra 1984, IEEE TASSP 32(3)) narrowband lowpass, edges in rad/sample:
model `F(z)` on `[0, L wp] / [L ws, pi]` (tolerances `delta_p/2`, `delta_s/(1 + delta_p)`) and image suppressor
`G(z)` on `[0, wp] / [2pi/L - ws, pi]`, both `design_filip_remez`. `L === nothing` picks the integer in
`[2, floor(pi/ws) - 1]` minimizing the Kaiser-estimated multipliers. The cascade `conv(F(z^L), G)` is
certified on a dense grid; specs are tightened until the realized cascade meets `(delta_p, delta_s)`.
"""
function design_ifir(wp::Real, ws::Real, delta_p::Real, delta_s::Real; L::Union{Nothing, Int}=nothing, precision_bits::Int=0)
    wp, ws, dp, ds = Float64(wp), Float64(ws), Float64(delta_p), Float64(delta_s)
    all(isfinite, (wp, ws, dp, ds)) && 0.0 < wp < ws < π || throw(ArgumentError("Require finite 0 < wp < ws < pi"))
    0.0 < dp < 1.0 && 0.0 < ds < 1.0 || throw(ArgumentError("Require finite 0 < delta_p, delta_s < 1"))
    L_max = floor(Int, π / ws) - 1
    est(l) = _mults(kaiser_fir_length(dp / 2, ds, l * (ws - wp))) + _mults(kaiser_fir_length(dp / 2, ds, 2π / l - ws - wp))
    Lsel = L === nothing ? (L_max >= 2 ? argmin(est, 2:L_max) : throw(ArgumentError("ws too wide for IFIR (L < 2)"))) : L
    2 <= Lsel && Lsel * ws < π && 2π / Lsel - ws > wp || throw(ArgumentError("L = $Lsel violates L ws < pi, 2pi/L - ws > wp"))
    tp, ts = dp / 2, ds / (1 + dp)
    for _ in 1:8
        f = _lowpass(Lsel * wp, Lsel * ws, tp, ts, precision_bits)
        g = _lowpass(wp, 2π / Lsel - ws, tp, ts, precision_bits)
        h = _conv(_upsample(f, Lsel), g)
        c = _certify(h, wp, ws)
        if _spec_ok(c, dp, ds)
            single, mult = _mults(kaiser_fir_length(dp, ds, ws - wp)), _mults(length(f)) + _mults(length(g))
            return IFIRResult(f, g, h, Lsel, length(f), length(g), length(h), mult, single, single / mult, c[1], c[2])
        end
        tp, ts = 0.8tp, 0.8ts
    end
    throw(ErrorException("IFIR cascade did not meet (delta_p, delta_s) after tightening"))
end

struct FRMResult
    prototype_taps::Vector{Float64} # H_a(z), odd Type I; H_c(z) = z^{-D_a} - H_a(z)
    mask_a_taps::Vector{Float64}    # H_Ma(z), zero-padded to the common masking length
    mask_c_taps::Vector{Float64}    # H_Mc(z), zero-padded to the common masking length
    taps_eq::Vector{Float64}        # H_a(z^M) H_Ma(z) + H_c(z^M) H_Mc(z)
    M::Int
    case::Symbol                    # :A (edge from H_a) or :B (edge from H_c)
    taps_prototype::Int
    taps_mask_a::Int
    taps_mask_c::Int
    equivalent_taps::Int
    n_multipliers_frm::Int
    n_multipliers_single_stage_est::Int
    multiplier_savings_ratio::Float64
    realized_pb_ripple_db::Float64
    realized_sb_atten_db::Float64
end

# Lim (1986) edges for interpolation factor M: (case, theta, phi, Ma pass/stop, Mc pass/stop) or nothing
function _frm_edges(wp::Float64, ws::Float64, M::Int)
    k = floor(Int, M * wp / 2π)
    θ, φ = M * wp - 2π * k, M * ws - 2π * k
    if k >= 1 && 1e-9 < θ < φ < π # 1e-9: M wp landing on 2pi k leaves no prototype passband
        return (:A, θ, φ, wp, (2π * (k + 1) - φ) / M, (2π * k - θ) / M, ws)
    end
    k = ceil(Int, M * ws / 2π)
    θ, φ = 2π * k - M * ws, 2π * k - M * wp
    if k >= 1 && 1e-9 < θ < φ < π
        return (:B, θ, φ, (2π * (k - 1) + φ) / M, ws, wp, (2π * k + θ) / M)
    end
    return nothing
end

_valid_edges(e) = e !== nothing && 0 < e[4] < e[5] < π && 0 < e[6] < e[7] < π

"""
    design_frm(wp, ws, delta_p, delta_s; M=nothing, precision_bits=0) -> FRMResult

Frequency-Response Masking (Lim 1986, IEEE TCAS 33(4)) lowpass with a very sharp transition anywhere in
`(0, pi)`: odd Type-I prototype `H_a` (via `design_filip_remez`) on `[0, theta] / [phi, pi]`, exact complement
`H_c = z^{-D_a} - H_a`, and masking filters `H_Ma`, `H_Mc` (Case A: `theta = M wp - 2pi k`, Case B:
`theta = 2pi k - M ws`), the shorter one zero-padded by `|N_Ma - N_Mc|/2` on both sides so both branches share
one delay. `M === nothing` picks the factor minimizing the Kaiser-estimated multipliers. The composite response
is certified on a dense grid and the specs are tightened until it meets `(delta_p, delta_s)`.
"""
function design_frm(wp::Real, ws::Real, delta_p::Real, delta_s::Real; M::Union{Nothing, Int}=nothing, precision_bits::Int=0)
    wp, ws, dp, ds = Float64(wp), Float64(ws), Float64(delta_p), Float64(delta_s)
    all(isfinite, (wp, ws, dp, ds)) && 0.0 < wp < ws < π || throw(ArgumentError("Require finite 0 < wp < ws < pi"))
    0.0 < dp < 1.0 && 0.0 < ds < 1.0 || throw(ArgumentError("Require finite 0 < delta_p, delta_s < 1"))
    function est(m)
        e = _frm_edges(wp, ws, m)
        _valid_edges(e) || return typemax(Int)
        return sum(_mults(kaiser_fir_length(dp / 2, ds / 2, e[i + 1] - e[i])) for i in (2, 4, 6))
    end
    Msel = M === nothing ? argmin(est, 2:max(2, floor(Int, π / (ws - wp)) ÷ 2)) : M
    e = _frm_edges(wp, ws, Msel)
    _valid_edges(e) || throw(ArgumentError("M = $Msel gives no valid Case A/B masking edges"))
    case, θ, φ, pa, sa, pc, sc = e
    # Error budget: |H| <= delta_mask + delta_proto where both overlap. H_a's stopband ripple reaches the overall
    # stopband in Case A; in Case B its passband ripple does (as H_c's stopband ripple), so swap the budgets.
    tp, ts = dp / 2, ds / 2
    for _ in 1:8
        ha = case == :A ? _lowpass(θ, φ, tp, ts, precision_bits) : _lowpass(θ, φ, ts, tp, precision_bits)
        Da = (length(ha) - 1) ÷ 2
        hc = -ha
        hc[Da + 1] += 1.0
        ma0, mc0 = _lowpass(pa, sa, tp, ts, precision_bits), _lowpass(pc, sc, tp, ts, precision_bits)
        n = max(length(ma0), length(mc0))
        pad(x) = (p = (n - length(x)) ÷ 2; [zeros(p); x; zeros(p)]) # both odd -> even difference
        ma, mc = pad(ma0), pad(mc0)
        h = _conv(_upsample(ha, Msel), ma) .+ _conv(_upsample(hc, Msel), mc)
        h = (h .+ reverse(h)) ./ 2 # the exact composite is symmetric; this removes conv rounding asymmetry
        c = _certify(h, wp, ws)
        if _spec_ok(c, dp, ds)
            single = _mults(kaiser_fir_length(dp, ds, ws - wp))
            mult = _mults(length(ha)) + _mults(length(ma0)) + _mults(length(mc0)) # H_c reuses H_a's delay line
            return FRMResult(ha, ma, mc, h, Msel, case, length(ha), length(ma0), length(mc0), length(h),
                mult, single, single / mult, c[1], c[2])
        end
        tp, ts = 0.8tp, 0.8ts
    end
    throw(ErrorException("FRM composite did not meet (delta_p, delta_s) after tightening"))
end

end # module IfirAndFrm
