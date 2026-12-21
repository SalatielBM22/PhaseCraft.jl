# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module CSDSearch

using ..FixedPoint: QFormatSpec, quantize_qmn
using ..SparseAndFWL: design_fwl_fir_milp, design_minimax_lp_type1

export CSDFWLResult,
    encode_csd,
    decode_csd,
    quantize_taps_csd,
    design_fwl_csd_local_search,
    design_fwl_auto

"""
    encode_csd(val, n_bits; max_spt=nothing) -> Vector{Int8}

Canonic Signed Digit (non-adjacent form; Reitwiesner, 1960) of `val` in the signed `n_bits` range,
least significant digit first: digits in `{-1, 0, +1}`, `d[i] * d[i+1] == 0`, minimal Hamming weight.
`max_spt` keeps only the `max_spt` most significant non-zero digits; if truncation exceeds
`2^(n_bits - 1) - 1`, it steps down to the largest valid signed `n_bits`-bit value (`2^(n_bits - 2)`).
"""
function encode_csd(val::Integer, n_bits::Int; max_spt::Union{Nothing, Int}=nothing)::Vector{Int8}
    2 <= n_bits <= 63 || throw(ArgumentError("n_bits must lie in 2..63"))
    v = Int64(val)
    -(Int64(1) << (n_bits - 1)) <= v <= (Int64(1) << (n_bits - 1)) - 1 ||
        throw(ArgumentError("$val is outside the signed $n_bits-bit range"))
    d = zeros(Int8, n_bits) # |v| <= 2^(n_bits-1) -> the NAF needs at most n_bits digits
    i = 1
    while v != 0
        if isodd(v)
            d[i] = Int8(2 - mod(v, 4)) # +1 if v = 1 (mod 4), -1 if v = 3 (mod 4): the next digit is then 0
            v -= d[i]
        end
        v >>= 1
        i += 1
    end
    if max_spt !== nothing
        max_spt >= 0 || throw(ArgumentError("max_spt must be >= 0"))
        nz = findall(!=(0), d)
        d[nz[1:max(0, length(nz) - max_spt)]] .= 0
        hi = (Int64(1) << (n_bits - 1)) - 1
        if decode_csd(d) > hi
            fill!(d, Int8(0))
            max_spt >= 1 && (d[n_bits - 1] = Int8(1))
        end
    end
    return d
end

"""
    decode_csd(digits) -> Int64

Exact value `sum_i digits[i] 2^(i-1)` of a least-significant-first signed-digit vector.
"""
decode_csd(digits::AbstractVector{<:Integer})::Int64 = sum(Int64(digits[i]) << (i - 1) for i in eachindex(digits); init=Int64(0))

_spt(v::Integer, B::Int)::Int = count(!=(0), encode_csd(v, B))

"""
    quantize_taps_csd(taps, qfmt; max_spt=3) -> NamedTuple

Round-half-to-even + saturate `taps` to `qfmt` (`quantize_qmn`), then keep at most `max_spt` CSD signed
power-of-two terms per tap. Returns `(taps_q, taps_int, csd_digits, total_spt_terms, max_spt_per_tap)`.
"""
function quantize_taps_csd(taps::AbstractVector{<:Real}, qfmt::QFormatSpec; max_spt::Int=3)
    _, ints = quantize_qmn(taps, qfmt)
    digits = [encode_csd(v, qfmt.total_bits; max_spt=max_spt) for v in ints]
    taps_int = Int64[decode_csd(d) for d in digits]
    spt = Int[count(!=(0), d) for d in digits]
    return (taps_q=Float64.(taps_int) ./ ldexp(1.0, qfmt.frac_bits), taps_int=taps_int, csd_digits=digits,
        total_spt_terms=sum(spt; init=0), max_spt_per_tap=maximum(spt; init=0))
end

struct CSDFWLResult
    taps_q::Vector{Float64}
    taps_int::Vector{Int64}
    csd_digits::Vector{Vector{Int8}}
    qformat::QFormatSpec
    max_spt::Int
    scale_alpha::Float64              # realized passband gain: errors below are measured on H / alpha
    realized_pb_err::Float64
    realized_sb_err::Float64
    stopband_atten_db::Float64        # -20 log10(realized_sb_err)
    direct_stopband_atten_db::Float64 # direct CSD rounding of h_cont (alpha = 1), same grid
    gain_db_vs_direct::Float64        # 20 log10(direct weighted minimax / final weighted minimax)
    total_spt_terms::Int
    adders_estimate::Int              # sum over unique taps of (SPT - 1) + (non-zero taps - 1) structural adders
    passes::Int
end

# Type-I half coefficients c[1] = h[M+1], c[m+1] = h[M+1-m]; A(w) = c1 + 2 sum c_{m+1} cos(m w) on a dense grid
_half(h::AbstractVector) = h[((length(h) + 1) >> 1):-1:1]
_full(c::AbstractVector) = [reverse(c); c[2:end]]

function _weighted_err(A::Vector{Float64}, pb::BitVector, alpha::Float64, pbw::Float64, sbw::Float64)
    e_pb, e_sb = 0.0, 0.0
    @inbounds for k in eachindex(A)
        a = A[k] / alpha
        pb[k] ? (e_pb = max(e_pb, abs(a - 1.0))) : (e_sb = max(e_sb, abs(a)))
    end
    return max(pbw * e_pb, sbw * e_sb), e_pb, e_sb
end

# nearest integer above (dir = +1) or below (dir = -1) v with at most max_spt CSD terms, inside the B-bit range
function _csd_neighbor(v::Int64, dir::Int, max_spt::Int, B::Int)::Union{Nothing, Int64}
    lo, hi = -(Int64(1) << (B - 1)), (Int64(1) << (B - 1)) - 1
    if max_spt == 0
        return (dir > 0 ? v < 0 : v > 0) ? Int64(0) : nothing
    elseif max_spt == 1 # O(1) power-of-two lookup (avoids O(2^(B-2)) linear scan)
        if dir > 0
            v < lo && return lo
            v < -1 && return -(Int64(1) << (63 - leading_zeros(UInt64(-(v + 1)))))
            v == -1 && return Int64(0)
            v == 0 && return Int64(1)
            k = 64 - leading_zeros(UInt64(v))
            return k <= B - 2 ? (Int64(1) << k) : nothing
        else
            v > (Int64(1) << (B - 2)) && return Int64(1) << (B - 2)
            v > 1 && return Int64(1) << (63 - leading_zeros(UInt64(v - 1)))
            v == 1 && return Int64(0)
            v == 0 && return Int64(-1)
            k = 64 - leading_zeros(UInt64(-v))
            return k <= B - 1 ? -(Int64(1) << k) : nothing
        end
    end
    u = v + dir
    while lo <= u <= hi
        _spt(u, B) <= max_spt && return u
        u += dir
    end
    return nothing
end

"""
    design_fwl_csd_local_search(h_cont, wp, ws, qfmt; max_spt=3, pb_weight=1.0, sb_weight=1.0, max_passes=8)
        -> CSDFWLResult

Multiplierless Type-I FWL refinement of a continuous symmetric lowpass `h_cont` (odd length) on the CSD grid
with at most `max_spt` signed power-of-two terms per tap (`nothing` = any integer). A scalar `alpha` in
`[0.5, 1.5]` first aligns the taps to the SPT grid (the passband gain becomes `alpha`, compensated downstream);
then coordinate descent moves each half coefficient to its adjacent CSD neighbours (symmetry kept) while the
weighted minimax error on a dense grid of `max(16 N, 2048)` points decreases.
"""
function design_fwl_csd_local_search(
    h_cont::AbstractVector{<:Real},
    wp::Real,
    ws::Real,
    qfmt::QFormatSpec;
    max_spt::Union{Nothing, Int}=3,
    pb_weight::Real=1.0,
    sb_weight::Real=1.0,
    max_passes::Int=8,
)::CSDFWLResult
    N = length(h_cont)
    isodd(N) && N >= 3 || throw(ArgumentError("Type-I CSD search requires odd length >= 3"))
    h_cont == reverse(h_cont) || throw(ArgumentError("h_cont must be symmetric (Type I)"))
    0.0 < wp < ws < π || throw(ArgumentError("Require 0 < wp < ws < pi"))
    B, spt_cap, pbw, sbw = qfmt.total_bits, something(max_spt, typemax(Int)), Float64(pb_weight), Float64(sb_weight)
    M = (N - 1) >> 1
    K = max(16 * N, 2048)
    om = [π * k / K for k in 0:K if π * k / K <= wp || π * k / K >= ws]
    pb = BitVector(om .<= wp)
    T = [m == 0 ? 1.0 : 2.0 * cos(m * w) for w in om, m in 0:M] # A = T * c / 2^F
    sc = ldexp(1.0, -qfmt.frac_bits)
    quant(h) = quantize_taps_csd(h, qfmt; max_spt=spt_cap).taps_int
    score(c_int, alpha) = _weighted_err(T * (Float64.(c_int) .* sc), pb, alpha, pbw, sbw)

    direct = _half(quant(h_cont))
    e_direct, _, sb_direct = score(direct, 1.0)
    best_alpha, best_c, best_e = 1.0, direct, e_direct
    for alpha in range(0.5, 1.5; length=101)
        c = _half(quant(alpha .* h_cont))
        e = score(c, alpha)[1]
        e < best_e && ((best_alpha, best_c, best_e) = (alpha, c, e))
    end

    c, alpha = copy(best_c), best_alpha
    A = T * (Float64.(c) .* sc)
    passes = 0
    for _ in 1:max_passes
        passes += 1
        improved = false
        for m in 1:(M + 1), dir in (1, -1)
            u = _csd_neighbor(c[m], dir, spt_cap, B)
            u === nothing && continue
            step = Float64(u - c[m]) * sc
            A .+= step .* @view(T[:, m])
            e = _weighted_err(A, pb, alpha, pbw, sbw)[1]
            if e < best_e
                best_e, c[m], improved = e, u, true
            else
                A .-= step .* @view(T[:, m])
            end
        end
        improved || break
    end

    _, e_pb, e_sb = _weighted_err(A, pb, alpha, pbw, sbw)
    taps_int = _full(c)
    digits = [encode_csd(v, B) for v in taps_int]
    spt_half = [count(!=(0), encode_csd(v, B)) for v in c]
    adders = sum(max(s - 1, 0) for s in spt_half; init=0) + max(count(!=(0), taps_int) - 1, 0)
    return CSDFWLResult(Float64.(taps_int) .* sc, taps_int, digits, qfmt, min(spt_cap, B), alpha, e_pb, e_sb,
        -20 * log10(max(e_sb, 1e-300)), -20 * log10(max(sb_direct, 1e-300)), 20 * log10(e_direct / best_e),
        sum(count(!=(0), d) for d in digits), adders, passes)
end

"""
    design_fwl_auto(n_taps, wp, ws, qfmt; milp_max_taps=81, max_spt=3, pb_weight=1.0, sb_weight=1.0,
                    time_limit_sec=10.0, max_passes=8) -> FWLMILPResult | CSDFWLResult

FWL dispatcher: the exact `HiGHS` MILP (`design_fwl_fir_milp`) when `n_taps <= milp_max_taps` and
`max_spt === nothing`; otherwise a continuous minimax prototype (`design_minimax_lp_type1`, `Clarabel`, robust
where Float64 Remez breaks down) refined by `design_fwl_csd_local_search`: `N = 65..201` in seconds.
"""
function design_fwl_auto(
    n_taps::Int,
    wp::Real,
    ws::Real,
    qfmt::QFormatSpec;
    milp_max_taps::Int=81,
    max_spt::Union{Nothing, Int}=3,
    pb_weight::Real=1.0,
    sb_weight::Real=1.0,
    time_limit_sec::Real=10.0,
    max_passes::Int=8,
)
    if n_taps <= milp_max_taps && max_spt === nothing
        return design_fwl_fir_milp(n_taps, Float64(wp), Float64(ws), qfmt; pb_weight=Float64(pb_weight),
            sb_weight=Float64(sb_weight), time_limit_sec=Float64(time_limit_sec))
    end
    h = design_minimax_lp_type1(n_taps, wp, ws; pb_weight=pb_weight, sb_weight=sb_weight).taps # exactly symmetric
    return design_fwl_csd_local_search(h, wp, ws, qfmt; max_spt=max_spt, pb_weight=pb_weight, sb_weight=sb_weight,
        max_passes=max_passes)
end

end # module CSDSearch
