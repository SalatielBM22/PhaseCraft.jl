# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module IIRFixedPointAudit

using LinearAlgebra
using Random
using ..FixedPoint: QFormatSpec, quantize_qmn
using ..WindowCatalog: build_window
using ..SpectralFFTL: SpectralWorkspace, next_pow2, eval_freq_response!
using ..DiffIIRBiquads: BiquadSection, quantize_sos_fixed, eval_sos_bigfloat_oracle

export IIRFixedPointAuditResult,
    eval_sos_fixed_point,
    audit_iir_fixed_point

"""Comprehensive fixed-point limit-cycle, overflow, SQNR, error-feedback, and SFDR audit of an IIR cascade."""
struct IIRFixedPointAuditResult
    q_state::QFormatSpec
    q_coeff::QFormatSpec
    requant::Symbol
    error_feedback::Symbol
    overflow::Symbol
    zero_input_tail_peak_lsb::Int
    zero_input_limit_cycle_free::Bool
    overload_recovery_tail_peak_lsb::Int
    overflow_limit_cycle_free::Bool
    tone_sqnr_db::Float64
    tone_sqnr_no_ef_db::Float64
    ef_noise_reduction_db::Float64
    tone_spurious_sfdr_db::Float64
    oracle_bits::Int
end

@inline function _round_shift_even(v::Int128, shift::Int)::Int128
    shift == 0 && return v
    half = Int128(1) << (shift - 1)
    q = v >> shift # arithmetic floor division by 2^shift
    rem = v - (q << shift)
    if rem > half || (rem == half && isodd(q))
        return q + Int128(1)
    end
    return q
end

@inline function _requantize_acc(v::Int128, shift::Int, mode::Symbol, rng::AbstractRNG)::Int128
    shift == 0 && return v
    if mode === :round_half_to_even
        return _round_shift_even(v, shift)
    elseif mode === :truncate
        return v >> shift
    elseif mode === :magnitude_truncation
        # Truncation toward zero: |Q(v)| <= |v| (Chang 1981 limit-cycle suppression)
        return v >= 0 ? (v >> shift) : -((-v) >> shift)
    else # :tpdf_dither (exact 2-LSB peak-to-peak integer TPDF before convergent rounding)
        u_max = (UInt128(1) << shift) - UInt128(1)
        d = Int128(rand(rng, UInt128) & u_max) - Int128(rand(rng, UInt128) & u_max)
        return _round_shift_even(v + d, shift)
    end
end

@inline function _apply_overflow(y::Int128, lo::Int128, hi::Int128, span::Int128, mode::Symbol)::Tuple{Int128, Bool}
    if mode === :symmetric_saturate
        yc = clamp(y, -hi, hi)
        return (yc, yc != y)
    elseif mode === :twos_complement_saturate
        yc = clamp(y, lo, hi)
        return (yc, yc != y)
    else # :wrap_around (two's-complement modulo wrap)
        yw = mod(y - lo, span) + lo
        return (yw, yw != y)
    end
end

"""
    eval_sos_fixed_point(sections, gain, x; q_state=QFormatSpec(1, 23), q_coeff=QFormatSpec(2, 30),
                         requant=:round_half_to_even, overflow=:symmetric_saturate,
                         error_feedback=:second_order_exact, seed=UInt64(20260401), allow_input_overload=false)
        -> (y_f64::Vector{Float64}, y_int::Vector{Int64})

Exact `Int128` Direct-Form I fixed-point simulator with configurable requantizer (`:round_half_to_even`,
`:truncate`, `:magnitude_truncation`, `:tpdf_dither`), overflow policy (`:symmetric_saturate`,
`:twos_complement_saturate`, `:wrap_around`), and error feedback (`:none`, `:first_order`,
`:second_order_exact`, `:second_order_integer`; Chang 1981, Laakso & Hartimo 1992).
When `allow_input_overload=true`, input samples bypass input-ADC clamping so internal biquad
state/accumulator saturation can be probed directly.
"""
function eval_sos_fixed_point(
    sections::AbstractVector{BiquadSection},
    gain::Real,
    x::AbstractVector{<:Real};
    q_state::QFormatSpec=QFormatSpec(1, 23),
    q_coeff::QFormatSpec=QFormatSpec(2, 30),
    requant::Symbol=:round_half_to_even,
    overflow::Symbol=:symmetric_saturate,
    error_feedback::Symbol=:second_order_exact,
    seed::UInt64=UInt64(20260401),
    allow_input_overload::Bool=false,
)::Tuple{Vector{Float64}, Vector{Int64}}
    !isempty(sections) || throw(ArgumentError("sections cannot be empty"))
    requant in (:round_half_to_even, :truncate, :magnitude_truncation, :tpdf_dither) ||
        throw(ArgumentError("Unsupported requant mode :$requant"))
    overflow in (:symmetric_saturate, :twos_complement_saturate, :wrap_around) ||
        throw(ArgumentError("Unsupported overflow mode :$overflow"))
    error_feedback in (:none, :first_order, :second_order_exact, :second_order_integer) ||
        throw(ArgumentError("Unsupported error_feedback mode :$error_feedback"))

    q = quantize_sos_fixed(sections, Float64(gain), q_coeff)
    Fs, Fc = q_state.frac_bits, q_coeff.frac_bits
    Ws = q_state.total_bits
    lo_s = -(Int128(1) << (Ws - 1))
    hi_s = (Int128(1) << (Ws - 1)) - Int128(1)
    span_s = Int128(1) << Ws
    scale_s = ldexp(1.0, Fs)
    rng = MersenneTwister(seed)

    # Quantize input x to q_state (with explicit input converter saturation) and apply quantized global gain
    N = length(x)
    buf = Vector{Int128}(undef, N)
    g_int = Int128(q.gain_int)
    @inbounds for n in 1:N
        xi_raw = round(Int128, Float64(x[n]) * scale_s, RoundNearest)
        xi = allow_input_overload ? xi_raw : clamp(xi_raw, lo_s, hi_s)
        yg = _requantize_acc(g_int * xi, Fc, requant, rng)
        yc, _ = allow_input_overload ? (yg, false) : _apply_overflow(yg, lo_s, hi_s, span_s, overflow)
        buf[n] = yc
    end

    S_c = Int128(1) << Fc
    for s in 1:length(sections)
        b0, b1, b2 = Int128(q.ints[s, 1]), Int128(q.ints[s, 2]), Int128(q.ints[s, 3])
        a1, a2 = Int128(q.ints[s, 4]), Int128(q.ints[s, 5])
        beta1, beta2 = if error_feedback === :none
            (Int128(0), Int128(0))
        elseif error_feedback === :first_order
            (-S_c, Int128(0))
        elseif error_feedback === :second_order_exact
            (a1, a2)
        else # :second_order_integer (zero extra multipliers: round(a1), round(a2))
            (Int128(round(Int, q.sections[s].a1)) * S_c, Int128(round(Int, q.sections[s].a2)) * S_c)
        end

        x1 = Int128(0); x2 = Int128(0)
        y1 = Int128(0); y2 = Int128(0)
        e1 = Int128(0); e2 = Int128(0)
        @inbounds for n in 1:N
            x0 = buf[n]
            acc = b0 * x0 + b1 * x1 + b2 * x2 - a1 * y1 - a2 * y2
            if error_feedback !== :none
                ef_term = _round_shift_even(beta1 * e1 + beta2 * e2, Fc)
                acc -= ef_term
            end
            y_raw = _requantize_acc(acc, Fc, requant, rng)
            y0, ov = _apply_overflow(y_raw, lo_s, hi_s, span_s, overflow)
            # Residual e[n] = v[n] - y_q[n] (zeroed on saturation so overload does not wind up error feedback)
            e0 = ov ? Int128(0) : (acc - (y0 << Fc))
            buf[n] = y0
            x2 = x1; x1 = x0
            y2 = y1; y1 = y0
            e2 = e1; e1 = e0
        end
    end

    y_int = Int64[Int64(v) for v in buf]
    y_f64 = Float64[Float64(v) / scale_s for v in y_int]
    return (y_f64, y_int)
end

function _measure_sfdr_db(y::Vector{Float64}, fs_hz::Float64, f_tone_hz::Float64)::Float64
    N = length(y)
    n_fft = next_pow2(N)
    # Kaiser β=18 (~ -139 dB PSL) avoids capping 24-bit Q1.23 SFDR at Blackman-Harris's -92 dB floor
    win = build_window(:kaiser, N; beta=18.0)
    yw = y .* win
    ws = SpectralWorkspace(n_fft)
    H = eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, yw)
    k_est = clamp(round(Int, f_tone_hz * n_fft / fs_hz) + 1, 10, ws.n_rfft - 10)
    k_fund = k_est - 3 + argmax(abs.(@view H[(k_est - 3):(k_est + 3)])) - 1
    fund_mag = max(abs(H[k_fund]), 1e-30)
    spur_max = 1e-30
    @inbounds for k in 10:(ws.n_rfft)
        abs(k - k_fund) <= 9 && continue
        a = abs(H[k])
        a > spur_max && (spur_max = a)
    end
    return 20.0 * log10(fund_mag / spur_max)
end

function _dominant_pole_info(sections::AbstractVector{BiquadSection}, fs::Float64)::Tuple{Float64, Float64}
    r_max, f_dom = 0.0, min(250.0, 0.1 * fs)
    for s in sections
        disc = s.a1 * s.a1 - 4.0 * s.a2
        if disc < 0.0
            r = sqrt(max(s.a2, 0.0))
            if r > r_max
                r_max = r
                theta = atan(sqrt(-disc), -s.a1)
                f_dom = clamp(theta * fs / (2.0 * π), 20.0, 0.45 * fs)
            end
        else
            r = max(abs(-s.a1 + sqrt(disc)), abs(-s.a1 - sqrt(disc))) / 2.0
            r > r_max && (r_max = r)
        end
    end
    return (r_max, f_dom)
end

"""
    audit_iir_fixed_point(sections, gain, fs_hz; q_state=QFormatSpec(1, 23), q_coeff=QFormatSpec(2, 30),
                          requant=:round_half_to_even, overflow=:symmetric_saturate,
                          error_feedback=:second_order_exact, bits=256, seed=UInt64(20260401)) -> IIRFixedPointAuditResult

Audit all three fixed-point IIR limit-cycle classes:
1. Class 1 (Granular / zero-input): unit impulse + zero tail (`>= max(48_000, fs)` and pole-decay-aware);
   inspects the final 4096 samples.
2. Class 2 (Overflow): `+6 dBFS` resonant/step overload burst + zero tail; confirms clean recovery under
   explicit saturation without self-sustained overflow oscillation.
3. Class 3 (Input-correlated & Error-Feedback gain): AES17-2020 `997 Hz` at `-60 dBFS` compared against
   `BigFloat(bits)` oracle on exact quantized inputs for SQNR, EF noise reduction (dB), and SFDR.
"""
function audit_iir_fixed_point(
    sections::AbstractVector{BiquadSection},
    gain::Real,
    fs_hz::Real;
    q_state::QFormatSpec=QFormatSpec(1, 23),
    q_coeff::QFormatSpec=QFormatSpec(2, 30),
    requant::Symbol=:round_half_to_even,
    overflow::Symbol=:symmetric_saturate,
    error_feedback::Symbol=:second_order_exact,
    bits::Int=256,
    seed::UInt64=UInt64(20260401),
)::IIRFixedPointAuditResult
    fs = Float64(fs_hz)
    (isfinite(fs) && fs > 0.0 && bits > 128) || throw(ArgumentError("need finite fs_hz > 0 and bits > 128"))

    q = quantize_sos_fixed(sections, Float64(gain), q_coeff)
    r_max, f_dom = _dominant_pole_info(q.sections, fs)
    n_decay = (0.0 < r_max < 1.0) ? ceil(Int, -(q_state.frac_bits + 6) * log(2.0) / log(max(r_max, 0.5))) : 48_000
    n_zero = clamp(max(48_000, round(Int, fs), n_decay + 4096), 48_000, 192_000)

    # Class 1: Granular / Zero-Input Limit Cycle
    x_zi = zeros(Float64, n_zero + 1)
    x_zi[1] = 1.0
    _, y_zi_int = eval_sos_fixed_point(sections, gain, x_zi;
        q_state=q_state, q_coeff=q_coeff, requant=requant, overflow=overflow,
        error_feedback=error_feedback, seed=seed)
    zi_peak = Int(maximum(abs, @view y_zi_int[(end - 4095):end]))
    zi_tol = requant === :tpdf_dither ? 2 : 0
    zi_free = zi_peak <= zi_tol

    # Class 2: Overflow Recovery Limit Cycle (both ADC-clamped 0 dBFS & unclamped +6 dBFS internal overload probes)
    ov_peak = 0
    for allow_ov in (false, true), (p_idx, n_burst) in enumerate((256, 384, 448, 512))
        x_ov = zeros(Float64, n_burst + n_zero)
        for n in 1:n_burst
            x_ov[n] = n <= 128 ? 2.0 : (n <= 256 ? -2.0 : sin(2.0 * π * f_dom * n / fs))
        end
        _, y_ov_int = eval_sos_fixed_point(sections, gain, x_ov;
            q_state=q_state, q_coeff=q_coeff, requant=requant, overflow=overflow,
            error_feedback=error_feedback, seed=seed + UInt64(p_idx + (allow_ov ? 4 : 0)),
            allow_input_overload=allow_ov)
        ov_peak = max(ov_peak, Int(maximum(abs, @view y_ov_int[(end - 4095):end])))
    end
    ov_free = ov_peak <= max(zi_tol, 1)

    # Class 3: AES17-2020 997 Hz @ -60 dBFS tone SQNR, Error-Feedback gain & SFDR vs BigFloat(bits)
    f_tone = 997.0 < 0.4 * fs ? 997.0 : 0.05 * fs
    n_warm, n_win = 4096, 8192
    n_tot = n_warm + n_win
    amp = 10.0^(-60.0 / 20.0)
    x_raw = Float64[amp * sin(2.0 * π * f_tone * (n - 1) / fs) for n in 1:n_tot]
    x_q, _ = quantize_qmn(x_raw, q_state)
    y_ref = eval_sos_bigfloat_oracle(q.sections, q.gain, x_q; bits=bits)
    y_ef, _ = eval_sos_fixed_point(sections, gain, x_q;
        q_state=q_state, q_coeff=q_coeff, requant=requant, overflow=overflow,
        error_feedback=error_feedback, seed=seed + UInt64(2))
    y_no, _ = eval_sos_fixed_point(sections, gain, x_q;
        q_state=q_state, q_coeff=q_coeff, requant=requant, overflow=overflow,
        error_feedback=:none, seed=seed + UInt64(2))

    sl = (n_warm + 1):n_tot
    p_sig = Float64(sum(abs2, @view y_ref[sl]))
    p_err_ef = Float64(sum(abs2(BigFloat(y_ef[i]) - y_ref[i]) for i in sl))
    p_err_no = Float64(sum(abs2(BigFloat(y_no[i]) - y_ref[i]) for i in sl))
    sqnr_ef = 10.0 * log10(max(p_sig, 1e-30) / max(p_err_ef, 1e-30))
    sqnr_no = 10.0 * log10(max(p_sig, 1e-30) / max(p_err_no, 1e-30))
    sfdr_db = _measure_sfdr_db(y_ef[sl], fs, f_tone)

    return IIRFixedPointAuditResult(
        q_state, q_coeff, requant, error_feedback, overflow,
        zi_peak, zi_free, ov_peak, ov_free,
        sqnr_ef, sqnr_no, sqnr_ef - sqnr_no, sfdr_db, bits,
    )
end

end # module IIRFixedPointAudit
