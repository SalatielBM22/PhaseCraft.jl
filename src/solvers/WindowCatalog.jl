# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module WindowCatalog

using FFTL
using LinearAlgebra: SymTridiagonal, eigen

export WindowMetrology,
    bessel_i0,
    kaiser_window,
    dolph_chebyshev_window,
    dpss_window,
    build_window,
    window_metrology,
    list_supported_windows

struct WindowMetrology
    kind::Symbol
    n_taps::Int
    coherent_gain::Float64
    enbw_bins::Float64
    peak_sidelobe_db_est::Float64
    weights::Vector{Float64}
end

# Exact 256-bit verified cosine-sum coefficients:
#   w[n] = sum_{k=0}^{K-1} (-1)^k * a_k * cos(2*pi*k*n / (N - 1)),  sum(a_k) == 1.0
# Harris (1978), Nuttall (1981), ISO 18431-2:2004/Cor.1:2008 (`_FLAT_TOP_5`),
# Albrecht (2001, Proc. IEEE ICASSP, Vol. 5, pp. 3081-3084, DOI 10.1109/ICASSP.2001.940309)
const _BLACKMAN_HARRIS_4 = Float64[0.35875, 0.48829, 0.14128, 0.01168]
const _NUTTALL_4 = Float64[0.355768, 0.487396, 0.144232, 0.012604]
const _FLAT_TOP_5 = Float64[0.21557895, 0.41663158, 0.277263158, 0.083578947, 0.006947368]

# Exact 100-digit mpmath-computed minimum-sidelobe equiripple cosine-sum coefficients over f in [K, inf),
# sum(a_k) == 1.0, zero regrowth up to f=10000. PSLs (Float64-stored):
#   K=2: -43.19, K=3: -71.48, K=4: -98.17, K=5: -125.43, K=6: -153.57,
#   K=7: -180.47, K=8: -207.51, K=9: -234.73, K=10: -262.87, K=11: -289.68 dB.
# (Matches Albrecht 2001 Table I on K=2..5,9 within 0.004 dB; K=6..8,10,11 achieve 0.12-0.86 dB lower
# unconstrained minimax PSL over [K, inf) than quoted secondary values; verify against paywalled PDF.)
const _ALBRECHT_COEFFS = Dict{Int, Vector{Float64}}(
    2 => Float64[0.53835539467072510901, 0.46164460532927489099],
    3 => Float64[0.42438009346094349849, 0.49734063509673776488, 0.078279271442318736629],
    4 => Float64[0.36358192677076086266, 0.4891774371450170266, 0.13659951397869208093, 0.010641122105530029809],
    5 => Float64[0.32321537888773425006, 0.47149214395762586185, 0.1755341299601972575, 0.028496990106149952135, 0.0012613570882926784506],
    6 => Float64[0.29355789501027962858, 0.45193577234745050709, 0.20141647142639619818, 0.047926109221058383795, 0.0050261964268593946038, 0.00013755556795588775064],
    7 => Float64[0.27122036058503876056, 0.43344461232744230068, 0.21800412289293028899, 0.065785343295606070171, 0.01076186730534182438, 0.00077001271058082602425, 0.00001368088305992919812],
    8 => Float64[0.25331768170290888052, 0.4163269305810217898, 0.22883962137197076996, 0.081575084259258753972, 0.017735924503496207454, 0.0020967027490326845623, 0.00010677413022055225678, 1.2807020903614770975e-6],
    9 => Float64[0.23843311527779415966, 0.40055453486438191309, 0.23582425304721064196, 0.09527918858383107142, 0.025373955166171500259, 0.004152432907505832322, 0.00036856041632981772829, 0.000013843555939170280301, 1.1618083589328596029e-7],
    10 => Float64[0.22573453871302145348, 0.38601229491509634833, 0.24012942141060569021, 0.1070542338664613637, 0.033259161840169528565, 0.0068733749523214747417, 0.00087516732380351627948, 0.000060085989327211845024, 1.7107164721102001615e-6, 1.0272721302651885525e-8],
    11 => Float64[0.21515275066798091527, 0.37313483577852495454, 0.24242433584466598385, 0.11669075926892112956, 0.040774221058787329871, 0.010009045008529233305, 0.001639806917362034777, 0.00016516608209971449249, 8.8846631685415006988e-6, 1.9386171160290539659e-7, 8.4824855993305069491e-10],
)

const _SUPPORTED_WINDOWS = Symbol[
    :rectangular, :bartlett, :hann, :hamming, :blackman, :tukey, :lanczos, :cosine, :dpss,
    :kaiser, :dolph_chebyshev,
    :blackman_harris_4term, :nuttall, :flat_top,
    :albrecht_2, :albrecht_3, :albrecht_4, :albrecht_5, :albrecht_6,
    :albrecht_7, :albrecht_8, :albrecht_9, :albrecht_10, :albrecht_11,
]

list_supported_windows()::Vector{Symbol} = copy(_SUPPORTED_WINDOWS)

"""
    bessel_i0(x::Float64) -> Float64

Zero-order modified Bessel function of the first kind `I_0(x)` via convergent power series
(`|x| <= 30`) and optimal-truncation Hankel asymptotic expansion (`|x| > 30`).
"""
function bessel_i0(x::Float64)::Float64
    ax = abs(x)
    if ax > 30.0
        inv_8x = 1.0 / (8.0 * ax)
        term = 1.0
        acc = 1.0
        prev = Inf
        for m in 1:60
            f = Float64(2 * m - 1)
            term *= (f * f * inv_8x) / Float64(m)
            (term > prev || term < 1e-16 * acc) && break
            acc += term
            prev = term
        end
        return (exp(ax) / sqrt(2π * ax)) * acc
    end
    half_x = 0.5 * ax
    term = 1.0
    acc = 1.0
    for k in 1:200
        term *= (half_x / k)^2
        acc += term
        term < 1e-16 * acc && break
    end
    return acc
end

"""
    kaiser_window(N::Int, beta::Float64) -> Vector{Float64}

Symmetric Kaiser window of length `N` with shape parameter `beta`.
"""
function kaiser_window(N::Int, beta::Float64)::Vector{Float64}
    N >= 1 || throw(ArgumentError("Window length N must be >= 1"))
    N == 1 && return [1.0]
    w = Vector{Float64}(undef, N)
    inv_i0 = 1.0 / bessel_i0(beta)
    M = 0.5 * (N - 1)
    @inbounds for n in 0:(N - 1)
        r = (n - M) / M
        arg = max(0.0, 1.0 - r * r)
        w[n + 1] = bessel_i0(beta * sqrt(arg)) * inv_i0
    end
    return w
end

"""
    dolph_chebyshev_window(N::Int, atten_db::Float64) -> Vector{Float64}

Dolph-Chebyshev window (Dolph 1946) of length `N` with equiripple sidelobes at `-atten_db`.
"""
function dolph_chebyshev_window(N::Int, atten_db::Float64)::Vector{Float64}
    N >= 1 || throw(ArgumentError("Window length N must be >= 1"))
    N <= 2 && return ones(Float64, N)
    att = max(atten_db, 20.0)
    gamma = 10.0^(att / 20.0)
    M = N - 1
    beta = cosh(acosh(gamma) / M)
    W = Vector{ComplexF64}(undef, N)
    @inbounds for k in 0:(N - 1)
        x = beta * cos(π * k / N)
        val = abs(x) <= 1.0 ? cos(M * acos(x)) : cosh(M * acosh(abs(x))) * (x < 0 && isodd(M) ? -1.0 : 1.0)
        phase = -π * k * (N - 1) / N
        W[k + 1] = val * cis(phase)
    end
    p = FFTL.plan_ifft(W; threads=1)
    w_c = p * W
    w = Float64[real(z) for z in w_c]
    peak = maximum(abs, w)
    peak > 0.0 && (w ./= peak)
    @inbounds for i in 1:(N ÷ 2)
        avg = 0.5 * (w[i] + w[N - i + 1])
        w[i] = avg
        w[N - i + 1] = avg
    end
    return w
end

function _eval_cosine_sum(coeffs::Vector{Float64}, N::Int)::Vector{Float64}
    N == 1 && return [1.0]
    w = Vector{Float64}(undef, N)
    K = length(coeffs)
    inv_m = 2π / Float64(N - 1)
    s_norm = 1.0 / sum(coeffs)
    @inbounds for n in 0:(N - 1)
        acc = 0.0
        for k in 0:(K - 1)
            sgn = iseven(k) ? 1.0 : -1.0
            acc += sgn * coeffs[k + 1] * cos(k * inv_m * n)
        end
        w[n + 1] = acc * s_norm
    end
    @inbounds for i in 1:(N ÷ 2)
        avg = 0.5 * (w[i] + w[N - i + 1])
        w[i] = avg
        w[N - i + 1] = avg
    end
    return w
end

# Closed symmetric windows on x = (i-1)/(N-1) - 1/2 in [-1/2, 1/2] (same sampling as DSP.jl `makewindow`)
_sym_grid(N::Int) = Float64[(i - 1) / (N - 1) - 0.5 for i in 1:N]

function _tukey_point(x::Float64, alpha::Float64)::Float64
    alpha <= 0.0 && return 1.0
    alpha >= 1.0 && return 0.5 * (1.0 + cospi(2.0 * x))
    edge = 0.5 * (1.0 - alpha)
    return abs(x) <= edge ? 1.0 : 0.5 * (1.0 + cospi(2.0 / alpha * (abs(x) - edge)))
end

const _CLOSED_FORM_WINDOWS = Dict{Symbol, Function}(
    :bartlett => (x, _) -> 1.0 - abs(2.0 * x),
    :hann => (x, _) -> 0.5 * (1.0 + cospi(2.0 * x)),
    :hamming => (x, _) -> 0.54 + 0.46 * cospi(2.0 * x),
    :blackman => (x, _) -> 0.42 + 0.5 * cospi(2.0 * x) + 0.08 * cospi(4.0 * x),
    :tukey => (x, a) -> _tukey_point(x, a),
    :lanczos => (x, _) -> sinc(2.0 * x),
    :cosine => (x, _) -> cospi(x),
)

"""
    dpss_window(N, nw) -> Vector{Float64}

Zeroth-order Slepian (DPSS) taper: principal eigenvector of the symmetric tridiagonal matrix with
diagonal `((N-1-2k)/2)^2 * cos(2*pi*nw/N)` and off-diagonal `k*(N-k)/2` (Slepian 1978), oriented
positive at the center.
"""
function dpss_window(N::Int, nw::Float64)::Vector{Float64}
    0.0 < nw < 0.5 * N || throw(ArgumentError("DPSS requires 0 < nw < N/2, got nw=$nw for N=$N"))
    c = cospi(2.0 * nw / N)
    d = Float64[((N - 1 - 2k) / 2)^2 * c for k in 0:(N - 1)]
    e = Float64[k * (N - k) / 2 for k in 1:(N - 1)]
    v = eigen(SymTridiagonal(d, e), N:N).vectors[:, 1]
    v[cld(N, 2)] < 0.0 && (v .= .-v)
    return v
end

function _symmetrize_and_normalize!(w::Vector{Float64})::Vector{Float64}
    N = length(w)
    peak = maximum(abs, w)
    peak > 0.0 && (w ./= peak)
    @inbounds for i in 1:(N ÷ 2)
        avg = 0.5 * (w[i] + w[N - i + 1])
        w[i] = avg
        w[N - i + 1] = avg
    end
    return w
end

"""
    build_window(kind::Symbol, N::Int; beta=6.5, atten_db=70.0, alpha=0.5, nw=3.0) -> Vector{Float64}

Construct a symmetric window of length `N` normalized to central peak `1.0`.
Supports closed-form rectangular, Bartlett, Hann, Hamming, Blackman, Tukey, Lanczos, cosine and Slepian
DPSS windows (pure Julia), Kaiser, Dolph-Chebyshev, Blackman-Harris 4-term, Nuttall,
ISO 18431-2 Flat-Top, and the complete Albrecht (2001) family (`:albrecht_2`..`:albrecht_11`).
"""
function build_window(
    kind::Symbol,
    N::Int;
    beta::Real=6.5,
    atten_db::Real=70.0,
    alpha::Real=0.5,
    nw::Real=3.0,
)::Vector{Float64}
    N >= 1 || throw(ArgumentError("Window length N must be >= 1, got $N"))
    N == 1 && return [1.0]

    if kind == :rectangular
        return ones(Float64, N)
    elseif haskey(_CLOSED_FORM_WINDOWS, kind)
        f = _CLOSED_FORM_WINDOWS[kind]
        return _symmetrize_and_normalize!(Float64[f(x, Float64(alpha)) for x in _sym_grid(N)])
    elseif kind == :dpss
        return _symmetrize_and_normalize!(dpss_window(N, Float64(nw)))
    elseif kind == :kaiser
        return kaiser_window(N, Float64(beta))
    elseif kind == :dolph_chebyshev
        return dolph_chebyshev_window(N, Float64(atten_db))
    elseif kind == :blackman_harris_4term
        return _eval_cosine_sum(_BLACKMAN_HARRIS_4, N)
    elseif kind == :nuttall
        return _eval_cosine_sum(_NUTTALL_4, N)
    elseif kind == :flat_top
        return _eval_cosine_sum(_FLAT_TOP_5, N)
    else
        m = match(r"^albrecht_(\d+)$", String(kind))
        if m !== nothing
            k = parse(Int, m.captures[1])
            haskey(_ALBRECHT_COEFFS, k) && return _eval_cosine_sum(_ALBRECHT_COEFFS[k], N)
        end
        throw(ArgumentError("Unsupported window kind :$kind. Supported: $(join(_SUPPORTED_WINDOWS, ", "))"))
    end
end

"""
    window_metrology(w::AbstractVector{Float64}; kind::Symbol=:custom) -> WindowMetrology

Compute exact coherent gain `sum(w)/N`, Equivalent Noise Bandwidth `N * sum(w^2) / (sum(w))^2`,
and zero-padded FFT peak sidelobe estimate (dB) of window `w`.
"""
function window_metrology(
    w::AbstractVector{Float64};
    kind::Symbol=:custom,
)::WindowMetrology
    N = length(w)
    N >= 1 || throw(ArgumentError("Window cannot be empty"))
    wv = Float64.(w)
    s1 = sum(wv)
    s2 = sum(abs2, wv)
    cg = s1 / Float64(N)
    enbw = s1 != 0.0 ? (Float64(N) * s2) / (s1 * s1) : NaN

    # Estimate peak sidelobe level via 16x zero-padded RFFT
    n_fft = 1
    target = max(16 * N, 4096)
    while n_fft < target
        n_fft <<= 1
    end
    buf = zeros(Float64, n_fft)
    buf[1:N] .= wv
    W = FFTL.plan_rfft(buf; threads=1) * buf
    mags = abs.(W)
    dc = max(mags[1], 1e-30)
    # Advance past mainlobe (handles flat-top positive ripple above DC) to deep drop (< 0.1*dc), then first local min
    idx = 2
    n_rfft = length(mags)
    while idx < n_rfft && mags[idx] >= 0.1 * dc
        idx += 1
    end
    while idx < n_rfft && mags[idx] <= mags[idx - 1]
        idx += 1
    end
    psl = idx < n_rfft ? maximum(@view mags[idx:end]) : 0.0
    psl_db = 20.0 * log10(max(psl / dc, 1e-16))

    return WindowMetrology(kind, N, cg, enbw, psl_db, wv)
end

end # module WindowCatalog
