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
# Harris (1978), Nuttall (1981), ISO 18431-2 / Heinzel (2002), Albrecht (2001, Proc. IEEE ICASSP, Vol. 5, pp. 3081-3084, DOI 10.1109/ICASSP.2001.940309)
const _BLACKMAN_HARRIS_4 = Float64[0.35875, 0.48829, 0.14128, 0.01168]
const _NUTTALL_4 = Float64[0.355768, 0.487396, 0.144232, 0.012604]
const _FLAT_TOP_5 = Float64[0.21557895, 0.41663158, 0.277263158, 0.083578947, 0.006947368]

const _ALBRECHT_COEFFS = Dict{Int, Vector{Float64}}(
    2 => Float64[5.38257911401500588e-01, 4.61742088598499412e-01],
    3 => Float64[4.24198647095006875e-01, 4.97367793056582852e-01, 7.84335598484102586e-02],
    4 => Float64[3.63443658596977359e-01, 4.89139183248835874e-01, 1.36736007578112745e-01, 1.06811505760740812e-02],
    5 => Float64[3.23210985934649808e-01, 4.71489748700156697e-01, 1.75538258357096910e-01, 2.84993866634654196e-02, 1.26162034463115909e-03],
    6 => Float64[2.93789845047894127e-01, 4.52096932713846322e-01, 2.01219444938148723e-01, 4.77665798969696756e-02, 4.99133454807498302e-03, 1.35862855066237916e-04],
    7 => Float64[2.71882422631307741e-01, 4.34009258384858376e-01, 2.17528745375072496e-01, 6.52438872031636113e-02, 1.05758562642868804e-02, 7.46808483746181089e-04, 1.30216575647051244e-05],
    8 => Float64[2.54335088999211034e-01, 4.17318216299226719e-01, 2.28247002442907854e-01, 8.06692609223330775e-02, 1.73179645781399230e-02, 2.01136265050046994e-03, 9.99475946309451204e-05, 1.15651304998099086e-06],
    9 => Float64[2.39642849265397445e-01, 4.01830412607302900e-01, 2.35248548825145121e-01, 9.41673785455988399e-02, 2.47603122437494612e-02, 3.98929849258541306e-03, 3.48180438818661221e-04, 1.29099316694901249e-05, 1.09649732693037818e-07],
    10 => Float64[2.27989173072724705e-01, 3.88617322795484110e-01, 2.39403450136206952e-01, 1.04967205786581835e-01, 3.18299451782602869e-02, 6.36511151701829245e-03, 7.76101701484272757e-04, 5.03526752818840893e-05, 1.32994258071097028e-06, 7.19437696289496901e-09],
    11 => Float64[2.17708478584674348e-01, 3.76258049381604565e-01, 2.41894542269610546e-01, 1.14370689855216354e-01, 3.89438798699274988e-02, 9.23358413443471811e-03, 1.44622340970961775e-03, 1.37540274075451341e-04, 6.87534559377464187e-06, 1.36351685180059112e-07, 5.23467964402511402e-10],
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

Zero-order modified Bessel function of the first kind `I_0(x)` via convergent power series.
"""
function bessel_i0(x::Float64)::Float64
    ax = abs(x)
    half_x = 0.5 * ax
    term = 1.0
    acc = 1.0
    for k in 1:40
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

Dolph-Chebyshev window of length `N` with equiripple sidelobes at `-atten_db`.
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
DPSS windows (pure Julia, no FFTW), Kaiser, Dolph-Chebyshev, Blackman-Harris 4-term, Nuttall,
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
    # Locate first local minimum past mainlobe
    idx = 2
    n_rfft = length(mags)
    while idx < n_rfft && mags[idx] <= mags[idx - 1]
        idx += 1
    end
    psl = idx < n_rfft ? maximum(@view mags[idx:end]) : 0.0
    psl_db = 20.0 * log10(max(psl / dc, 1e-16))

    return WindowMetrology(kind, N, cg, enbw, psl_db, wv)
end

end # module WindowCatalog
