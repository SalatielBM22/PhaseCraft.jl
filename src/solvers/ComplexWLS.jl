# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Complex-target WLS-IRLS used by the workbench for mixed and minimum-phase designs (included in ParametricWorkbench)

function _synthesize_complex_wls_irls_qr(
    freqs_hz::Vector{Float64},
    H_des::Vector{ComplexF64},
    weights::Vector{Float64},
    fs_hz::Float64,
    N::Int;
    irls_iters::Int=4,
    lp::Float64=4.0,
    delay::Float64=0.5 * (N - 1),
)::Vector{Float64}
    K = length(freqs_hz)
    A = Matrix{Float64}(undef, 2K, N)
    b = Vector{Float64}(undef, 2K)
    @inbounds for k in 1:K
        w = 2π * freqs_hz[k] / fs_hz
        H_c = H_des[k] * cis(-w * delay)
        b[k] = real(H_c)
        b[K + k] = imag(H_c)
        for n in 0:(N - 1)
            s, c = sincos(w * n)
            A[k, n + 1] = c
            A[K + k, n + 1] = -s
        end
    end

    w_cur = Float64[max(wi, 1e-12) for wi in weights]
    h = zeros(Float64, N)
    n_passes = max(1, 1 + irls_iters)
    sw2 = Vector{Float64}(undef, 2K)
    for iter in 1:n_passes
        @inbounds for k in 1:K
            s = sqrt(w_cur[k])
            sw2[k] = s
            sw2[K + k] = s
        end
        h_new = qr(A .* sw2) \ (b .* sw2)
        if iter > 1 && lp > 2.0 # Burrus-Barreto-Selesnick IRLS damping
            tau = 1.0 / (lp - 1.0)
            h .= tau .* h_new .+ (1.0 - tau) .* h
        else
            h = h_new
        end
        if iter < n_passes
            res = A * h .- b
            @inbounds for k in 1:K
                r = hypot(res[k], res[K + k])
                w_cur[k] = max(weights[k] * (r + 1e-6)^(lp - 2.0), 1e-12)
            end
        end
    end
    return h
end
