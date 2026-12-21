# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module ComplexSOCP

using Clarabel
using JuMP

export LowDelayFIRResult,
    ComplexFIRResult,
    design_low_delay_fir_socp,
    design_complex_fir_socp,
    complex_freq_response

"""
    complex_freq_response(h, omegas) -> Vector{ComplexF64}

`H(e^{jw}) = sum_n h[n] e^{-j w (n - 1)}` evaluated directly for real or complex taps at any `w` in `[-pi, pi]`.
"""
complex_freq_response(h::AbstractVector{<:Number}, omegas::AbstractVector{<:Real})::Vector{ComplexF64} =
    ComplexF64[sum(h[n] * cis(-w * (n - 1)) for n in eachindex(h)) for w in omegas]

# min delta s.t. || w_k [ReA_k x - dR_k; ImA_k x - dI_k] ||_2 <= delta at every grid point (SecondOrderCone, Clarabel)
function _minimax_socp(ReA::Matrix{Float64}, ImA::Matrix{Float64}, dR::Vector{Float64}, dI::Vector{Float64}, w::Vector{Float64})
    model = Model(Clarabel.Optimizer)
    set_silent(model)
    @variable(model, x[1:size(ReA, 2)])
    @variable(model, delta >= 0.0)
    @objective(model, Min, delta)
    for k in axes(ReA, 1)
        w[k] > 0.0 || continue # don't-care (transition) points
        @constraint(model, [delta; w[k] * (ReA[k, :]' * x - dR[k]); w[k] * (ImA[k, :]' * x - dI[k])] in SecondOrderCone())
    end
    optimize!(model)
    st = termination_status(model)
    st in (MOI.OPTIMAL, MOI.ALMOST_OPTIMAL) || throw(ErrorException("Clarabel SOCP did not converge: $st"))
    return value.(x), value(delta), string(st)
end

struct LowDelayFIRResult
    taps::Vector{Float64}
    target_delay::Float64
    delta::Float64                    # SOCP optimum: weighted minimax complex error on the design grid
    realized_max_complex_err::Float64 # max W |H - M e^{-jwd}| on the dense certification grid
    passband_ripple_db::Float64       # 20 log10(max |H|/M / min |H|/M) over the passbands
    stopband_atten_db::Float64        # -20 log10 max |H| over the stopbands (Inf without stopband)
    max_phase_err_rad::Float64        # max |arg(H e^{jwd})| over the passbands
    max_gd_err_samples::Float64       # max |tau_g - d| over the passbands
    solver_status::String
end

"""
    design_low_delay_fir_socp(n_taps, bands, target_delay; n_grid=0) -> LowDelayFIRResult
    design_low_delay_fir_socp(n_taps, (wp, ws), target_delay; pb_weight=1.0, sb_weight=1.0, n_grid=0)

Low-delay almost-linear-phase real FIR via complex minimax SOCP (Lobo, Vandenberghe, Boyd & Lebret 1998;
Lu & Hinamoto 2003; contrast Wu, Gao & Teo 2013 nonconvex canonical-duality magnitude/group-delay method):
minimize the weighted minimax complex error `max_k W_k |H(e^{jw_k}) - M_k e^{-j w_k d}|` as an SOCP over
`JuMP + Clarabel`, with a prescribed (possibly fractional) group delay `0 < d <= (n_taps - 1)/2`. `bands` lists
`(w_lo, w_hi, magnitude, weight)` in rad/sample over `[0, pi]` (magnitude 0 marks a stopband); the `(wp, ws)`
method is the lowpass case. Metrics are certified on a dense grid of `16 n_taps + 1` points over `[0, pi]`.
"""
function _adaptive_socp_band(lo::Float64, hi::Float64, n_pts::Int)::Vector{Float64}
    n = max(8, n_pts)
    return Float64[lo + (hi - lo) * 0.5 * (1.0 - cos(π * k / (n - 1))) for k in 0:(n - 1)]
end

function design_low_delay_fir_socp(
    n_taps::Int,
    bands::AbstractVector{<:Tuple},
    target_delay::Real;
    n_grid::Int=0,
    adaptive_grid::Bool=(n_taps > 256),
)::LowDelayFIRResult
    N, d = n_taps, Float64(target_delay)
    N >= 3 || throw(ArgumentError("n_taps must be >= 3"))
    (isfinite(d) && 0.0 < d <= (N - 1) / 2) || throw(ArgumentError("target_delay must be finite in (0, (n_taps - 1)/2]"))
    bs = [(Float64(b[1]), Float64(b[2]), Float64(b[3]), Float64(b[4])) for b in bands]
    (!isempty(bs) && all(b -> all(isfinite, b) && 0.0 <= b[1] < b[2] <= π && b[3] >= 0.0 && b[4] > 0.0, bs)) ||
        throw(ArgumentError("bands must be non-empty finite (w_lo < w_hi in [0, pi], magnitude >= 0, weight > 0)"))
    K = n_grid > 0 ? n_grid : (adaptive_grid ? max(6 * N, 1024) : 20 * N)
    om, mg, wt = Float64[], Float64[], Float64[]
    for (lo, hi, m, w) in bs
        n_seg = max(8, ceil(Int, K * (hi - lo) / π))
        pts = adaptive_grid ? _adaptive_socp_band(lo, hi, n_seg) : collect(range(lo, hi; length=n_seg))
        append!(om, pts)
        append!(mg, fill(m, length(pts)))
        append!(wt, fill(w, length(pts)))
    end
    C = [cos(w * n) for w in om, n in 0:(N - 1)]
    S = [sin(w * n) for w in om, n in 0:(N - 1)]
    h, delta, st = _minimax_socp(C, -S, mg .* cos.(om .* d), -mg .* sin.(om .* d), wt)

    err, pmax, pmin, smax, ph, gd = 0.0, 0.0, Inf, 0.0, 0.0, 0.0
    for w in range(0.0, π; length=16 * N + 1)
        i = findfirst(b -> b[1] <= w <= b[2], bs)
        i === nothing && continue
        _, _, m, wgt = bs[i]
        H = sum(h[n] * cis(-w * (n - 1)) for n in 1:N)
        err = max(err, wgt * abs(H - m * cis(-w * d)))
        if m > 0.0
            pmax, pmin = max(pmax, abs(H) / m), min(pmin, abs(H) / m)
            ph = max(ph, abs(angle(H * cis(w * d))))
            if abs2(H) > 1e-24
                tau = real(sum((n - 1) * h[n] * cis(-w * (n - 1)) for n in 1:N) / H) # Re{FFT(n h) / FFT(h)}
                gd = max(gd, abs(tau - d))
            end
        else
            smax = max(smax, abs(H))
        end
    end
    return LowDelayFIRResult(h, d, delta, err, 20 * log10(pmax / pmin), -20 * log10(smax), ph, gd, st)
end

design_low_delay_fir_socp(n_taps::Int, edges::Tuple{Real, Real}, target_delay::Real;
    pb_weight::Real=1.0, sb_weight::Real=1.0, n_grid::Int=0, adaptive_grid::Bool=(n_taps > 256)) =
    design_low_delay_fir_socp(n_taps, [(0.0, edges[1], 1.0, pb_weight), (edges[2], π, 0.0, sb_weight)], target_delay;
        n_grid=n_grid, adaptive_grid=adaptive_grid)

struct ComplexFIRResult
    taps::Vector{ComplexF64}
    delta::Float64                    # SOCP optimum: weighted minimax complex error on the design grid
    realized_max_complex_err::Float64 # dense [-pi, pi] grid when desired/weights are callables, else the design grid
    max_mirror_asymmetry_db::Float64  # max_w ||H(w)|_dB - |H(-w)|_dB| over a dense [0, pi] grid (-300 dB floor)
    solver_status::String
end

"""
    design_complex_fir_socp(n_taps, omegas, desired_complex, weights; n_dense=0) -> ComplexFIRResult

Complex-coefficient FIR `h = h_R + j h_I` via convex minimax SOCP (Lobo, Vandenberghe, Boyd & Lebret 1998;
Lu & Hinamoto 2003; contrast Karam & McClellan 1995 complex Remez) for asymmetric I/Q responses over the full
band `[-pi, pi]` (SSB, analytic bandpass, complex equalization):
`Re H = sum h_R cos(nw) + h_I sin(nw)`, `Im H = sum h_I cos(nw) - h_R sin(nw)`, minimizing the weighted
minimax complex error with `JuMP + Clarabel`. `desired_complex` / `weights` are vectors aligned with `omegas`
or callables of `w` (weight 0 = don't care); callables are also certified on a dense grid of `2 * Kd + 1`
points over `[-pi, pi]`, where `Kd = max(n_dense, 16 * n_taps)`.
"""
function design_complex_fir_socp(
    n_taps::Int,
    omegas::AbstractVector{<:Real},
    desired_complex,
    weights;
    n_dense::Int=0,
)::ComplexFIRResult
    N = n_taps
    N >= 2 || throw(ArgumentError("n_taps must be >= 2"))
    om = Float64.(omegas)
    (!isempty(om) && all(w -> isfinite(w) && -π <= w <= π, om)) ||
        throw(ArgumentError("omegas must be non-empty finite values in [-pi, pi]"))
    sample(f, w) = f isa AbstractVector ? f : map(f, w)
    D, W = ComplexF64.(sample(desired_complex, om)), Float64.(sample(weights, om))
    length(D) == length(W) == length(om) || throw(ArgumentError("desired_complex/weights must match omegas"))
    (all(isfinite, D) && all(w -> isfinite(w) && w >= 0.0, W)) ||
        throw(ArgumentError("desired_complex and weights must be finite (weights >= 0)"))
    C = [cos(w * n) for w in om, n in 0:(N - 1)]
    S = [sin(w * n) for w in om, n in 0:(N - 1)]
    x, delta, st = _minimax_socp([C S], [-S C], real.(D), imag.(D), W)
    h = complex.(x[1:N], x[(N + 1):end])

    Kd = max(n_dense, 16 * N)
    dense = !(desired_complex isa AbstractVector || weights isa AbstractVector)
    om_c = dense ? collect(range(-π, π; length=2Kd + 1)) : om
    Dc, Wc = dense ? (ComplexF64.(map(desired_complex, om_c)), Float64.(map(weights, om_c))) : (D, W)
    err = maximum(Wc .* abs.(complex_freq_response(h, om_c) .- Dc))
    pos = range(0.0, π; length=Kd + 1)
    db(H) = 20 .* log10.(max.(abs.(H), 1e-15))
    asym = maximum(abs.(db(complex_freq_response(h, pos)) .- db(complex_freq_response(h, -pos))))
    return ComplexFIRResult(h, delta, err, asym, st)
end

end # module ComplexSOCP
