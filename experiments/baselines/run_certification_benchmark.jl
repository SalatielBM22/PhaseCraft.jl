#!/usr/bin/env julia
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Stopband certification on 600 quantized FIR filters: discrete 8N-point FFT grid vs. ContinuousBounds.
# Usage: julia --project=. experiments/baselines/run_certification_benchmark.jl

using Dates
using JSON3
using Random
using Statistics
using PhaseCraft
using PhaseCraft.ContinuousBounds: bound_fir_band_continuous, certify_fir_stopband_continuous
using PhaseCraft.FilipRemez: design_remez_highpass, design_remez_lowpass
using PhaseCraft.FixedPoint: QFormatSpec
using PhaseCraft.HalfBandAndCIC: design_halfband_vaidyanathan_nguyen
using PhaseCraft.ManifestV0Exporter: quantize_taps_to_int64
using PhaseCraft.SpectralFFTL: SpectralWorkspace, eval_freq_response!, next_pow2
using PhaseCraft.TfsAndApodizing: _factor_pd_minphase_kolmogorov
using PhaseCraft.WindowCatalog: build_window, kaiser_window

const SEED = 20261222
const ORDERS = (31, 63, 127, 255, 511)
const FORMATS = ("Q1.15" => QFormatSpec(1, 15), "Q1.17" => QFormatSpec(1, 17), "Q1.23" => QFormatSpec(1, 23))
const FAMILIES = (:remez_lowpass, :remez_highpass, :windowed, :half_band, :minphase_pd)
const REPS = 8 # 5 orders * 3 formats * 5 families * 8 = 600
const FP_TOL_DB = 1e-6 # differences below this are Float64 noise, not a missed peak
const OUT_PATH = joinpath(@__DIR__, "results", "certification_600_summary.json")

db(x) = 20.0 * log10(max(x, 1e-15))

# One random design -> (taps, stopband). Transition widths scale as 1/N, giving ~40-90 dB designs.
function design(rng, family::Symbol, N::Int, rep::Int)
    tw = 2π * (2.2 + 1.8 * rand(rng)) / N
    if family === :half_band
        wp = 0.5π - 0.5 * tw
        return design_halfband_vaidyanathan_nguyen(N, wp).taps, (π - wp, Float64(π))
    end
    wc = π * (0.25 + 0.5 * rand(rng))
    lo, hi = wc - tw / 2, wc + tw / 2
    if family === :remez_highpass
        return design_remez_highpass(N, lo, hi).taps_f64, (0.0, lo)
    elseif family === :remez_lowpass
        return design_remez_lowpass(N, lo, hi).taps_f64, (hi, Float64(π))
    elseif family === :minphase_pd
        h = design_remez_lowpass(N, lo, hi; sb_weight=10.0).taps_f64
        return _factor_pd_minphase_kolmogorov(h, N; pd_lift_db=-100.0), (hi, Float64(π))
    end
    # windowed sinc: Kaiser on odd repetitions, Albrecht on even ones
    win = isodd(rep) ? kaiser_window(N, 5.0 + 4.0 * rand(rng)) : build_window(Symbol(:albrecht_, rand(rng, 3:6)), N)
    c = (N - 1) / 2
    h = [win[n + 1] * (n == c ? wc / π : sin(wc * (n - c)) / (π * (n - c))) for n in 0:(N - 1)]
    return h ./ sum(h), (min(wc + 2tw, 0.95π), Float64(π))
end

mag(h, w) = abs(evalpoly(cis(-w), h))

function golden_max(f, a, b)
    r = (sqrt(5.0) - 1) / 2
    for _ in 1:40
        d = r * (b - a)
        f(b - d) > f(a + d) ? (b = a + d) : (a = b - d)
    end
    return f((a + b) / 2)
end

bin_magnitudes(ws, h) = abs.(eval_freq_response!(Vector{ComplexF64}(undef, ws.n_rfft), ws, h))
band_bins(M, (lo, hi)) = [k for k in 0:(M ÷ 2) if lo <= 2π * k / M <= hi]

# Dense grid, then golden-section search around its three largest local maxima; band edges included
function true_peak(ws, h, band)
    M, H = ws.n_fft, bin_magnitudes(ws, h)
    ks = band_bins(M, band)
    at(k) = get(H, k + 1, 0.0)
    peaks = filter(k -> at(k) >= at(k - 1) && at(k) >= at(k + 1), ks)
    top = partialsort(peaks, 1:min(3, length(peaks)); by=at, rev=true)
    dw = 2π / M
    refined = [golden_max(w -> mag(h, w), max(band[1], (k - 1) * dw), min(band[2], (k + 1) * dw)) for k in top]
    return max(maximum(at, ks), mag(h, band[1]), mag(h, band[2]), maximum(refined; init=0.0))
end

function certify(h, band, N, ws8, ws_dense)
    H8 = bin_magnitudes(ws8, h)
    grid = maximum(k -> H8[k + 1], band_bins(ws8.n_fft, band))
    # One timing per filter; the reported median runs over the 120 filters of each order
    fixed, t_fixed = @timed bound_fir_band_continuous(h, band...; n_fft=16N)
    # Same target rule as ExportGate telemetry: the filter's own nominal level
    req_db = clamp(-db(fixed.grid_max_mag), 40.0, 180.0)
    (; bound), t_adaptive = @timed certify_fir_stopband_continuous(h, band..., req_db)
    truth = true_peak(ws_dense, h, band)
    miss_db = db(truth) - db(grid)
    edge_miss_db = db(truth) - db(max(grid, mag(h, band[1]), mag(h, band[2])))
    return (; N, miss_db, edge_miss_db, ms_fixed=1e3t_fixed, ms_adaptive=1e3t_adaptive,
        slack_fixed=fixed.continuous_upper_db - db(truth), slack_adaptive=bound.continuous_upper_db - db(truth),
        violated=truth > fixed.continuous_upper_mag || truth > bound.continuous_upper_mag)
end

function summarize(rows)
    p95(f) = quantile(f.(rows), 0.95)
    med(f) = median(f.(rows))
    return Dict{String, Any}(
        "n_filters" => length(rows),
        "envelope_violations" => count(r -> r.violated, rows),
        "grid_8N_underestimates" => count(r -> r.miss_db > FP_TOL_DB, rows),
        "grid_8N_underestimates_over_0p1_db" => count(r -> r.miss_db > 0.1, rows),
        "grid_8N_plus_edges_underestimates" => count(r -> r.edge_miss_db > FP_TOL_DB, rows),
        "grid_8N_plus_edges_underestimates_over_0p1_db" => count(r -> r.edge_miss_db > 0.1, rows),
        "grid_8N_plus_edges_miss_db_max" => maximum(r -> r.edge_miss_db, rows),
        "grid_8N_miss_db_median" => med(r -> r.miss_db), "grid_8N_miss_db_max" => maximum(r -> r.miss_db, rows),
        "slack_16N_db_median" => med(r -> r.slack_fixed), "slack_16N_db_p95" => p95(r -> r.slack_fixed),
        "slack_adaptive_db_median" => med(r -> r.slack_adaptive), "slack_adaptive_db_p95" => p95(r -> r.slack_adaptive),
        "time_16N_ms_median" => med(r -> r.ms_fixed), "time_adaptive_ms_median" => med(r -> r.ms_adaptive),
    )
end

function main()
    rng = MersenneTwister(SEED)
    rows = NamedTuple[]
    for N in ORDERS
        ws8, ws_dense = SpectralWorkspace(next_pow2(8N)), SpectralWorkspace(max(65_536, next_pow2(128N)))
        for (fmt, q) in FORMATS, family in FAMILIES, rep in 1:REPS
            h, band = design(rng, family, N, rep)
            h_q = quantize_taps_to_int64(h, q) ./ exp2(q.frac_bits)
            isempty(rows) && certify(h_q, band, N, ws8, ws_dense) # compile before the first timing
            push!(rows, merge((; fmt, family), certify(h_q, band, N, ws8, ws_dense)))
        end
        println("N = $N done"); flush(stdout)
    end
    @assert length(rows) == 600
    total = summarize(rows)
    @assert total["envelope_violations"] == 0 "ContinuousBounds envelope violated: $(filter(r -> r.violated, rows))"

    # Full hash of the measured code; "-dirty" flags uncommitted changes
    git_commit = readchomp(`git -C $(@__DIR__) describe --always --dirty --abbrev=40 --exclude='*'`)
    summary = Dict{String, Any}(
        "git_commit" => git_commit, "date_utc" => string(now(UTC)), "seed" => SEED, "julia_version" => string(VERSION),
        "cpu" => Sys.CPU_NAME, "os" => string(Sys.KERNEL), "arch" => string(Sys.ARCH),
        "total" => total,
        "by_order" => [merge(Dict{String, Any}("N" => N), summarize(filter(r -> r.N == N, rows))) for N in ORDERS],
        "by_family" => Dict(String(f) => summarize(filter(r -> r.family === f, rows)) for f in FAMILIES),
    )
    mkpath(dirname(OUT_PATH))
    open(io -> JSON3.pretty(io, summary), OUT_PATH, "w")
    r4(x) = x isa Integer ? x : round(x; sigdigits=4)
    for d in [summary["by_order"]; [total]]
        println(get(d, "N", "all"), " | ", join(("$k=$(r4(d[k]))" for k in sort!(collect(keys(d))) if k != "N"), " "))
    end
    println("Wrote $OUT_PATH")
end

main()
