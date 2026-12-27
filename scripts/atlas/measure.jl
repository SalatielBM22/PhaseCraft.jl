# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Measures a delivered filter from the files on disk (manifest, report or WAV) by direct sums, sharing no code with src/.

at(h, w) = evalpoly(cis(-w), h) # response of the taps h at w rad per sample
db(x) = 20log10(max(abs(x), 1e-300))
grid(a, b, n) = range(Float64(a), Float64(b); length=n)

function read_manifest(path)
    p = JSON3.read(read(path, String))["payload"]
    scale = big(2.0)^p["fixedPoint"]["coeffFormat"]["fracBits"]
    rate(k) = Float64(p["clocking"][k])
    return (gain=parse(Float64, p["bitGrowthAndGain"]["nominalPassbandGainDecimal"]), topology=String(p["topology"]), ids=[String(b["bankId"]) for b in p["banks"]], banks=[Float64.(big.(b["tapsInt"]) ./ scale) for b in p["banks"]],
        fs_in=rate("inputSampleRateHz"), fs_out=rate("outputSampleRateHz"))
end

"""
What was delivered: `H(f_hz)`, the rate `fs` at which it runs, and the name of the structure. `banks` holds the coefficients.
`floor_db` is how far below the peak the plot, which has only Float64 accuracy or a cut impulse response, must still agree.
"""
function delivered(recipe, dir, manifest_path)
    wf, spec, fs = recipe["workflow"], recipe["specification"], Float64(recipe["specification"]["fs_hz"])
    rows(suffix) = filter(endswith(suffix), readdir(dir; join=true))
    report() = JSON3.read(read(only(rows("_report.json")), String))
    m = manifest_path === nothing ? nothing : read_manifest(manifest_path)
    if wf == "IIR_SYNTHESIS"
        r = report()
        H(f) = (z = cispi(-2f / fs); r["q2_30_gain"] * prod(evalpoly(z, (s["b0"], s["b1"], s["b2"])) / evalpoly(z, (1.0, s["a1"], s["a2"])) for s in r["q2_30_sections"]))
        return (; H, fs, structure="IIR", banks=Vector{Float64}[], floor_db=-80.0, denominators=[[1.0, s["a1"], s["a2"]] for s in r["q2_30_sections"]])
    elseif wf == "WARPED_FIR"
        l, w = report()["lambda_q"], only(m.banks)
        warped(f) = (z = cispi(-2f / fs); evalpoly((z - l) / (1 - l * z), w))
        return (; H=warped, fs, structure="warped FIR", banks=m.banks, floor_db=-60.0)
    elseif get(recipe["design"], "method", "") in ("thiran_allpass", "wls_allpass")
        r = report()
        allpass(f) = (z = cispi(-2f / fs); evalpoly(z, Tuple(r["b"])) / evalpoly(z, Tuple(r["a"])))
        return (; H=allpass, fs, structure="all-pass", banks=Vector{Float64}[], floor_db=-80.0, denominators=[Float64.(r["a"])])
    elseif get(recipe["design"], "method", "") == "omoms5"
        h = vec(WAV.wavread(only(rows("f64.wav")))[1])
        return (; H=f -> at(h, 2π * f / fs), fs, structure="sampled kernel", banks=[h], floor_db=-100.0)
    elseif haskey(spec, "multiway_crossover")
        return (; H=f -> sum(at(b, 2π * f / fs) for b in m.banks), fs, structure="crossover", banks=m.banks, floor_db=-80.0)
    elseif startswith(m.topology, "FARROW")
        rate = m.topology == "FARROW_TRANSPOSED" ? m.fs_out : m.fs_in
        return (; H=f -> at(m.banks[1], 2π * f / rate), fs=rate, structure="Farrow", banks=m.banks, floor_db=-100.0)
    elseif startswith(m.ids[1], "stage")
        # A half-band stage runs at the higher of its two rates; the base stage runs at the lower rate of the converter
        low, top, k = minmax(m.fs_in, m.fs_out)..., length(m.banks)
        rates = m.fs_in > m.fs_out ? [top / 2.0^(i - 1) for i in 1:k] : [low * 2.0^(i - 1) for i in 1:k]
        cascade(f) = prod(at(b, 2π * f / r) for (b, r) in zip(m.banks, rates))
        return (; H=cascade, fs=top, structure="cascade", banks=m.banks, floor_db=-100.0)
    end
    rate = haskey(spec, "cic") ? m.fs_out : m.ids[1] == "sinc_main" ? Float64(lcm(Int(m.fs_in), Int(m.fs_out))) :
        m.topology == "FIR_HALF_BAND" ? max(m.fs_in, m.fs_out) : m.fs_in
    h = only(m.banks)
    # A searched FLOAT32 or FLOAT64 filter is plotted as such, and its manifest rounds the taps again to integers
    floor_db = haskey(recipe["design"], "phase_classes") && startswith(recipe["quantization"]["coeff_format"], "FLOAT") ? -60.0 : -100.0
    return (; H=f -> at(h, 2π * f / rate), fs=rate, structure="FIR", banks=m.banks, floor_db, gain=m.gain)
end

"""Largest difference in dB between the plotted magnitude and the delivered filter, where the plot is above the floor. NaN for a plot with nothing to compare."""
function plotted_error_db(freq, d)
    f, mag = Float64.(freq["freqs_hz"]), Float64.(freq["mag_db"])
    all(isfinite, mag) || return NaN
    top = maximum(mag)
    picks = filter(k -> mag[k] > top + d.floor_db, unique(round.(Int, grid(1, length(f), 97))))
    return maximum(k -> abs(db(d.H(f[k])) - mag[k]), picks; init=isempty(picks) ? NaN : 0.0)
end

"""
The response that the limits of the recipe are about, with its passband and stopbands in Hz and the gain it should have.
`nothing` if the recipe draws no bands.
"""
function bands(recipe, d)
    spec, des = recipe["specification"], recipe["design"]
    wp, ws, half = get(spec, "passband_edge", nothing), get(spec, "stopband_edge", nothing), d.fs / 2
    if d.structure == "cascade"
        m, low = d.fs, Float64(min(spec["fs_hz"], d.fs))
        low = spec["direction"] == "downsample" ? d.fs / spec["rate_factor"] : low
        folds = [(k * low - 0.4535low, min(k * low + 0.4535low, m / 2)) for k in 1:(round(Int, m / low)÷2)]
        return (H=d.H, pass=(0.0, 0.4535low), stops=[(0.4995low, low / 2); folds], gain=1.0)
    elseif d.structure == "Farrow"
        # Continuous-time response of the interpolator: the taps at 128 delays inside one sample
        N, phases = length(d.banks[1]), ((0:127) .+ 0.5) ./ 128 .- 0.5
        taps = [evalpoly.(mu, zip(d.banks...)) for mu in phases]
        image(f) = (w = 2π * f / d.fs; sum(at(h, w) * cis(w * ((N - 1) / 2 + mu)) for (h, mu) in zip(taps, phases)) / 128)
        edge = spec["passband_edge"] * half
        return (H=image, pass=(0.0, edge), stops=[(r * d.fs - edge, r * d.fs + edge) for r in 1:des["farrow_n_images"]], gain=1.0)
    elseif d.structure != "FIR"
        return nothing
    elseif haskey(spec, "cic")
        N, R, M = (spec["cic"][k] for k in ("stages", "rate_change", "diff_delay"))
        cic(f) = f == 0 ? 1.0 : (x = π * f / d.fs; (sin(M * x) / (R * M * sin(x / R)))^N)
        return (H=f -> d.H(f) * cic(f), pass=(0.0, wp * half), stops=[(ws * half, half)], gain=1.0)
    elseif get(des, "topology", "") == "half_band"
        return (H=d.H, pass=(0.0, wp * half), stops=[((1 - wp) * half, half)], gain=1.0)
    elseif get(des, "topology", "") == "rational_sinc"
        fs_in, fs_out = Float64(spec["fs_hz"]), Float64(spec["output_sample_rate_hz"])
        edge = min(fs_in, fs_out) / 2
        return (H=d.H, pass=(0.0, (1 - des["transition_ratio"]) * edge), stops=[(edge, half)], gain=1.0)
    elseif wp !== nothing && ws !== nothing
        return (H=d.H, pass=(0.0, wp * half), stops=[(ws * half, half)], gain=get(des, "method", "") == "csd_local_search" ? d.gain : 1.0)
    end
    return nothing
end

"""Frequencies where the recipe itself fixes the level in dB: the centre of a lone equalizer band or the corner of a lone crossover."""
function fixed_levels(recipe)
    spec, levels = recipe["specification"], Tuple{Float64, Float64}[]
    haskey(spec, "measurement") && return levels
    eq, xo = get(spec, "parametric_eq", []), get(spec, "crossovers", [])
    if length(eq) == 1 && isempty(xo)
        b, pre = only(eq), get(spec, "preamp_db", 0.0)
        b["kind"] == "peaking" && push!(levels, (b["fc_hz"], pre + b["gain_db"]))
        b["kind"] == "low_shelf" && push!(levels, (20.0, pre + b["gain_db"]), (20000.0, pre))
        b["kind"] == "high_shelf" && push!(levels, (20.0, pre), (20000.0, pre + b["gain_db"]))
    elseif length(xo) == 1 && isempty(eq) && only(xo)["pass_type"] != "band_pass"
        level = get(Dict("butterworth" => -10log10(2), "linkwitz_riley" => -20log10(2)), only(xo)["family"], nothing)
        level === nothing || push!(levels, (only(xo)["fc_hz"], level))
    end
    return levels
end

function band_numbers(b, n)
    mags((lo, hi)) = [abs(b.H(f)) for f in grid(lo, hi, n)]
    pass = mags(b.pass)
    return Dict{String, Any}("ripple_db" => db(maximum(pass)) - db(minimum(pass)), "gain_error_db" => maximum(abs, db.(extrema(pass) ./ b.gain)),
        "attenuation_db" => db(b.gain) - db(maximum(s -> maximum(mags(s)), b.stops)))
end

function measure(result, recipe, data, dir)
    path = hasproperty(result, :manifest_path) ? result.manifest_path : nothing
    path === nothing || verify_manifest(String(path))
    d = delivered(recipe, dir, path)
    out = Dict{String, Any}("structure" => d.structure, "plot_rate_ok" => d.fs == data["fs_hz"], "response_error_db" => plotted_error_db(data["freq"], d))
    b = bands(recipe, d)
    if b !== nothing
        n = d.structure == "Farrow" ? 400 : 16 * maximum(length, d.banks)
        merge!(out, band_numbers(b, n))
    end
    haskey(d, :denominators) && (out["pole_radius"] = maximum(pole_radius, d.denominators))
    levels = fixed_levels(recipe)
    isempty(levels) || (out["level_error_db"] = maximum(((f, want),) -> abs(db(d.H(f)) - want), levels))
    if d.structure == "all-pass"
        # A Thiran all-pass has the requested delay at DC by definition; a least-squares one spreads its error over the band
        delay, edge = recipe["specification"]["target_delay_samples"], recipe["specification"]["passband_edge"]
        off(w) = abs(angle(d.H(w * d.fs / 2π) * cis(w * delay))) / w
        out["delay_error_samples"] = recipe["design"]["method"] == "thiran_allpass" ? off(0.01π) : maximum(off, grid(0.01, edge * π, 400))
        recipe["design"]["method"] == "thiran_allpass" || (out["stated_delay_error_samples"] = JSON3.read(read(only(filter(endswith("_report.json"), readdir(dir; join=true))), String))["max_phase_delay_err"])
        out["gain_error_db"] = maximum(f -> abs(db(d.H(f))), grid(0, d.fs / 2, 200))
    end
    return out
end

"""Largest pole magnitude of `1 / (a[1] + a[2] z^-1 + ...)`, from the eigenvalues of the companion matrix."""
function pole_radius(a)
    n = length(a) - 1
    return maximum(abs, eigvals([i == 1 ? -a[j + 1] / a[1] : Float64(i == j + 1) for i in 1:n, j in 1:n]))
end

"""The judge itself must refuse filters that are plainly wrong: all zeros, a scaled impulse, and a limit that nobody measured."""
function check_judge()
    recipe = Dict("specification" => Dict("passband_edge" => 0.2, "stopband_edge" => 0.4, "min_stopband_atten_db" => 40.0), "design" => Dict())
    for h in (zeros(9), [0.01; zeros(8)])
        d = (H=f -> at(h, 2π * f / 48e3), fs=48e3, structure="FIR", banks=[h], gain=1.0)
        b = bands(recipe, d)
        isempty(judge(band_numbers(b, 100), recipe)) && error("the judge accepts the broken filter $h")
    end
    isempty(judge(Dict{String, Any}(), recipe)) && error("the judge accepts a limit that was not measured")
    flat = (H=f -> 1.0, floor_db=-60.0)
    for mag in (fill(NaN, 9), fill(-Inf, 9))
        isnan(plotted_error_db(Dict("freqs_hz" => 1.0:9.0, "mag_db" => mag), flat)) || error("the judge accepts a plot of $(mag[1])")
    end
    0.9899 < pole_radius([1.0, 0.0, 0.0, 0.970299]) < 0.9901 && !isempty(judge(Dict{String, Any}("pole_radius" => 1.0), Dict("specification" => Dict(), "design" => Dict()))) ||
        error("the judge accepts a pole on the unit circle")
end

"""The rules that a filter breaks. An attenuation, ripple or imaging limit that the recipe states and nothing measured is itself a failure, and so is a NaN. The other limits are left to the compiler."""
function judge(m, recipe)
    spec, broken = recipe["specification"], String[]
    need(key, ok, what) = haskey(m, key) && !ok(m[key]) && push!(broken, "$what: $(m[key])")
    need("plot_rate_ok", identity, "the plot uses another sample rate")
    need("response_error_db", <(0.01), "dB between the plot and the delivered file")
    # The droop of a linear or cubic Lagrange interpolator is part of its definition
    gain_tol = max(0.1, 1.001 * get(spec, "max_passband_ripple_db", 0.0), get(recipe["design"], "method", "") == "lagrange_farrow" ? 0.4 : 0.0)
    need("gain_error_db", <(gain_tol), "dB of passband gain error")
    need("level_error_db", <(0.5), "dB of error at the frequency that the recipe fixes")
    need("pole_radius", <(1), "is the largest pole magnitude")
    # The error that a least-squares all-pass spreads over the band must be the one that the report states
    stated = get(m, "stated_delay_error_samples", 0.0)
    need("delay_error_samples", x -> abs(x - stated) < 0.01 && x < 0.5, "samples of delay error, stated $stated (a plain delay line reaches 0.5)")
    for (limit, key, met, stated) in (("min_stopband_atten_db", "attenuation_db", (x, l) -> x >= l - 1e-6, >(0)), ("max_passband_ripple_db", "ripple_db", (x, l) -> x <= l + 1e-6, isfinite),
        ("max_imaging_db", "attenuation_db", (x, l) -> x >= -l - 1e-6, isfinite))
        haskey(spec, limit) && stated(spec[limit]) || continue
        haskey(m, key) ? met(m[key], spec[limit]) || push!(broken, "$key = $(m[key]), and $limit = $(spec[limit])") : push!(broken, "$limit is stated but was not measured")
    end
    return broken
end
