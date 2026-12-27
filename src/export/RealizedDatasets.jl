# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# One place that turns compiled results into a `RealizationDataset`, so LaTeX and plots always show the same filter.
module RealizedDatasets

using ..RealizationAnalysis: PoleZeroAnalysis, RealizationDataset, allpass_pole_zero, analyze_realization, warped_pole_zero
using ..WarpedFIR: eval_wfir_time_domain

export manifest_prototype, warped_fir_dataset, sampled_ir_dataset

"""
    manifest_prototype(manifest; ways=nothing) -> (taps, fs_hz, topology)

Realized prototype filter of a `v0.1.0` manifest: polyphase banks are re-interleaved, the stages of a multistage cascade
become one FIR at the highest rate (`FIR_MULTISTAGE`), and the `ways` of a crossover are summed. `fs_hz` is the rate at which
the taps run, which for a rate converter is not always the input rate.
"""
function manifest_prototype(manifest::AbstractDict; ways=nothing)
    payload = manifest["payload"]
    banks, topo = payload["banks"], String(payload["topology"])
    scale = exp2(Int(payload["fixedPoint"]["coeffFormat"]["fracBits"]))
    fs_in, fs_out = Float64(payload["clocking"]["inputSampleRateHz"]), Float64(payload["clocking"]["outputSampleRateHz"])
    if topo == "FIR_POLYPHASE" && startswith(String(banks[1]["bankId"]), "stage")
        # Decimator stage k runs at fs_in / 2^(k-1), upsampler stage k (from 0) at fs_in * 2^k
        top = max(fs_in, fs_out)
        h = [1.0]
        for (k, b) in enumerate(banks)
            step = fs_in > fs_out ? 1 << (k - 1) : round(Int, top / fs_in) >> (k - 1)
            h = _cascade_stage(h, Float64.(b["tapsInt"]) ./ scale, step)
        end
        return (taps=h, fs_hz=top, topology="FIR_MULTISTAGE")
    end
    taps = if ways !== nothing
        sum(w.taps_q for w in ways)
    elseif topo == "FIR_POLYPHASE" && length(banks) > 1
        Float64[Float64(b["tapsInt"][r]) / scale for r in eachindex(banks[1]["tapsInt"]) for b in banks]
    else
        Float64[Float64(t) / scale for t in banks[1]["tapsInt"]]
    end
    # A rational resampler filters at L * fs_in; a folded decimator and the sub-filters of a transposed Farrow, at the output rate
    fs = banks[1]["bankId"] == "sinc_main" ? Float64(lcm(Int(fs_in), Int(fs_out))) :
        topo == "FARROW_TRANSPOSED" || (topo == "FIR_SYMMETRIC_FOLDED" && fs_in > fs_out) ? fs_out : fs_in
    return (taps=taps, fs_hz=fs, topology=topo)
end

# Convolution of `h` with the taps `g` of a stage that runs `step` times slower
function _cascade_stage(h::Vector{Float64}, g::Vector{Float64}, step::Int)::Vector{Float64}
    y = zeros(Float64, length(h) + (length(g) - 1) * step)
    for (k, gk) in enumerate(g)
        gk == 0.0 || (@views y[((k - 1) * step + 1):((k - 1) * step + length(h))] .+= gk .* h)
    end
    return y
end

"""Dataset of a quantized warped FIR: sampled response, exact warped poles and zeros, and its own weights."""
function warped_fir_dataset(res, cert, name::AbstractString)::RealizationDataset
    imp = zeros(Float64, 2048); imp[1] = 1.0
    return analyze_realization(eval_wfir_time_domain(cert.weights_q, cert.lambda_q, imp), res.fs_hz; name=name,
        topology="WARPED_FIR", pz=warped_pole_zero(cert.weights_q, cert.lambda_q, Symbol(res.phase_mode)), coeffs=cert.weights_q)
end

"""Dataset of a result known by its sampled impulse response (all-pass fractional delay, spline kernel)."""
function sampled_ir_dataset(res, workflow::AbstractString, name::AbstractString)::RealizationDataset
    design = hasproperty(res, :design) ? res.design : nothing
    pz = hasproperty(design, :schur_cohn) ? allpass_pole_zero(design.a, :non_minimum_phase) :
        PoleZeroAnalysis(ComplexF64[], ComplexF64[], NaN, 0.0, :not_applicable, :not_applicable)
    return analyze_realization(Float64.(res.sampled_ir), res.fs_hz; name=name, pz=pz, coeffs=nothing,
        topology=hasproperty(res, :method) ? uppercase(String(res.method)) : workflow)
end

end # module RealizedDatasets
