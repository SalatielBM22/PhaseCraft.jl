# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# One place that turns compiled results into a `RealizationDataset`, so LaTeX and plots always show the same filter.
module RealizedDatasets

using ..RealizationAnalysis: PoleZeroAnalysis, RealizationDataset, allpass_pole_zero, analyze_realization, warped_pole_zero
using ..WarpedFIR: eval_wfir_time_domain

export manifest_prototype, warped_fir_dataset, sampled_ir_dataset

"""
    manifest_prototype(manifest; ways=nothing) -> (taps, fs_hz, topology)

Realized prototype filter of a `v0.1.0` manifest: polyphase banks are re-interleaved, the `ways` of a crossover
are summed, and folded decimators are referred to the output rate at which their taps run.
"""
function manifest_prototype(manifest::AbstractDict; ways=nothing)
    payload = manifest["payload"]
    banks, topo = payload["banks"], String(payload["topology"])
    scale = exp2(Int(payload["fixedPoint"]["coeffFormat"]["fracBits"]))
    taps = if ways !== nothing
        sum(w.taps_q for w in ways)
    elseif topo == "FIR_POLYPHASE" && length(banks) > 1
        Float64[Float64(b["tapsInt"][r]) / scale for r in eachindex(banks[1]["tapsInt"]) for b in banks]
    else
        Float64[Float64(t) / scale for t in banks[1]["tapsInt"]]
    end
    fs_in, fs_out = Float64(payload["clocking"]["inputSampleRateHz"]), Float64(payload["clocking"]["outputSampleRateHz"])
    return (taps=taps, fs_hz=(topo == "FIR_SYMMETRIC_FOLDED" && fs_in > fs_out) ? fs_out : fs_in, topology=topo)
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
    fs = hasproperty(res, :fs_hz) ? Float64(res.fs_hz) : hasproperty(design, :fs_hz) ? Float64(design.fs_hz) : 48_000.0
    pz = hasproperty(design, :schur_cohn) ? allpass_pole_zero(design.a, :non_minimum_phase) :
        PoleZeroAnalysis(ComplexF64[], ComplexF64[], NaN, 0.0, :not_applicable, :not_applicable)
    return analyze_realization(Float64.(res.sampled_ir), fs; name=name, pz=pz, coeffs=nothing,
        topology=hasproperty(res, :method) ? uppercase(String(res.method)) : workflow)
end

end # module RealizedDatasets
