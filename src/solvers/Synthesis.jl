# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module Synthesis

using FFTL
using LinearAlgebra
using Statistics
using ..Spec
using ..SpectralFFTL
using ..PhaseEngine: certify_minphase_schur_cohn
using ..FixedPoint: quantize_taps, compute_preringing_db
using ..WindowCatalog: bessel_i0, kaiser_window, dolph_chebyshev_window, build_window

export SynthesisResult,
    makima_interp,
    hz_to_erb,
    erb_bandwidth_hz,
    smooth_fractional_octave,
    smooth_erb,
    smooth_fdw,
    kaiser_window,
    dolph_chebyshev_window,
    kirkeby_eq_response,
    synthesize_linear_wls_qr,
    synthesize_linear_windowed,
    synthesize_minphase_kolmogorov,
    minphase_response,
    synthesize_minphase_dhct,
    synthesize_mixed_kirkeby,
    synthesize_apodizing,
    synthesize_fir,
    certify_minphase_schur_cohn,
    quantize_taps,
    compute_preringing_db,
    compute_erb_weights

include("WindowingAndEQ.jl")
include("LinearWLS.jl")
include("PhaseSynthesis.jl")

end # module Synthesis
