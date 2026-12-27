# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module PhaseEngine

using DoubleFloats: Double64
using LinearAlgebra
using ..Spec
using ..SpectralFFTL
using ..Contracts
using ..AcousticImporters: MeasurementRecord, coherence_to_operator_c_support

export SchurCohnCertification,
    MinimumPhaseFactorResult,
    PhaseEvidenceItem,
    OperatorCResult,
    NaturalPhaseResult,
    ArbitraryPhaseCurve,
    ArbitraryPhaseBlend,
    UnifiedPhaseTarget,
    classify_phase_validity,
    certify_schur_cohn,
    certify_minphase_schur_cohn,
    certify_minphase_argument_principle,
    certify_minphase_auto,
    scaled_autocorrelation_residual,
    factor_minimum_phase_pei_lin,
    factor_minimum_phase_mian_nainer,
    factor_minimum_phase_orchard_willson,
    factor_minimum_phase_zero_extraction,
    herrmann_schuessler_power_poly,
    factor_minimum_phase_a9,
    kolmogorov_simpson_minphase_oracle,
    kolmogorov_trapezoidal_minphase_oracle,
    compute_operator_c,
    osm_measurement_to_phase_evidence,
    build_natural_phase_target,
    apply_causalization,
    build_arbitrary_phase_target,
    build_phase_target,
    synthesize_prescribed_phase_fir

include("SchurCohn.jl")
include("OperatorC.jl")
include("OpenSoundMeterBridge.jl")
include("SpectralFactorization.jl")
include("ZeroExtraction.jl")
include("ArbitraryPhase.jl")

end # module PhaseEngine
