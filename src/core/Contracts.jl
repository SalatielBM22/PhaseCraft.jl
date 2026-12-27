# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module Contracts

using SHA
using ..Spec

export PhasePolicyMode,
    PHASE_POLICY_LINEAR,
    PHASE_POLICY_MINIMUM,
    PHASE_POLICY_NATURAL,
    PHASE_POLICY_ARBITRARY,
    MinimumPhaseMethod,
    MP_AUTO_A9,
    MP_REAL_CEPSTRUM_PEI_LIN,
    MP_MIAN_NAINER_OFFCIRCLE,
    MP_ORCHARD_WILLSON_PD,
    MP_KOLMOGOROV_FFT,
    MP_KOLMOGOROV_SIMPSON,
    MP_UNIT_CIRCLE_EXTRACTION,
    PhaseEvidenceKind,
    EVIDENCE_KNOWN_MODEL,
    EVIDENCE_MEASURED,
    EVIDENCE_IMPULSE_RESPONSE,
    EVIDENCE_RECONSTRUCTED_MINIMUM,
    EVIDENCE_USER_PRESCRIBED,
    EVIDENCE_JUSTIFIED_CORRECTION,
    EVIDENCE_HEURISTIC,
    EVIDENCE_UNKNOWN,
    PhaseReferenceFrame,
    REF_FRAME_INTRINSIC,
    REF_FRAME_OBSERVED,
    NumericalValidity,
    NUM_VALID,
    NUM_FLOOR,
    NUM_UNDEFINED,
    ValidationStatus,
    VALIDATION_PASS,
    VALIDATION_WARN,
    VALIDATION_FAIL,
    DiagnosticSeverity,
    DIAG_INFO,
    DIAG_WARN,
    DIAG_ERROR,
    FinalSystemPhaseFrame,
    FINAL_FRAME_AS_OBSERVED,
    FINAL_FRAME_INTRINSIC,
    RePhaseExportFormat,
    REPHASE_WAV_F32,
    REPHASE_WAV_F64,
    REPHASE_WAV_PCM32,
    REPHASE_WAV_PCM24,
    REPHASE_WAV_PCM16,
    REPHASE_TXT_ASCII,
    REPHASE_BIN_F32,
    REPHASE_BIN_F64,
    REPHASE_BIN_INT32,
    REPHASE_BIN_INT16,
    REPHASE_C_HEADER,
    CodegenTargetFormat,
    CODEGEN_RUST_COEFFS,
    CODEGEN_RUST_FIR,
    CODEGEN_RUST_FIR_DS32,
    CODEGEN_SV_PKG,
    CODEGEN_SV_FIR,
    CODEGEN_AMARANTH_COEFFS,
    CODEGEN_AMARANTH_FIR,
    AbstractPhaseSolver,
    AbstractExportGate,
    ProductionExportBlockedError,
    ValidationArtifactMismatchError,
    ValidationDiagnostic,
    coefficients_fingerprint_sha256,
    coefficients_crc32

@enum PhasePolicyMode::UInt8 begin
    PHASE_POLICY_LINEAR = 1
    PHASE_POLICY_MINIMUM = 2
    PHASE_POLICY_NATURAL = 3
    PHASE_POLICY_ARBITRARY = 4
end

@enum MinimumPhaseMethod::UInt8 begin
    MP_AUTO_A9 = 1
    MP_REAL_CEPSTRUM_PEI_LIN = 2
    MP_MIAN_NAINER_OFFCIRCLE = 3
    MP_ORCHARD_WILLSON_PD = 4
    MP_KOLMOGOROV_FFT = 5
    MP_KOLMOGOROV_SIMPSON = 6
    MP_UNIT_CIRCLE_EXTRACTION = 7
end

@enum PhaseEvidenceKind::UInt8 begin
    EVIDENCE_KNOWN_MODEL = 1
    EVIDENCE_MEASURED = 2
    EVIDENCE_IMPULSE_RESPONSE = 3
    EVIDENCE_RECONSTRUCTED_MINIMUM = 4
    EVIDENCE_USER_PRESCRIBED = 5
    EVIDENCE_JUSTIFIED_CORRECTION = 6
    EVIDENCE_HEURISTIC = 7
    EVIDENCE_UNKNOWN = 8
end

@enum PhaseReferenceFrame::UInt8 begin
    REF_FRAME_INTRINSIC = 1
    REF_FRAME_OBSERVED = 2
end

@enum NumericalValidity::UInt8 begin
    NUM_VALID = 1
    NUM_FLOOR = 2
    NUM_UNDEFINED = 3
end

@enum ValidationStatus::UInt8 begin
    VALIDATION_PASS = 1
    VALIDATION_WARN = 2
    VALIDATION_FAIL = 3
end

@enum DiagnosticSeverity::UInt8 begin
    DIAG_INFO = 1
    DIAG_WARN = 2
    DIAG_ERROR = 3
end

@enum FinalSystemPhaseFrame::UInt8 begin
    FINAL_FRAME_AS_OBSERVED = 1
    FINAL_FRAME_INTRINSIC = 2
end

@enum RePhaseExportFormat::UInt8 begin
    REPHASE_WAV_F32 = 1
    REPHASE_WAV_F64 = 2
    REPHASE_WAV_PCM24 = 3
    REPHASE_WAV_PCM16 = 4
    REPHASE_TXT_ASCII = 5
    REPHASE_BIN_F32 = 6
    REPHASE_BIN_F64 = 7
    REPHASE_C_HEADER = 8
    REPHASE_WAV_PCM32 = 9
    REPHASE_BIN_INT32 = 10
    REPHASE_BIN_INT16 = 11
end

@enum CodegenTargetFormat::UInt8 begin
    CODEGEN_RUST_COEFFS = 1
    CODEGEN_RUST_FIR = 2
    CODEGEN_SV_PKG = 3
    CODEGEN_SV_FIR = 4
    CODEGEN_AMARANTH_COEFFS = 5
    CODEGEN_AMARANTH_FIR = 6
    CODEGEN_RUST_FIR_DS32 = 7
end

abstract type AbstractPhaseSolver end
abstract type AbstractExportGate end

"""
    ProductionExportBlockedError(message, codes)

Thrown by the fail-closed ExportGate when production serialization is attempted
from a realization whose canonical validation status is `VALIDATION_FAIL` without `force=true`.
"""
struct ProductionExportBlockedError <: Exception
    message::String
    codes::Vector{String}
end

Base.showerror(io::IO, e::ProductionExportBlockedError) =
    print(io, "ProductionExportBlockedError: ", e.message)

"""
    ValidationArtifactMismatchError(message, expected_sha256, actual_sha256)

Thrown when the coefficient vector passed to an exporter does not match the
SHA-256 fingerprint recorded in the `PlantValidationReport`. Never bypassed by `force=true`.
"""
struct ValidationArtifactMismatchError <: Exception
    message::String
    expected_sha256::String
    actual_sha256::String
end

Base.showerror(io::IO, e::ValidationArtifactMismatchError) =
    print(io, "ValidationArtifactMismatchError: ", e.message)

"""
    ValidationDiagnostic

Single structured diagnostic entry emitted by `PlantValidation` and consumed by `ExportGate`.
"""
struct ValidationDiagnostic
    code::String
    severity::DiagnosticSeverity
    message::String
    measured::Float64
    limit::Float64
end

"""
    coefficients_fingerprint_sha256(taps::AbstractVector{<:Real}) -> String

Compute canonical lowercase hex SHA-256 fingerprint over contiguous little-endian IEEE 754 Float64 tap bytes.
"""
function coefficients_fingerprint_sha256(taps::AbstractVector{<:Real})::String
    buf = Vector{Float64}(undef, length(taps))
    @inbounds for i in eachindex(taps)
        val = Float64(taps[i])
        # Normalize -0.0 to +0.0 for deterministic cross-platform hashing
        buf[i] = val == 0.0 ? 0.0 : htol(val)
    end
    bytes = reinterpret(UInt8, buf)
    return bytes2hex(SHA.sha256(bytes))
end

"""
    coefficients_crc32(taps::AbstractVector{<:Real}) -> UInt32

Compute IEEE 802.3 CRC32 over contiguous little-endian Float32 tap bytes (firmware parity).
"""
function coefficients_crc32(taps::AbstractVector{<:Real})::UInt32
    buf = Vector{Float32}(undef, length(taps))
    @inbounds for i in eachindex(taps)
        v = Float32(taps[i])
        buf[i] = v == 0.0f0 ? 0.0f0 : htol(v)
    end
    bytes = reinterpret(UInt8, buf)
    crc = UInt32(0xFFFFFFFF)
    @inbounds for b in bytes
        crc ⊻= UInt32(b)
        for _ in 1:8
            mask = UInt32(0) - (crc & UInt32(1))
            crc = (crc >> 1) ⊻ (UInt32(0xEDB88320) & mask)
        end
    end
    return ~crc
end

end # module Contracts
