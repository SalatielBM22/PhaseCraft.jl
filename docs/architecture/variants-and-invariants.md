<!-- SPDX-License-Identifier: Apache-2.0 -->

# Variants and Scientific Invariants

## 1. Orthogonal Variant Axes

| Axis | Supported Variants | Governing Module |
| :--- | :--- | :--- |
| **V1 — Approximation Norm / Solver** | Filip (2016) Remez ($L_\infty$), Householder-QR WLS ($L_2$), IRLS/PCLS ($L_p$), Kaiser/Dolph–Chebyshev Window, Convex Autocorrelation LP/SOCP/KYP-SDP, Reweighted-$L_1$ Sparse LP/FISTA, FWL MILP | `src/solvers/` |
| **V2 — Phase Policy** | Linear (Types I–IV), Minimum (Problems A/B/C), Maximum (time-reversed), Natural (Operator C), Mixed (Kirkeby), Apodizing (Craven), Arbitrary (phase/GD curve or GD blend) | `src/phase/` |
| **V3 — Multirate / ASRC Topology** | Vaidyanathan–Nguyen Half-Band, Hogenauer CIC + inverse-sinc compensation FIR, Vesma–Saramäki Modified Farrow (interpolation), Transposed Farrow (decimation), Unser B-Splines / O-MOMS | `src/multirate/` |
| **V4 — Target Arithmetic / Quantization** | `Float64`, `Float32`, `Q1.15`, `Q1.17`, `Q1.23`, `Q1.31`, arbitrary signed `Q_{m.n}` (up to 48-bit JSON-safe integers) | `src/quantize/` |
| **V5 — Target Hardware / Export Format** | `dsp-coeff-manifest` v0 (`OpenStrata`/`TesseraSyn` Amaranth), rePhase (`WAV f32/f64/PCM24/PCM16`, `TXT`, `BIN`, `C`), Gowin SV (`PARALLEL`/`TDM`), ABNT/IBGE tables & vector plots | `src/export/` |

## 2. Non-Negotiable Scientific Invariants

1. **Zero Normal Equations ($A^T A$):** All weighted least-squares, IRLS, and Levenberg–Marquardt steps solve augmented systems via Householder QR or SVD so condition numbers are never squared.
2. **Zero DC Normalization in Minimum-Phase Factorization:** Converting or factoring HPF, BPF, notch, or arbitrary EQ filters never divides by $\sum h[n]$.
3. **Strict Positive-Definiteness for Spectral Factorization:** Both Convex Autocorrelation (`R(\omega_k) >= \epsilon > 0`, `D = r[0]/2`) and Olivier–Barnard PD Cholesky + Orchard–Willson (`\gamma = \tau + \epsilon`) enforce strict positive-definiteness past the waterfall point rather than bare semi-definite lifting.
4. **Root-Free High-Order Certification:** Minimum-phase confinement is certified via extended-precision (`BigFloat(256)`) Schur–Cohn reflection coefficients ($|k_m| < 1 - \text{tol}$), avoiding companion-matrix eigenvalue failure above $N \approx 128$.
5. **Operator C Invariants:** $|H_C(\omega)| \equiv 1$, `confidence` never substitutes for policy weight `alpha`, non-`NUM_VALID` bins contribute identically `0`, `REF_FRAME_OBSERVED` requires explicit `bulk_delay_samples`, and causalization delay $D_c$ is strictly excluded from $C_E(\omega)$.
6. **Modified Farrow Midpoint Symmetry:** Even-$N$ Modified Farrow centers $\tilde{\mu} = \mu - 0.5 \in [-0.5, 0.5)$ so subfilters $C_p(z)$ are strictly Type-II symmetric (even $p$) and Type-IV antisymmetric (odd $p$), certified across `64–256` fractional phases.
7. **Quantized-Input `>128-Bit` Oracle Separation & BMOA:** `Float64` kernels are always audited against `BigFloat(256)` evaluated over exact quantized IEEE 754 inputs $x_q$, never against `Float64` or unquantized analytic inputs.
8. **Exact Fixed-Point Headroom & Parhi Feasibility:** Accumulator widths satisfy `minAccBitsL1Bound = ceil(log2(2^(W_x - 1) * l1NormInt + 1)) + 1`; CIC widths satisfy $W_{\text{in}} + \lceil N_{\text{cic}}\log_2(R M) \rceil$; Parhi folded edges satisfy $D_F(U \to V) = N w(e) - P_U + v - u \ge 0$.
