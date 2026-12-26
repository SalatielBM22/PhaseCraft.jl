<!-- SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22 -->
<!-- SPDX-License-Identifier: Apache-2.0 -->

# ADR-0004: Unit-Circle Zero Extraction for Minimum-Phase Factorization

* **Status:** Accepted
* **Date:** 2026-12-26
* **Deciders:** SalatielBM22 (`PhaseCraft`)
* **References:** Kolmogorov (1941); Goodman, Micchelli, Rodriguez & Seatzu (*Adv. Comput. Math.* 7(4), 1997, DOI `10.1023/A:1018915407202`); Sayed & Kailath (*Numer. Linear Algebra Appl.* 8(6–7), 2001, DOI `10.1002/nla.250`); Olivier & Barnard (*IET Signal Process.* 17(1), 2022, DOI `10.1049/sil2.12166`).

## Context

Equiripple and windowed stopbands, band-stop filters and notches have zeros on $|z| = 1$, where $\log|H|$ diverges. The recipes avoided this by adding a constant to $|H|^2$ (positive-definite lift), which raises the whole floor and moves $|H|$ by an error of $-95$ to $-127$ dB. Separately, a `notch` band reached only $-18.6$ dB (5 kHz, $Q = 2$, 255 taps), whatever the factorizer: the window had already filled the cusp of $|H|$ in the linear-phase prototype.

## Decision

1. **Divide the zeros out before the logarithm.** The real amplitude $A(\omega)$ of a linear-phase FIR changes sign at each simple zero. The zeros are bracketed on a grid and refined in `Double64`, without polynomial root-finding. Zeros forced at $z = \pm 1$ by the symmetry type, and double zeros there, are included. The remainder is strictly positive, and Kolmogorov factors it to `Float64` accuracy. The decay of its cepstrum is checked: a missed zero leaves a slow tail and the grid is refined, up to a limit after which the function refuses.
2. **Return the zeros at radius $\rho = 1 - m$.** Since $|1 - \rho e^{j\theta}|^2 = \rho\thinspace|1 - e^{j\theta}|^2 + (1 - \rho)^2$, after division by $\sqrt{\rho}$ the magnitude changes only to second order in $m$ away from the zeros, and the depth at each zero is proportional to $m$.
3. **Choose $m$ after quantization.** The recipes take the smallest $m$ whose quantized taps are still minimum phase, and fall back to the lift, which survives coarse formats better. If neither fits the format and survives, the extracted factor is kept. The Schur–Cohn status in the report is always that of the quantized taps. It comes from the exact step-down up to 4096 taps, because the argument principle cannot see on which side a zero lies when it is $10^{-8}$ from the circle; longer recipes are refused.
4. **Make a recipe notch an exact zero.** The target gets the sign of $A(\omega)$, which removes the cusp, and the smallest window-weighted correction (Householder QR) makes $A(\omega_0) = 0$. Dividing the target by the zero was rejected: with a filter too short for the notch it produced a boost of up to 20 dB.

## Alternatives Measured

Autocorrelation residual on Remez lowpass prototypes with zeros on the unit circle (Julia 1.12, `Float64` unless stated):

| Method | $N = 31$ | $N = 61$ | $N = 101$ | Notes |
| :--- | :--- | :--- | :--- | :--- |
| **Zero extraction** ($m = 10^{-8}$) | 1.6·10⁻¹⁵ | 3.7·10⁻¹⁵ | 7.6·10⁻¹⁵ | 0.02 to 0.03 s |
| Riccati equation by ordered generalized Schur | 3.7·10⁻¹² | 7.4·10⁻¹¹ | 2.7·10⁻⁸ | $O(N^3)$; at machine precision only without unit-circle zeros |
| Bauer (banded Cholesky, `Double64`) | 7.0·10⁻⁷ (order 3 968) | not run | 6.6·10⁻⁷ (order 12 928) | algebraic convergence, about 1/order² |
| SDP for the Gram matrix (`Clarabel`) | 2.8·10⁻⁵ (5 to 9 s) | 3.0·10⁻⁵ (222 s) | not run | `ALMOST_OPTIMAL` |

* **`HiGHS`** solves LP, QP and MILP; the factorization is none of them.
* **Reading the taps from the matrix $P$ of the KYP-SDP** in `ConvexAutocorr.jl` does not work: any feasible $P$ satisfies the constraint, and the solver returns an interior one, not the extremal solution that carries the factor (residual 0.91 at $N = 31$).

## Consequences

* **Positive:** $|H|$ is preserved to `Float64` accuracy; recipe notches are real notches; minimum-phase recipes from 1025 to 4096 taps, which always stopped at the lift, now compile.
* **Negative:** the exact certificate costs about 7 s per attempt at 4096 taps. Only linear-phase prototypes qualify, and zeros of even order inside $(0, \pi)$, or of order three or more at $z = \pm 1$, still need the lift.
* **Unchanged:** an explicit `pd_lift_db` keeps the previous path; the convex route (Problem C) already guarantees a positive spectrum and keeps Orchard–Willson.
