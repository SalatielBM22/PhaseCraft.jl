<!-- SPDX-License-Identifier: Apache-2.0 -->

# Scientific Literature Review: FIR Synthesis, Spectral Factorization, Multirate ASRC, and Numerical Metrology

This review grounds every solver, phase transformation, multirate architecture, and verification oracle in `ScientificFIRCompiler` in peer-reviewed signal processing, optimization, and numerical analysis literature.

---

## 1. Linear-Phase Minimax, WLS/IRLS, and Convex FIR Synthesis

1. **Improved Parks–McClellan / Remez Exchange (McClellan & Parks, 1973; Filip, 2016):**
   Classical Parks–McClellan implementations suffer from catastrophic numerical instability in Lagrange interpolation and missed continuous extrema on uniform search grids at high order ($N > 150$) or deep stopbands ($\delta_s < 10^{-8}$). Filip (*ACM TOMS* 43(1), 2016) resolves these failure modes via second-form barycentric Lagrange evaluation on $x = \cos\omega$, Chebyshev-proxy colleague-matrix rootfinding for continuous extrema, Clenshaw recurrence tap recovery, and arbitrary-precision (`BigFloat`/`MPFR`) promotion when $\delta_s < 10^{-8}$.
2. **Householder-QR WLS & IRLS/PCLS (Burrus, Barreto & Selesnick, 1994; Adams, 1991; Selesnick, Lang & Burrus, 1996):**
   Forming normal equations $A^T A x = A^T b$ squares the condition number $\kappa(A)^2$. Solving weighted least squares and $L_p$-homotopy IRLS directly through Householder QR preserves full `binary64` conditioning across steep transition bands and perceptual ERB frequency grids.
3. **Convex Autocorrelation Synthesis via Fejér–Riesz & KYP-SDP (Wu, Boyd & Vandenberghe, 1996, 1998):**
   Magnitude-squared FIR specifications ($L(\omega)^2 \le |H(\omega)|^2 \le U(\omega)^2$) are nonconvex in $h[n]$ but globally convex in autocorrelation lags $r[t] = \sum_i h[i]h[i+t]$ under the Fejér–Riesz non-negativity condition $R(\omega) \ge 0$. Discretized LP/SOCP requires an explicit intersample margin $R(\omega_k) \ge \epsilon > 0$; exact semi-infinite certification uses the Kalman–Yakubovich–Popov (KYP) LMI with positive-real half-spectrum $F(z) = \frac{r[0]}{2} + \sum_{t=1}^{n-1} r[t] z^{-t}$ (`D = r[0]/2`).
4. **Sparse FIR & Exact Finite Word-Length (FWL) Synthesis (Kodek, 1980; Baran, Wei & Oppenheim, 2010; Karpinski et al., 2024):**
   Reweighted-$L_1$ convex relaxation ($w_n^{(k+1)} = 1/(|h_n^{(k)}| + \epsilon)$) yields `20%–50%` zero taps for FPGA clock/power gating. Direct rounding of continuous taps can degrade stopband attenuation by `6–20 dB`; exact FWL MILP solves directly over integer coefficient lattices $c_n \in [-2^{B-1}, 2^{B-1}-1]$, with continuous conic LP/SOCP fallback when MILP exceeds time budgets.

---

## 2. Minimum-Phase Problems (A/B/C) & Root-Free Certification

`ScientificFIRCompiler` enforces strict mathematical separation among three distinct minimum-phase problems:

* **Problem A (Magnitude $\to$ Intrinsic Minimum Phase):** Kolmogorov (1939, 1941) spectral factorization, homomorphic real cepstrum, periodic Discrete Hilbert Transform (`DHilbT`, Damera-Venkata, Evans & McCaslin, 2000), and purely real Bracewell Discrete Hartley Transform (`DHT`/`FHT`, Pei & Jaw, 1989) are algebraically equivalent on the same periodic log-spectrum. Genuine structural independence is provided by **zero-FFT composite Simpson 1/3 direct quadrature** of the cosine cepstral integral.
* **Problem B (Mixed/Linear-Phase FIR $\to$ Same-Length Minimum-Phase FIR):** Root-free conversion without DC normalization via **Pei & Lin (2006)** real cepstrum and **Mian & Nainer (1982)** off-unit-circle complex cepstrum on order-scaled radii $\rho = \exp(\alpha / M)$ inside the annular ROC $1 < \rho < \min_{|z_k|>1} |z_k|$.
* **Problem C (Direct Optimal Minimum-Phase Design):** **Herrmann & Schüssler (1970)** or Convex Autocorrelation LP/SOCP/KYP-SDP produces a $(2N-1)$-tap power polynomial factored into $N$ minimum-phase taps. **Olivier & Barnard (2022)** proved that bare semi-definite lifting ($\gamma = |\lambda_{\min}|$) stalls iterative solvers above machine floor, whereas strict positive-definite lifting $\gamma = \tau + \epsilon$ at the **waterfall point** enables banded Cholesky warm-start + **Orchard & Willson (2003)** / **Wilson (1969)** refinement to `binary64` precision.
* **Root-Free High-Order Certification:** Because companion-matrix eigenvalues fail above $N \approx 128$ near $|z| = 1$ (Chen & Parks, 1986), minimum-phase confinement is certified strictly via extended-precision (`BigFloat(256)`) **Schur–Cohn** reflection coefficients ($|k_m| < 1 - \text{tol}$).

---

## 3. Multirate Decimation/Interpolation, Farrow ASRC & B-Splines

1. **Vaidyanathan–Nguyen Half-Band Filters (1987):** Designing an even-length Type-II prototype $g[n]$ of length $2K = (N+1)/2$ and zero-stretching $H(z) = \frac{1}{2}(z^{-D} + G(z^2))$ guarantees exact structural zeros at all even offsets from center $D = 2K - 1$ with zero numerical drift.
2. **Hogenauer CIC & Low-Rate Inverse-Sinc Compensation (1981):** Multiplierless CIC decimators require exact internal width $W_{\text{in}} + \lceil N_{\text{cic}} \log_2(R M) \rceil$ so two's-complement wrap-around cancels algebraically, followed by a low-rate compensation FIR matching $D_{\text{comp}}(\omega_{\text{low}}) = \left(\frac{R M \sin(\omega_{\text{low}}/(2R))}{\sin(M\omega_{\text{low}}/2)}\right)^{N_{\text{cic}}}$.
3. **Vesma–Saramäki Modified & Transposed Farrow ASRC (2002, 2007):** Centering fractional delay around midpoint $(N-1)/2$ via $\tilde{\mu} = \mu - 0.5 \in [-0.5, 0.5)$ makes subfilters $C_p(z)$ strictly Type-II symmetric (even $p$) and Type-IV antisymmetric (odd $p$), halving hardware multipliers. Direct minimax/WLS frequency-domain optimization over passband and all Nyquist image replicas achieves `< -140 dB` imaging (surpassing time-domain Lagrange/Hermite by `> 100 dB`); the **Transposed Farrow** structure extends alias-free ASRC to arbitrary decimation ($f_{\text{out}} < f_{\text{in}}$).
4. **Unser B-Splines & O-MOMS (Unser, 1999; Blu, Thévenaz & Unser, 2001):** Exact knot interpolation for B-splines of degree $n \ge 2$ and O-MOMS requires causal + anti-causal all-pole IIR prefiltering $(b^n)^{-1}(z)$ with mirror-symmetric boundary initialization.

---

## 4. `>128-Bit` Oracles, BMOA Attribution & Audio Metrology Standards

* **Quantized-Input Oracles & BMOA (`<B, M, O>`, Jiang et al., 2026):** Evaluating `BigFloat(256)` references strictly over quantized IEEE 754 inputs $x_q$ separates algorithmic rounding from input quantization; BMOA separates Baseline deviation $D_s$ from Reference error $E_i$ across 5 deterministic stress families.
* **Metrology & Compliance:** ABNT NBR 5891:2014 (half-to-even rounding), ABNT NBR 14724:2024 / IBGE (1993) tables & figures, JCGM 100:2008 (GUM uncertainty), AES17-2020, ITU-R BS.1770-5 (4× True Peak), Lipshitz–Wannamaker–Vanderkooy (1992, 2 LSB TPDF dither), and Parhi (1999, VLSI folding $D_F \ge 0$).
