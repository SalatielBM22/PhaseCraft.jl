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
4. **Sparse FIR & Exact Finite Word-Length (FWL) Synthesis (Kodek, 1980, 2024; Baran, Wei & Oppenheim, 2010):**
   Reweighted-$L_1$ convex relaxation ($w_n^{(k+1)} = 1/(|h_n^{(k)}| + \epsilon)$) yields `20%–50%` zero taps for FPGA clock/power gating. Direct rounding of continuous taps can degrade stopband attenuation by `6–20 dB`; exact FWL MILP solves directly over integer coefficient lattices $c_n \in [-2^{B-1}, 2^{B-1}-1]$, with continuous conic LP/SOCP fallback when MILP exceeds time budgets.

---

## 2. Minimum-Phase Problems (A/B/C) & Root-Free Certification

`ScientificFIRCompiler` enforces strict mathematical separation among three distinct minimum-phase problems:

* **Problem A (Magnitude $\to$ Intrinsic Minimum Phase):** Kolmogorov (1939, 1941) spectral factorization, homomorphic real cepstrum, periodic Discrete Hilbert Transform (`DHilbT`, Damera-Venkata, Evans & McCaslin, 2000), and purely real Bracewell Discrete Hartley Transform (`DHT`/`FHT`, Pei & Jaw, 1989) are algebraically equivalent on the same periodic log-spectrum. Genuine structural independence is provided by **zero-FFT direct quadrature** of the cosine cepstral integral: the `BigFloat(256)` periodic trapezoidal rule (Section 7) and, for compatibility, composite Simpson 1/3.
* **Problem B (Mixed/Linear-Phase FIR $\to$ Same-Length Minimum-Phase FIR):** Root-free conversion without DC normalization via **Pei & Lin (2006)** real cepstrum and **Mian & Nainer (1982)** off-unit-circle complex cepstrum on order-scaled radii $\rho = \exp(\alpha / M)$ inside the annular ROC $1 < \rho < \min_{|z_k|>1} |z_k|$.
* **Problem C (Direct Optimal Minimum-Phase Design):** **Herrmann & Schüssler (1970)** or Convex Autocorrelation LP/SOCP/KYP-SDP produces a $(2N-1)$-tap power polynomial factored into $N$ minimum-phase taps. **Olivier & Barnard (2022)** proved that bare semi-definite lifting ($\gamma = |\lambda_{\min}|$) stalls iterative solvers above machine floor, whereas strict positive-definite lifting $\gamma = \tau + \epsilon$ at the **waterfall point** enables banded Cholesky warm-start + **Orchard & Willson (2003)** / **Wilson (1969)** refinement to `binary64` precision.
* **Root-Free High-Order Certification:** Because companion-matrix eigenvalues fail above $N \approx 128$ near $|z| = 1$ (Chen & Parks, 1986), minimum-phase confinement is certified strictly via extended-precision (`BigFloat(256)`) **Schur–Cohn** reflection coefficients ($|k_m| < 1 - \text{tol}$). The step-down is $O(N^2)$ in `BigFloat`, so `certify_minphase_auto` runs it for $N \le 1024$ (or when it stops at step 1, $|h_N/h_1| \ge 1$) and otherwise applies the **argument principle** on an oversampled `FFTL` spectrum ($O(N \log N)$): with $\min|H| > 10^{-12}\max|H|$, the unwrapped phase over $[0, \pi]$ changes by $-\pi$ per zero outside the unit circle, so a net winding of $0$ certifies minimum phase (status `:argument_principle_minphase`, no reflection bound reported).

---

## 3. Multirate Decimation/Interpolation, Farrow ASRC & B-Splines

1. **Vaidyanathan–Nguyen Half-Band Filters (1987):** Designing an even-length Type-II prototype $g[n]$ of length $2K = (N+1)/2$ and zero-stretching $H(z) = \frac{1}{2}(z^{-D} + G(z^2))$ guarantees exact structural zeros at all even offsets from center $D = 2K - 1$ with zero numerical drift.
2. **Hogenauer CIC & Low-Rate Inverse-Sinc Compensation (1981):** Multiplierless CIC decimators require exact internal width $W_{\text{in}} + \lceil N_{\text{cic}} \log_2(R M) \rceil$ so two's-complement wrap-around cancels algebraically, followed by a low-rate compensation FIR matching $D_{\text{comp}}(\omega_{\text{low}}) = \left(\frac{R M \sin(\omega_{\text{low}}/(2R))}{\sin(M\omega_{\text{low}}/2)}\right)^{N_{\text{cic}}}$.
3. **Vesma–Saramäki Modified & Transposed Farrow ASRC (2002, 2007):** Centering fractional delay around midpoint $(N-1)/2$ via $\tilde{\mu} = \mu - 0.5 \in [-0.5, 0.5)$ makes subfilters $C_p(z)$ strictly Type-II symmetric (even $p$) and Type-IV antisymmetric (odd $p$), halving hardware multipliers. Direct minimax/WLS frequency-domain optimization over passband and all Nyquist image replicas achieves `< -140 dB` imaging (surpassing time-domain Lagrange/Hermite by `> 100 dB`); the **Transposed Farrow** structure extends alias-free ASRC to arbitrary decimation ($f_{\text{out}} < f_{\text{in}}$).
4. **Unser B-Splines & O-MOMS (Unser, 1999; Blu, Thévenaz & Unser, 2001):** Exact knot interpolation for B-splines of degree $n \ge 2$ and O-MOMS requires causal + anti-causal all-pole IIR prefiltering $(b^n)^{-1}(z)$ with mirror-symmetric boundary initialization.

---

## 4. `>128-Bit` Oracles, BMOA Attribution & Audio Metrology Standards

* **Quantized-Input Oracles & BMOA (`<B, M, O>`, Jiang et al., 2026):** Evaluating `BigFloat(256)` references strictly over quantized IEEE 754 inputs $x_q$ separates algorithmic rounding from input quantization; BMOA separates Baseline deviation $D_s$ from Reference error $E_i$ across 5 deterministic stress families.
* **Steady-State BMOA Window:** For $N > 512$ the audit drives $N + n_{\text{eval}} - 1$ stimulus samples and compares only the $n_{\text{eval}}$ outputs $n \ge N$, each of which exercises every tap: $O(n_{\text{eval}} N)$ instead of $O(N^2)$, bit-identical (0 ULP) to the matching outputs of the full evaluation.
* **Metrology & Compliance:** ABNT NBR 5891:2014 (half-to-even rounding), ABNT NBR 14724:2024 / IBGE (1993) tables & figures, JCGM 100:2008 (GUM uncertainty), AES17-2020, ITU-R BS.1770-5 (4× True Peak), Lipshitz–Wannamaker–Vanderkooy (1992, 2 LSB TPDF dither), and Parhi (1999, VLSI folding $D_F \ge 0$).

---

## 5. Arbitrary, Mixed and Complex Phase Synthesis

* **Natural / Arbitrary Phase (`OperatorC.jl`, `ArbitraryPhase.jl`):** coherence-gated measured phase (Operator C) and prescribed phase targets are synthesized by complex Householder-QR WLS on $H(e^{j\omega}) \approx M(\omega)e^{j\phi(\omega)}$, never through normal equations.
* **Low-Delay Almost-Linear Phase (Wu, Gao & Teo, 2013):** a real FIR with prescribed group delay $d < (N-1)/2$ minimizes the weighted minimax complex error $\max_k W_k |H(e^{j\omega_k}) - M_k e^{-j\omega_k d}|$, which is a second-order cone program (one 3-dimensional cone per grid point). `ComplexSOCP.design_low_delay_fir_socp` solves it with `Clarabel` and certifies ripple, attenuation, phase and group-delay error on a dense grid ($\ge 16N$); e.g. $N = 61$ at $d = 15$ (half the linear-phase delay) reaches $< 0.05$ sample group-delay error with $> 80$ dB stopband.
* **Complex-Coefficient FIR (Karam & McClellan, 1995):** $h = h_R + j h_I$ with $\operatorname{Re}H = \sum h_R\cos n\omega + h_I \sin n\omega$, $\operatorname{Im}H = \sum h_I\cos n\omega - h_R\sin n\omega$ over the whole band $[-\pi, \pi]$; the same SOCP yields asymmetric I/Q responses (analytic bandpass, SSB, complex equalization) for `OpenStrata`, e.g. $> 50$ dB rejection of the negative image $[-0.5\pi, -0.2\pi]$ of a $[0.2\pi, 0.5\pi]$ passband at $N = 63$.

## 6. Narrow-Transition Filters: IFIR and FRM

* **Interpolated FIR (Neuvo, Dong & Mitra, 1984):** $H(z) = F(z^L)G(z)$, model $F$ on $[0, L\omega_p]/[L\omega_s, \pi]$ and image suppressor $G$ on $[0, \omega_p]/[2\pi/L - \omega_s, \pi]$. For narrowband lowpass filters the multiplier count drops by $\approx L$-fold on the model; `design_ifir` picks $L$ from Kaiser estimates and certifies the realized cascade ($0.04\pi/0.06\pi$, 60 dB: $3.3\times$ fewer multipliers).
* **Frequency-Response Masking (Lim, 1986):** $H(z) = H_a(z^M)H_{Ma}(z) + H_c(z^M)H_{Mc}(z)$ with the exact complement $H_c = z^{-D_a} - H_a$ places a sharp transition anywhere in $(0, \pi)$ (Case A: edge from $H_a$; Case B: edge from $H_c$). Because the two masking transitions always sum to $2\pi/M$, basic FRM saves at most $\approx\sqrt{\pi/(8\Delta\omega)}$ multipliers over one stage: $2.5\times$ at $\Delta\omega = 0.02\pi$ (realized $1.9\times$), $3.5\times$ at $0.01\pi$ (realized $2.8\times$), $5\times$ at $0.005\pi$ (realized $4.0\times$). The prototype's ripple budget is case-dependent (its stopband ripple reaches the overall stopband in Case A, its passband ripple in Case B).

## 7. Zero-FFT Cepstral Quadrature: Periodic Trapezoid vs. Simpson 1/3

For the smooth even periodic $L(\theta) = \ln|H(e^{j\theta})|$, the periodic trapezoidal rule converges exponentially (Trefethen & Weideman, 2014): its only error is aliasing, $\tilde c_n = c_n + c_{2M-n} + c_{2M+n} + \dots$. Composite Simpson 1/3 is a Richardson combination that also uses the half-resolution grid, so it aliases at $c_{M-n}$ and needs $n_{\text{harm}} < M/2$. `kolmogorov_trapezoidal_minphase_oracle` evaluates the folded rule in `BigFloat(256)`. For $H = 1 - r z^{-1}$ the remaining error is the cepstral truncation $\sum_{n > n_{\text{harm}}} r^n/n$: $r = 0.6$, $M = 64$ gives $8.8 \cdot 10^{-15}$ (Simpson: $7 \cdot 10^{-9}$); $M = 128$ gives $1.4 \cdot 10^{-27}$; $r = 0.3$, $M = 64$ gives $3.6 \cdot 10^{-32}$.

## 8. Multiplierless FWL: CSD and Local Search Beyond the MILP Ceiling

Canonic signed digit (non-adjacent form) coefficients minimize the number of signed power-of-two terms, so each tap costs (terms $-1$) adders in a multiplierless FPGA datapath. Exact FWL MILP (Kodek) is practical only up to $N \approx 61$; above it (or with an SPT budget) `design_fwl_auto` builds a continuous minimax prototype (`Clarabel` LP, robust where `Float64` Remez breaks down) and `design_fwl_csd_local_search` scales it by $\alpha \in [0.5, 1.5]$ to align with the SPT grid, then moves each symmetric coefficient to adjacent CSD values while the dense-grid weighted minimax error decreases ($N = 75..201$ in seconds, $4.6$–$8$ dB over direct CSD rounding with $\le 3$ SPT terms per tap).

## 9. B-Splines / O-MOMS vs. Modified / Transposed Farrow

B-spline and O-MOMS interpolation require causal + anti-causal IIR prefiltering over the whole signal (mirror boundaries), so they belong to offline / block processing. Continuous streaming ASRC in audio and FPGA datapaths uses the (transposed) Farrow structure, whose polynomial subfilters are plain FIRs with bounded latency and fixed-point coefficients (Q5.23 for $< -140$ dB imaging).

## 10. Order Ceilings ($N_{\max}$) and Automatic Fallbacks

| Stage | Exact / preferred method | Ceiling | Fallback above the ceiling | Automatic |
| :--- | :--- | :--- | :--- | :--- |
| Minimum-phase certification | `BigFloat(256)` Schur–Cohn step-down, $O(N^2)$ | $N \le 1024$ (or step-1 exit, $\lvert h_N/h_1\rvert \ge 1$) | Argument principle on `FFTL` spectrum, $O(N\log N)$ (`certify_minphase_auto`) | Yes |
| BMOA audit | Full transient evaluation | $N \le 512$ | Steady-state window, $O(n_{\text{eval}} N)$, 0-ULP parity | Yes |
| FWL coefficients | `HiGHS` MILP (Kodek) | $N \le 61$, no SPT budget | `Clarabel` minimax LP + CSD local search (`design_fwl_auto`) | Yes |
| Remez exchange | `Float64` Filip (2016) | minimax error $\gtrsim 10^{-6}$ | `BigFloat(256)` exchange (leveling-gap check) | Yes |
| Memetic polish | Householder-QR WLS (linear) / convex Gauss–Newton (minimum phase) | $N \le 2047$ / $N \le 511$ | Winner kept unpolished | Yes |
| WLS-QR in `synthesize_fir` | Householder-QR on $4N$ subsampled bins | $N \le 255$ | Windowed frequency sampling | Yes |
| Convex autocorrelation | KYP-SDP (exact semi-infinite) | $N \approx 120$–$200$ (SDP size $N^2$) | LP/QP on a dense grid with intersample margin + PD lift, or Remez / cepstral minimum phase | No (choose the formulation) |
