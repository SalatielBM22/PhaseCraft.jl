<!-- SPDX-License-Identifier: Apache-2.0 -->

# Ubiquitous Engineering Glossary

Shared canonical vocabulary across `ScientificFIRCompiler`, `OpenStrata`, and `TesseraSyn`:

* **ASRC (Arbitrary Sample-Rate Conversion):** Continuous-ratio resampling ($f_{\text{out}} / f_{\text{in}} \in \mathbb{R}^+$) realized via Hybrid Polyphase + Modified Farrow (interpolation) or Transposed Farrow (decimation).
* **BMOA (`<B, M, O>`):** Build–Microarchitecture–Oracle numerical attribution framework (Jiang et al., 2026) separating Baseline deviation $D_s = d(y_c, y_s)$ from Reference error $E_i = d(y_i, r)$ across 5 deterministic stress families.
* **CIC (Cascaded Integrator–Comb):** Multiplierless multirate decimator/interpolator (Hogenauer, 1981) with order $N_{\text{cic}}$, rate factor $R$, differential delay $M \in \{1, 2\}$, and exact bit growth $\lceil N_{\text{cic}} \log_2(R M) \rceil$.
* **DHilbT vs. DHT/FHT:** **Discrete Hilbert Transform** (`DHilbT`) reconstructs minimum phase from log-magnitude; **Discrete Hartley Transform** (`DHT`/`FHT`, Bracewell) is a purely real orthogonal transform ($\operatorname{cas}\theta = \cos\theta + \sin\theta$). Never conflate the two acronyms.
* **ERB (Equivalent Rectangular Bandwidth):** Auditory filter bandwidth $\text{ERB}(f) = 24.7(0.00437 f + 1)$ Hz (Glasberg & Moore, 1990).
* **FDW (Frequency-Dependent Windowing):** Frequency-varying smoothing window with constant cycle count $Q \propto f / \Delta f$ (Hatziantoniou & Mourjopoulos, 2000; Karjalainen & Paatero, 2001).
* **FWL (Finite Word Length):** Quantized fixed-point coefficient representation ($Q_{m.n}$); quantization always yields a new filter realization requiring full dense-grid re-verification.
* **KYP Lemma (Kalman–Yakubovich–Popov):** Exact Linear Matrix Inequality (LMI) certifying $R(\omega) = 2\operatorname{Re}\{F(e^{j\omega})\} \ge 0$ globally without grid discretization, using $D = r[0]/2$.
* **MCDM (Multi-Criteria Decision Making):** Pareto candidate selection combining Knee Point, TOPSIS, VIKOR, and Augmented Chebyshev ASF with JCGM 100:2008 GUM uncertainty propagation.
* **Modified Farrow:** Even-$N$ polynomial interpolator shifted around midpoint $(N - 1)/2$ via $\tilde{\mu} = \mu - 0.5 \in [-0.5, 0.5)$ so subfilters $C_p(z)$ are strictly Type-II (even $p$) and Type-IV (odd $p$) symmetric (Vesma & Saramäki, 2007).
* **O-MOMS:** Optimal Maximal-Order Minimal-Support spline basis (Blu, Thévenaz & Unser, 2001) minimizing asymptotic $L_2$ approximation error for fixed support.
* **Operator C:** All-pass ($|H_C(\omega)| \equiv 1$) evidence-backed phase correction $C_E(\omega) = \sum_k S_k(\omega)\alpha_k(\omega)\Delta\phi_k(\omega)$ strictly separating policy weight $\alpha$ from epistemic `confidence` and excluding causalization delay $D_c$.
* **Parhi Folding Equation:** $D_F(U \to V) = N w(e) - P_U + v - u \ge 0$, certifying causality and non-negative register delays under time-multiplexed folding factor $N$.
* **Schur–Cohn Certification:** Root-free step-down reflection-coefficient test ($|k_m| < 1 - \text{tol}$) in `BigFloat(256)` certifying minimum-phase zero confinement without companion-matrix root-finding.
* **TPDF Dither:** 2 LSB peak-to-peak Triangular Probability Density Function dither (Lipshitz, Wannamaker & Vanderkooy, 1992) eliminating quantization distortion and noise modulation.
* **Waterfall Point:** Smallest strict positive-definite lift $\gamma = \tau + \epsilon$ above $|\lambda_{\min}|$ where Olivier–Barnard PD Cholesky + Orchard–Willson residual collapses to the `binary64` floor.
