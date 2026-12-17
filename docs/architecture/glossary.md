<!-- SPDX-License-Identifier: Apache-2.0 -->

# Ubiquitous Engineering Glossary

Terms used across the code, the schemas and the documentation:

* **ASRC (Arbitrary Sample-Rate Conversion):** Continuous-ratio resampling ($f_{\text{out}} / f_{\text{in}} \in \mathbb{R}^+$) realized via Hybrid Polyphase + Modified Farrow (interpolation) or Transposed Farrow (decimation).
* **AutoPlan:** Contract-driven sizing (`AutoPlanner.jl`): from the target's frequency resolution and `max_group_delay_ms` it recommends `n_taps`, the analysis FFT (bin $\le f_{\text{res}}/4$) and minimum-phase escalation, and recompiles one contract at several sample rates.
* **Bendat–Piersol Phase Error ($\sigma_\phi$):** Standard deviation of an estimated transfer-function phase from $n_d$ averaged spectral frames and magnitude-squared coherence $\gamma^2$: $\sigma_\phi \approx \sqrt{(1 - \gamma^2)/(2 n_d \gamma^2)}$ rad (Bendat & Piersol, 2010); drives `:bendat_piersol` confidence gating in `OperatorC`.
* **BMOA (`<B, M, O>`):** Baseline–Mechanism–Outcome Attribution framework (Jiang et al., 2026) separating Baseline deviation $D_s = d(y_c, y_s)$ from Reference error $E_i = d(y_i, r)$ across 5 deterministic stress families.
* **CIC (Cascaded Integrator–Comb):** Multiplierless multirate decimator/interpolator (Hogenauer, 1981) with order $N_{\text{cic}}$, rate factor $R$, differential delay $M \in \{1, 2\}$, and exact bit growth $\lceil N_{\text{cic}} \log_2(R M) \rceil$.
* **CSD (Canonic Signed Digit):** Non-adjacent signed-digit form ($d_i \in \{-1, 0, 1\}$, $d_i d_{i+1} = 0$) with the fewest non-zero digits; each tap costs (SPT terms $-1$) adders in a multiplierless datapath (`CSDSearch.jl`).
* **Cytomic / TPT SVF:** Andrew Simper's trapezoidal (topology-preserving transform, Zavalishin) state-variable filter: $g = \tan(\pi f_c/f_s)$, $k = 1/Q$, output $m_0 v_0 + m_1 v_1 + m_2 v_2$; stable for any $g, k > 0$ and well behaved under audio-rate modulation.
* **DHilbT vs. DHT/FHT:** **Discrete Hilbert Transform** (`DHilbT`) reconstructs minimum phase from log-magnitude; **Discrete Hartley Transform** (`DHT`/`FHT`, Bracewell) is a purely real orthogonal transform ($\operatorname{cas}\theta = \cos\theta + \sin\theta$). Never conflate the two acronyms.
* **Direct DDSP:** Deterministic differentiable DSP: coefficients are optimized with exact gradients through the DSP operators themselves, with no neural network or training data; the result is only a proposal until deterministic certification accepts it.
* **ERB (Equivalent Rectangular Bandwidth):** Auditory filter bandwidth $\text{ERB}(f) = 24.7(0.00437 f + 1)$ Hz (Glasberg & Moore, 1990).
* **Expanded-Circle IIR Fitting:** Matching $H(\gamma e^{j\omega})$, $\gamma > 1$, to the FFT of $h[n]\gamma^{-n}$, which damps time-domain wrap-around / truncation of the target impulse response by $\gamma^{-N_{\text{FFT}}}$.
* **FDW (Frequency-Dependent Windowing):** Frequency-varying smoothing window with constant cycle count $Q \propto f / \Delta f$ (Hatziantoniou & Mourjopoulos, 2000; Karjalainen & Paatero, 2001).
* **FRM (Frequency-Response Masking):** $H(z) = H_a(z^M)H_{Ma}(z) + H_c(z^M)H_{Mc}(z)$ with $H_c = z^{-D_a} - H_a$ (Lim, 1986); places a sharp transition anywhere in $(0, \pi)$ with fewer multipliers than one stage.
* **FWL (Finite Word Length):** Quantized fixed-point coefficient representation ($Q_{m.n}$); quantization always yields a new filter realization requiring full dense-grid re-verification.
* **Horbach–Keele Crossover:** Constant-directivity multi-way crossover whose driver filters follow a prescribed off-axis attenuation for a given driver spacing ratio (Horbach & Keele, AES 32nd Conf., 2007).
* **IFIR (Interpolated FIR):** $H(z) = F(z^L)G(z)$: a sparse model filter stretched by $L$ plus an image suppressor $G$ (Neuvo, Dong & Mitra, 1984), cutting multipliers for narrowband lowpass filters.
* **KYP Lemma (Kalman–Yakubovich–Popov):** Exact Linear Matrix Inequality (LMI) certifying $R(\omega) = 2\operatorname{Re}\{F(e^{j\omega})\} \ge 0$ globally without grid discretization, using $D = r[0]/2$.
* **Linkwitz Transform:** Biquad that replaces a closed-box woofer's measured resonance $(f_0, Q_0)$ with a target $(f_p, Q_p)$, extending or reshaping the low-frequency alignment.
* **Magnitude-Squared Coherence (MSC $\gamma^2$ vs. $|\gamma|$):** Canonical normalized cross-spectral coherence $\gamma^2(f) = |G_{xy}(f)|^2 / (G_{xx}(f) G_{yy}(f)) \in [0, 1]$ used throughout `OperatorC` and Bendat–Piersol statistics; OpenSoundMeter (`psmokotnin/osm`) exports linear coherence $|\gamma| = \sqrt{\gamma^2}$, which `AcousticImporters.jl` squares on import to preserve canonical $\gamma^2$.
* **MCDM (Multi-Criteria Decision Making):** Pareto candidate selection combining Knee Point, TOPSIS, VIKOR, and Augmented Chebyshev ASF with JCGM 100:2008 GUM uncertainty propagation.
* **Modified Farrow:** Even-$N$ polynomial interpolator shifted around midpoint $(N - 1)/2$ via $\tilde{\mu} = \mu - 0.5 \in [-0.5, 0.5)$ so subfilters $C_p(z)$ are strictly Type-II (even $p$) and Type-IV (odd $p$) symmetric (Vesma & Saramäki, 2007).
* **O-MOMS:** Optimal Maximal-Order Minimal-Support spline basis (Blu, Thévenaz & Unser, 2001) minimizing asymptotic $L_2$ approximation error for fixed support.
* **Operator C:** All-pass ($|H_C(\omega)| \equiv 1$) evidence-backed phase correction $C_E(\omega) = \sum_k S_k(\omega)\alpha_k(\omega)\Delta\phi_k(\omega)$ strictly separating policy weight $\alpha$ from epistemic `confidence` and excluding causalization delay $D_c$.
* **Parhi Folding Equation:** $D_F(U \to V) = N w(e) - P_U + v - u \ge 0$, certifying causality and non-negative register delays under time-multiplexed folding factor $N$.
* **Pure-Phase Parametric EQ:** Standalone unity-magnitude ($|H(\omega)| \equiv 1$) phase equalization (`ParametricPhaseEQ.jl`) composed of additive `PHASE_BELL`, `PHASE_SHELF` and `GROUP_DELAY_BELL` bands decoupled from magnitude EQ and optionally routed through `OperatorC` for group-delay bounding.
* **Schroeder Frequency:** $f_S \approx 2000\sqrt{T_{60}/V}$ Hz; below it a room behaves as discrete modes, whose spatial nulls are not minimum phase and must not be boosted.
* **Schur–Cohn Certification:** Root-free step-down reflection-coefficient test ($|k_m| < 1 - \text{tol}$) in `BigFloat(256)` certifying minimum-phase zero confinement without companion-matrix root-finding.
* **TPDF Dither:** 2 LSB peak-to-peak Triangular Probability Density Function dither (Lipshitz, Wannamaker & Vanderkooy, 1992) eliminating quantization distortion and noise modulation.
* **VJP (Vector-Jacobian Product):** The reverse-mode pullback $\bar x = J^{\mathsf T}\bar y$ of an operator; `AdjointFFTL.jl` implements it in closed form for `rfft`, smooth group delay and the 4x true peak.
* **Waterfall Point:** Smallest strict positive-definite lift $\gamma = \tau + \epsilon$ above $|\lambda_{\min}|$ where Olivier–Barnard PD Cholesky + Orchard–Willson residual collapses to the `binary64` floor.
