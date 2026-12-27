<!-- SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22 -->
<!-- SPDX-License-Identifier: Apache-2.0 -->

# A Quantized Filter, Proved

Other checks in this repository measure filters. This one proves a result about two of them, for every real frequency and without rounding:

1. The 63-tap `Q1.23` lowpass in `certificate.json` satisfies $\lvert H(e^{j\omega}) \rvert < 1/25000$ (−87.96 dB) for all $\omega \in [\pi/3, \pi]$, and $\bigl\lvert \lvert H(e^{j\omega}) \rvert - 1 \bigr\rvert < 1/25000$ for all $\omega \in [0, \pi/6]$.
2. Its exact stopband peak lies between 3.339699e-5 and 3.341369e-5, so the envelope reported by `ContinuousBounds.jl` (3.34507e-5) is not below it.
3. All 62 zeros of the 63-tap minimum-phase filter in the same file are strictly inside the unit circle.

## Check It

```bash
python3 experiments/formal_proof/verify_certificate.py   # all three claims; standard library only, under a second
cd experiments/formal_proof/lean && lake exe cache get && lake build   # claim 1, checked by Lean 4 with Mathlib
```

`build_certificate.jl` designs and quantizes the filters with the solvers of the compiler and writes `certificate.json`. Both checkers start again from the integer taps. Only the `ContinuousBounds.jl` envelope of claim 2 is read from the file, and compared with the proved peak.

## Why It Holds

**From frequencies to a polynomial.** The taps are symmetric, so $H(e^{j\omega}) = e^{-j31\omega} A(\cos\omega)$ with

$$
A(x) = h[31] + 2\sum_{k=1}^{31} h[31+k] T_k(x),
$$

where $T_k$ is the Chebyshev polynomial, $T_k(\cos\omega) = \cos k\omega$. The taps are integers over $2^{23}$, so $A$ has exact rational coefficients. The bands become intervals of $x = \cos\omega$: the stopband is $[-1, 1/2]$ because $\cos(\pi/3) = 1/2$, and the passband lies inside $[a, 1]$ for any $a > 0$ with $a^2 \le 3/4 = \cos^2(\pi/6)$.

**From a limit to positivity.** $\lvert A - D \rvert < \delta$ on an interval means that $\delta - (A - D)$ and $\delta + (A - D)$ are both positive there.

**Positivity, first method.** For $t \ge 0$, $x = (a + bt)/(1 + t)$ runs over $[a, b)$. If $F$ has degree $n$, then $(1+t)^n F(x)$ is a polynomial in $t$. If all its coefficients are positive, it is positive for every $t \ge 0$, and so is $F$ on $[a, b)$. The certificate cuts the bands into 15 and 5 pieces on which this works. The last piece runs slightly past the band, so the endpoint is covered too.

**Positivity, second method.** Sturm's theorem counts the real roots of $F$ in an interval from the sign changes of a sequence of remainders. The count is zero and $F$ is positive at one end, so $F$ is positive throughout. The Python checker uses both methods, and they share only the construction and the evaluation of $F$.

**Minimum phase.** The Schur–Cohn recursion divides out one zero at a time. All zeros are inside the unit circle exactly when every reflection coefficient has absolute value below 1. The recursion runs in fractions, so no tolerance is involved.

## What Lean Adds

The Python script checks the arithmetic, and the paragraphs above connect it to frequencies. In [`lean/FormalProof.lean`](lean/FormalProof.lean) that connection is proved as well: `H` is defined as the sum of complex exponentials over the 63 taps, and the theorems `stopband` and `passband` speak about real `ω`. The proof uses only the three standard axioms (`propext`, `Classical.choice`, `Quot.sound`). It covers claim 1, not claims 2 and 3.

## What Is Not Proved

- The result is about these two sets of integer taps, not about the compiler. Another filter needs its own certificate.
- It describes ideal arithmetic. That the generated code computes the same sum is checked by the bit-exact simulations of other filters in the tests, not here.
