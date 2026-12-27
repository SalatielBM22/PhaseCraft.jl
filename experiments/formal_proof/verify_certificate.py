#!/usr/bin/env python3
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
"""Proves the claims of certificate.json with integers and fractions only: no floating point, no third-party package.

Usage: python3 experiments/formal_proof/verify_certificate.py [certificate.json]

The proofs are in README.md. `require` raises on the first statement that does not hold.
"""
import json
import pathlib
import re
import sys
from fractions import Fraction as F

HERE = pathlib.Path(__file__).resolve().parent


def require(ok, what):
    if not ok:
        raise SystemExit(f"NOT PROVED: {what}")
    print(f"proved: {what}")


def horner(p, x):
    y = F(0)
    for c in reversed(p):
        y = y * x + c
    return y


def amplitude(taps, frac_bits):
    """A(x), x = cos(w), low degree first: |H(e^jw)| = |A(cos w)| for symmetric taps of odd length."""
    m = len(taps) // 2
    prev, cur = [1] + [0] * m, [0, 1] + [0] * (m - 1)  # Chebyshev T_0, T_1
    p = [taps[m] * c for c in prev]
    for k in range(1, m + 1):
        p = [a + 2 * taps[m + k] * c for a, c in zip(p, cur)]
        prev, cur = cur, [2 * a - b for a, b in zip([0] + cur[:m], prev)]
    return [F(c, 2**frac_bits) for c in p]


def positive_on(f, a, b):
    """True only if f > 0 on [a, b]: every coefficient of (1+t)^n f((a+bt)/(1+t)) is positive."""
    def lin(c, d, p):
        return [c * x + d * y for x, y in zip(p + [0], [0] + p)]
    q, u = [f[-1]], [F(1)]
    for c in reversed(f[:-1]):
        u = lin(1, 1, u)
        q = [x + c * y for x, y in zip(lin(a, b, q), u)]
    return all(c > 0 for c in q)


def sturm_roots(f, a, b):
    """Number of distinct real roots of f in (a, b] (Sturm). Independent of positive_on."""
    f = f[: max(i for i, c in enumerate(f) if c) + 1]
    chain = [f, [k * c for k, c in enumerate(f)][1:]]
    while len(chain[-1]) > 1:
        r, d = list(chain[-2]), chain[-1]
        while len(r) >= len(d):
            k = r[-1] / d[-1]
            r = [x - k * y for x, y in zip(r, [0] * (len(r) - len(d)) + d)][:-1]
        while r and r[-1] == 0:
            r.pop()
        if not r:
            break
        s = abs(r[-1])
        chain.append([-c / s for c in r])
    def changes(x):
        signs = [v > 0 for v in (horner(p, x) for p in chain) if v]
        return sum(s != t for s, t in zip(signs, signs[1:]))
    return changes(a) - changes(b)


def bounded(p, target, delta, pieces):
    """|A - target| < delta on the union of the pieces, proved twice."""
    for s in (1, -1):
        f = [-s * c for c in p]
        f[0] += delta + s * target
        if not all(a < b and positive_on(f, a, b) for a, b in zip(pieces, pieces[1:])):
            return False
        if horner(f, pieces[0]) <= 0 or sturm_roots(f, pieces[0], pieces[-1]) != 0:
            return False
    return True


def schur_cohn(taps):
    """True iff every zero of sum(h[n] z^-n) has |z| < 1: all reflection coefficients in (-1, 1)."""
    if taps[0] == 0:
        return False
    a = [F(t, taps[0]) for t in taps]
    while len(a) > 1:
        k = a[-1]
        if abs(k) >= 1:
            return False
        a = [(x - k * y) / (1 - k * k) for x, y in zip(a, reversed(a))][:-1]
    return True


def main():
    cert = json.loads(pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else HERE / "certificate.json").read_text())
    lp, bits = cert["lowpass"], cert["frac_bits"]
    taps, delta, den = lp["taps_int"], F(lp["delta"]), lp["breakpoint_denominator"]
    require(len(taps) % 2 == 1 and taps == taps[::-1], f"the {len(taps)} taps are symmetric, so H(e^jw) = e^(-jw{len(taps) // 2}) A(cos w)")
    p = amplitude(taps, bits)
    stop, pas = ([F(k, den) for k in lp[f"{b}_breakpoints"]] for b in ("stopband", "passband"))
    require(stop[0] <= -1 and stop[-1] >= F(1, 2), "the stopband pieces cover cos w for w in [pi/3, pi] (cos(pi/3) = 1/2)")
    require(0 < pas[0] and pas[0] ** 2 <= F(3, 4) and pas[-1] >= 1, "the passband pieces cover cos w for w in [0, pi/6] (cos(pi/6)^2 = 3/4)")
    require(bounded(p, 0, delta, stop), f"|H(e^jw)| < {delta} for every w in [pi/3, pi]")
    require(bounded(p, 1, delta, pas), f"|A(cos w) - 1| < {delta} for every w in [0, pi/6]")

    peak = lp["stopband_peak"]
    x, lo, up = F(peak["at_x"]), F(peak["lower"]), F(peak["upper"])
    require(-1 <= x <= F(1, 2) and abs(horner(p, x)) >= lo, f"the stopband peak is at least {float(lo):.9e}")
    ends = (F(-1), F(1, 2))
    tight = all(horner(f, ends[0]) > 0 and sturm_roots(f, *ends) == 0 for f in ([up - p[0]] + [-c for c in p[1:]], [up + p[0]] + p[1:]))
    require(tight, f"the stopband peak is less than {float(up):.9e}")
    # Fraction(float) is exact, so this compares the Float64 envelope with proved numbers
    require(F(cert["continuous_bounds_jl"]["upper"]) >= up, "the ContinuousBounds.jl envelope is not below the proved peak")

    mp = cert["minimum_phase"]["taps_int"]
    require(schur_cohn(mp), f"all {len(mp) - 1} zeros of the minimum-phase filter are strictly inside the unit circle")

    lean = (HERE / "lean" / "FormalProof.lean").read_text()
    ints = lambda name: [int(v) for v in re.search(rf"def {name} : List ℤ :=\s*\[(.*?)\]", lean, re.S).group(1).split(",")]
    require(ints("taps") == taps and ints("stopBreaks") == lp["stopband_breakpoints"] and ints("passBreaks") == lp["passband_breakpoints"],
            "FormalProof.lean is about the same taps and breakpoints")
    require(f"/ 2 ^ {bits} * Complex.exp" in lean and f"upper 0) {den} stopBreaks" in lean and f"[2 ^ {bits} * (1 + {1 / delta} * target)]" in lean,
            "FormalProof.lean uses the same coefficient format, limit and breakpoint denominator")
    print("PASS")


if __name__ == "__main__":
    main()
