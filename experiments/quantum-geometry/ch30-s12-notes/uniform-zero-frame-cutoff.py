#!/usr/bin/env python3
"""Least number of appended zero frames that keeps every pair of a layer
distinguishable to the absolute precision e^gamma/(6t)
(section 30.12 of Geometric Intuition for Quantum Computing).

For addresses 64^t <= u < v < 2*64^t let f_k = R(64^k v) - R(64^k u) and
E(t, K) = max over pairs of (sup_k |f_k| - max_{k<=K} |f_k|).  The program
checks, for every depth 3 <= t <= 64, that E(t, K_t) < e^gamma/(6t) and
E(t, K_t - 1) > e^gamma/(6t), where K_t = 2 for t <= 23 and K_t = 3 for
24 <= t <= 64.  So the least K is 2 on 3..23 and 3 on 24..64.

Upper bound (all pairs): E(t,K) <= C log(1 + 1/(6(t+K))) + (P/phi(P)) 64^-K / 2
with C = e^gamma and P the largest primorial <= 4*64^t.  Lower bound: one
explicit pair u = 64^t, v an odd multiple of an odd lcm, for which f strictly
decreases from a negative value, so the loss at K-1 equals f_{K-1} - f_inf.
The two-ray difference f_k = f_inf + excess(k) is taken from
../replay/robin-earliest-frame-readout.py, which certifies depths 23 and 24.

Run from the repository root with python-flint 0.9.0:
    python3 experiments/quantum-geometry/ch30-s12-notes/uniform-zero-frame-cutoff.py
"""
import sys
from fractions import Fraction
from math import gcd
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpz

CHECKS = 0
FAILURES = 0


def check(name, ok):
    global CHECKS, FAILURES
    CHECKS += 1
    if not ok:
        FAILURES += 1
    print(("ok   " if ok else "FAIL ") + name)


replay = run_path(str(Path(__file__).resolve().parents[1] / "replay" / "robin-earliest-frame-readout.py"))
ray_pair = replay["ray_pair"]
PRIMES = [p for p in range(2, 2000) if fmpz(p).is_prime()]
# The depth-24 witness of the replay.
SPECIAL = {24: 44600888556964893401705281030205912338300875}


def odd_lcm(w):
    a = 1
    for p in PRIMES[1:]:
        if p > w:
            break
        pk = p
        while pk * p <= w:
            pk *= p
        a *= pk
    return a


def witness_candidates(t):
    u = 64 ** t
    w = 3
    while odd_lcm(w + 1) < 2 * u:
        w += 1
    for ww in range(w, max(2, w - 20), -1):
        a = odd_lcm(ww)
        top = (2 * u - 1) // a
        m = top if top % 2 else top - 1
        tried = 0
        while m * a > u and tried < 4000:
            yield m * a
            m -= 2
            tried += 1


def main():
    ctx.prec = 220
    C = arb.const_euler().exp()
    for t in range(3, 65):
        K = 2 if t <= 23 else 3
        u = 64 ** t
        target = C / (6 * t)
        primorial, euler = 1, Fraction(1)
        for p in PRIMES:
            if primorial * p > 4 * u:
                break
            primorial *= p
            euler *= Fraction(p, p - 1)
        assert primorial * p > 4 * u
        cap = arb(euler.numerator) / euler.denominator
        upper = C * (arb(1) / (6 * (t + K))).log1p() + cap / (2 * 64 ** K)
        best = None
        candidates = [SPECIAL[t]] if t in SPECIAL else witness_candidates(t)
        for v in candidates:
            assert u < v < 2 * u and v % 2
            limit, d, excess = ray_pair(u, v)
            if not (d > 0 and arb(limit.numerator) / limit.denominator + excess(0) < 0):
                continue
            lower = excess(K - 1)
            if lower > target:
                best = (v, lower)
                break
        ok = upper < target and best is not None
        ratio = (upper / target).str(6)
        check(f"t={t}: K={K} suffices (upper/target {ratio}) and K={K - 1} fails"
              + (f" (witness v={best[0]}, loss/target {(best[1] / target).str(8)})" if best else ""), ok)

    if FAILURES:
        print(f"FAIL {FAILURES} of {CHECKS} checks")
        sys.exit(1)
    print(f"PASS {CHECKS} checks")


if __name__ == "__main__":
    main()
