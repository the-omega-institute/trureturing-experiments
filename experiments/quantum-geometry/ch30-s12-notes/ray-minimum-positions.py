#!/usr/bin/env python3
"""Where a zero-gate ray separates two addresses, and where two constant-gate
rays attain their least Robin margin (section 30.12 of Geometric Intuition for
Quantum Computing).

Part A.  For u = 267855 and v = 267856 put f_k = R(64^k v) - R(64^k u).  At
2*delta = 1.65845719 exactly one k >= 0, namely k = 5, has |f_k| > 2*delta.
The program checks every k <= 119 with Arb balls and bounds all k >= 120 at
once.  It uses the two-ray identity f_k = f_inf + ex(k) of ray_pair in
../replay/robin-earliest-frame-readout.py.

Part B.  For the constant words of gates d = 1 and 63 repeated t frames,
q = 64^t + d (64^t - 1)/63.  The least margin over the ray R(64^k q), k >= 0,
is attained first and only at k = 2, 1 for t = 69 and k = 2, 3 for t = 7236.
The program checks that the increment R(64^(k+1) q) - R(64^k q) is negative
for k < K and positive at k = K, and checks the two inequalities of the note
that keep every later increment positive.  The bounds on sigma(q)/q are those
of ../replay/robin-hurwitz-products.py (function trial_ratio_bounds, and the
cyclotomic bound for t = 7236, d = 1).

Run from the repository root with python-flint 0.9.0:
    python3 experiments/quantum-geometry/ch30-s12-notes/ray-minimum-positions.py
"""
import sys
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


REPLAY = Path(__file__).resolve().parents[1] / "replay"


def part_a():
    ray_pair = run_path(str(REPLAY / "robin-earliest-frame-readout.py"))["ray_pair"]
    u, v = 267855, 267856
    limit, d, excess = ray_pair(u, v)
    lim = arb(limit.numerator) / limit.denominator
    threshold = arb("1.65845719")
    separating, undecided = [], []
    for k in range(120):
        value = abs(lim + excess(k))
        if value > threshold:
            separating.append(k)
        elif not value < threshold:
            undecided.append(k)
    check("k <= 119: no interval overlaps the threshold", not undecided)
    check("k <= 119: only k = 5 has |f_k| > 1.65845719", separating == [5])
    # For k >= 120: |ex(k)| <= C*delta/(k+y) + |d| 64^-k with delta = log_64(v/u) > 0.
    c = arb.const_euler().exp()
    base = arb(64).log()
    y = arb(u).log() / base
    delta = (arb(v) / u).log() / base
    dd = abs(arb(d.numerator) / d.denominator)
    tail = abs(lim) + c * delta / (120 + y) + dd * (arb(1) / 64) ** 120
    print("     tail bound for k >= 120:", tail.str(12))
    check("k >= 120: |f_k| <= tail bound < 1.65845719", tail < threshold)


def part_b():
    sys.path.insert(0, str(REPLAY))
    hurwitz = run_path(str(REPLAY / "robin-hurwitz-products.py"))
    trial_ratio_bounds = hurwitz["trial_ratio_bounds"]
    c, h = arb.const_euler().exp(), arb(64).log()
    primorial = fmpz.primorial_ui(10000)
    for t, winners in ((69, (2, 1)), (7236, (2, 3))):
        for digit, expected in zip((1, 63), winners):
            q = 64 ** t + digit * ((64 ** t - 1) // 63)
            if t == 7236 and digit == 1:
                ell = t + 1
                assert fmpz(ell).is_prime() and 63 % ell
                lo, hi = arb(1), ((1 + arb(6 * ell).log()) / ell).exp()
            else:
                lo, hi = trial_ratio_bounds(q, 10000, primorial)
            log_q = arb(q).log()

            def gain(k):
                return c * (1 + h / (log_q + k * h)).log()

            def cost(k):
                return arb(63) / 64 ** (k + 1)

            # R(64^(k+1) q) - R(64^k q) = gain(k) - cost(k) * sigma(q)/q for odd q.
            ok = q % 2 == 1
            for k in range(expected):
                ok = ok and gain(k) < cost(k) * lo
            ok = ok and gain(expected) > cost(expected) * hi
            # Later increments: gain(k+1) >= gain(k)/2 because
            # (log q + kh)/(log q + (k+1)h) >= 1/2 and log(1+x) is concave;
            # cost(k+1) = cost(k)/64.  So gain stays above cost * hi.
            ok = ok and log_q >= h
            check(f"t={t}, gate {digit}: increments negative before k={expected}, "
                  f"positive at k={expected} and after", ok)


def main():
    ctx.prec = 220
    part_a()
    part_b()
    if FAILURES:
        print(f"FAIL {FAILURES} of {CHECKS} checks")
        sys.exit(1)
    print(f"PASS {CHECKS} checks")


if __name__ == "__main__":
    main()
