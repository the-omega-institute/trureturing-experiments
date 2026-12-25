#!/usr/bin/env python3
"""Independent floating-point cross-check of the kernel constants of Lemma U (consistency only, no proof).

Companion program of guinand-weil-mass-bound-unconditional.md in this directory (Lemma U is stated there).
Separate code from guinand-weil-mass-bound-unconditional.py: numpy, beta as a plain product of 60 sinc factors, the
suprema over |eta| <= 1/2 by sampling 21 values of eta in [0, 1/2] (Re K is even in eta), integrals by the midpoint
rule with step 1/128 on [0, 400].  The sampled suprema are below the true ones and the midpoint rule is not an
enclosure, so the float values must come out below the ball bounds of the program, and close to them.
Usage:  python3 guinand-weil-mass-bound-unconditional-float-crosscheck.py
Prints one line per check; last line RESULT: as stated / RESULT: FAILED.
"""
import math
import sys

import numpy as np

A = 69 / 200
# end points printed by guinand-weil-mass-bound-unconditional.py (constants section of the companion note)
CLAIM_I0 = {20: 3.241e-2, 25: 1.202e-2, 30: 1.330e-3, 35: 6.126e-4, 40: 6.012e-4, 50: 6.500e-5, 60: 1.269e-5,
            80: 2.189e-6, 100: 2.855e-7, 150: 2.440e-9}
CLAIM_G0, CLAIM_M1 = 1.813e-4, 3.297e-3
CLAIM_M = 14.7313110625
FAIL = []


def line(ok, msg):
    print(("[ok] " if ok else "FAIL ") + msg, flush=True)
    if not ok:
        FAIL.append(msg)


def beta(z, J=60):
    p = np.ones_like(z)
    for j in range(1, J + 1):
        w = A * z / 2 ** j
        small = np.abs(w) < 1e-6
        p = p * np.where(small, 1 - w * w / 6, np.sin(w) / np.where(small, 1, w))
    return p


def main():
    h = 1 / 128
    xs = np.arange(0, 400, h) + h / 2
    etas = np.linspace(0, 0.5, 21)
    Ap = np.zeros_like(xs)
    nu = np.zeros_like(xs)
    for e in etas:
        k = (beta(xs + 1j * e) ** 2).real
        Ap = np.maximum(Ap, np.maximum(k, 0))
        nu = np.maximum(nu, np.maximum(-k, 0))
    K0 = (beta(xs + 0j) ** 2).real
    m = 2 * np.sum(K0) * h
    line(abs(m - CLAIM_M) < 1e-6, f"int_(-400)^400 K = {m:.10f} (program: {CLAIM_M})")
    rows = []
    for d, c in CLAIM_I0.items():
        v = np.sum(Ap[xs >= d]) * h
        good = v <= c and v >= 0.9 * c
        line(good, f"delta {d}: float int_delta^400 A = {v:.4e} <= program bound {c:.4e} (ratio {v / c:.4f})")
        rows.append(v / c)
    g0 = np.sum(nu) * h
    m1 = np.sum(xs * nu) * h
    line(g0 <= CLAIM_G0 and g0 >= 0.5 * CLAIM_G0,
         f"float int_0^400 nu = {g0:.4e} <= G0 bound {CLAIM_G0:.4e} (ratio {g0 / CLAIM_G0:.3f})")
    line(m1 <= CLAIM_M1 and m1 >= 0.5 * CLAIM_M1,
         f"float int_0^400 y nu = {m1:.4e} <= M1 bound {CLAIM_M1:.4e} (ratio {m1 / CLAIM_M1:.3f})")
    first = xs[nu > 0][0] if np.any(nu > 0) else None
    line(first is not None and first > 17.0, f"first sample with Re K < 0 in the strip: x = {first:.4f} "
                                             f"(program: Re K > 0 on [0, 17.625])")
    print("RESULT: FAILED" if FAIL else "RESULT: as stated")
    sys.exit(1 if FAIL else 0)


if __name__ == '__main__':
    main()
