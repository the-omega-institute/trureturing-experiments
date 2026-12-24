#!/usr/bin/env python3
"""Recheck program for cosine-variance-finite-rank-and-odd-relations.md (theorems 13-17, cosine variance with positive
finite rank and odd-sum relations).

Run:  python3 -B run_check.py          (about 4 minutes)
One line per check; the last line is "RESULT: as stated" or "RESULT: FAILED";
the exit code is 1 on failure.

Parts
  A  exact or 50-digit identities used in the proofs (sympy, mpmath, enumeration)
  S  lemmas 15a/15b, S_p and C_p by two methods, sign patterns, theorem 15 at a
     hypothetical exact triple                                  (check_part_s.py)
  T  theorems 13 and 14 end to end on toy ordinate sets, with controls
                                                                (check_part_t.py)
  U  theorem 17 on actual ordinates at eta = 1e-10 (pairs reproduce the archived
     theorem 10 numbers; triples)                               (check_part_u.py)
Libraries: Python standard library, sympy, mpmath, numpy, scipy, python-flint.
"""
import importlib.util
import itertools
import math
import os
import random
import sys
import time

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
fails = []


def report(ok, msg):
    print(("[ok] " if ok else "[FAIL] ") + msg, flush=True)
    if not ok:
        fails.append(msg)


def load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def part_a():
    mp.mp.dps = 50
    rnd = random.Random(13)
    # A1 theorem 13: residue weights and their Fourier values
    worst = mp.mpf(0)
    cases = [(7, [1, 3]), (11, [3, 5]), (5, [1, 2]), (13, [2, 3, 5]), (9, [1, 4])]
    for Q, ns in cases:
        for _ in range(5):
            a = mp.mpf(rnd.uniform(0.3, 0.95))
            t = [mp.mpf(rnd.uniform(-0.05, 0.05)) for _ in ns]
            nu = [(1 - a) / Q + (a if r == 0 else 0) + sum(2 * tn * mp.cos(2 * mp.pi * r * n / Q) / Q for tn, n in zip(t, ns))
                  for r in range(Q)]
            worst = max(worst, abs(sum(nu) - 1))
            for n, tn in zip(ns, t):
                worst = max(worst, abs(sum(nu[r] * mp.cos(2 * mp.pi * r * n / Q) for r in range(Q)) - (a + tn)))
    report(worst < mp.mpf(10)**-45,
           "A1 theorem 13 (50 digits, Q > 2 max n): nu_r = a[r=0] + (1-a)/Q + sum_n (2/Q) t_n cos(2 pi r n/Q) has sum 1 and "
           "Fourier value a + t_n at each n; worst deviation %s over %d random cases" % (mp.nstr(worst, 3), 5 * len(cases)))

    # A2 nonnegativity condition and a violating mutation
    okc = True
    for _ in range(200):
        Q = rnd.choice([7, 11, 13])
        ns = [1, 3] if Q == 7 else [3, 5]
        a = rnd.uniform(0.5, 0.95)
        budget = (1 - a) / 2
        t = [rnd.uniform(-1, 1) for _ in ns]
        sc = budget / sum(abs(x) for x in t) * rnd.uniform(0, 1)
        t = [x * sc for x in t]
        nu = [(1 - a) / Q + (a if r == 0 else 0) + sum(2 * tn * math.cos(2 * math.pi * r * n / Q) / Q for tn, n in zip(t, ns))
              for r in range(Q)]
        okc &= min(nu) >= -1e-15
    a = 2 / 3
    t = [0, -0.4]
    nuv = [(1 - a) / 7 + (a if r == 0 else 0) + sum(2 * tn * math.cos(2 * math.pi * r * n / 7) / 7 for tn, n in zip(t, [1, 3]))
           for r in range(7)]
    report(okc and min(nuv) < 0,
           "A2 theorem 13: 2 sum|t_n| <= 1 - a gives nu >= 0 (200 random cases); the mutation t_3 = -0.4 > (1-a)/2 gives "
           "min nu = %.3f < 0" % min(nuv))

    # A3 theorem 17 variance identity, exact, p = 3 and p = 5
    ok = True
    for p in (3, 5):
        c, g, gc = sp.symbols("c g gamma_c")
        xs = sp.symbols("x1:%d" % (p + 1))
        m1 = sum(xs) / p
        m2 = sum(x**2 for x in xs) / p
        Vmu = (1 - c) * g**2 + c * gc**2 - ((1 - c) * g + c * gc)**2
        Vnu = (1 - c) * g**2 + c * m2 - ((1 - c) * g + c * m1)**2
        D2 = (gc - m1) * (gc + m1 - 2 * g)
        D1 = gc**2 - m2 - 2 * g * (gc - m1)
        ok &= sp.expand(Vmu - Vnu - (c * D1 - c**2 * D2)) == 0
        ok &= sp.expand(D1 - (D2 - (m2 - m1**2))) == 0
    report(ok, "A3 theorem 17 (sympy, exact): V(mu) - V(nu) = c D1 - c^2 D2 with D2 = (gc-m1)(gc+m1-2g), "
               "D1 = gc^2 - m2 - 2g(gc-m1) = D2 - var(parts), for p = 3 and p = 5")

    # A4 theorem 15 limit
    mp.mp.dps = 40
    g = mp.mpf("14.134725141734693790457251983562")
    L = 73653 - g**4
    S3 = 8 / (3 * mp.sqrt(3))
    rows, ok = [], True
    for xsv in ((mp.mpf(1) / 3,) * 3, (mp.mpf("0.3"), mp.mpf("0.3"), mp.mpf("0.4")), (mp.mpf("0.25"), mp.mpf("0.35"), mp.mpf("0.4"))):
        rho = sum(x * x for x in xsv) / 3
        lim = (1 - rho) * mp.sqrt(2 / S3) / 2
        for gc in (mp.mpf(10)**6, mp.mpf(10)**9):
            parts = [x * gc for x in xsv]
            m1 = sum(parts) / 3
            m2 = sum(x * x for x in parts) / 3
            cc = L / (gc**4 - g**4)
            D2 = (gc - m1) * (gc + m1 - 2 * g)
            D1 = gc * gc - m2 - 2 * g * (gc - m1)
            ratio = (cc * D1 - cc**2 * D2) / 2 / mp.sqrt(cc * S3 / 2) / mp.sqrt(L)
            ok &= abs(ratio - lim) < 50 * g / gc
        rows.append("x=%s: limit %s" % (",".join(mp.nstr(x, 3) for x in xsv), mp.nstr(lim, 8)))
    report(ok, "A4 theorem 15 (40 digits): half the variance gap over sqrt(L eta_c) approaches (1-rho) sqrt(2/S_3)/2 within "
               "O(g/gamma_c) at gamma_c = 1e6, 1e9; " + "; ".join(rows))

    # A5 thresholds for p = 3
    x = sp.symbols("x")
    S3s = sp.Rational(8, 3) / sp.sqrt(3)
    rstar = 1 - sp.sqrt(S3s / 2)
    roots = sp.solve(sp.Eq((2 * x**2 + (1 - 2 * x)**2) / 3, rstar), x)
    rv = sorted(float(sp.N(r, 30)) for r in roots)
    ok = abs(float(sp.N(rstar, 30)) - 0.1226170) < 1e-6 and abs(rv[0] - 0.257479) < 1e-5 and abs(rv[1] - 0.409187) < 1e-5
    # at the endpoints the constant equals 1/2 exactly
    vals = [float(sp.N((1 - (2 * r**2 + (1 - 2 * r)**2) / 3) * sp.sqrt(2 / S3s) / 2, 30)) for r in roots]
    ok &= all(abs(v - 0.5) < 1e-25 for v in vals)
    report(ok, "A5 theorem 15, p = 3 (sympy, exact radicals): the constant exceeds 1/2 iff rho < 1 - sqrt(S_3/2) = %.7f; "
               "for c = 2a + b this means a/c in (%.6f, %.6f)" % (float(sp.N(rstar)), rv[0], rv[1]))

    # A6 lemma 15b inequality p cos(pi/p) > p - 2 for odd p >= 3
    ok = all(p * mp.cos(mp.pi / p) > p - 2 for p in range(3, 2001, 2)) and mp.pi**2 / 6 < 2
    report(ok, "A6 lemma 15b (40 digits): p cos(pi/p) > p - 2 for odd 3 <= p <= 1999 (and p(1-cos(pi/p)) <= pi^2/(2p) <= pi^2/6 < 2 "
               "for all p >= 3), so the critical points with one index at pi - u are not maxima")

    # A7 sign-pattern criterion: single primitive relations, exhaustive
    def complete(gens, m):
        pats = set()
        for xv in itertools.product((0, 1), repeat=m):
            if all(sum(k[i] * xv[i] for i in range(m)) % 2 == 0 for k in gens):
                pats.add(xv)
        return all(xv in pats or tuple(1 - v for v in xv) in pats for xv in itertools.product((0, 1), repeat=m))
    n_checked, ok = 0, True
    for m in (2, 3, 4):
        for k in itertools.product(range(-3, 4), repeat=m):
            if 0 in k or math.gcd(*[abs(v) for v in k]) != 1:
                continue
            n_checked += 1
            ok &= complete([k], m) == (sum(k) % 2 == 1)
    two_pairs = complete([(-2, 1, 0, 0), (0, 0, -2, 1)], 4)
    mixed = complete([(1, 1, -1, 0), (2, 0, 0, -1)], 4)
    report(ok and not two_pairs and not mixed,
           "A7 proposition 16 (exact enumeration): a primitive relation k with nonzero entries |k_i| <= 3 on 2-4 ordinates is "
           "sign-complete iff sum k_i is odd (%d relations); two disjoint 2:1 pairs, and c = a+b with d = 2a, are not "
           "sign-complete (rank of the relations mod 2 is 2)" % n_checked)

    # A8 C_p asymptotics used in the heuristic remark
    def Sp(p):
        f = lambda u: mp.cos(p * u) - mp.cos(u)
        df = lambda u: -p * mp.sin(p * u) + mp.sin(u)
        best = max(abs(f(mp.mpf(0))), abs(f(mp.pi)))
        grid = [mp.pi * i / (40 * p) for i in range(40 * p + 1)]
        for a0, b0 in zip(grid[:-1], grid[1:]):
            if df(a0) * df(b0) < 0:
                best = max(best, abs(f(mp.findroot(df, (a0, b0), solver="anderson"))))
        return best
    rows, ok = [], True
    for p in (11, 21, 41, 81):
        Cp = (1 - mp.mpf(1) / p**2) * mp.sqrt(2 / Sp(p)) / 2
        pred = (mp.pi**2 / 8 - 1) / (2 * p**2)
        ok &= abs((Cp - mp.mpf(1) / 2) / pred - 1) < 3 / mp.mpf(p)**2 * 10
        rows.append("p=%d: (C_p-1/2)p^2 = %s" % (p, mp.nstr((Cp - mp.mpf(1) / 2) * p**2, 6)))
    report(ok, "A8 (40 digits): C_p - 1/2 = (pi^2/8 - 1)/(2p^2) (1 + O(p^-2)), (pi^2/8-1)/2 = %s; %s"
           % (mp.nstr((mp.pi**2 / 8 - 1) / 2, 6), "; ".join(rows)))


def main():
    t0 = time.time()
    part_a()
    load("check_part_s").run(report)
    PT = load("check_part_t")
    Z = PT.zeros(1500)
    PT.run(report, Z)
    PT.run14(report, Z)
    load("check_part_u").run(report)
    print("total time %.0f s" % (time.time() - t0))
    if fails:
        print("%d check(s) failed" % len(fails))
        print("RESULT: FAILED")
        sys.exit(1)
    print("RESULT: as stated")


if __name__ == "__main__":
    main()
