#!/usr/bin/env python3
"""Replay for the note tribonacci-pair-block-gaps.md.

The open chain has N >= 1 sites. The bond between sites j and j+1 carries the letter F_j of a factor F of
the Tribonacci word W (A -> AB, B -> AC, C -> A), with hoppings t_A = rho^2, t_B = rho, t_C = 1 and zero
diagonal. With #B and #C the numbers of B and C bonds and #BAB the number of occurrences of BAB in F, put
n_1 = #C + #BAB and n_2 = #C + #B - #BAB.

Default run:
  D1  the word: substitution, factors, forbidden words, words between letters C, C-free factors  (exact)
  D2  the four-site block of an occurrence of BAB                                               (exact)
  D3  Theorem 1: pivot counts on sample chains at six values of rho, and a control             (exact)
  D4  Theorem 2: the 19 segment words, the two threshold functions, widths and constants      (exact)
  D5  root counts by Descartes' rule on all factors of length at most 60                        (exact)
  D6  Theorem 3 for all chains: G1 on [1/4, 403/1000], G2 on [3/10, 401/1000]                  (exact)
  D7  Theorem 3 for long chains: G2 with >= 10 bonds, G1 with >= 10, 20 and 40 bonds            (exact)
  D8  the certificate rejects energies beyond the closing points                                 (exact)
--full adds
  F1a to F1i   Descartes counts for Theorem 1, one value of rho each, 17257 chains each        (exact)
  F2           Descartes counts for Theorem 2 at eleven pairs (rho, gap), 11202 chains each    (exact)
  F3           Descartes counts at three points of the certified boxes, 11202 chains each       (exact)
  F5a F5b      the floating-point observations quoted in the note                               (float)
--only NAME[,NAME...] runs only the named stages, for example --only F1a.

Every check prints one line that starts with [ok] or [FAIL] and ends with its evidence class. The last
line is 'RESULT: as stated' with exit status 0 if every check passes, and 'RESULT: FAILED' with exit status
1 otherwise. Needs sympy and python-flint besides the standard library; stages F5a and F5b also need numpy,
scipy and mpmath. Run with Python 3.13, sympy 1.14, python-flint 0.9, numpy 2.5, scipy 1.18 and mpmath 1.3.
"""
import argparse
import math
import os
import sys
import time
from fractions import Fraction as Fr
from functools import lru_cache

COUNT = {"ok": 0, "FAIL": 0}
# The floating-point stages solve many small eigenvalue problems; extra BLAS threads only slow them down.
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")


def check(name, got, want, evidence):
    tag = "ok" if got == want else "FAIL"
    COUNT[tag] += 1
    extra = "" if tag == "ok" else f"   expected {want}"
    print(f"[{tag}] {name}: {got}{extra} ({evidence})", flush=True)


def info(text):
    print(f"      {text}", flush=True)


# ---------------------------------------------------------------------------------------------- the word
SUB = {"A": "AB", "B": "AC", "C": "A"}
SEGMENT_WORDS = ["", "A", "B", "AA", "AB", "BA", "AAB", "ABA", "BAA", "BAB", "AABA", "ABAA", "ABAB",
                 "BAAB", "BABA", "ABAAB", "ABABA", "BAABA", "ABAABA"]


def sigma(u):
    return "".join(SUB[c] for c in u)


def sigma_k(u, k):
    for _ in range(k):
        u = sigma(u)
    return u


@lru_cache(maxsize=None)
def prefix(n):
    w = "A"
    while len(w) < n:
        w = sigma(w)
    return w


def length2_factors():
    """Every length-2 factor of W = sigma(W) lies in sigma(xy) for a length-2 factor xy; close {AB}."""
    found = {"AB"}
    while True:
        new = set(found)
        for xy in found:
            im = sigma(xy)
            new.update(im[i:i + 2] for i in range(len(im) - 1))
        if new == found:
            return sorted(found)
        found = new


@lru_cache(maxsize=None)
def factors(n):
    """All factors of W of length n: windows of sigma^k(x) sigma^k(y), xy a length-2 factor, where
    min_a |sigma^k(a)| >= n - 1, so that a window of length n meets at most two level-k blocks."""
    if n == 0:
        return ("",)
    if n == 1:
        return ("A", "B", "C")
    k = 0
    while len(sigma_k("C", k)) < n - 1:
        k += 1
    out = set()
    for xy in length2_factors():
        s = sigma_k(xy[0], k) + sigma_k(xy[1], k)
        out.update(s[i:i + n] for i in range(len(s) - n + 1))
    return tuple(sorted(out))


def occ(u, f):
    return sum(1 for i in range(len(u) - len(f) + 1) if u[i:i + len(f)] == f)


def n_gap(F, gap):
    nC, nB, nP = F.count("C"), F.count("B"), occ(F, "BAB")
    return nC + nP if gap == 1 else nC + nB - nP


def below(t2, E):
    """Number of negative pivots of H - E (Sylvester), H zero-diagonal tridiagonal, squared hoppings t2."""
    cnt = 0
    d = -E
    for j in range(len(t2) + 1):
        if d == 0:
            raise ZeroDivisionError("zero pivot")
        if d < 0:
            cnt += 1
        if j < len(t2):
            d = -E - t2[j] / d
    return cnt


# ------------------------------------------------------------------------------- D1 to D3: the original note
def stage_D1():
    W = prefix(300000)
    check("W is fixed by the substitution on its first 300000 letters", sigma(W)[:300000] == W[:300000], True,
          "exact")
    check("length-2 factors, by closing {AB} under the substitution", length2_factors(),
          ["AA", "AB", "AC", "BA", "CA"], "exact")
    check("number of factors of length n equals 2n + 1 for 1 <= n <= 60",
          all(len(factors(n)) == 2 * n + 1 for n in range(1, 61)), True, "exact")
    words = ("BB", "BC", "CB", "CC", "AAA", "CAC", "CAA", "AAC", "BABAB", "CAAC")
    check("factors among " + ", ".join(words), [w for w in words if w in factors(len(w))], [], "exact")
    check("factors of length 4 of the form xAAy", [F for F in factors(4) if F[1:3] == "AA"], ["BAAB"], "exact")
    check("factors of length 7 without C", [F for F in factors(7) if "C" not in F], [], "exact")
    cfree = sorted((F for n in range(7) for F in factors(n) if "C" not in F), key=lambda s: (len(s), s))
    check("factors without C (the 19 segment words)", cfree == SEGMENT_WORDS, True, "exact")
    gaps = sorted({F[1:-1] for n in range(2, 9) for F in factors(n)
                   if F[0] == "C" and F[-1] == "C" and "C" not in F[1:-1]})
    check("words w without C such that CwC is a factor", gaps, ["ABA", "ABAABA", "ABABA"], "exact")
    u = "A"
    rows = []
    for _ in range(14):
        v = sigma(u)
        rows.append(occ(v, "BAB") == occ(u, "AA") and occ(v, "AA") == u.count("C") - (1 if u.endswith("C") else 0))
        u = v
    check("for u = sigma^k(A), k < 14: #BAB(sigma(u)) = #AA(u) and #AA(sigma(u)) = #C(u) - [u ends with C]",
          all(rows), True, "exact")
    A = [prefix(1)] + [sigma_k("A", j) for j in range(1, 22)]
    check("#BAB(A_k) = #C(A_{k-2}) - [A_{k-2} ends with C] for 2 <= k <= 21, A_k = sigma^k(A)",
          all(occ(A[j], "BAB") == A[j - 2].count("C") - (1 if A[j - 2].endswith("C") else 0) for j in range(2, 22)),
          True, "exact")
    beta = 1.8392867552141612
    check("frequency of BAB in sigma^14(A), and beta^-5, to four decimals",
          (round(occ(u, "BAB") / len(u), 4), round(beta ** -5, 4)), (0.0475, 0.0475), "float")


def stage_D2():
    for rho in (Fr(1, 12), Fr(1, 40)):
        a, b = rho, rho ** 2
        p = [[Fr(1)], [Fr(0), Fr(1)]]
        for t in (a, b, a):
            q = [Fr(0)] + p[-1]
            for i, c in enumerate(p[-2]):
                q[i] -= t * t * c
            p.append(q)
        want = [rho ** 4, 0, -(2 * rho ** 2 + rho ** 4), 0, 1]
        prod = [rho ** 4, 0, -(2 * rho ** 2) - rho ** 4, 0, 1]   # (x^2 - rho^2 x - rho^2)(x^2 + rho^2 x - rho^2)
        check(f"rho = {rho}: the path (rho, rho^2, rho) has characteristic polynomial "
              "(x^2 - rho^2 x - rho^2)(x^2 + rho^2 x - rho^2)", p[-1] == want == prod, True, "exact")


def theorem1_sample(rho, W):
    eta = 2 * rho ** 3 / (1 - 3 * rho)
    g1 = (-rho - rho ** 2 / 2 + eta, -rho - eta)
    g2 = (-rho + eta, -rho - rho ** 3 / 8 + rho ** 2 / 2 - eta)
    hop2 = {"A": rho ** 4, "B": rho ** 2, "C": Fr(1)}
    energies = [-rho - rho ** 2] + [g1[0] + (g1[1] - g1[0]) * Fr(k, 100) for k in (1, 50, 99)] \
        + [g2[0] + (g2[1] - g2[0]) * Fr(k, 100) for k in (1, 50, 99)] + [-rho + rho ** 2]
    chains = bad = 0
    for N in (2, 3, 4, 5, 6, 7, 8, 9, 10, 13, 24, 44, 81, 149, 274, 504, 927):
        starts = range(0, 200) if N <= 81 else (0, 1, 7, 31, 100, 1234, 54321, 200001)
        for s in starts:
            F = W[s:s + N - 1]
            nC, nB, nP = F.count("C"), F.count("B"), occ(F, "BAB")
            want = [nC] + [nC + nP] * 3 + [nC + nB - nP] * 3 + [nC + nB]
            t2 = [hop2[c] for c in F]
            try:
                got = [below(t2, E) for E in energies]
            except ZeroDivisionError:
                got = None
            chains += 1
            bad += 0 if got == want else 1
    return g1[0] < g1[1] and g2[0] < g2[1], chains, bad


def stage_D3():
    W = prefix(300000)
    for rho in (Fr(1, 12), Fr(1, 13), Fr(1, 16), Fr(1, 20), Fr(1, 40), Fr(1, 100)):
        check(f"rho = {rho}: G1' and G2' non-empty; chains tested; chains with a wrong count at 8 energies",
              theorem1_sample(rho, W), (True, 2632, 0), "exact")
    rho = Fr(1, 16)
    eta = 2 * rho ** 3 / (1 - 3 * rho)
    hop2 = {"A": rho ** 4, "B": rho ** 2, "C": Fr(1)}
    F = "ABABABA"
    mid1 = -rho - rho ** 2 / 4 - rho ** 3 / 16
    check("rho = 1/16: the control point lies in G1'", -rho - rho ** 2 / 2 + eta < mid1 < -rho - eta, True, "exact")
    check("control, bond word ABABABA (not a factor): levels below that point, #C + #BAB",
          (below([hop2[c] for c in F], mid1), F.count("C") + occ(F, "BAB")), (1, 2), "exact")


# ----------------------------------------------------------------------------------- D4: Theorem 2
def thm1p_energies(rho, gap):
    if gap == 1:
        return -rho - rho ** 2 / 2 + rho ** 4, -rho - Fr(8, 5) * rho ** 3
    return -rho + Fr(3, 2) * rho ** 4, -rho + rho ** 2 / 2 - Fr(11, 10) * rho ** 3


def stage_D4():
    import sympy as sp
    r, T = sp.symbols("r T")

    def charpoly(word):
        t2 = {"A": r ** 4, "B": r ** 2}
        p0, p1 = sp.Integer(1), T
        for c in word:
            p0, p1 = p1, sp.expand(T * p1 - t2[c] * p0)
        return p1

    def no_zero(expr, rho0):
        """True if the rational function expr(r) has no zero and no pole for 0 < r <= rho0."""
        num, den = sp.fraction(sp.together(expr))
        for part in (num, den):
            P = sp.Poly(sp.expand(part), r)
            k = min(m[0] for m in P.monoms())
            P = sp.Poly(sp.expand(sp.cancel(P.as_expr() / r ** k)), r)
            if P.eval(0) == 0 or P.count_roots(0, rho0) != 0:
                return False
        return True

    rho_s = sp.Rational(1, 10)
    for gap, rho0 in ((1, sp.Rational(1, 4)), (2, sp.Rational(3, 10))):
        if gap == 1:
            Elo, Ehi = -r - r ** 2 / 2 + r ** 4, -r - sp.Rational(8, 5) * r ** 3
        else:
            Elo, Ehi = -r + sp.Rational(3, 2) * r ** 4, -r + r ** 2 / 2 - sp.Rational(11, 10) * r ** 3
        Tlo, Thi = Elo - r ** 4 / (1 + Elo), Ehi + r ** 4 / (1 - Ehi)
        width = sp.expand(Ehi - Elo)
        check(f"G{gap}: E_lo < E_hi and -1 < E_lo for 0 < rho <= {rho0}",
              no_zero(width, rho0) and width.subs(r, rho0) > 0 and no_zero(1 + Elo, rho0)
              and (1 + Elo).subs(r, rho0) > 0, True, "exact")
        bad = [w for w in SEGMENT_WORDS
               if not (no_zero(charpoly(w).subs(T, Tlo), rho0) and no_zero(charpoly(w).subs(T, Thi), rho0))]
        check(f"G{gap}: segment words with an eigenvalue at T_lo or T_hi for some 0 < rho <= {rho0}", bad, [],
              "exact")
        got, inside = [], []
        tlo, thi = Tlo.subs(r, rho_s), Thi.subs(r, rho_s)
        for w in SEGMENT_WORDS:
            P = sp.Poly(charpoly(w).subs(r, rho_s), T)
            got.append(P.count_roots(-10, tlo) - (1 if P.eval(tlo) == 0 else 0))
            inside.append(P.count_roots(tlo, thi))
        want = [n_gap(w, gap) for w in SEGMENT_WORDS]
        check(f"G{gap}: at rho = 1/10, eigenvalues of the 19 segment words below T_lo equal "
              + ("#BAB" if gap == 1 else "#B - #BAB"), got == want, True, "exact")
        info(f"counts {dict(zip([w or '(site)' for w in SEGMENT_WORDS], got))}")
        check(f"G{gap}: at rho = 1/10, eigenvalues of the segment words in [T_lo, T_hi]", sum(inside), 0, "exact")
    w1 = lambda x: Fr(1, 2) - Fr(8, 5) * x - x ** 2          # (E_hi - E_lo) / rho^2 for G1, decreasing
    w2 = lambda x: Fr(1, 2) - Fr(11, 10) * x - Fr(3, 2) * x ** 2   # the same for G2
    check("(E_hi - E_lo)/rho^2 at rho = 1/4 and 1/12 for G1, at rho = 3/10 and 1/12 for G2",
          " ".join(str(x) for x in (w1(Fr(1, 4)), w1(Fr(1, 12)), w2(Fr(3, 10)), w2(Fr(1, 12)))),
          "3/80 259/720 7/200 191/480", "exact")
    check("entropy constants 8/(3/80), 8/(7/200), 8/(259/720), 8/(191/480)",
          " ".join(str(8 / x) for x in (Fr(3, 80), Fr(7, 200), Fr(259, 720), Fr(191, 480))),
          "640/3 1600/7 5760/259 3840/191", "exact")
    contained = True
    for rho in (Fr(1, 12), Fr(1, 13), Fr(1, 16), Fr(1, 20), Fr(1, 40), Fr(1, 100)):
        eta = 2 * rho ** 3 / (1 - 3 * rho)
        s_lo, s_hi = rho + rho ** 3 / 8 - rho ** 5 / 128, rho + rho ** 3 / 8
        g1 = (-s_hi - rho ** 2 / 2 + eta, -rho - eta)          # contains G1 of Theorem 1
        g2 = (-rho + eta, -s_lo + rho ** 2 / 2 - eta)          # contains G2 of Theorem 1
        a1, b1 = thm1p_energies(rho, 1)
        a2, b2 = thm1p_energies(rho, 2)
        contained &= a1 < g1[0] and g1[1] < b1 and a2 < g2[0] and g2[1] < b2
    check("at the six values of rho of D3, the intervals of Theorem 2 contain G1 and G2 of Theorem 1",
          contained, True, "exact")


# -------------------------------------------------------------------- Descartes counts (independent method)
def charpoly_scaled(F, p, q):
    """Integer characteristic polynomial det(y - q^2 H) of the chain with bond word F at rho = p/q."""
    from flint import fmpz_poly
    h2 = {"A": (p * p) ** 2, "B": (p * q) ** 2, "C": (q * q) ** 2}
    P0, P1 = fmpz_poly([1]), fmpz_poly([0, 1])
    for c in F:
        P0, P1 = P1, P1.left_shift(1) - h2[c] * P0
    return P1


def sign_variations(coeffs):
    s, prev = 0, 0
    for c in coeffs:
        if c == 0:
            continue
        sg = 1 if c > 0 else -1
        if prev and sg != prev:
            s += 1
        prev = sg
    return s


def above_and_mult(f, x):
    """(number of roots of f greater than x, multiplicity of x); exact for a real-rooted f (Descartes)."""
    from flint import fmpz_poly, fmpz
    u, v = x.numerator, x.denominator
    n = f.degree()
    c = f.coeffs()
    vp = [fmpz(1)]
    for _ in range(n):
        vp.append(vp[-1] * v)
    g = fmpz_poly([c[k] * vp[n - k] for k in range(n + 1)])(fmpz_poly([u, 1]))
    gc = g.coeffs()
    z = 0
    while z < len(gc) and gc[z] == 0:
        z += 1
    return sign_variations(gc[z:]), z


def theorem1_points(rho):
    eta = 2 * rho ** 3 / (1 - 3 * rho)
    s_lo, s_hi = rho + rho ** 3 / 8 - rho ** 5 / 128, rho + rho ** 3 / 8      # s_lo <= s <= s_hi
    return [-rho - rho ** 2, -s_hi - rho ** 2 / 2 - eta, -s_lo - rho ** 2 / 2 + eta, -rho - eta,
            -rho + eta, -s_hi + rho ** 2 / 2 - eta, -s_lo + rho ** 2 / 2 + eta, -rho + rho ** 2]


def theorem1_partition(F, rho):
    """Root counts of the chain in the eight pieces (-inf,E1) [E1,j1) [j1,a1] (a1,b1) [b1,a2] (a2,b2) [b2,j2]
    (j2,E2] of (-inf, -rho + rho^2], and whether E1 or E2 is a root."""
    p, q = rho.numerator, rho.denominator
    f = charpoly_scaled(F, p, q)
    N = len(F) + 1
    R, Z = [], []
    for x in theorem1_points(rho):
        a, z = above_and_mult(f, x * q * q)
        R.append(a)
        Z.append(z)
    c = [N - R[0] - Z[0], R[0] + Z[0] - R[1] - Z[1], R[1] + Z[1] - R[2], R[2] - R[3] - Z[3],
         R[3] + Z[3] - R[4], R[4] - R[5] - Z[5], R[5] + Z[5] - R[6], R[6] - R[7]]
    return c, Z[0] > 0 or Z[7] > 0


def theorem1_descartes(rho, lengths):
    pts = theorem1_points(rho)
    if not all(pts[i] < pts[i + 1] for i in range(7)):
        return 0, None
    chains = bad = 0
    for n in lengths:
        for F in factors(n):
            nC, nB, nP = F.count("C"), F.count("B"), occ(F, "BAB")
            got, at_end = theorem1_partition(F, rho)
            chains += 1
            bad += 0 if (got == [nC, 0, nP, 0, nB - 2 * nP, 0, nP, 0] and not at_end) else 1
    return chains, bad


def interval_descartes(rho, gap, E1, E2, lengths):
    """Chains with a root in [E1, E2] or a count below E1 different from n_gap."""
    p, q = rho.numerator, rho.denominator
    chains = bad = 0
    for n in lengths:
        for F in factors(n):
            N = len(F) + 1
            f = charpoly_scaled(F, p, q)
            R1, Z1 = above_and_mult(f, E1 * q * q)
            R2, _ = above_and_mult(f, E2 * q * q)
            chains += 1
            bad += 0 if N - R1 - Z1 == n_gap(F, gap) == N - R2 else 1
    return chains, bad


def stage_D5():
    lengths = range(1, 61)
    check("Theorem 1 at rho = 1/12, all factors of length <= 60: chains, chains with a wrong count in the 8 pieces",
          theorem1_descartes(Fr(1, 12), lengths), (3720, 0), "exact")
    for name, F in (("ABABABA", "ABABABA"), ("BABAB", "BABAB")):
        nC, nB, nP = F.count("C"), F.count("B"), occ(F, "BAB")
        got, _ = theorem1_partition(F, Fr(1, 12))
        check(f"control, bond word {name} (not a factor) at rho = 1/12: counts in the 8 pieces differ from "
              "the formula", got != [nC, 0, nP, 0, nB - 2 * nP, 0, nP, 0], True, "exact")
    for rho, gap in ((Fr(1, 4), 1), (Fr(1, 4), 2), (Fr(3, 10), 2)):
        E1, E2 = thm1p_energies(rho, gap)
        check(f"Theorem 2 G{gap} at rho = {rho}, all factors of length <= 60: chains, chains with a root in "
              f"[E_lo, E_hi] or a wrong count", interval_descartes(rho, gap, E1, E2, lengths), (3720, 0), "exact")
    tabs = box_tables()
    for name, gap in (("ALL_G1", 1), ("ALL_G2", 2)):
        ra, rb, E1, E2, _ = next(b for b in tabs[name]["boxes"] if b[1] == Fr(2, 5))
        check(f"box [{ra}, {rb}] of G{gap} at rho = 2/5, all factors of length <= 60: chains, chains with a root "
              "in [E1, E2] or a wrong count", interval_descartes(Fr(2, 5), gap, E1, E2, lengths), (3720, 0),
              "exact")
    ra, rb, E1, E2, _ = tabs["LONG_G2_L10"]["boxes"][-1]
    check(f"box [{ra}, {rb}] of G2 for chains with >= 10 bonds, at rho = 1/2, factors of length 10 to 60",
          interval_descartes(Fr(1, 2), 2, E1, E2, range(10, 61)), (3621, 0), "exact")
    c, b = interval_descartes(Fr(1, 2), 2, E1, E2, range(1, 10))
    check("control: the same energies at rho = 1/2 fail for some factor of length < 10", b > 0, True, "exact")
    info(f"{b} of the {c} factors of length 1 to 9 have a root in [E1, E2] or a count different from n_2")


# ------------------------------------------------------------------------------- pivot certificates
GRID = 1 << 80


def down(x):
    return Fr(math.floor(x * GRID), GRID)


def up(x):
    return Fr(math.ceil(x * GRID), GRID)


def image(I, E, tau):
    """Outward-rounded image of the pivot interval I under d -> -E - t^2/d with t^2 in tau; I avoids 0."""
    a, b = I
    ta, tb = tau
    if a > 0:
        return down(-E - tb / a), up(-E - ta / b)
    if b < 0:
        return down(-E - ta / a), up(-E - tb / b)
    raise ZeroDivisionError("pivot interval contains 0")


def rule(u, gap):
    """Sign rule: the pivot after the prefix u is negative exactly when this holds."""
    if u.endswith("C"):
        return True
    if gap == 1:
        return u.endswith("BAB")
    return u.endswith("B") and not u.endswith("BAB")


def sign_ok(I, neg):
    return I[1] < 0 if neg else I[0] > 0


@lru_cache(maxsize=None)
def transitions(K):
    return tuple((v[:K], v[K], v[1:]) for v in factors(K + 1))


def certify(ra, rb, E, gap, k, L0, max_sweeps=4000):
    """True if, for every rho in [ra, rb] and every factor u of W with |u| >= L0, the chain with bond word u
    has exactly n_gap(u) eigenvalues below E and E is not an eigenvalue.

    Pivot intervals are propagated exactly over all factors of length <= K = max(k, L0) from d(empty) = -E;
    none may contain 0. The deviation D(u) = #{prefixes v of u with d(v) < 0} - n_gap(u) must vanish at
    length L0, and from then on every pivot must have the sign of the rule. Longer factors are covered by
    the closure of the intervals of the factors of length K under one more letter (states = factors of
    length K); every state interval, also one that is never enlarged, must lie on the side the rule
    prescribes."""
    K = max(k, L0, 3)
    tau = {"A": (ra ** 4, rb ** 4), "B": (ra ** 2, rb ** 2), "C": (Fr(1), Fr(1))}
    if not -E > 0:
        return False, "d(empty) = -E is not positive"
    level = {"": ((-E, -E), 0)}
    for n in range(1, K + 1):
        new = {}
        for u in factors(n):
            Ip, Dp = level[u[:-1]]
            Iu = image(Ip, E, tau[u[-1]])
            if Iu[0] <= 0 <= Iu[1]:
                return False, f"{u}: pivot interval contains 0"
            neg = Iu[1] < 0
            r = rule(u, gap)
            Du = Dp + int(neg) - int(r)
            if n == L0 and Du != 0:
                return False, f"{u}: deviation {Du}"
            if n > L0 and neg != r:
                return False, f"{u}: pivot against the sign rule"
            new[u] = (Iu, Du)
        level = new
    I = {u: v[0] for u, v in level.items()}
    wrong = [u for u, J in I.items() if not sign_ok(J, rule(u, gap))]
    if wrong:
        return False, f"{wrong[0]}: pivot against the sign rule"
    for sweep in range(max_sweeps):
        changed = False
        for s, x, s2 in transitions(K):
            J = image(I[s], E, tau[x])
            lo, hi = I[s2]
            if J[0] < lo or J[1] > hi:
                I[s2] = (min(lo, J[0]), max(hi, J[1]))
                changed = True
                if not sign_ok(I[s2], rule(s2, gap)):
                    return False, f"state {s2}: leaves its side at sweep {sweep}"
        if not changed:
            return True, f"closed after {sweep} sweeps"
    return False, "no closure"


BOXDATA = """
@ ALL_G1 1 0 1/4
51/200 -281249417 -279354442 12
13/50 -287568708 -285666544 12
53/200 -293918933 -292017761 12
27/100 -300300068 -298408370 12
11/40 -306712074 -304838634 12
7/25 -313154895 -311308799 12
57/200 -319628456 -317819100 12
29/100 -326132667 -324369756 12
59/200 -332667416 -330960969 12
3/10 -339232572 -337592929 12
61/200 -345827985 -344265810 12
31/100 -352453484 -350979771 12
63/200 -359108876 -357734955 12
8/25 -365793946 -364531489 12
13/40 -372508455 -371369487 12
33/100 -379252141 -378249045 12
67/200 -386024716 -385170241 12
17/50 -392825866 -392133139 12
69/200 -399655253 -399137787 12
7/20 -406512507 -406184213 12
141/400 -412309130 -410733527 12
71/200 -415757698 -414284058 12
143/400 -419212959 -417845007 12
9/25 -422674855 -421416369 12
29/80 -426143327 -424998142 12
73/200 -429618310 -428590319 12
147/400 -433099742 -432192893 12
37/100 -436587555 -435805857 12
149/400 -440081681 -439429201 12
3/8 -443582048 -443062914 12
151/400 -447088583 -446706986 12
19/50 -450601210 -450361404 12
61/160 -453553192 -452703948 12
153/400 -455313723 -454537811 12
307/800 -457075726 -456374248 12
77/200 -458839190 -458213257 12
309/800 -460604105 -460054835 12
31/80 -462370459 -461898981 12
311/800 -464138243 -463745692 12
39/100 -465907445 -465594964 12
313/800 -467678054 -467446797 12
157/400 -469450058 -469301187 12
629/1600 -470935375 -470485967 12
63/160 -471822326 -471414795 12
631/1600 -472709619 -472344260 12
79/200 -473597252 -473274363 12
633/1600 -474485223 -474205101 12
317/800 -475373530 -475136476 12
127/320 -476262173 -476068486 12
159/400 -477151150 -477001132 12
637/1600 -478040459 -477934413 12
319/800 -478930099 -478868328 12
1277/3200 -479674838 -479464007 12
639/1600 -480119880 -479931369 12
1279/3200 -480565004 -480398888 12
2/5 -481010210 -480866566 12
3203/8000 -481484590 -481402285 12
1603/4000 -482019056 -481963934 12
1283/3200 -482466276 -482321962 12
3209/8000 -482733588 -482602931 12
6421/16000 -483000929 -482883956 12
803/2000 -483268298 -483165039 12
6427/16000 -483535697 -483446179 12
643/1600 -483803124 -483727375 12
6433/16000 -484070580 -484008629 12
1609/4000 -484338065 -484289939 12
6439/16000 -484605579 -484571306 12
3221/8000 -484873121 -484852729 12
12887/32000 -485096902 -485032034 12
1289/3200 -485230692 -485172782 12
12893/32000 -485364490 -485313544 12
403/1000 -485498294 -485454320 12
@ ALL_G2 2 0 3/10
61/200 -288321823 -283658372 12
31/100 -292771789 -288192094 12
63/200 -297201288 -292725374 12
8/25 -301609505 -297258243 12
13/40 -305995605 -301790724 12
33/100 -310358729 -306322823 12
67/200 -314697998 -310854538 12
17/50 -319012514 -315385854 12
69/200 -323301363 -319916743 12
7/20 -327563611 -324447169 12
71/200 -331798309 -328977085 12
9/25 -336004496 -333506432 12
73/200 -340181195 -338035144 12
37/100 -344327421 -342563146 12
149/400 -347715854 -345395593 12
3/8 -349759409 -347654881 12
151/400 -351794701 -349913885 12
19/50 -353821601 -352172592 12
153/400 -355839986 -354430991 12
77/200 -357849728 -356689069 12
31/80 -359850702 -358946814 12
311/800 -361474096 -360343943 12
39/100 -362466301 -361471434 12
313/800 -363456234 -362598827 12
157/400 -364443877 -363726121 12
63/160 -365429216 -364853314 12
631/1600 -366226905 -365547967 12
79/200 -366717422 -366111198 12
633/1600 -367207353 -366674402 12
317/800 -367696695 -367237579 12
127/320 -368185448 -367800728 12
159/400 -368673608 -368363849 12
637/1600 -369161175 -368926943 12
51/128 -369555110 -369272926 12
319/800 -369798341 -369554378 12
1277/3200 -370041423 -369835823 12
639/1600 -370284355 -370117261 12
1279/3200 -370527136 -370398691 12
2559/6400 -370723186 -370571425 12
2/5 -370844437 -370712116 12
3201/8000 -370956332 -370831063 12
1601/4000 -371053275 -370943610 12
3203/8000 -371150194 -371056157 12
801/2000 -371247088 -371168702 12
641/1600 -371343958 -371281246 12
1603/4000 -371440804 -371393788 12
6413/16000 -371518975 -371462812 12
3207/8000 -371567376 -371519080 12
1283/3200 -371615770 -371575347 12
401/1000 -371664158 -371631614 12
@ LONG_G2_L10 2 10 2/5
81/200 -365470794 -355872847 20
41/100 -369055248 -359619740 20
83/200 -372592560 -363342614 20
21/50 -376081680 -367041059 20
17/40 -381723306 -374017262 20
43/100 -385048300 -377568635 20
87/200 -388315688 -381084812 20
7/16 -391141557 -383512463 20
11/25 -392723867 -385239928 20
177/400 -394291105 -386958237 20
89/200 -395843146 -388667325 20
179/400 -397379868 -390367129 20
9/20 -398901150 -392057587 20
181/400 -400406875 -393738641 20
91/200 -401896930 -395410232 20
73/160 -401286043 -393706669 20
183/400 -402044841 -394575630 20
367/800 -402800106 -395442871 20
23/50 -403551827 -396308387 20
37/80 -404585040 -397837281 20
93/200 -406070457 -399559172 20
187/400 -407541534 -401274122 20
47/100 -408998193 -402982111 20
377/800 -410156137 -404019936 20
189/400 -410871862 -404868048 20
379/800 -411583935 -405714405 20
19/40 -412292349 -406559007 20
761/1600 -412855145 -407070633 20
381/800 -413206164 -407491452 20
763/1600 -413556264 -407911830 20
191/400 -411815314 -406938349 20
383/800 -412403068 -407753935 20
12/25 -413150714 -408627463 20
77/160 -413895387 -409499710 20
193/400 -414637083 -410370679 20
387/800 -415375798 -411240368 20
97/200 -416111526 -412108779 20
389/800 -419607371 -415739021 20
39/80 -417574007 -413841771 20
391/800 -418300752 -414706353 20
49/100 -419024496 -415569660 20
157/320 -421023918 -417048474 20
393/800 -421352624 -417458692 20
787/1600 -421680391 -417868469 20
197/400 -422007219 -418277802 20
79/160 -422474430 -419016448 20
99/200 -423123344 -419832811 20
397/800 -423768492 -420647408 20
159/320 -424268668 -421130764 20
199/400 -424587962 -421536564 20
797/1600 -423794665 -421200824 20
399/800 -424144888 -421627618 20
799/1600 -426934611 -424842963 20
1/2 -427205868 -425180608 20
@ LONG_G1_L10 1 10 2/5
161/400 -480330771 -479073724 20
81/200 -484596086 -483248261 20
163/400 -487715746 -486665296 20
41/100 -491422655 -490480128 20
329/800 -494684587 -493037634 20
33/80 -496516520 -494934526 20
331/800 -498350444 -496834340 20
83/200 -500186355 -498737075 20
333/800 -502024248 -500642732 20
167/400 -503301488 -502176226 20
67/160 -505173186 -504107636 20
21/50 -507047262 -506042244 20
673/1600 -508335974 -507098444 20
337/800 -509274568 -508067767 20
27/64 -510213754 -509037891 20
169/400 -511153532 -510008816 20
677/1600 -512093903 -510980543 20
339/800 -513034865 -511953071 20
679/1600 -513976418 -512926402 20
17/40 -514918562 -513900534 20
1361/3200 -517077146 -515754483 20
681/1600 -517527117 -516223255 20
1363/3200 -517977166 -516692165 20
341/800 -516980346 -515895139 20
273/640 -517452246 -516383313 20
683/1600 -517924294 -516871688 20
1367/3200 -518914600 -517705672 20
171/400 -519378725 -518188971 20
1369/3200 -519842969 -518672452 20
137/320 -520307334 -519156117 20
1371/3200 -520771819 -519639965 20
343/800 -521236424 -520123995 20
1373/3200 -521701150 -520608209 20
2747/6400 -522551675 -521225820 20
687/1600 -522779926 -521465249 20
2749/6400 -523008200 -521704719 20
55/128 -523236498 -521944230 20
2751/6400 -523464818 -522183783 20
43/100 -523693162 -522423376 20
2753/6400 -523921529 -522663011 20
1377/3200 -524149919 -522902687 20
551/1280 -524378332 -523142405 20
689/1600 -523688315 -522769861 20
1379/3200 -524074296 -523238856 20
69/160 -524548401 -523730046 20
1381/3200 -525022653 -524221438 20
691/1600 -525497051 -524713031 20
1383/3200 -525971596 -525204825 20
173/400 -527195754 -526196465 20
277/640 -527653232 -526677090 20
693/1600 -528110802 -527157879 20
1387/3200 -528568463 -527638833 20
111/256 -528951410 -527945407 20
347/800 -529180303 -528185989 20
1389/3200 -529152999 -528380529 20
139/320 -529619750 -528867856 20
1391/3200 -530086620 -529355365 20
87/200 -530553608 -529843058 20
1393/3200 -531020714 -530330934 20
697/1600 -531487939 -530818994 20
279/640 -532603326 -532047859 20
349/800 -533049821 -532512324 20
1397/3200 -532630584 -532111114 20
559/1280 -533725748 -533053138 20
699/1600 -533952077 -533290020 20
2797/6400 -534178424 -533526937 20
1399/3200 -534404788 -533763887 20
2799/6400 -534631170 -534000872 20
7/16 -534857570 -534237891 20
2801/6400 -535083987 -534474943 20
1401/3200 -535310422 -534712030 20
2803/6400 -535536875 -534949151 20
701/1600 -535763344 -535186306 20
561/1280 -535989832 -535423495 20
1403/3200 -536216337 -535660718 20
2807/6400 -536287178 -535664452 20
351/800 -536516789 -535906351 20
2809/6400 -536746423 -536148290 20
281/640 -536976079 -536390271 20
2811/6400 -537205757 -536632292 20
703/1600 -537435457 -536874355 20
2813/6400 -537665179 -537116459 20
1407/3200 -537894923 -537358604 20
563/1280 -538124689 -537600789 20
11/25 -538354478 -537843016 20
2817/6400 -538584288 -538085284 20
1409/3200 -538814120 -538327593 20
2819/6400 -539043975 -538569943 20
141/320 -539273851 -538812334 20
2821/6400 -539503749 -539054766 20
1411/3200 -539733669 -539297239 20
2823/6400 -539963611 -539539753 20
353/800 -540039350 -539679492 20
113/256 -540274065 -539925241 20
1413/3200 -540508809 -540171035 20
2827/6400 -540743581 -540416875 20
707/1600 -541294004 -541023472 20
283/640 -541542967 -541357649 20
177/400 -541990474 -541824263 20
1417/3200 -542438029 -542290983 20
709/1600 -542843025 -542693897 20
1419/3200 -543260922 -543116198 20
71/160 -543721514 -543602575 20
1421/3200 -544182193 -544089116 20
711/1600 -544642958 -544575820 20
1423/3200 -545103808 -545062688 20
2847/6400 -545488746 -545372390 20
89/200 -545719230 -545615928 20
2849/6400 -545949736 -545859508 20
57/128 -546180263 -546103128 20
2851/6400 -546410811 -546346789 20
713/1600 -546641380 -546590492 20
2853/6400 -546871971 -546834235 20
1427/3200 -547102584 -547078019 20
571/1280 -547328952 -547319001 20
5711/12800 -547525804 -547476884 20
357/800 -547641136 -547598823 20
5713/12800 -547756472 -547720771 20
2857/6400 -547871814 -547842730 20
1143/2560 -547987161 -547964700 20
1429/3200 -548102514 -548086679 20
5717/12800 -548217872 -548208669 20
2287/5120 -548314188 -548286225 20
2859/6400 -548371871 -548347227 20
11437/25600 -548429554 -548408230 20
5719/12800 -548487240 -548469237 20
11439/25600 -548544926 -548530246 20
143/320 -548602614 -548591257 20
11441/25600 -548660303 -548652272 20
5721/12800 -548717994 -548713288 20
4577/10240 -548766158 -548752077 20
11443/25600 -548795004 -548782587 20
22887/51200 -548823851 -548813098 20
2861/6400 -548852698 -548843609 20
22889/51200 -548881545 -548874121 20
2289/5120 -548910392 -548904633 20
22891/51200 -548939240 -548935146 20
5723/12800 -548968088 -548965660 20
9157/20480 -548992172 -548985057 20
22893/51200 -549006596 -549000314 20
45787/102400 -549021021 -549015572 20
11447/25600 -549035445 -549030830 20
45789/102400 -549049870 -549046087 20
4579/10240 -549064294 -549061345 20
45791/102400 -549078719 -549076603 20
1431/3200 -549093144 -549091862 20
@ LONG_G1_L20 1 20 2/5
321/800 -480368532 -477066752 20
161/400 -482152610 -478907436 20
323/800 -483938280 -480750651 20
81/200 -485725536 -482596396 20
13/32 -487514370 -484444669 20
651/1600 -489020240 -485631552 20
163/400 -489915787 -486557332 20
653/1600 -490811723 -487483742 20
327/800 -491708049 -488410784 20
131/320 -492604764 -489338457 20
41/100 -493501865 -490266760 20
657/1600 -494399354 -491195694 20
329/800 -495297228 -492125258 20
659/1600 -493840461 -491485436 20
33/80 -494763240 -492432351 20
661/1600 -495686587 -493380020 20
331/800 -496610502 -494328442 20
663/1600 -497534984 -495277618 20
83/200 -498460034 -496227548 20
133/320 -499385649 -497178233 20
333/800 -501402912 -498857058 20
667/1600 -502316937 -499800769 20
167/400 -503231434 -500745172 20
669/1600 -504146400 -501690266 20
67/160 -505061836 -502636052 20
671/1600 -505977741 -503582530 20
21/50 -506894114 -504529698 20
673/1600 -507810954 -505477559 20
337/800 -508728261 -506426111 20
27/64 -509646034 -507375354 20
169/400 -510564272 -508325288 20
677/1600 -511482974 -509275914 20
339/800 -512402140 -510227231 20
679/1600 -513321770 -511179240 20
17/40 -514241861 -512131939 20
681/1600 -515162415 -513085330 20
341/800 -516083429 -514039411 20
683/1600 -517004903 -514994184 20
171/400 -517926836 -515949647 20
137/320 -518849228 -516905801 20
343/800 -519772078 -517862646 20
687/1600 -520695384 -518820182 20
43/100 -521619147 -519778408 20
689/1600 -522543366 -520737325 20
69/160 -523468038 -521696932 20
1381/3200 -524990047 -522810001 20
691/1600 -525445144 -523285214 20
1383/3200 -525900328 -523760583 20
173/400 -526355600 -524236107 20
277/640 -526810959 -524711787 20
693/1600 -527266406 -525187622 20
1387/3200 -527721940 -525663613 20
347/800 -528177561 -526139759 20
139/320 -527415534 -526050215 20
87/200 -528358503 -527024352 20
697/1600 -529302023 -527999248 20
349/800 -530246095 -528974902 20
699/1600 -531190718 -529951315 20
1399/3200 -533646961 -532065414 20
7/16 -534098276 -532535413 20
1401/3200 -532784954 -531461424 20
701/1600 -533911602 -532386291 20
1403/3200 -534376597 -532870153 20
351/800 -534841703 -533354188 20
281/640 -535306919 -533838394 20
703/1600 -535772246 -534322773 20
1407/3200 -536237684 -534807324 20
11/25 -536703233 -535292047 20
1409/3200 -537168892 -535776943 20
141/320 -537634661 -536262010 20
1411/3200 -538100541 -536747249 20
353/800 -538566530 -537232661 20
1413/3200 -539032630 -537718245 20
2827/6400 -540374026 -538992216 20
707/1600 -540208155 -538640119 20
2829/6400 -540437108 -538880265 20
283/640 -540666081 -539120449 20
2831/6400 -540895075 -539360671 20
177/400 -541124090 -539600933 20
1417/3200 -540368485 -539309206 20
709/1600 -540843617 -539801305 20
1419/3200 -541318885 -540293594 20
71/160 -541794289 -540786074 20
1421/3200 -542269829 -541278742 20
711/1600 -542745504 -541771601 20
1423/3200 -543221316 -542264650 20
89/200 -544636639 -543384138 20
57/128 -545095377 -543866003 20
713/1600 -545554196 -544348022 20
1427/3200 -546013097 -544830194 20
357/800 -546472079 -545312520 20
1429/3200 -546931141 -545794999 20
143/320 -547390285 -546277632 20
1431/3200 -547849509 -546760418 20
179/400 -548308814 -547243358 20
1433/3200 -548377543 -547466014 20
717/1600 -548845926 -547955206 20
287/640 -549314417 -548444569 20
359/800 -549783015 -548934104 20
1437/3200 -550251720 -549423811 20
719/1600 -551527377 -550835796 20
1439/3200 -551975166 -551301697 20
9/20 -552422998 -551767695 20
1441/3200 -552870871 -552233791 20
721/1600 -553318787 -552699985 20
577/1280 -553516287 -552727713 20
1443/3200 -553743333 -552965460 20
2887/6400 -553970395 -553203238 20
361/800 -554197471 -553441047 20
2889/6400 -554424562 -553678888 20
289/640 -554651668 -553916759 20
2891/6400 -554878789 -554154662 20
723/1600 -555105925 -554392596 20
2893/6400 -555333076 -554630562 20
1447/3200 -555560242 -554868558 20
181/400 -555837827 -555245200 20
1449/3200 -556292253 -555721405 20
29/64 -556746738 -556197735 20
2901/6400 -556974982 -556271656 20
1451/3200 -557205397 -556514599 20
2903/6400 -557435832 -556757580 20
363/800 -557666285 -557000600 20
581/1280 -557896758 -557243657 20
1453/3200 -558127251 -557486752 20
2907/6400 -558357762 -557729885 20
727/1600 -558588293 -557973057 20
2909/6400 -558818843 -558216266 20
291/640 -559049412 -558459514 20
2911/6400 -559280000 -558702799 20
91/200 -559510607 -558946123 20
2913/6400 -559741234 -559189484 20
1457/3200 -559971879 -559432884 20
583/1280 -560202544 -559676321 20
729/1600 -560433227 -559919797 20
2917/6400 -560663930 -560163310 20
1459/3200 -561138546 -560772704 20
73/160 -561388190 -561107968 20
1461/3200 -561836861 -561575987 20
731/1600 -562285569 -562044100 20
1463/3200 -562734315 -562512307 20
183/400 -563115602 -562879365 20
293/640 -563631918 -563449006 20
733/1600 -564080774 -563917496 20
2933/6400 -564431003 -564174582 20
1467/3200 -564658741 -564413814 20
587/1280 -564953185 -564753113 20
367/800 -565177657 -564987466 20
2937/6400 -565402139 -565221843 20
1469/3200 -565626630 -565456243 20
2939/6400 -565851130 -565690667 20
5879/12800 -566062921 -565874246 20
147/320 -566175178 -565991473 20
5881/12800 -566287436 -566108706 20
2941/6400 -566399697 -566225944 20
5883/12800 -566511960 -566343189 20
1471/3200 -566624225 -566460439 20
1177/2560 -566736492 -566577695 20
11771/25600 -566842399 -566669507 20
2943/6400 -566898535 -566728139 20
11773/25600 -566954670 -566786772 20
5887/12800 -567010807 -566845407 20
471/1024 -567012643 -566822593 20
23/50 -567069614 -566882481 20
11777/25600 -567126586 -566942370 20
5889/12800 -567183558 -567002262 20
11779/25600 -567240532 -567062155 20
589/1280 -567297506 -567122051 20
11781/25600 -567354481 -567181948 20
5891/12800 -567411457 -567241847 20
11783/25600 -567468434 -567301748 20
1473/3200 -567525411 -567361651 20
23569/51200 -567576023 -567404047 20
2357/5120 -567604512 -567434000 20
23571/51200 -567633002 -567463953 20
5893/12800 -567661492 -567493907 20
23573/51200 -567689982 -567523861 20
11787/25600 -567718472 -567553816 20
943/2048 -567746963 -567583771 20
2947/6400 -567775453 -567613726 20
23577/51200 -567849733 -567712366 20
11789/25600 -567877805 -567741694 20
23579/51200 -567905878 -567771023 20
1179/2560 -567933950 -567800353 20
11791/25600 -567965208 -567842420 20
737/1600 -568021354 -567901081 20
11793/25600 -568077500 -567959743 20
5897/12800 -568133648 -568018407 20
2359/5120 -568189795 -568077072 20
2949/6400 -568245944 -568135738 20
11797/25600 -568302092 -568194407 20
5899/12800 -568358242 -568253076 20
23597/51200 -568411206 -568299004 20
11799/25600 -568439281 -568328340 20
23599/51200 -568467356 -568357676 20
59/128 -568495431 -568387012 20
23601/51200 -568523507 -568416349 20
11801/25600 -568551582 -568445686 20
9441/20480 -568541594 -568413945 20
23603/51200 -568555842 -568428929 20
47207/102400 -568570090 -568443914 20
5901/12800 -568584339 -568458898 20
47209/102400 -568598587 -568473883 20
4721/10240 -568648255 -568541997 20
47211/102400 -568662293 -568556666 20
92209/200000 -568601593 -568455276 30
1475469/3200000 -568620789 -568499920 30
2951063/6400000 -568669066 -568538819 30
737797/1600000 -568697985 -568569422 30
2951313/6400000 -568726904 -568600026 30
1475719/3200000 -568755823 -568630630 30
2951563/6400000 -568784743 -568661235 30
368961/800000 -568813663 -568691841 30
2951813/6400000 -568842583 -568722447 30
1475969/3200000 -568930728 -568841891 30
2952063/6400000 -568958806 -568871233 30
738047/1600000 -568986883 -568900576 30
2952313/6400000 -568986614 -568887398 30
1476219/3200000 -569015114 -568917374 30
2952563/6400000 -569043614 -568947351 30
184543/400000 -569072114 -568977328 30
2952813/6400000 -569100614 -569007306 30
5905751/12800000 -569125927 -569028518 30
1476469/3200000 -569140177 -569043507 30
5906001/12800000 -569154428 -569058496 30
2953063/6400000 -569168678 -569073485 30
5906251/12800000 -569182929 -569088475 30
738297/1600000 -569197179 -569103465 30
5906501/12800000 -569211430 -569118454 30
2953313/6400000 -569225680 -569133444 30
5906751/12800000 -569174576 -569083079 30
1476719/3200000 -569189355 -569098597 30
5907001/12800000 -569204134 -569114116 30
2953563/6400000 -569218913 -569129634 30
5907251/12800000 -569233692 -569145153 30
369211/800000 -569248471 -569160672 30
5907501/12800000 -569263251 -569176191 30
2953813/6400000 -569278030 -569191710 30
5907751/12800000 -569292810 -569207229 30
1476969/3200000 -569368190 -569283349 30
5908001/12800000 -569382441 -569298340 30
2954063/6400000 -569396692 -569313332 30
738547/1600000 -569414132 -569337092 30
2954313/6400000 -569442635 -569367075 30
1477219/3200000 -569471138 -569397059 30
2954563/6400000 -569499641 -569427043 30
46167/100000 -569528145 -569457028 30
2954813/6400000 -569576544 -569516857 30
1477469/3200000 -569604625 -569546208 30
2955063/6400000 -569632706 -569575559 30
738797/1600000 -569660787 -569604910 30
2955313/6400000 -569652464 -569579657 30
1477719/3200000 -569681392 -569610280 30
2955563/6400000 -569710321 -569640904 30
369461/800000 -569739250 -569671528 30
2955813/6400000 -569768179 -569702153 30
1477969/3200000 -569797109 -569732779 30
5912001/12800000 -569821254 -569752240 30
2956063/6400000 -569835719 -569767553 30
5912251/12800000 -569850184 -569782867 30
739047/1600000 -569864649 -569798180 30
5912501/12800000 -569879114 -569813494 30
2956313/6400000 -569893580 -569828807 30
5912751/12800000 -569908045 -569844121 30
1478219/3200000 -569938279 -569883088 30
5913001/12800000 -569952532 -569898084 30
2956563/6400000 -569966786 -569913080 30
184793/400000 -569930081 -569889470 30
2956813/6400000 -569960286 -569920949 30
1478469/3200000 -569990492 -569952428 30
2957063/6400000 -570069751 -570026830 30
739297/1600000 -570098259 -570056824 30
2957313/6400000 -570126767 -570086819 30
1478719/3200000 -570155275 -570116814 30
5915001/12800000 -570180592 -570138035 30
2957563/6400000 -570194846 -570153033 30
5915251/12800000 -570209101 -570168031 30
369711/800000 -570223355 -570183029 30
5915501/12800000 -570237609 -570198027 30
2957813/6400000 -570251864 -570213026 30
5915751/12800000 -570238908 -570200814 30
1478969/3200000 -570253694 -570216345 30
5916001/12800000 -570268480 -570231875 30
2958063/6400000 -570298636 -570257652 30
5916251/12800000 -570313103 -570272969 30
739547/1600000 -570327570 -570288288 30
5916501/12800000 -570342038 -570303606 30
2958313/6400000 -570356505 -570318924 30
5916751/12800000 -570370973 -570334243 30
1479219/3200000 -570385441 -570349562 30
5917001/12800000 -570399908 -570364881 30
2958563/6400000 -570414376 -570380200 30
5917251/12800000 -570428844 -570395519 30
92459/200000 -570443312 -570410838 30
5917501/12800000 -570457780 -570426158 30
2958813/6400000 -570472248 -570441477 30
5917751/12800000 -570486716 -570456797 30
1479469/3200000 -570501185 -570472117 30
5918001/12800000 -570515653 -570487437 30
2959063/6400000 -570536962 -570513019 30
5918251/12800000 -570551218 -570528020 30
739797/1600000 -570565473 -570543021 30
5918501/12800000 -570579729 -570558022 30
2959313/6400000 -570570028 -570552061 30
5918751/12800000 -570593800 -570573584 30
1479719/3200000 -570608589 -570589119 30
2959563/6400000 -570624929 -570613668 30
369961/800000 -570655146 -570645163 30
2959813/6400000 -570689715 -570679561 30
1479969/3200000 -570719293 -570710632 30
2960063/6400000 -570751944 -570743751 30
740047/1600000 -570780883 -570774397 30
2960313/6400000 -570809823 -570805043 30
1480219/3200000 -570838762 -570835690 30
2960563/6400000 -570866678 -570865655 30
5921251/12800000 -570891853 -570885810 30
185043/400000 -570906324 -570901134 30
5921501/12800000 -570920794 -570916458 30
2960813/6400000 -570935264 -570931783 30
5921751/12800000 -570949735 -570947107 30
1480469/3200000 -570964205 -570962432 30
5922001/12800000 -570978331 -570977527 30
@ LONG_G1_L40 1 40 5922001/12800000
5923001/12800000 -572423127 -571703947 40
5924001/12800000 -572539203 -571824762 40
5925001/12800000 -572655285 -571945585 40
5926001/12800000 -572771373 -572066415 40
5927001/12800000 -572887467 -572187254 40
5928001/12800000 -573003566 -572308101 40
5929001/12800000 -573119672 -572428955 40
5930001/12800000 -573235783 -572549818 40
5931001/12800000 -573351900 -572670689 40
5932001/12800000 -573468023 -572791568 40
5933001/12800000 -573584152 -572912455 40
5934001/12800000 -573700287 -573033350 40
5935001/12800000 -573816428 -573154253 40
5936001/12800000 -573932574 -573275164 40
5938001/12800000 -574074138 -573465964 40
5940001/12800000 -574306465 -573707838 40
5942001/12800000 -574538815 -573949744 40
5944001/12800000 -574771189 -574191681 40
5946001/12800000 -575003586 -574433651 40
5948001/12800000 -575236007 -574675652 40
5949001/12800000 -575443014 -574847733 40
5950001/12800000 -575559242 -574968756 40
5951001/12800000 -575675477 -575089786 40
5952001/12800000 -575791717 -575210825 40
5953001/12800000 -575907964 -575331872 40
5954001/12800000 -576024216 -575452926 40
5955001/12800000 -576140474 -575573989 40
5956001/12800000 -576256738 -575695059 40
5956501/12800000 -576360281 -575781140 40
5957001/12800000 -576418418 -575841681 40
5957501/12800000 -576476556 -575902224 40
5958001/12800000 -576534695 -575962768 40
5958501/12800000 -576592836 -576023315 40
5959001/12800000 -576650978 -576083864 40
5959501/12800000 -576709122 -576144414 40
5960001/12800000 -576767268 -576204967 40
5960501/12800000 -576985384 -576505476 40
5961001/12800000 -577042844 -576565000 40
5961501/12800000 -577100306 -576624526 40
5962001/12800000 -577157768 -576684054 40
5962501/12800000 -577215232 -576743584 40
5963001/12800000 -576959643 -576333533 40
5963501/12800000 -577018487 -576395133 40
5964001/12800000 -577077333 -576456735 40
5964501/12800000 -577136181 -576518339 40
5965001/12800000 -577195030 -576579945 40
5965501/12800000 -577253881 -576641554 40
5966001/12800000 -576855557 -576398380 40
5966501/12800000 -576916480 -576461373 40
5966751/12800000 -577420891 -576804103 40
5967001/12800000 -577450319 -576834911 40
5967251/12800000 -577479748 -576865719 40
5967501/12800000 -577279433 -576743366 40
5967751/12800000 -577309381 -576774521 40
5968001/12800000 -577339328 -576805676 40
5968251/12800000 -577369276 -576836832 40
5968501/12800000 -577399224 -576867988 40
5968751/12800000 -577429173 -576899145 40
5969001/12800000 -577459122 -576930303 40
5969251/12800000 -577489072 -576961461 40
5969501/12800000 -577519022 -576992620 40
5969751/12800000 -577548973 -577023779 40
5970001/12800000 -577578924 -577054939 40
5970251/12800000 -577608876 -577086099 40
5970501/12800000 -577638828 -577117260 40
5970751/12800000 -577668780 -577148422 40
5971001/12800000 -577698733 -577179584 40
5971251/12800000 -577728687 -577210747 40
5971501/12800000 -578127734 -577611003 40
5971751/12800000 -578156824 -577641303 40
5972001/12800000 -578185915 -577671604 40
5972251/12800000 -578215006 -577701905 40
5972501/12800000 -578244097 -577732206 40
5973001/12800000 -577922753 -577423223 40
5973501/12800000 -577982667 -577485558 40
5974001/12800000 -578042583 -577547896 40
5974501/12800000 -578594767 -578172825 40
5975001/12800000 -578652264 -578232399 40
5975501/12800000 -578709762 -578291974 40
5976001/12800000 -578767262 -578351551 40
5976501/12800000 -578824763 -578411130 40
5977001/12800000 -578882265 -578470711 40
5977501/12800000 -578939769 -578530293 40
5978001/12800000 -578997274 -578589877 40
5979001/12800000 -579061155 -578674962 40
5980001/12800000 -579176172 -578794142 40
5981001/12800000 -579291194 -578913328 40
5982001/12800000 -579406222 -579032521 40
5983001/12800000 -579521255 -579151721 40
5983501/12800000 -579629915 -579245419 40
5984001/12800000 -579687436 -579305024 40
5984501/12800000 -579744958 -579364631 40
5985001/12800000 -579802482 -579424240 40
5985501/12800000 -579860006 -579483850 40
5986001/12800000 -579917533 -579543462 40
5986501/12800000 -579975060 -579603076 40
5987001/12800000 -580032589 -579662692 40
5987501/12800000 -579477103 -579109293 40
5988001/12800000 -579720975 -579294299 40
5988501/12800000 -579780944 -579356705 40
5989001/12800000 -579840914 -579419112 40
5989501/12800000 -579900887 -579481522 40
5990001/12800000 -579960861 -579543934 40
5990501/12800000 -580020838 -579606349 40
5991001/12800000 -580080816 -579668765 40
5991501/12800000 -580140795 -579731184 40
5992001/12800000 -580200777 -579793606 40
5992501/12800000 -580260761 -579856030 40
5993001/12800000 -580320746 -579918456 40
5993501/12800000 -580380733 -579980884 40
5994001/12800000 -580838129 -580497494 40
5994501/12800000 -580895678 -580557136 40
5995001/12800000 -580953227 -580616780 40
5995501/12800000 -581010779 -580676425 40
5996001/12800000 -581068331 -580736072 40
5996501/12800000 -581125885 -580795721 40
5997001/12800000 -581183440 -580855371 40
5997501/12800000 -581240996 -580915024 40
5998001/12800000 -581298554 -580974678 40
5998501/12800000 -581356113 -581034334 40
5999001/12800000 -581413674 -581093991 40
5999501/12800000 -581471235 -581153650 40
5999751/12800000 -581146362 -580767119 40
6000001/12800000 -581176368 -580798348 40
6000251/12800000 -581206374 -580829578 40
6000501/12800000 -581236381 -580860809 40
6000751/12800000 -581266388 -580892040 40
6001001/12800000 -581296395 -580923272 40
6001251/12800000 -581326403 -580954504 40
6001501/12800000 -581356412 -580985737 40
3000813/6400000 -581647120 -581272082 40
6001751/12800000 -581661687 -581287261 40
6002001/12800000 -581258619 -580942998 40
6002251/12800000 -581289154 -580974583 40
6002501/12800000 -581319689 -581006168 40
6002751/12800000 -581350225 -581037754 40
6003001/12800000 -581692182 -581276954 40
6003251/12800000 -581721669 -581307841 40
6003501/12800000 -581751156 -581338728 40
6003751/12800000 -581780643 -581369616 40
6004001/12800000 -581810130 -581400505 40
6004251/12800000 -581839619 -581431394 40
6004501/12800000 -581869107 -581462283 40
6004751/12800000 -581898596 -581493173 40
6005001/12800000 -581928085 -581524064 40
6005251/12800000 -581957575 -581554955 40
6005501/12800000 -581987065 -581585847 40
6005751/12800000 -582016555 -581616739 40
6006001/12800000 -582046046 -581647632 40
6006251/12800000 -582075537 -581678525 40
6006501/12800000 -582105029 -581709419 40
6006751/12800000 -582134521 -581740313 40
6007001/12800000 -582164013 -581771208 40
6007501/12800000 -582061107 -581729812 40
6008001/12800000 -582121146 -581792307 40
6008501/12800000 -582181188 -581854804 40
6009001/12800000 -582241231 -581917303 40
6009251/12800000 -582286897 -581954243 40
6009501/12800000 -582316920 -581985494 40
6009751/12800000 -582346943 -582016746 40
6010001/12800000 -582376967 -582047998 40
6010251/12800000 -582406991 -582079251 40
6010501/12800000 -582437016 -582110505 40
6010751/12800000 -582467041 -582141759 40
6011001/12800000 -582821120 -582543360 40
6011251/12800000 -582757681 -582434857 40
6011501/12800000 -582786830 -582465235 40
6011751/12800000 -582815978 -582495613 40
6012001/12800000 -582845127 -582525992 40
6012251/12800000 -582965107 -582692616 40
6012501/12800000 -582993906 -582722469 40
6012751/12800000 -583022704 -582752322 40
6013001/12800000 -583051503 -582782176 40
6013251/12800000 -583080303 -582812029 40
6013501/12800000 -583109103 -582841884 40
6013751/12800000 -582694296 -582428131 40
6014001/12800000 -582724854 -582459744 40
6014251/12800000 -582755413 -582491358 40
6014501/12800000 -582917472 -582610639 40
6014751/12800000 -582947504 -582641902 40
6015001/12800000 -582977537 -582673166 40
6015251/12800000 -583007570 -582704430 40
6015501/12800000 -583037604 -582735695 40
6015751/12800000 -583067638 -582766961 40
6016001/12800000 -583097673 -582798227 40
6016251/12800000 -582999902 -582744290 40
6016501/12800000 -583030465 -582775909 40
6017001/12800000 -583080212 -582836304 40
6017501/12800000 -583141342 -582899546 40
6018001/12800000 -583202474 -582962791 40
6018501/12800000 -583263608 -583026038 40
6019001/12800000 -583324744 -583089288 40
6019501/12800000 -583385882 -583152540 40
6020001/12800000 -583447023 -583215794 40
6020251/12800000 -583727683 -583409407 40
6020501/12800000 -583757197 -583440330 40
6020751/12800000 -583786712 -583471255 40
6021001/12800000 -583816226 -583502180 40
6021251/12800000 -583845742 -583533105 40
6021501/12800000 -583875257 -583564031 40
6021751/12800000 -583904773 -583594958 40
6022001/12800000 -583934289 -583625885 40
6022251/12800000 -583963806 -583656812 40
6022501/12800000 -583993323 -583687740 40
6022751/12800000 -584022841 -583718669 40
6023001/12800000 -584052359 -583749598 40
6023251/12800000 -584081877 -583780528 40
376461/800000 -584106598 -583800262 40
6023501/12800000 -584121357 -583815727 40
3011813/6400000 -584136117 -583831193 40
6023751/12800000 -584150876 -583846658 40
6024001/12800000 -584318992 -584096156 40
3012063/6400000 -584195156 -583893055 40
6024251/12800000 -584209916 -583908521 40
6024501/12800000 -584008757 -583788039 40
6025001/12800000 -584058532 -583848471 40
6026001/12800000 -584158088 -583969343 40
6026501/12800000 -584513628 -584275975 40
6027001/12800000 -584571970 -584336789 40
6027501/12800000 -584364362 -584164900 40
6028001/12800000 -584425534 -584228193 40
6028501/12800000 -584486708 -584291488 40
6029001/12800000 -584547884 -584354786 40
6029501/12800000 -584609062 -584418086 40
6030001/12800000 -584670242 -584481388 40
6030501/12800000 -584731424 -584544693 40
6030751/12800000 -584967613 -584708666 40
6031001/12800000 -584997143 -584739612 40
6031251/12800000 -585026674 -584770559 40
6031501/12800000 -585056206 -584801506 40
6031751/12800000 -585085738 -584832454 40
6032001/12800000 -585115270 -584863402 40
6032251/12800000 -585144803 -584894351 40
6032501/12800000 -585174336 -584925301 40
6032751/12800000 -585203869 -584956250 40
6033001/12800000 -585294954 -585079527 40
6033251/12800000 -585385330 -585201741 40
6033501/12800000 -585414156 -585231630 40
6033751/12800000 -585442983 -585261519 40
6034001/12800000 -585471810 -585291409 40
3017063/6400000 -585499036 -585314896 40
6034251/12800000 -585513450 -585329841 40
754297/1600000 -585527864 -585344786 40
6034501/12800000 -585542278 -585359732 40
3017313/6400000 -585556692 -585374677 40
6034751/12800000 -585571106 -585389623 40
1508719/3200000 -585374410 -585163300 40
6035001/12800000 -585389444 -585178954 40
3017563/6400000 -585404479 -585194609 40
6035251/12800000 -585509192 -585270050 40
377211/800000 -585523961 -585285527 40
6035501/12800000 -585538730 -585301005 40
3017813/6400000 -585553499 -585316483 40
6035751/12800000 -585568268 -585331962 40
6036001/12800000 -585645139 -585444595 40
6036251/12800000 -585674323 -585475020 40
6036501/12800000 -585703508 -585505446 40
6036751/12800000 -585732693 -585535872 40
6037001/12800000 -585761879 -585566299 40
6037251/12800000 -585791064 -585596726 40
6037501/12800000 -585820251 -585627154 40
6037751/12800000 -585849437 -585657583 40
6038001/12800000 -585824164 -585606320 40
6038501/12800000 -585786959 -585608797 40
6039001/12800000 -585847109 -585671432 40
6039501/12800000 -585907262 -585734070 40
6040001/12800000 -585967416 -585796710 40
6040501/12800000 -586027572 -585859352 40
6041001/12800000 -586087730 -585921996 40
6041251/12800000 -586133475 -585959015 40
6041501/12800000 -586163555 -585990339 40
6041751/12800000 -586267338 -586070798 40
6042001/12800000 -586296886 -586101767 40
6042501/12800000 -586336046 -586155163 40
6043001/12800000 -586395144 -586217105 40
6043501/12800000 -586454244 -586279050 40
6044001/12800000 -586513346 -586340996 40
6044501/12800000 -586572450 -586402945 40
6045001/12800000 -586673219 -586527393 40
6045501/12800000 -586731614 -586588278 40
6046001/12800000 -586790011 -586649166 40
6046501/12800000 -586848409 -586710055 40
6047001/12800000 -586906808 -586770946 40
6048001/12800000 -586978029 -586867094 40
6049001/12800000 -587094836 -586988889 40
6050001/12800000 -587211648 -587110691 40
6051001/12800000 -587328467 -587232501 40
6052001/12800000 -587445291 -587354318 40
6053001/12800000 -587537556 -587439296 40
6054001/12800000 -587678958 -587597976 40
6054501/12800000 -587754850 -587642358 40
6055001/12800000 -587813986 -587704351 40
6055501/12800000 -587873124 -587766346 40
6056001/12800000 -587932264 -587828342 40
6056501/12800000 -587991405 -587890341 40
6057001/12800000 -588050548 -587952342 40
6057501/12800000 -588133530 -588050101 40
6058001/12800000 -588191961 -588111034 40
6058501/12800000 -588250394 -588171968 40
6059001/12800000 -588308828 -588232905 40
6059501/12800000 -588367264 -588293844 40
6059751/12800000 -588419285 -588337141 40
6060001/12800000 -588448504 -588367611 40
6060251/12800000 -588477723 -588398082 40
6060501/12800000 -588506943 -588428554 40
6060751/12800000 -588536163 -588459026 40
6061001/12800000 -588565383 -588489499 40
6061251/12800000 -588594604 -588519972 40
6061501/12800000 -588623825 -588550445 40
6061751/12800000 -588653047 -588580919 40
6062001/12800000 -588682269 -588611393 40
6062251/12800000 -588661761 -588592138 40
6062501/12800000 -588691878 -588623508 40
6062751/12800000 -588721996 -588654879 40
6063001/12800000 -588752114 -588686250 40
6063251/12800000 -588782233 -588717622 40
6063501/12800000 -588812352 -588748994 40
6063751/12800000 -588842472 -588780367 40
6064001/12800000 -588872592 -588811741 40
6064251/12800000 -588902712 -588843115 40
6064501/12800000 -588932833 -588874490 40
6064751/12800000 -588962955 -588905865 40
6065001/12800000 -589017007 -588953194 40
6065251/12800000 -589046591 -588984212 40
6065501/12800000 -589076177 -589015230 40
6065751/12800000 -589105762 -589046249 40
6066001/12800000 -589135348 -589077269 40
6066251/12800000 -589164935 -589108289 40
6066501/12800000 -589194522 -589139309 40
3033313/6400000 -589219295 -589159097 40
6066751/12800000 -589234088 -589174607 40
1516719/3200000 -589248882 -589190118 40
6067001/12800000 -589263676 -589205629 40
3033563/6400000 -589278470 -589221140 40
6067251/12800000 -589293264 -589236651 40
379211/800000 -589308058 -589252162 40
6067501/12800000 -589322853 -589267674 40
3033813/6400000 -589337647 -589283185 40
6067751/12800000 -589312133 -589271825 40
1516969/3200000 -589327466 -589287695 40
6068001/12800000 -589342798 -589303566 40
3034063/6400000 -589358131 -589319436 40
6068251/12800000 -589373464 -589335307 40
"""


@lru_cache(maxsize=None)
def box_tables():
    """Box lists: '@ name gap L0 start', then lines 'rho_b 10^9*E1 10^9*E2 k'; consecutive boxes share ends."""
    tables, cur, prev = {}, None, None
    for line in BOXDATA.strip().split("\n"):
        f = line.split()
        if f[0] == "@":
            cur = tables[f[1]] = {"gap": int(f[2]), "L0": int(f[3]), "start": Fr(f[4]), "boxes": []}
            prev = Fr(f[4])
        else:
            rb = Fr(f[0])
            cur["boxes"].append((prev, rb, Fr(int(f[1]), 10 ** 9), Fr(int(f[2]), 10 ** 9), int(f[3])))
            prev = rb
    return tables


def trunc2(x):
    """x > 0 truncated to two significant digits, as a string like 2.0e-5."""
    e = math.floor(math.log10(x))
    m = math.floor(x / 10 ** (e - 1)) / 10
    return f"{m:.1f}e{e}"


def run_boxes(name, label, cover, nboxes, ranges):
    """Certify every box of one table at both of its energies, and check the coverage and the widths."""
    tab = box_tables()[name]
    boxes = tab["boxes"]
    t0 = time.time()
    bad = []
    for ra, rb, E1, E2, k in boxes:
        ok = ra < rb and E1 < E2
        for E in (E1, E2):
            if ok:
                ok, _ = certify(ra, rb, E, tab["gap"], k, tab["L0"])
        if not ok:
            bad.append(f"[{ra}, {rb}]")
    span = f"[{boxes[0][0]}, {boxes[-1][1]}]"
    check(f"{label}: boxes, interval covered, boxes failing the certificate at E1 or E2",
          (len(boxes), span, bad[:3]), (nboxes, f"[{cover[0]}, {cover[1]}]", []), "exact")
    info(f"{len(boxes)} boxes on [{float(boxes[0][0]):.9f}, {float(boxes[-1][1]):.9f}], "
         f"k = {sorted(set(b[4] for b in boxes))}, {time.time() - t0:.1f} s")
    for (a, b), w in ranges:
        sel = [E2 - E1 for ra, rb, E1, E2, k in boxes if ra < b and rb > a]
        check(f"{label}: smallest certified width E2 - E1 of the boxes meeting [{float(a)}, {float(b)}]",
              trunc2(float(min(sel))), w, "exact")


def stage_D6():
    run_boxes("ALL_G1", "G1, all chains", (Fr(1, 4), Fr(403, 1000)), 72,
              [((Fr(1, 4), Fr(3, 10)), "1.6e-3"), ((Fr(3, 10), Fr(35, 100)), "3.2e-4"),
               ((Fr(35, 100), Fr(39, 100)), "2.3e-4"), ((Fr(39, 100), Fr(2, 5)), "6.1e-5"),
               ((Fr(2, 5), Fr(403, 1000)), "2.0e-5")])
    run_boxes("ALL_G2", "G2, all chains", (Fr(3, 10), Fr(401, 1000)), 50,
              [((Fr(3, 10), Fr(35, 100)), "3.1e-3"), ((Fr(35, 100), Fr(39, 100)), "9.0e-4"),
               ((Fr(39, 100), Fr(2, 5)), "1.2e-4"), ((Fr(2, 5), Fr(401, 1000)), "3.2e-5")])


L20_RANGES = [((Fr(2, 5), Fr(45, 100)), "6.5e-4"), ((Fr(45, 100), Fr(46, 100)), "1.5e-4"),
              ((Fr(46, 100), Fr(5922001, 12800000)), "8.0e-7")]
L40_RANGES = [((Fr(5922001, 12800000), Fr(47, 100)), "2.6e-4"), ((Fr(47, 100), Fr(6068251, 12800000)), "3.8e-5")]


def stage_D7():
    run_boxes("LONG_G2_L10", "G2, chains with >= 10 bonds", (Fr(2, 5), Fr(1, 2)), 54,
              [((Fr(2, 5), Fr(45, 100)), "6.8e-3"), ((Fr(45, 100), Fr(49, 100)), "3.4e-3"),
               ((Fr(49, 100), Fr(1, 2)), "2.0e-3")])
    run_boxes("LONG_G1_L10", "G1, chains with >= 10 bonds", (Fr(2, 5), Fr(1431, 3200)), 146,
              [((Fr(2, 5), Fr(44, 100)), "5.1e-4"), ((Fr(44, 100), Fr(1431, 3200)), "1.2e-6")])
    run_boxes("LONG_G1_L20", "G1, chains with >= 20 bonds", (Fr(2, 5), Fr(5922001, 12800000)), 321, L20_RANGES)
    run_boxes("LONG_G1_L40", "G1, chains with >= 40 bonds", (Fr(5922001, 12800000), Fr(6068251, 12800000)), 343,
              L40_RANGES)


def stage_D8():
    for gap, E, where in ((1, Fr(-1, 2), "BABAC"), (1, Fr(-49, 100), "ABAABA"), (2, Fr(-37, 100), "ABABA"),
                          (2, Fr(-7, 20), "ABAB")):
        ok, why = certify(Fr(41, 100), Fr(41, 100), E, gap, 12, 0)
        check(f"rho = 41/100, G{gap}, E = {E}: the all-chain certificate fails, at the factor", (ok, why.split(":")[0]),
              (False, where), "exact")
    ok, why = certify(Fr(1, 2), Fr(1, 2), Fr(-62291, 100000), 1, 40, 40)
    check("rho = 1/2, G1, E = -0.62291, chains with >= 40 bonds: the certificate fails", ok, False, "exact")
    info(f"reason: {why}")


# ------------------------------------------------------------------------------------- --full, exact
F1_LENGTHS = list(range(1, 121)) + [150, 200, 256, 300, 400]
F2_LENGTHS = list(range(1, 101)) + [200, 300]


def stage_F1(rhos):
    for rho in rhos:
        t0 = time.time()
        check(f"Theorem 1 at rho = {rho}: all factors of length <= 120 and of length 150, 200, 256, 300, 400; "
              "chains, chains with a wrong count in the 8 pieces", theorem1_descartes(rho, F1_LENGTHS),
              (17257, 0), "exact")
        info(f"{time.time() - t0:.1f} s")


def stage_F2():
    for rho, gap in ((Fr(1, 11), 1), (Fr(1, 11), 2), (Fr(1, 10), 1), (Fr(1, 10), 2), (Fr(1, 8), 1),
                     (Fr(1, 8), 2), (Fr(1, 5), 1), (Fr(1, 5), 2), (Fr(1, 4), 1), (Fr(1, 4), 2), (Fr(3, 10), 2)):
        E1, E2 = thm1p_energies(rho, gap)
        check(f"Theorem 2 G{gap} at rho = {rho}, all factors of length <= 100 and of length 200, 300: chains, "
              "chains with a root in [E_lo, E_hi] or a wrong count",
              interval_descartes(rho, gap, E1, E2, F2_LENGTHS), (11202, 0), "exact")


def stage_F3():
    tabs = box_tables()
    for name, gap, rho in (("ALL_G1", 1, Fr(2, 5)), ("ALL_G1", 1, Fr(1999, 5000)), ("ALL_G2", 2, Fr(2, 5))):
        ra, rb, E1, E2, _ = next(b for b in tabs[name]["boxes"] if b[0] <= rho <= b[1])
        check(f"box [{ra}, {rb}] of G{gap} at rho = {rho}, all factors of length <= 100 and of length 200, 300: "
              "chains, chains with a root in [E1, E2] or a wrong count",
              interval_descartes(rho, gap, E1, E2, F2_LENGTHS), (11202, 0), "exact")


# ------------------------------------------------------------------------------------- --full, float
def float_levels(F, rho):
    import numpy as np
    from scipy.linalg import eigvalsh_tridiagonal
    hop = {"A": rho ** 2, "B": rho, "C": 1.0}
    if not F:
        return np.zeros(1)
    return eigvalsh_tridiagonal(np.zeros(len(F) + 1), np.array([hop[c] for c in F]))


def common_window(rho, gap, words):
    """(largest level with index n_gap - 1, smallest level with index n_gap) over the given bond words."""
    lo, hi = -math.inf, math.inf
    for F in words:
        ev = float_levels(F, rho)
        m = n_gap(F, gap)
        if m >= 1:
            lo = max(lo, ev[m - 1])
        if m <= len(F):
            hi = min(hi, ev[m])
    return lo, hi


def near(x, want, tol):
    return abs(x - want) <= tol


def stage_F5a():
    import mpmath as mp
    import numpy as np
    mp.mp.dps = 30

    def lv(F, rho):
        hop = {"A": rho ** 2, "B": rho, "C": mp.mpf(1)}
        M = mp.zeros(len(F) + 1, len(F) + 1)
        for j, c in enumerate(F):
            M[j, j + 1] = M[j + 1, j] = hop[c]
        return sorted(mp.eigsy(M)[0])

    def lengths_thm1(r):
        s = math.sqrt(r * r + r ** 4 / 4)
        eta = 2 * r ** 3 / (1 - 3 * r)
        return r * r / 2 + (s - r) - 2 * eta, r * r / 2 - (s - r) - 2 * eta

    zeros = []
    for i in (0, 1):
        a, b = 1 / 12, 1 / 8
        for _ in range(60):
            c = (a + b) / 2
            a, b = (c, b) if lengths_thm1(c)[i] > 0 else (a, c)
        zeros.append(round(a, 4))
    check("rho where the lengths of G1 and G2 in Theorem 1 vanish, between 1/12 and 1/8, to 4 decimals", zeros,
          [0.0924, 0.0894], "float")
    r1 = mp.findroot(lambda r: lv("ABAABA", r)[0] - lv("CABABAC", r)[2], 0.4038)
    r2 = mp.findroot(lambda r: lv("ABABA", r)[1] - lv("BACABACAB", r)[4], 0.4012)
    check("rho where the lowest level of ABAABA meets the third level of CABABAC, to six decimals",
          round(float(r1), 6), 0.404274, "float")
    check("rho where the second level of ABABA meets the fifth level of BACABACAB, to six decimals",
          round(float(r2), 6), 0.401392, "float")
    upto60 = [F for n in range(1, 61) for F in factors(n)]
    signs = []
    for gap, r in ((1, float(r1)), (2, float(r2))):
        for dr in (-2e-4, 2e-4):
            lo, hi = common_window(r + dr, gap, upto60)
            signs.append(bool(hi - lo > 0))
            info(f"G{gap}, rho = {r + dr:.6f}: common window of all factors of length <= 60 has width {hi - lo:+.3e}")
    check("the common window of all factors of length <= 60 is open 2e-4 below and closed 2e-4 above both points",
          signs, [True, False, True, False], "float")
    W = prefix(400000)
    longw = [W[s:s + 400] for s in range(0, 390000, 3900)]
    table = {0.40: ((0.0008, 0.0067, 0.0080, 0.0101, 0.0107), (0.0004, 0.0249, 0.0279, 0.0292, 0.0294)),
             0.42: ((-0.0032, 0.0033, 0.0051, 0.0076, 0.0085), (-0.0066, 0.0220, 0.0259, 0.0277, 0.0279)),
             0.45: ((-0.0110, -0.0035, -0.0006, 0.0026, 0.0043), (-0.0201, 0.0155, 0.0210, 0.0238, 0.0242)),
             0.50: ((-0.0296, -0.0206, -0.0143, -0.0096, -0.0048), (-0.0517, -0.0023, 0.0070, 0.0125, 0.0135))}
    for rho, rows in table.items():
        for gap in (1, 2):
            per_len = {n: common_window(rho, gap, factors(n)) for n in range(1, 61)}
            lw = common_window(rho, gap, longw)
            got = []
            for L0 in (1, 7, 10, 20, 40):
                lo = max([per_len[n][0] for n in range(L0, 61)] + [lw[0]])
                hi = min([per_len[n][1] for n in range(L0, 61)] + [lw[1]])
                got.append(hi - lo)
            check(f"rho = {rho}, G{gap}: width of the common window of chains with >= 1, 7, 10, 20, 40 bonds, "
                  "to 4 decimals", all(near(g, w, 5.1e-5) for g, w in zip(got, rows[gap - 1])), True, "float")
            info(" ".join(f"{g:+.5f}" for g in got))
    rho = 1 / 12
    hop = {"A": rho ** 2, "B": rho, "C": 1.0}
    best = 0.0
    for n in range(1, 15):
        for F in factors(n):
            N = n + 1
            H = np.zeros((N, N))
            for j, c in enumerate(F):
                H[j, j + 1] = H[j + 1, j] = hop[c]
            _, U = np.linalg.eigh(H)
            for m0 in {n_gap(F, 1), n_gap(F, 2)}:
                for m in (m0, N - m0):
                    R = U[:, :m] @ U[:, :m].T
                    for a in range(N):
                        for b in range(a + 1, N + 1):
                            if b - a == N:
                                continue
                            lam = np.linalg.eigvalsh(R[a:b, a:b])
                            lam = lam[(lam > 1e-14) & (lam < 1 - 1e-14)]
                            best = max(best, float(-(lam * np.log(lam) + (1 - lam) * np.log1p(-lam)).sum()))
    check("rho = 1/12, fillings n_1, n_2, N - n_1, N - n_2: largest interval entropy over all factors of length "
          "<= 14 and all proper intervals, to 4 decimals", round(best, 4), 1.3869, "float")


def bulk_proxy(rho, L=2000, edge=30):
    """Floating-point estimate of the two bulk gaps: for ten windows of L bonds, the levels with weight
    below 1/2 on the first and last `edge` sites, split at the index n_gap."""
    import numpy as np
    from scipy.linalg import eigh_tridiagonal
    W = prefix(2_000_000)
    hop = {"A": rho ** 2, "B": rho, "C": 1.0}
    out = {1: [-math.inf, math.inf], 2: [-math.inf, math.inf]}
    for st in range(0, 1_900_000, 190_000):
        F = W[st:st + L]
        ev, U = eigh_tridiagonal(np.zeros(L + 1), np.array([hop[c] for c in F]))
        wt = (U[:edge] ** 2).sum(0) + (U[-edge:] ** 2).sum(0)
        for gap in (1, 2):
            m = n_gap(F, gap)
            out[gap][0] = max(out[gap][0], ev[:m][wt[:m] < 0.5][-1])
            out[gap][1] = min(out[gap][1], ev[m:][wt[m:] < 0.5][0])
    return out


def stage_F5b():
    import numpy as np
    from scipy.linalg import eigh_tridiagonal, eigvalsh_tridiagonal
    W = prefix(1_000_000)
    windows = {}
    for rho, want in ((0.3, (0.0208, 0.0365)), (0.5, (0.0225, 0.0654))):
        win = bulk_proxy(rho)
        windows[rho] = win
        got = (win[1][1] - win[1][0], win[2][1] - win[2][0])
        check(f"rho = {rho}: widths of the interior-level gaps G1, G2 of ten windows of 2000 bonds, to 4 decimals",
              all(near(g, w, 5.1e-5) for g, w in zip(got, want)), True, "float")
        info(f"G1 ({win[1][0]:+.5f}, {win[1][1]:+.5f}), G2 ({win[2][0]:+.5f}, {win[2][1]:+.5f})")
    chains = [F for n in range(20, 41) for F in factors(n)] + [W[s:s + 600] for s in range(0, 900_000, 9_000)]
    for rho, gap in ((0.3, 1), (0.3, 2), (0.5, 1), (0.5, 2)):
        a, b = windows[rho][gap]
        lo, hi = (a + b) / 2 - 0.45 * (b - a), (a + b) / 2 + 0.45 * (b - a)
        hop = {"A": rho ** 2, "B": rho, "C": 1.0}
        same_end = most = unassigned = 0
        for F in chains:
            N = len(F) + 1
            ev, U = eigh_tridiagonal(np.zeros(N), np.array([hop[c] for c in F]))
            idx = np.where((ev > lo) & (ev < hi))[0]
            most = max(most, len(idx))
            ends = [("L" if (U[:10, j] ** 2).sum() > 0.5 else "R" if (U[-10:, j] ** 2).sum() > 0.5 else "?")
                    for j in idx]
            same_end += ends.count("L") > 1 or ends.count("R") > 1
            unassigned += ends.count("?")
        check(f"rho = {rho}, G{gap}, central 90% of that gap, {len(chains)} chains with >= 20 bonds: at most two "
              "levels inside; chains with two levels assigned to the same end", (most <= 2, same_end), (True, 0),
              "float")
        info(f"levels assigned to neither end (weight <= 1/2 on the first and on the last 10 sites): {unassigned}")
    a, b = windows[0.3][1]
    hop = {"A": 0.09, "B": 0.3, "C": 1.0}
    full = max(int(((ev > a) & (ev < b)).sum()) for ev in
               (eigvalsh_tridiagonal(np.zeros(len(F) + 1), np.array([hop[c] for c in F])) for F in chains))
    check("rho = 0.3, G1, the whole estimated gap: largest number of levels of one of these chains inside", full, 3,
          "float")


# ------------------------------------------------------------------------------------------- driver
TITLES = {
    "D1": "the word", "D2": "the four-site block", "D3": "Theorem 1, pivot counts on sample chains",
    "D4": "Theorem 2, segment words and threshold functions", "D5": "Descartes counts, factors of length <= 60",
    "D6": "Theorem 3, pivot certificates for all chains", "D7": "Theorem 3, pivot certificates for long chains",
    "D8": "controls beyond the closing points",
    **{f"F1{c}": "Descartes counts for Theorem 1" for c in "abcdefghi"},
    "F2": "Descartes counts for Theorem 2",
    "F3": "Descartes counts in the certified boxes", "F5a": "floating-point observations, short chains",
    "F5b": "floating-point observations, long windows and end states",
}
DEFAULT = ["D1", "D2", "D3", "D4", "D5", "D6", "D7", "D8"]
FULL = [f"F1{c}" for c in "abcdefghi"] + ["F2", "F3", "F5a", "F5b"]
STAGES = {
    "D1": stage_D1, "D2": stage_D2, "D3": stage_D3, "D4": stage_D4, "D5": stage_D5, "D6": stage_D6,
    "D7": stage_D7, "D8": stage_D8,
    "F1a": lambda: stage_F1([Fr(1, 12)]), "F1b": lambda: stage_F1([Fr(1, 13)]),
    "F1c": lambda: stage_F1([Fr(1, 16)]), "F1d": lambda: stage_F1([Fr(1, 20)]),
    "F1e": lambda: stage_F1([Fr(1, 40)]), "F1f": lambda: stage_F1([Fr(1, 100)]),
    "F1g": lambda: stage_F1([Fr(2, 25)]), "F1h": lambda: stage_F1([Fr(7, 90)]),
    "F1i": lambda: stage_F1([Fr(1, 1000)]),
    "F2": stage_F2, "F3": stage_F3,
    "F5a": stage_F5a, "F5b": stage_F5b,
}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--full", action="store_true", help="also run the stages F1a to F5b")
    ap.add_argument("--only", help="comma-separated stage names, for example D6,F1a")
    args = ap.parse_args()
    names = args.only.split(",") if args.only else DEFAULT + (FULL if args.full else [])
    unknown = [n for n in names if n not in STAGES]
    if unknown:
        ap.error(f"unknown stage {unknown[0]}")
    t_all = time.time()
    for name in names:
        t0 = time.time()
        print(f"stage {name}: {TITLES[name]}", flush=True)
        STAGES[name]()
        print(f"      stage {name}: {time.time() - t0:.1f} s", flush=True)
    print(f"checks: {COUNT['ok']} ok, {COUNT['FAIL']} failed; time {time.time() - t_all:.0f} s")
    print("RESULT: as stated" if COUNT["FAIL"] == 0 else "RESULT: FAILED")
    return 0 if COUNT["FAIL"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
