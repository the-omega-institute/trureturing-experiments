#!/usr/bin/env python3
"""Second reader: the small-rho part of the older note (Theorem 2 of tribonacci-pair-block-gaps.md), checked again.

Everything is exact (Python integers and Fractions); the root counting is a Sturm sequence written here, not sympy.

1. the word: C-free factors and the words between consecutive letters C, from the closure of the length-2 factors;
2. the bulk operator: only the segments B, BAB, BAAB occur; the hypothesis of the older criterion for them is
   checked by exact root counting on (0, 1/4] and (0, 3/10], and the inertia at the thresholds is counted;
3. all chains: the hypothesis of the older Theorem 2 for its 19 segment words;
4. the conclusion on long chains (exact inertia of H - E at both ends of the intervals), random factors;
5. where the hypothesis stops: the largest rho for which the fixed end points still work, for the bulk and for all chains.
"""
import sys
from fractions import Fraction as Q
from random import Random

ok = True


def note(c, t):
    global ok
    ok &= bool(c)
    print("[%s] %s" % ("ok" if c else "FAIL", t), flush=True)


SUB = {"A": "AB", "B": "AC", "C": "A"}


def sigma(w, n=1):
    for _ in range(n):
        w = "".join(SUB[c] for c in w)
    return w


def pairs():
    s = {"AB"}
    while True:
        t = s | {sigma(p)[i:i + 2] for p in s for i in range(len(sigma(p)) - 1)}
        if t == s:
            return sorted(s)
        s = t


def factors(n):
    k = 0
    while len(sigma("C", k)) < n - 1:
        k += 1
    out = set()
    for p in pairs():
        w = sigma(p, k)
        out |= {w[i:i + n] for i in range(len(w) - n + 1)}
    return sorted(out)


# ---------------------------------------------------------------- polynomials over Q, lists of coefficients
def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def padd(p, q, s=1):
    n = max(len(p), len(q))
    return trim([(p[i] if i < len(p) else 0) + s * (q[i] if i < len(q) else 0) for i in range(n)])


def pmul(p, q):
    if not p or not q:
        return []
    r = [Q(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return trim(r)


def pdivmod(a, b):
    a, q = list(a), [Q(0)] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b) and a:
        c = Q(a[-1]) / b[-1]
        d = len(a) - len(b)
        q[d] = c
        for i, t in enumerate(b):
            a[i + d] -= c * t
        a = trim(a[:-1]) if a[-1] == 0 or True else a
    return trim(q), a


def peval(p, x):
    r = Q(0)
    for c in reversed(p):
        r = r * x + c
    return r


def deriv(p):
    return trim([i * c for i, c in enumerate(p)][1:])


def gcd(a, b):
    while b:
        a, b = b, pdivmod(a, b)[1]
    return [c / a[-1] for c in a]


def sturm(p):
    p = trim(p)
    g = gcd(p, deriv(p)) if len(p) > 1 else [Q(1)]
    p = pdivmod(p, g)[0]
    s = [p, deriv(p)]
    while s[-1]:
        r = pdivmod(s[-2], s[-1])[1]
        s.append([-c for c in r])
    return s[:-1]


def var(s, x):
    v = [peval(p, x) for p in s]
    v = [t for t in v if t != 0]
    return sum((a < 0) != (b < 0) for a, b in zip(v, v[1:]))


def roots_in(p, a, b):
    """number of distinct real roots of p in (a, b]"""
    p = trim(p)
    if len(p) <= 1:
        return 0
    s = sturm(p)
    return var(s, a) - var(s, b)


# ------------------------------------------------------------------- thresholds as rational functions of rho
R = [Q(0), Q(1)]
R4 = [Q(0)] * 4 + [Q(1)]
ELO = {1: [Q(0), Q(-1), Q(-1, 2), Q(0), Q(1)], 2: [Q(0), Q(-1), Q(0), Q(0), Q(3, 2)]}
EHI = {1: [Q(0), Q(-1), Q(0), Q(-8, 5)], 2: [Q(0), Q(-1), Q(1, 2), Q(-11, 10)]}
RHO0 = {1: Q(1, 4), 2: Q(3, 10)}


def T(gap, which):
    """(numerator, denominator): T_lo = E - rho^4/(1+E), T_hi = E + rho^4/(1-E)"""
    if which == "lo":
        den = padd([Q(1)], ELO[gap])
        return padd(pmul(ELO[gap], den), R4, -1), den
    den = padd([Q(1)], EHI[gap], -1)
    return padd(pmul(EHI[gap], den), R4), den


def charpoly(word, t):
    """numerator of det(T - H_w), T = num/den, as a polynomial in rho"""
    num, den = t
    t2 = {"A": R4, "B": [Q(0), Q(0), Q(1)]}
    p0, p1 = [Q(1)], num
    for c in word:
        p0, p1 = p1, padd(pmul(num, p1), pmul(pmul(den, den), pmul(t2[c], p0)), -1)
    return p1


def no_zero_on(p, rho0):
    """no zero of p on (0, rho0]: divide out the power of rho, then count roots exactly"""
    p = trim(p)
    while p and p[0] == 0:
        p = p[1:]
    return roots_in(p, Q(0), rho0) == 0


def inertia(word, rho, E):
    """exact (number of eigenvalues < E, E is an eigenvalue?)"""
    t2 = {"A": rho**4, "B": rho**2, "C": Q(1)}
    p0, p1, neg = Q(1), -E, 0
    for c in word + "|":
        if p1 == 0:
            return None
        neg += (p0 < 0) != (p1 < 0)
        if c == "|":
            return neg
        p0, p1 = p1, -E * p1 - t2[c] * p0
        m = max(abs(p0), abs(p1))
        # rescale by a positive rational so that the numbers stay small: divide by an integer power of two (exact)
        if m.numerator.bit_length() - m.denominator.bit_length() > 200:
            p0, p1 = p0 / 2**200, p1 / 2**200


def int_inertia(word, rho, E):
    """the same with integers only"""
    p, q = rho.numerator, rho.denominator
    e, D = E.numerator, E.denominator
    # scale each step by q^2 D: P_{j+1} = -e q^2 P_j - (q^2 D)^2 t^2 P_{j-1}
    c = {"A": (p * p * D) ** 2, "B": (p * q * D) ** 2, "C": (q * q * D) ** 2}
    m = -e * q * q
    a, b, neg = 1, m, 0
    for ch in word:
        if b == 0:
            return None
        neg += (a < 0) != (b < 0)
        a, b = b, m * b - c[ch] * a
    if b == 0:
        return None
    return neg + ((a < 0) != (b < 0))


def bab(w):
    return sum(w[i:i + 3] == "BAB" for i in range(len(w) - 2))


def ngap(w, gap):
    return w.count("C") + (bab(w) if gap == 1 else w.count("B") - bab(w))


def pev(p, x):
    return peval(p, x)


def main():
    note(pairs() == ["AA", "AB", "AC", "BA", "CA"], "length-2 factors: %s" % pairs())
    free = sorted({w for n in range(1, 9) for w in factors(n) if "C" not in w}, key=lambda t: (len(t), t))
    segs = [""] + free
    note(max(map(len, free)) == 6 and len(segs) == 19, "factors without C: %d words with the empty one, longest length %d" % (len(segs), max(map(len, free))))
    between = sorted({w[1:-1] for n in range(2, 12) for w in factors(n) if w[0] == w[-1] == "C" and "C" not in w[1:-1]})
    note(between == ["ABA", "ABAABA", "ABABA"], "words between consecutive letters C: %s; so the segments of the bulk operator are B, BAB, BAAB" % between)
    note(all(t not in factors(len(t)) for t in ("CAC", "CAAC", "BB", "BC", "CB", "CC")), "CAC, CAAC, BB, BC, CB, CC are not factors")

    bulk = ["B", "BAB", "BAAB"]
    for gap in (1, 2):
        r0 = RHO0[gap]
        # E_lo < E_hi, 1 + E_lo > 0, 1 - E_hi > 0 on (0, r0]
        d = padd(EHI[gap], ELO[gap], -1)
        g1 = no_zero_on(d, r0) and pev(d, r0) > 0
        g2 = no_zero_on(padd([Q(1)], ELO[gap]), r0) and pev(padd([Q(1)], ELO[gap]), r0) > 0
        note(g1 and g2, "G%d: E_lo < E_hi and E_lo > -1 on (0, %s]; (E_hi-E_lo)/rho^2 at %s is %s" % (gap, r0, r0, pev(d, r0) / r0**2))
        for name, words in (("bulk segments", bulk), ("all 19 segment words", segs)):
            bad = [w for w in words for wh in ("lo", "hi") if not no_zero_on(charpoly(w, T(gap, wh)), r0)]
            note(not bad, "G%d, %s: no eigenvalue equals T_lo or T_hi for any 0 < rho <= %s; exceptions %s" % (gap, name, r0, bad))
            for smp in (Q(1, 10), Q(1, 7), r0):
                res = []
                for w in words:
                    tl, th = [pev(T(gap, wh)[0], smp) / pev(T(gap, wh)[1], smp) for wh in ("lo", "hi")]
                    res.append((int_inertia(w, smp, tl), int_inertia(w, smp, th)))
                want = [ngap(w, gap) for w in words]
                note(all(a == b == c for (a, b), c in zip(res, want)), "G%d, %s: at rho = %s the numbers of eigenvalues below T_lo and below T_hi are both %s" % (
                    gap, name, smp, "#BAB" if gap == 1 else "#B-#BAB"))
        # the closed forms used in the hand derivation: eigenvalues of B, BAB, BAAB
    x = Q(1, 9)
    for w, eig2 in (("B", [(1, 0)]), ("BAAB", [(1, 0), (1, 2)])):
        for a, b in eig2:                      # eigenvalue^2 = a rho^2 + b rho^4
            # check that T^2 - a rho^2 - b rho^4 divides the characteristic polynomial (numerically exact at one rho)
            p = [[Q(1)], [Q(0), Q(1)]]
            for c in w:
                t2 = x**4 if c == "A" else x**2
                p.append(padd(pmul([Q(0), Q(1)], p[-1]), [t2 * z for z in p[-2]], -1))
            note(pdivmod(p[-1], [-(a * x**2 + b * x**4), Q(0), Q(1)])[1] == [], "eigenvalues +-sqrt(%d rho^2 + %d rho^4) of the segment %s (exact division at rho = 1/9)" % (a, b, w))
    p = [[Q(1)], [Q(0), Q(1)]]
    for c in "BAB":
        t2 = x**4 if c == "A" else x**2
        p.append(padd(pmul([Q(0), Q(1)], p[-1]), [t2 * z for z in p[-2]], -1))
    f1, f2 = [-x**2, -x**2, Q(1)], [-x**2, x**2, Q(1)]
    note(p[-1] == pmul(f1, f2), "characteristic polynomial of BAB is (T^2 - rho^2 T - rho^2)(T^2 + rho^2 T - rho^2), at rho = 1/9")

    # 4. conclusion on random long chains
    rnd = Random(4)
    W = sigma("A", 15)
    tot = bad = 0
    for gap, rhos in ((1, (Q(1, 4), Q(1, 5), Q(17, 100), Q(1, 12), Q(1, 50))), (2, (Q(3, 10), Q(1, 4), Q(1, 6), Q(1, 12), Q(1, 50)))):
        for rho in rhos:
            e1, e2 = pev(ELO[gap], rho), pev(EHI[gap], rho)
            for _ in range(60):
                L = rnd.randrange(0, 260)
                i = rnd.randrange(0, len(W) - L)
                w = W[i:i + L]
                tot += 1
                bad += not (int_inertia(w, rho, e1) == int_inertia(w, rho, e2) == ngap(w, gap))
    note(bad == 0, "%d random chains with 0..259 bonds: exactly n_i eigenvalues below E_lo and below E_hi; exceptions %d" % (tot, bad))

    # 5. how far do the fixed end points reach
    for gap in (1, 2):
        for name, words in (("bulk segments", bulk), ("all 19 segment words", segs)):
            polys = [charpoly(w, T(gap, wh)) for w in words for wh in ("lo", "hi")] + [padd(EHI[gap], ELO[gap], -1)]
            lo, hi = RHO0[gap], Q(1, 2)
            f = lambda r: all(no_zero_on(p, r) for p in polys)
            if f(hi):
                print("      G%d, %s: the end points work on all of (0, 1/2]" % (gap, name))
                continue
            for _ in range(24):
                m = (lo + hi) / 2
                lo, hi = (m, hi) if f(m) else (lo, m)
            print("      G%d, %s: the fixed end points work exactly up to rho = %.6f" % (gap, name, float(lo)))
    print("RESULT:", "as expected" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
