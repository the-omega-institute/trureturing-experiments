#!/usr/bin/env python3
"""Second reader: an independent cone certificate along energy curves E(x), x = 1 - rho, for the Tribonacci chain
(Section 12 of the note tribonacci-pair-block-bulk-gaps.md).

Method (different from the curve certificate and from the curve cross-check):
on a panel |x - x0| <= r every block matrix is the Taylor polynomial of
degree DEG in y = (x - x0)/r with ball coefficients, multiplied along the substitution rule and truncated.  The discarded
tail is bounded with the weighted l^1 norm ||P||_R = sum_k |P_k| R^k (submultiplicative), started from hand bounds for the
letters.  On a subinterval of the panel the polynomials are re-expanded at its midpoint; the cone condition is the sign
condition for the four determinants (Lemma 4 of the note).  A panel is bisected until every
subinterval has one level n and one common cone for the three blocks sigma^n(A), sigma^n(B), sigma^n(C).

Arguments:  curves [G1|G2]      the three curves of Theorem 3 on [x_*, 0.53]
            tail                the same three curves on [10^-9, x_*], directly (Lemma 6 not used)
            between             six curves strictly between them, kappa = +-1/4, +-1/2, +-3/4, on [10^-6, 0.53]
            control             curves outside the gap by the first-order prediction must be refused
Ball arithmetic: python-flint.  Floating point only proposes cones.
"""
import sys
import time
from collections import Counter
from fractions import Fraction as Q
from math import atan2, cos, sin, pi, hypot, floor

from flint import arb, arb_poly, fmpq, ctx

ctx.prec = 640
DEG = 170
PANEL_R = 8         # radius (in units of the half width of a panel) of the weighted l^1 norm that bounds the tails
ZERO, ONE = arb(0), arb(1)


def rat(q):
    q = Q(q)
    return arb(fmpq(q.numerator, q.denominator))


def up(x):
    return x.upper()


def tribonacci_root():
    f = lambda t: ((t - 1) * t - 1) * t - 1
    a, b = Q(18, 10), Q(19, 10)
    for _ in range(700):
        m = (a + b) / 2
        a, b = (m, b) if f(m) < 0 else (a, m)
    assert f(a) < 0 <= f(b)
    return rat(a).union(rat(b))


BETA = tribonacci_root()
BI = 1 / BETA
LAB = {"G1": (-1, 2, 1), "G2": (1, -1, 1)}
PCOEF = {"G1": ("2.195", "-0.628", "0.804", "-1.220"), "G2": ("0.7816", "-1.623", "0.283", "2.248")}
WID = {"G1": Q(1, 100), "G2": Q(1, 50)}
XSTAR = {"G1": Q(4, 410744), "G2": Q(3, 2) / 121415}


def lengths(n):
    a = b = c = 1
    for _ in range(n):
        a, b, c = a + b, a + c, a
    return a, b, c


def frame(gap):
    l = LAB[gap]
    nu = l[0] * BI + l[1] * BI**2 + l[2] * BI**3
    th = arb.pi() * (1 - nu)
    return th.cos(), th.sin()


def trunc(P, deg):
    return P if P.degree() <= deg else arb_poly(P.coeffs()[: deg + 1])


def mul(P, S):
    a, b, c, d = P
    e, f, g, h = S
    return (trunc(a * e + b * g, DEG), trunc(a * f + b * h, DEG), trunc(c * e + d * g, DEG), trunc(c * f + d * h, DEG))


def cf(P, k):
    return P[k] if k <= P.degree() else ZERO


def opn(M):
    a, b, c, d = M
    return up((((a + d) ** 2 + (c - b) ** 2).sqrt() + ((a - d) ** 2 + (b + c) ** 2).sqrt()) / 2)


class Panel:
    """Taylor polynomials of F^-1 M_U F in y, x = x0 + r y, |y| <= 1, for the levels 0..nmax."""

    def __init__(self, Ecoef, c, s, x0, r, R, nmax):
        self.x0, self.r = x0, r
        X0, r_, Rr = rat(x0), rat(r), rat(r) * R
        o = 1 - X0
        assert o - Rr > 0
        E = arb_poly(Ecoef)(arb_poly([X0, r_]))
        g = E - arb_poly([c])
        q = r_ / o
        geo = [ONE]
        for _ in range(DEG):
            geo.append(geo[-1] * q)
        lets, logs = [], []
        g0 = cf(g, 0)
        gt = sum((abs(cf(g, k)) * R**k for k in range(1, g.degree() + 1)), ZERO)
        for a in "ABC":
            if a == "A":
                t = arb_poly([o * o, -2 * o * r_, r_ * r_])
                T = arb_poly([geo[k] * (k + 1) / (o * o) for k in range(DEG + 1)])
                T0, Tt = 1 / o**2, 1 / (o - Rr) ** 2 - 1 / o**2
                tt = 2 * o * Rr + Rr**2
            elif a == "B":
                t = arb_poly([o, -r_])
                T = arb_poly([geo[k] / o for k in range(DEG + 1)])
                T0, Tt = 1 / o, 1 / (o - Rr) - 1 / o
                tt = Rr
            else:
                t, T, T0, Tt, tt = arb_poly([1]), arb_poly([1]), ONE, ZERO, ZERO
            gT = trunc(g * T, DEG)
            M = (gT, arb_poly([-s]) * T, (t - arb_poly([c]) * gT) * (1 / s), arb_poly([c]) * T)
            lets.append(M)
            e11 = abs(g0) * Tt + gt * T0 + gt * Tt
            l1 = opn(tuple(cf(e, 0) for e in M)) + e11 + s * Tt + (tt + abs(c) * e11) / s + abs(c) * Tt
            logs.append(up(l1).log())
        A, B, C = lets
        lA, lB, lC = logs
        self.level = [((A, B, C), (lA, lB, lC))]
        for _ in range(nmax):
            A, B, C = mul(B, A), mul(C, A), A
            lA, lB, lC = lA + lB, lA + lC, lA
            self.level.append(((A, B, C), (lA, lB, lC)))
        self.R = R

    def tail(self, n):
        """bound of the operator norm of the discarded part on |y| <= 1, for the three blocks of level n"""
        return [up(up(l).exp() / (arb(self.R) ** DEG * (self.R - 1))) for l in self.level[n][1]]

    def local(self, n, ym, h):
        """for each block: value, derivative term, entrywise remainder on y = ym + h t, |t| <= 1"""
        out = []
        sub = arb_poly([rat(ym), rat(h)])
        for P, tl in zip(self.level[n][0], self.tail(n)):
            M0, M1, Rm = [], [], []
            for e in P:
                f = e(sub)
                M0.append(cf(f, 0))
                M1.append(cf(f, 1))
                Rm.append(up(sum((up(abs(cf(f, k))) for k in range(2, f.degree() + 1)), ZERO) + tl))
            out.append((M0, M1, Rm))
        return out


def four(loc, v, w):
    """signs of det(Mv,w), det(v,Mv), det(Mw,w), det(v,Mw) on the subinterval: +1, -1 or 0 (undecided)"""
    M0, M1, Rm = loc
    av, aw = [abs(t) for t in v], [abs(t) for t in w]

    def ap(M, z):
        return M[0] * z[0] + M[1] * z[1], M[2] * z[0] + M[3] * z[1]

    sg = set()
    for z, az in ((v, av), (w, aw)):
        p0, p1 = ap(M0, z), ap(M1, z)
        rr = (Rm[0] * az[0] + Rm[1] * az[1], Rm[2] * az[0] + Rm[3] * az[1])
        for val, der, rad in ((p0[0] * w[1] - p0[1] * w[0], p1[0] * w[1] - p1[1] * w[0], rr[0] * aw[1] + rr[1] * aw[0]),
                              (v[0] * p0[1] - v[1] * p0[0], v[0] * p1[1] - v[1] * p1[0], av[0] * rr[1] + av[1] * rr[0])):
            b = val + arb(0, up(abs(der) + rad))
            sg.add(1 if b > 0 else -1 if b < 0 else 0)
            if 0 in sg or len(sg) > 1:
                return 0
    return sg.pop()


def contracted(M):
    a, b, c, d = (float(t.mid()) for t in M)
    # direction of the smallest singular value: minimise |M(cos,sin)|^2
    p, q, m = a * a + c * c, a * b + c * d, b * b + d * d
    big = max(abs(p), abs(q), abs(m), 1e-300)
    return 0.5 * atan2(2 * q / big, (p - m) / big) + pi / 2


PADS = (0.78, 0.5, 0.3, 0.17, 0.09, 0.045, 0.02, 0.008, 0.003)


def cones(loc):
    """complements of the padded hull of the three contracted directions (floating-point proposal)"""
    s = [contracted(l[0]) for l in loc]
    base = s[0]
    d = [((t - base + pi / 2) % pi) - pi / 2 for t in s]
    lo, hi = base + min(d), base + max(d)
    for pad in PADS:
        a, b = hi + pad, lo + pi - pad
        if b - a <= 0.01:
            continue
        v = (Q(round(cos(a) * 4096), 4096), Q(round(sin(a) * 4096), 4096))
        w = (Q(round(cos(b) * 4096), 4096), Q(round(sin(b) * 4096), 4096))
        if v[0] * w[1] - v[1] * w[0] > 0:
            yield v, w


def try_sub(P, levels, ym, h):
    for n in levels:
        loc = P.local(n, ym, h)
        for v, w in cones(loc):
            V, W = [rat(t) for t in v], [rat(t) for t in w]
            if all(four(l, V, W) for l in loc):
                return n, v, w
    return None


def panels(xlo, xhi):
    """rational panels, geometric for small x and of bounded width for larger x"""
    out, a = [], xlo
    while a < xhi:
        step = min(a / 5, (1 - a) / 40)
        b = a + step
        b = min(xhi, Q(floor(b * 10**22), 10**22))
        assert b > a
        out.append((a, b))
        a = b
    assert out[0][0] == xlo and out[-1][1] == xhi and all(p[1] == q[0] for p, q in zip(out, out[1:]))
    return out


def cover(Ecoef, c, s, xlo, xhi, keep=None, minlevel=3, xi=(0.4, 60), depth=9, verbose=False):
    """returns (number of accepted subintervals, Counter of levels, list of failures)"""
    used, bad, total = Counter(), [], 0
    for a, b in panels(xlo, xhi):
        x0, r = (a + b) / 2, (b - a) / 2
        lv = [n for n in range(minlevel, 60) if xi[0] <= float(x0) * lengths(n)[0] <= xi[1]]
        P = Panel(Ecoef, c, s, x0, r, PANEL_R, max(lv))
        stack = [(Q(-1), Q(1), 0)]
        last = None
        while stack:
            y1, y2, k = stack.pop()
            order = ([last] if last else []) + [n for n in lv if n != last]
            hit = try_sub(P, order, (y1 + y2) / 2, (y2 - y1) / 2)
            if hit:
                last = hit[0]
                used[last] += 1
                total += 1
                if keep is not None:
                    keep.append((x0 + r * y1, x0 + r * y2) + hit)
            elif k == depth:
                bad.append((float(x0 + r * y1), float(x0 + r * y2)))
                if len(bad) > 3:
                    return total, used, bad
            else:
                m = (y1 + y2) / 2
                stack += [(m, y2, k + 1), (y1, m, k + 1)]
        if verbose:
            print("    panel [%.6g, %.6g] done, %d accepted so far, levels %s" % (a, b, total, sorted(used)), flush=True)
    return total, used, bad


# ------------------------------------------------------------------------------- exact label from half turns
def zb_mul(p, q):
    c = [0] * 5
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            c[i + j] += x * y
    for k in (4, 3):
        for m in (1, 2, 3):
            c[k - m] += c[k]
        c[k] = 0
    return tuple(c[:3])


def zb_pow(n):
    base, out = ((0, 1, 0) if n >= 0 else (-1, -1, 1)), (1, 0, 0)     # 1/beta = beta^2-beta-1
    for _ in range(abs(n)):
        out = zb_mul(out, base)
    return out


def sub(word, n):
    for _ in range(n):
        word = "".join({"A": "AB", "B": "AC", "C": "A"}[t] for t in word)
    return word


def label_at(rho, E, n, K):
    """K = (v, w) in the original coordinates (u, t u) with det > 0, rational; rational rho and E.
    Counts for each block the half turns of the lift and returns the IDS in Z[beta] as (c0, c1, c2).
    All in exact rational arithmetic; the image of v must lie in the cone, which is checked."""
    t2 = {"A": rho**4, "B": rho**2, "C": Q(1)}
    f = {"A": zb_pow(-1), "B": zb_pow(-2), "C": zb_pow(-3)}
    v, w = K
    tot = (0, 0, 0)
    ks = {}
    for X in "ABC":
        u, z, turns = v[0], v[1], 0                 # state (u, z), slope z/u
        # number of half turns: follow the slope zeta; a half turn is completed when zeta > E (sign change of u)
        zeta = z / u
        for ch in sub(X, n):
            assert zeta != E
            turns += zeta > E
            zeta = t2[ch] / (E - zeta)
        # position of the image relative to the lift of the cone that starts at v
        a, b = v[1] / v[0], w[1] / w[0]
        if a < b:
            assert a < zeta < b
        else:
            assert zeta > a or zeta < b
            turns -= zeta < b
        ks[X] = turns
        tot = tuple(p + turns * q for p, q in zip(tot, f[X]))
    ids = tuple(p - q for p, q in zip((1, 0, 0), zb_mul(tot, zb_pow(-n))))
    return ks, ids


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "curves"
    ok = True
    if mode == "curves":
        names = [g for g in ("G1", "G2") if len(sys.argv) < 3 or sys.argv[2] == g]
        for gap in names:
            c, s = frame(gap)
            for kap in (0, 1, -1):
                p = [Q(t) for t in PCOEF[gap]]
                p[0] += kap * WID[gap]
                Ec = [2 * c] + [rat(t) for t in p]
                for lo, hi in ((Q(1, 10), Q(53, 100)), (XSTAR[gap], Q(1, 10))):
                    t0 = time.time()
                    tot, used, bad = cover(Ec, c, s, lo, hi)
                    ok &= not bad
                    print("[%s] %s kappa=%+d: every x in [%s, %s] has a common cone; %d subintervals, levels %s; %.0f s%s"
                          % ("ok" if not bad else "FAIL", gap, kap, float(lo), float(hi), tot,
                             dict(sorted(used.items())), time.time() - t0, "" if not bad else "  not covered near %s" % bad[:2]), flush=True)
        print("RESULT:", "covered" if ok else "NOT covered")
    if mode == "tail":
        # the range of Lemma 6, treated directly on [10^-9, x_*], without the lemma
        for gap in ("G1", "G2"):
            c, s = frame(gap)
            for kap in (0, 1, -1):
                p = [Q(t) for t in PCOEF[gap]]
                p[0] += kap * WID[gap]
                Ec = [2 * c] + [rat(t) for t in p]
                t0 = time.time()
                tot, used, bad = cover(Ec, c, s, Q(1, 10**9), XSTAR[gap])
                ok &= not bad
                print("[%s] %s kappa=%+d: every x in [1e-9, %.4g] has a common cone; %d subintervals, levels %d to %d; %.0f s"
                      % ("ok" if not bad else "FAIL", gap, kap, float(XSTAR[gap]), tot, min(used), max(used), time.time() - t0), flush=True)
        print("RESULT:", "covered" if ok else "NOT covered")
    if mode == "between":
        # a direct test of "no spectrum between the three curves", which the note deduces from the constancy of the IDS
        for gap in ("G1", "G2"):
            c, s = frame(gap)
            for kap in (Q(-3, 4), Q(-1, 2), Q(-1, 4), Q(1, 4), Q(1, 2), Q(3, 4)):
                p = [Q(t) for t in PCOEF[gap]]
                p[0] += kap * WID[gap]
                Ec = [2 * c] + [rat(t) for t in p]
                t0 = time.time()
                tot, used, bad = cover(Ec, c, s, Q(1, 10**6), Q(53, 100))
                ok &= not bad
                print("[%s] %s kappa=%s: every x in [1e-6, 0.53] has a common cone; %d subintervals, levels %d to %d; %.0f s"
                      % ("ok" if not bad else "FAIL", gap, kap, tot, min(used), max(used), time.time() - t0), flush=True)
        print("RESULT:", "covered" if ok else "NOT covered")
    if mode == "control":
        # +-0.05 (G1) and +-0.25 (G2) are the shifts of Section 12.5
        for gap, sh in (("G1", Q(1, 20)), ("G2", Q(1, 4))):
            c, s = frame(gap)
            for sg in (1, -1):
                for lo, hi in ((Q(1, 1000), Q(11, 10000)), (Q(1, 50), Q(21, 1000))):
                    p = [Q(t) for t in PCOEF[gap]]
                    p[0] += sg * sh
                    Ec = [2 * c] + [rat(t) for t in p]
                    tot, used, bad = cover(Ec, c, s, lo, hi, depth=7)
                    ok &= bool(bad)
                    print("[%s] %s with p %+g on [%s, %s]: refused = %s (accepted subintervals %d)" % (
                        "ok" if bad else "FAIL", gap, float(sg * sh), float(lo), float(hi), bool(bad), tot), flush=True)
        print("RESULT:", "refused as expected" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
