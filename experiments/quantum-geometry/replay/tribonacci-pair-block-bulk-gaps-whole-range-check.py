#!/usr/bin/env python3
"""Independent certificate for the first pairing-block bulk gap of the Tribonacci hopping chain on the whole
range 0 < rho <= 1/2.

Model: zero on-site energy, hoppings (t_A, t_B, t_C) = (rho^2, rho, 1) along the hull of sigma: A -> AB, B -> AC, C -> A.
Transfer step over a bond with hopping t at energy E: (u, w) -> ((E u - w)/t, t u).

Claim checked. Put
    E_c(rho) = -rho - rho^2/4 - 29/50 rho^3 + 19/100 rho^4,          E = E_c(rho) + rho^2 h,
    a = -rho + 16/5 rho^2 - 7 rho^3 + 5 rho^4,
    b = -rho + 17/20 rho^2 - 11/10 rho^3 + 19/25 rho^4 + 6/5 rho^2 h,
    v = (1, a), w = (-1, -b), K = cone(v, w).
For every 0 < rho <= 1/2 and |h| <= 1/25, and for the three words W = sigma^6(X), X = A, B, C, with transfer matrix M:
    det(v, w) = a - b > 0, and det(Mv, w), det(v, Mv), det(Mw, w), det(v, Mw) are nonzero with one common sign.
Then Mv and Mw both lie in the interior of K (or both in the interior of -K), so M K is inside int K up to sign.

Method.
  * each determinant is computed as an exact polynomial in (rho, h), monomial basis, by pushing v and w through the
    word letter by letter with the scaled step (u, w) -> (E u - w, t^2 u), which is t > 0 times the transfer step
    (the companion certificate builds homogeneous forms by the block recursion instead);
  * the largest power of rho dividing the polynomial is removed (rho > 0, the sign is not changed);
  * test 1 (whole range): on a rectangle the polynomial is written in the tensor Bernstein basis,
        D = sum_{k,l} T_kl s^k (1-s)^(n-k) u^l (1-u)^(m-l),   rho = r0 + (r1-r0) s,  h = h0 + (h1-h0) u;
    if all T_kl are nonzero with one sign, D has that sign on the closed rectangle.  The T_kl are obtained from the
    monomial coefficients by the substitution s = t/(1+t): sum_k T_k t^k = (1+t)^n q(t/(1+t)), done as
    reverse -> shift by one -> reverse, first in s and then in u.  Otherwise the rectangle is bisected;
  * test 2 (a different algorithm, also on the whole range): the polynomial is re-expanded exactly at the centre of a
    box, D = sum c_ij x^i y^j, and the box is accepted when |c_00| > sum_{(i,j) != (0,0)} |c_ij| d_r^i d_h^j; then D
    has the sign of c_00 on the closed box.  Otherwise the box is bisected.
All arithmetic is exact (flint.fmpq, flint.fmpq_poly); nothing is rounded.
Controls: a strip ten times wider must not be certified by either test, and the pointwise criterion must fail on part
of a grid in h.  The last line is "RESULT: as stated" or "RESULT: FAILED"; the exit status is nonzero on failure.
About one to three minutes.  Nothing is read or written, no subprocess, no network.
"""
import sys, time, random
from fractions import Fraction
from math import comb
from flint import fmpq, fmpq_poly


def Q(a, b=1):
    return fmpq(a, b)


ZERO = fmpq_poly([0])
ONE = fmpq_poly([1])
R2 = fmpq_poly([0, 0, 1])
E0 = fmpq_poly([0, -1, Q(-1, 4), Q(-29, 50), Q(19, 100)])
ACONE = fmpq_poly([0, -1, Q(16, 5), -7, 5])
B0 = fmpq_poly([0, -1, Q(17, 20), Q(-11, 10), Q(19, 25)])
B1 = fmpq_poly([0, 0, Q(6, 5)])
TSQ = {"A": R2 * R2, "B": R2, "C": ONE}          # t^2
SUB = {"A": "AB", "B": "AC", "C": "A"}
HMAX = Q(1, 25)


def word(x, n):
    w = x
    for _ in range(n):
        w = "".join(SUB[c] for c in w)
    return w


# ---- polynomials in h whose coefficients are polynomials in rho: lists of fmpq_poly
def hadd(p, q, sign=1):
    n = max(len(p), len(q))
    out = []
    for i in range(n):
        x = p[i] if i < len(p) else ZERO
        y = q[i] if i < len(q) else ZERO
        out.append(x + y if sign > 0 else x - y)
    return out


def hmul(p, q):
    out = [ZERO] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i + j] = out[i + j] + x * y
    return out


def times_energy(u):                      # (E0 + rho^2 h) u
    out = [x * E0 for x in u] + [ZERO]
    for i, x in enumerate(u):
        out[i + 1] = out[i + 1] + x * R2
    return out


def push(vec, wd):
    u, w = vec
    for c in wd:
        u, w = hadd(times_energy(u), w, -1), [x * TSQ[c] for x in u]
    return u, w


def trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == ZERO:
        p.pop()
    return p


def valuation(p):
    best = None
    for c in p:
        cs = c.coeffs()
        for i, z in enumerate(cs):
            if z != 0:
                best = i if best is None else min(best, i)
                break
    return best


def drop_rho_power(p):
    k = valuation(p)
    return [fmpq_poly(c.coeffs()[k:]) if c != ZERO else ZERO for c in p], k


def determinants(x, n):
    wd = word(x, n)
    v = ([ONE], [ACONE])
    w = ([-ONE], [-B0, -B1])
    mv, mw = push(v, wd), push(w, wd)

    def det(p, q):
        return trim(hadd(hmul(p[0], q[1]), hmul(p[1], q[0]), -1))
    return [det(mv, w), det(v, mv), det(mw, w), det(v, mw)]


# ---- evaluation at a point, and the direct numerical computation used to test the polynomials
def value(D, rho, h):
    tot = Q(0)
    hp = Q(1)
    for c in D:
        tot += c(rho) * hp
        hp *= h
    return tot


def direct(x, n, rho, h):
    """the four determinants from exact fractions, unscaled transfer steps, no polynomial"""
    F = Fraction
    E = -rho - rho**2 / 4 - F(29, 50) * rho**3 + F(19, 100) * rho**4 + rho**2 * h
    a = -rho + F(16, 5) * rho**2 - 7 * rho**3 + 5 * rho**4
    b = -rho + F(17, 20) * rho**2 - F(11, 10) * rho**3 + F(19, 25) * rho**4 + F(6, 5) * rho**2 * h
    t = {"A": rho * rho, "B": rho, "C": F(1)}
    wd = word(x, n)

    def run(p):
        u, w = p
        for c in wd:
            u, w = (E * u - w) / t[c], t[c] * u
        return u, w
    v, w = (F(1), a), (F(-1), -b)
    mv, mw = run(v), run(w)
    d = lambda p, q: p[0] * q[1] - p[1] * q[0]
    scale = F(1)
    for c in wd:
        scale *= t[c]
    return [scale * z for z in (d(mv, w), d(v, mv), d(mw, w), d(v, mw))], a - b


# ---- the box test
def box_sign(D, box):
    """(sign, bx, by): sign of D on the closed box if certified, else 0; bx, by are the pure-x and pure-y parts of the bound"""
    r0, r1, h0, h1 = box
    rc, hc, dr, dh = (r0 + r1) / 2, (h0 + h1) / 2, (r1 - r0) / 2, (h1 - h0) / 2
    shift = fmpq_poly([rc, 1])
    q = [p(shift) for p in D]
    if hc != 0:
        n = len(q)
        s = []
        for j in range(n):
            acc = ZERO
            hp = Q(1)
            for m in range(j, n):
                acc = acc + q[m] * (hp * comb(m, j))
                hp *= hc
            s.append(acc)
        q = s
    c00 = q[0][0]
    tot = bx = by = Q(0)
    yp = Q(1)
    for j, p in enumerate(q):
        xp = Q(1)
        for i, c in enumerate(p.coeffs()):
            if c != 0 and (i or j):
                term = abs(c) * xp * yp
                tot += term
                if j == 0:
                    bx += term
                elif i == 0:
                    by += term
            xp *= dr
        yp *= dh
    if abs(c00) > tot:
        return (1 if c00 > 0 else -1), bx, by
    return 0, bx, by


def mobius(coeffs, n):
    """coefficients T_0..T_n with sum_k T_k t^k = (1+t)^n q(t/(1+t)), q = sum coeffs[i] s^i, deg q <= n"""
    c = list(coeffs) + [Q(0)] * (n + 1 - len(coeffs))
    assert len(c) == n + 1
    g = fmpq_poly(c[::-1])(fmpq_poly([1, 1]))        # (z^n q(1/z)) at z -> 1 + z
    gc = g.coeffs()
    gc = gc + [Q(0)] * (n + 1 - len(gc))
    return gc[::-1]


def bernstein_sign(D, box):
    """(sign, bx, by): the common strict sign of all tensor Bernstein coefficients of D on the rectangle, else 0"""
    r0, r1, h0, h1 = box
    aff = fmpq_poly([r0, r1 - r0])
    q = [p(aff) for p in D]                          # rho = r0 + (r1-r0) s
    m = len(q) - 1
    dh = h1 - h0
    qq = []                                          # h = h0 + (h1-h0) u
    for j in range(m + 1):
        acc = ZERO
        hp = Q(1)
        for mm in range(j, m + 1):
            acc = acc + q[mm] * (hp * comb(mm, j))
            hp *= h0
        qq.append(acc * dh**j)
    n = max(p.degree() for p in qq)
    rows = [mobius(p.coeffs(), n) for p in qq]       # rows[j][k]
    sign = 0
    for k in range(n + 1):
        col = mobius([rows[j][k] for j in range(m + 1)], m)
        for z in col:
            t = 1 if z > 0 else (-1 if z < 0 else 0)
            if t == 0 or (sign and t != sign):
                return 0, Q(1), Q(0)                 # refine in rho first
            sign = t
    return sign, Q(0), Q(0)



def certify(polys, box, maxdepth, log=None, test=None, every=20):
    """polys: list of (name, [D...], need) where the D of one entry must be nonzero with one common sign on every box
    (need = +1 forces that sign).  Returns (number of accepted boxes, list of rejected boxes, total rho-length x h-length)."""
    stack = [(box, 0)]
    good, bad, area = 0, [], Q(0)
    t0 = time.time()
    while stack:
        bx_, d = stack.pop()
        fail = None
        for name, Ds, need in polys:
            signs = []
            for D in Ds:
                s, bx, by = (test or box_sign)(D, bx_)
                if s == 0:
                    fail = (bx, by)
                    break
                signs.append(s)
            if fail is None and (len(set(signs)) != 1 or (need and signs[0] != need)):
                fail = (Q(1), Q(0)) if d % 2 == 0 else (Q(0), Q(1))      # signs disagree: must be refined (or it is false)
            if fail is not None:
                break
        r0, r1, h0, h1 = bx_
        if fail is None:
            good += 1
            area += (r1 - r0) * (h1 - h0)
            if log and good % every == 0:
                print("   ... %d boxes accepted, %d waiting, %.0f s" % (good, len(stack), time.time() - t0), flush=True)
            continue
        if d >= maxdepth:
            bad.append(bx_)
            continue
        if fail[0] >= fail[1]:
            m = (r0 + r1) / 2
            stack += [((m, r1, h0, h1), d + 1), ((r0, m, h0, h1), d + 1)]
        else:
            m = (h0 + h1) / 2
            stack += [((r0, r1, m, h1), d + 1), ((r0, r1, h0, m), d + 1)]
    return good, bad, area


def pointwise(P, rho, h):
    """True if the criterion holds at the point (exact)"""
    if not (ACONE(rho) - B0(rho) - B1(rho) * h > 0):
        return False
    for x in "ABC":
        vals = [value(D, rho, h) for D in P[x]]
        if any(z == 0 for z in vals) or len({z > 0 for z in vals}) != 1:
            return False
    return True


if __name__ == "__main__":
    t0 = time.time()
    ok = True

    def report(name, cond, extra=""):
        global ok
        ok = ok and bool(cond)
        print(("PASS " if cond else "FAIL ") + name + ((" " + extra) if extra else "") + "  (%.0f s)" % (time.time() - t0), flush=True)

    N = 6
    print("block lengths:", [len(word(x, N)) for x in "ABC"], flush=True)
    RAW = {x: determinants(x, N) for x in "ABC"}
    P, pw = {}, {}
    for x in "ABC":
        P[x], pw[x] = [], []
        for D in RAW[x]:
            Dn, k = drop_rho_power(D)
            P[x].append(Dn)
            pw[x].append(k)
    print("powers of rho removed:", pw, " degrees in h:", {x: [len(D) - 1 for D in P[x]] for x in "ABC"},
          " degrees in rho:", {x: [max(c.degree() for c in D) for D in P[x]] for x in "ABC"}, flush=True)

    # 0. the polynomials equal a direct exact computation at random points (also at very small rho and on the strip edges)
    rnd = random.Random(20261227)
    same = cnt = 0
    for trial in range(12):
        num = rnd.randint(1, 499)
        rho = [Fraction(num, 1000), Fraction(1, 10**6 + rnd.randint(0, 99)), Fraction(1, 2)][trial % 3]
        h = [Fraction(rnd.randint(-40, 40), 1000), Fraction(1, 25), Fraction(-1, 25)][(trial // 3) % 3]
        x = "ABC"[trial % 3]
        dd, amb = direct(x, N, rho, h)
        fr = Q(rho.numerator, rho.denominator)
        fh = Q(h.numerator, h.denominator)
        mine = [value(D, fr, fh) for D in RAW[x]]
        cnt += 1
        same += all(Q(z.numerator, z.denominator) == m for z, m in zip(dd, mine)) and (
            Q(amb.numerator, amb.denominator) == ACONE(fr) - B0(fr) - B1(fr) * fh)
    report("the polynomials equal the direct letter-by-letter computation at %d rational points" % cnt, same == cnt)

    # 1. the certificate: 0 <= rho <= 1/2 (closed at 0 after removing the power of rho), |h| <= 1/25
    AMB = [fmpq_poly([Q(47, 20), Q(-59, 10), Q(106, 25)]), fmpq_poly([Q(-6, 5)])]      # (a - b)/rho^2
    chk = all(ACONE(r) - B0(r) - B1(r) * h == r * r * value(AMB, r, h) for r in (Q(1, 3), Q(2, 7)) for h in (Q(1, 9), Q(-1, 30)))
    report("(a - b)/rho^2 = 47/20 - 59/10 rho + 106/25 rho^2 - 6/5 h", chk)
    polys = [("a-b", [AMB], 1)] + [(x, P[x], 0) for x in "CBA"]
    BOX = (Q(0), Q(1, 2), -HMAX, HMAX)
    good, bad, area = certify(polys, BOX, 12, log=True, test=bernstein_sign, every=1)
    report("test 1 (Bernstein): cone criterion for sigma^6(A), sigma^6(B), sigma^6(C) on 0 < rho <= 1/2, |h| <= 1/25",
           not bad and area == Q(1, 2) * 2 * HMAX, "[%d rectangles accepted, %d rejected, areas add up exactly: %s]" % (good, len(bad), area == Q(1, 2) * 2 * HMAX))
    good, bad, area = certify(polys, BOX, 60, log=True, every=10)
    report("test 2 (expansion at the centre): the same statement on the whole range",
           not bad and area == Q(1, 2) * 2 * HMAX, "[%d boxes accepted, %d rejected, areas add up exactly: %s]" % (good, len(bad), area == Q(1, 2) * 2 * HMAX))

    # 2. controls
    # 2a. pointwise scan: where does the criterion hold along h at fixed rho?  It must hold on |h| <= 1/25 and fail somewhere.
    for rho in (Q(1, 2), Q(1, 4), Q(1, 100)):
        hold = [k for k in range(-60, 61) if pointwise(P, rho, Q(k, 100))]
        runs, start = [], None
        for k in range(-60, 62):
            if k in hold and start is None:
                start = k
            if k not in hold and start is not None:
                runs.append((start, k - 1))
                start = None
        report("control: at rho = %s, on the grid h = k/100 (|k| <= 60), the criterion holds exactly for k in %s" % (rho, runs),
               all(k in hold for k in range(-4, 5)) and len(hold) < 121)
    # 2b. a strip ten times wider contains points where the criterion fails, so the box test must not certify it
    g2, b2, _ = certify(polys, (Q(1, 4), Q(1, 2), Q(-2, 5), Q(2, 5)), 5, test=bernstein_sign)
    g3, b3, _ = certify(polys, (Q(31, 64), Q(1, 2), Q(-2, 5), Q(2, 5)), 6)
    report("control: test 1 does not certify 1/4 <= rho <= 1/2, |h| <= 2/5", len(b2) > 0, "[%d accepted, %d rejected at depth 5]" % (g2, len(b2)))
    report("control: test 2 does not certify 31/64 <= rho <= 1/2, |h| <= 2/5", len(b3) > 0, "[%d accepted, %d rejected at depth 6]" % (g3, len(b3)))
    print("RESULT: " + ("as stated" if ok else "FAILED"))
    if not ok:
        sys.exit(1)
