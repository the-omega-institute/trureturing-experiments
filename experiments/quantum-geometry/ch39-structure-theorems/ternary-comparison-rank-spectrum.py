#!/usr/bin/env python3
"""Finite exact checks for the feature ranks of ternary comparison structures.

Every number is an integer or a Fraction.  Sample points are rational points of
the unit quaternions and of the unit circle, drawn from a generator with a fixed
seed.  The statements and the proofs are in ternary-comparison-rank-spectrum.md.

Run: python3 experiments/quantum-geometry/ch39-structure-theorems/ternary-comparison-rank-spectrum.py
"""
import random
import sys
from fractions import Fraction as F
from itertools import product

CHECKS = 0
FAILURES = 0
RND = random.Random(20261223)
HALF = F(1, 2)


def check(label, got, expected):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + label)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected))


class Bad(list):
    """Collects the first few exceptions to a statement; [] means none."""

    def test(self, ok, case):
        if not ok and len(self) < 3:
            self.append(case)


# --------------------------------------------------------------------------
# Exact linear algebra
# --------------------------------------------------------------------------

def rank(rows):
    a = [list(map(F, r)) for r in rows]
    if not a:
        return 0
    r = 0
    for c in range(len(a[0])):
        p = next((i for i in range(r, len(a)) if a[i][c] != 0), None)
        if p is None:
            continue
        a[r], a[p] = a[p], a[r]
        for i in range(r + 1, len(a)):
            if a[i][c] != 0:
                q = a[i][c] / a[r][c]
                a[i] = [x - q * y for x, y in zip(a[i], a[r])]
        r += 1
        if r == len(a):
            break
    return r


def det(rows):
    a = [list(map(F, r)) for r in rows]
    d = F(1)
    for c in range(len(a)):
        p = next((i for i in range(c, len(a)) if a[i][c] != 0), None)
        if p is None:
            return F(0)
        if p != c:
            a[c], a[p] = a[p], a[c]
            d = -d
        d *= a[c][c]
        for i in range(c + 1, len(a)):
            q = a[i][c] / a[c][c]
            if q:
                a[i] = [x - q * y for x, y in zip(a[i], a[c])]
    return d


# --------------------------------------------------------------------------
# Quaternions, the circle, rational sample points
# --------------------------------------------------------------------------

def qm(a, b):
    return (a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
            a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
            a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
            a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0])


def qc(a):
    return (a[0], -a[1], -a[2], -a[3])


def neg(a):
    return tuple(-t for t in a)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def tri(a, b, c):
    """The transfer a b^{-1} c of unit quaternions."""
    return qm(qm(a, qc(b)), c)


def sphere_point(d):
    """A rational point of S^d by inverse stereographic projection."""
    u = [F(RND.randint(-6, 6), RND.randint(1, 5)) for _ in range(d)]
    s = sum(t * t for t in u)
    return ((1 - s) / (1 + s),) + tuple(2 * t / (1 + s) for t in u)


def rq():
    return sphere_point(3)


def rc():
    return sphere_point(1)


def cm(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cc(a):
    return (a[0], -a[1])


def cpow(a, n):
    r = (F(1), F(0))
    for _ in range(n):
        r = cm(r, a)
    return r


ONE, I, J, K = [tuple(F(int(i == k)) for i in range(4)) for k in range(4)]
UNIT, MINUS = (F(1), F(0)), (F(-1), F(0))


# --------------------------------------------------------------------------
# 1. The arithmetic of the spectrum
# --------------------------------------------------------------------------

def check_arithmetic():
    size = 400
    selfconj = [(d * d, "self%d" % d) for d in range(2, 20)]
    pairs = [(2 * d * d, "pair%d" % d) for d in range(1, 15)]
    com = [s % 2 == 0 for s in range(size)]
    non = [False] * size
    for s in range(size):
        for v, name in selfconj + pairs[1:]:
            if v <= s and (com[s - v] or non[s - v]):
                non[s] = True
        if s >= 2 and non[s - 2]:
            non[s] = True
    check("ranks n <= 400 of commutative structures are the odd numbers",
          [s + 1 for s in range(size) if com[s]], list(range(1, size + 1, 2)))
    check("ranks n <= 400 of noncommutative structures are 5, 7 and all n >= 9",
          [s + 1 for s in range(size) if non[s]], [5, 7] + list(range(9, size + 1)))

    parts = sorted(selfconj + pairs)

    def decompositions(total):
        out = []

        def go(i, left, acc):
            if left == 0:
                if any(t != "pair1" for t in acc):
                    out.append(tuple(sorted(acc)))
                return
            for k in range(i, len(parts)):
                if parts[k][0] <= left:
                    go(k, left - parts[k][0], acc + [parts[k][1]])
        go(0, total, [])
        return sorted(out)

    expected = {4: [], 5: [("self2",)], 6: [], 7: [("pair1", "self2")], 8: [],
                9: [("pair1", "pair1", "self2"), ("pair2",), ("self2", "self2")],
                10: [("self3",)]}
    for n in range(4, 11):
        check("noncommutative decompositions of n - 1 for n = %d" % n,
              decompositions(n - 1), expected[n])


# --------------------------------------------------------------------------
# 2. The models: a group Sp(1)^a x U(1)^b and a class function f
# --------------------------------------------------------------------------

def gmul(a, b):
    return (tuple(qm(x, y) for x, y in zip(a[0], b[0])),
            tuple(cm(x, y) for x, y in zip(a[1], b[1])))


def ginv(a):
    return (tuple(qc(x) for x in a[0]), tuple(cc(x) for x in a[1]))


def grand(nq, nc):
    return (tuple(rq() for _ in range(nq)), tuple(rc() for _ in range(nc)))


def check_model(name, nq, nc, f, n, zero=None, kernel=()):
    """Exact Gram rank on n + 6 points; axioms on 12 random quadruples."""
    def kap(x, y):
        return f(gmul(ginv(y), x))

    pts = [grand(nq, nc) for _ in range(n + 6)]
    check("%s: Gram rank on %d points" % (name, n + 6),
          rank([[kap(x, y) for y in pts] for x in pts]), n)
    e = ((ONE,) * nq, (UNIT,) * nc)
    bad = Bad()
    bad.test(f(e) == 1, "f(1)")
    for g in kernel:
        bad.test(f(g) == 1, ("kernel", g))
    if zero is not None:
        bad.test(f(zero) == 0, "zero")
    for _ in range(12):
        x, y, u, v = [grand(nq, nc) for _ in range(4)]
        r, s = gmul(ginv(u), v), gmul(u, ginv(v))
        k = kap(x, y)
        bad.test(kap(gmul(x, r), gmul(y, r)) == k, "right transfer")
        bad.test(kap(gmul(s, x), gmul(s, y)) == k, "left transfer")
        bad.test(kap(y, x) == k and 0 <= k < 1, "symmetry and range")
    check("%s: symmetry, invariance, range%s on samples"
          % (name, "" if zero is None else ", value 0"), bad, [])


def spin(q, m):
    """chi_m(q)/m for the irreducible representation of SU(2) of dimension m."""
    a, b = F(1), 2 * q[0]                      # U_0, U_1 at Re q
    for _ in range(m - 1):
        a, b = b, 2 * q[0] * b - a
    return a / m


def check_models():
    minus = neg(ONE)
    for k in range(5):
        w1, v = (HALF, F(0)) if k == 0 else (F(1, 4), F(1, 4 * k))
        check_model("SU(2) x T^%d" % k, 1, k,
                    lambda g: HALF + w1 * g[0][0][0] + v * sum(c[0] for c in g[1]),
                    5 + 2 * k, ((minus,), (MINUS,) * k))
    for k in range(5):
        w0, w1, v = (F(1, 4), F(3, 4), F(0)) if k == 0 else (F(3, 8), F(3, 8), F(1, 4 * k))
        check_model("SO(3) x T^%d" % k, 1, k,
                    lambda g: w0 + w1 * spin(g[0][0], 3) + v * sum(c[0] for c in g[1]),
                    10 + 2 * k, ((I,), (MINUS,) * k), [((minus,), (UNIT,) * k)])
    for k in range(1, 6):
        check_model("T^%d" % k, 0, k,
                    lambda g: HALF + F(1, 2 * k) * sum(c[0] for c in g[1]),
                    1 + 2 * k, ((), (MINUS,) * k))
    check_model("U(2) with 1/2 + Re tr/4", 1, 1,
                lambda g: HALF + HALF * g[0][0][0] * g[1][0][0],
                9, ((minus,), (UNIT,)), [((minus,), (MINUS,))])
    check_model("SU(2)^2 with weights 1/3, 1/6", 2, 0,
                lambda g: HALF + F(1, 3) * g[0][0][0] + F(1, 6) * g[0][1][0],
                9, ((minus, minus), ()))
    check_model("SU(2) x S^1 with characters 1 and 3", 1, 1,
                lambda g: HALF + F(1, 4) * g[0][0][0] + F(1, 8) * g[1][0][0]
                + F(1, 8) * cpow(g[1][0], 3)[0], 9, ((minus,), (MINUS,)))
    # 60 cos t + 25 cos 2t = 2(5 cos t + 3)^2 - 43, so the minimum is -43 at cos t = -3/5
    check_model("SU(2) x S^1 with characters 1 and 2", 1, 1,
                lambda g: (143 + 100 * g[0][0][0] + 60 * g[1][0][0]
                           + 25 * cpow(g[1][0], 2)[0]) / F(328),
                9, ((minus,), ((F(-3, 5), F(4, 5)),)))
    bad = Bad()
    for _ in range(50):
        c = rc()
        bad.test(60 * c[0] + 25 * cpow(c, 2)[0] == 2 * (5 * c[0] + 3) ** 2 - 43, c)
    check("60 cos t + 25 cos 2t = 2(5 cos t + 3)^2 - 43 on samples", bad, [])
    bad = Bad()
    for _ in range(30):
        x, y = rq(), rq()
        g = qm(qc(y), x)
        bad.test(F(1, 4) + F(3, 4) * spin(g, 3) == dot(x, y) ** 2, (x, y))
    check("1/4 + (3/4) chi_3/3 is <x,y>^2 on samples", bad, [])
    # the rank formula with more irreducible representations of SU(2)
    for dims in [(1, 2, 3), (1, 2, 4), (1, 2, 3, 4)]:
        pts = [rq() for _ in range(sum(d * d for d in dims) + 3)]
        gram = [[sum(spin(qm(qc(y), x), d) for d in dims) / len(dims) for y in pts] for x in pts]
        check("SU(2) with irreducibles of dimensions %s: rank is the sum of squares" % (dims,),
              rank(gram), sum(d * d for d in dims))
    # an added constant does not change the rank (Corollary 3)
    pts = [rq() for _ in range(11)]
    for c in (F(1, 5), F(9, 10)):
        gram = [[c + (1 - c) * (1 + dot(x, y)) / 2 for y in pts] for x in pts]
        check("c + (1-c)(1+<x,y>)/2 with c = %s has rank 5" % c, rank(gram), 5)


# --------------------------------------------------------------------------
# 3. Chain connectedness is needed
# --------------------------------------------------------------------------

def check_finite_groups():
    perms = [p for p in product(range(3), repeat=3) if len(set(p)) == 3]

    def pm(a, b):
        return tuple(a[b[i]] for i in range(3))

    def pinv(a):
        return tuple(a.index(i) for i in range(3))

    def fix(a):
        return sum(a[i] == i for i in range(3))

    def sign(a):
        return 1 if fix(a) in (0, 3) else -1

    cos3 = [F(1), -HALF, -HALF]
    prod = [(p, z) for p in perms for z in range(3)]
    cases = [
        ("S_3", perms, pm, pinv,
         lambda a: HALF + F(1, 4) * sign(a) + F(1, 4) * F(fix(a) - 1, 2), 6),
        ("S_3 x Z/3", prod, lambda a, b: (pm(a[0], b[0]), (a[1] + b[1]) % 3),
         lambda a: (pinv(a[0]), -a[1] % 3),
         lambda a: HALF + F(1, 8) * sign(a[0]) + F(1, 4) * F(fix(a[0]) - 1, 2)
         + F(1, 8) * cos3[a[1]], 8)]
    for name, els, mul, inv, f, n in cases:
        def kap(x, y):
            return f(mul(inv(y), x))
        check("%s: Gram rank" % name, rank([[kap(x, y) for y in els] for x in els]), n)
        bad = Bad()
        for x in els:
            for y in els:
                k = kap(x, y)
                bad.test(0 <= k <= 1 and (k == 1) == (x == y) and k == kap(y, x), (x, y))
                for u in els:
                    bad.test(kap(mul(u, x), mul(u, y)) == k == kap(mul(x, u), mul(y, u)),
                             (x, y, u))
        check("%s: reading axioms except positivity, all pairs and translations" % name, bad, [])
        bad = Bad()
        for x in els:
            for y in els:
                bad.test(mul(mul(x, inv(y)), y) == x and mul(mul(x, inv(x)), y) == y, (x, y))
        check("%s: cancellation laws, all pairs" % name, bad, [])
        check("%s: noncommutative" % name,
              any(mul(x, y) != mul(y, x) for x in els for y in els), True)


# --------------------------------------------------------------------------
# 4. Identities used in the proof of Theorem 4
# --------------------------------------------------------------------------

def check_proof_identities():
    bad = Bad()
    for _ in range(200):
        g = rq()
        row = [qm(qc(b), g)[3] for b in (ONE, I, J)]
        x = ONE if row[0] == row[1] == 0 else (row[1], -row[0], F(0), F(0))
        y, s = qm(qc(x), g), dot(x, x)
        bad.test(s > 0 and x[3] == 0 and y[3] == 0 and dot(y, y) == s
                 and tuple(t / s for t in qm(x, y)) == g, g)
    check("Step 7: g = x y with x, y without k-component, 200 unit quaternions", bad, [])

    bad = Bad()
    for _ in range(100):
        u, a, b, c = rq(), rq(), rq(), rq()

        def s(q):
            return neg(qm(qm(u, qc(q)), u))
        t = dot(u, a)
        bad.test(s(a) == tuple(p - 2 * t * q for p, q in zip(a, u)), "reflection")
        bad.test(s(tri(a, b, c)) == tri(s(c), s(b), s(a)), "reverses the transfer")
    check("q -> -u q* u is the reflection in the hyperplane orthogonal to u and reverses the transfer",
          bad, [])

    bad = Bad()
    base = (ONE, I, J, K)
    for _ in range(40):
        b = tuple(F(RND.randint(-4, 4), 9) for _ in range(4))
        m = [[F(0)] * 9 for _ in range(9)]
        m[0][0] = HALF
        for s in range(4):
            m[1 + s][1 + s] = m[5 + s][5 + s] = F(2)
            for t in range(4):
                m[1 + s][5 + t] = m[5 + t][1 + s] = 4 * dot(qm(b, base[t]), base[s])
        bad.test(det(m) == HALF * (4 - 16 * dot(b, b)) ** 4, b)
    check("Step 8: Gram determinant of the nine vectors is (4-16|b|^2)^4/2, 40 rational b", bad, [])

    bad = Bad()
    count = {1: 0, -1: 0}
    for t in range(200):
        p, q, x, y, z = [rq() for _ in range(5)]
        sign = 1 if t % 2 else -1

        def f(v):
            return qm(qm(p, v if sign == 1 else qc(v)), q)
        image = f(tri(x, y, z))
        keeps = image == tri(f(x), f(y), f(z))
        turns = image == tri(f(z), f(y), f(x))
        bad.test(det([f(v) for v in base]) == sign, "determinant")
        bad.test((keeps, turns) == ((True, False) if sign == 1 else (False, True)), (p, q, x, y, z))
        count[sign] += 1
    check("isometries of S^3: determinant 1 preserves the transfer and -1 reverses it, %d + %d samples"
          % (count[1], count[-1]), bad, [])


def moving_dimension(copy, points):
    """dim span{phi(h) - phi(1)} over all products h of at most three points of the copy."""
    gens = [copy(x) for x in points]
    one = tuple(ONE for _ in gens[0])
    layer, words = [one], []
    for _ in range(3):
        layer = [tuple(qm(a, b) for a, b in zip(w, g)) for w in layer for g in gens]
        words += layer
    return rank([[s - t for p, q in zip(h, one) for s, t in zip(p, q)] for h in words])


def check_moving_part():
    """The space W_1 of Step 5 for the two copies x -> (x, x), x -> (x, x*) in Sp(1)^2."""
    s2 = [sphere_point(2) + (F(0),) for _ in range(5)]
    s3 = [rq() for _ in range(5)]
    bad = Bad()
    for x in s2:
        bad.test(qc(x) == qm(qm(neg(K), x), K), x)
    check("x* = k^-1 x k when x has no k-component", bad, [])

    def diag(x):
        return (x, x)

    def twist(x):
        return (x, qc(x))
    check("dim W_1 for the copies (x, x) and (x, x*) of the 2-sphere without k-component",
          (moving_dimension(diag, s2), moving_dimension(twist, s2)), (4, 4))
    check("dim W_1 for the copies (x, x) and (x, x*) of the 3-sphere",
          (moving_dimension(diag, s3), moving_dimension(twist, s3)), (4, 8))


# --------------------------------------------------------------------------
# 5. Sharpness
# --------------------------------------------------------------------------

def check_sharpness():
    w1, w2 = F(1, 3), F(1, 6)

    def kap(a, b):
        return HALF + w1 * dot(a[0], b[0]) + w2 * dot(a[1], b[1])

    def tri2(a, b, c):
        return tuple(tri(p, q, r) for p, q, r in zip(a, b, c))

    def twist(x):
        return (x, qc(x))

    def diag(x):
        return (x, x)

    bad, bad2 = Bad(), Bad()
    for _ in range(60):
        x, y, z = rq(), rq(), rq()
        for f in (twist, diag):
            bad.test(kap(f(x), f(y)) == (1 + dot(x, y)) / 2, (x, y))
        bad2.test(diag(tri(x, y, z)) == tri2(diag(x), diag(y), diag(z)), (x, y, z))
    check("rank 9: x -> (x, x*) and x -> (x, x) preserve the reading", bad, [])
    check("rank 9: x -> (x, x) preserves the transfer", bad2, [])
    image = twist(tri(I, ONE, J))
    check("rank 9: at (i, 1, j) the twisted copy gives (k, -k)", image, (K, neg(K)))
    check("rank 9: the transfer of its values is (k, k)",
          tri2(twist(I), twist(ONE), twist(J)), (K, K))
    check("rank 9: the reversed transfer of its values is (-k, -k)",
          tri2(twist(J), twist(ONE), twist(I)), (neg(K), neg(K)))

    def layers(a, b):
        return (1 + dot(a[0], b[0])) / 2 if a[1] == b[1] else HALF
    pts = [(rq(), s) for s in (0, 1) for _ in range(9)]
    check("rank 9: the two-layer model Sp(1) x Z/2 has Gram rank 9",
          rank([[layers(a, b) for b in pts] for a in pts]), 9)

    bad = Bad()
    for _ in range(60):
        a, b = rc(), rc()
        c = cm(cc(b), a)[0]
        qa, qb = (a[0], a[1], F(0), F(0)), (b[0], b[1], F(0), F(0))
        bad.test(HALF + c / 2 == (1 + dot(a, b)) / 2, "rank 3")
        bad.test(HALF + F(1, 5) * dot(qa, qb) + F(3, 10) * c == (1 + dot(a, b)) / 2, "rank 7")
    check("circles with reading (1+<x,y>)/2 in U(1), rank 3, and in SU(2) x S^1, rank 7", bad, [])

    # without kappa >= 0
    pts = [rq() for _ in range(10)]
    check("<x,y> on Sp(1) has rank 4", rank([[dot(x, y) for y in pts] for x in pts]), 4)
    bad = Bad()
    for _ in range(60):
        x, y = sphere_point(2), sphere_point(2)       # imaginary units
        # j(x) = (1 + x)/sqrt 2, so <j(x), j(y)> = (1 + <x, y>)/2; j(x) has norm 1
        fx, fy = (F(1),) + x, (F(1),) + y
        bad.test(dot(fx, fy) / 2 == (1 + dot(x, y)) / 2 and dot(fx, fx) == 2, (x, y))
    check("it contains the copy x -> (1+x)/sqrt 2 of the sphere of imaginary units", bad, [])

    def signed(a, b):
        return (a[1] * b[1] + dot(a[0], b[0])) / 2
    pts = [(rq(), s) for s in (1, -1) for _ in range(7)]
    check("(ss'+<q,q'>)/2 on Sp(1) x {1,-1} has rank 5",
          rank([[signed(a, b) for b in pts] for a in pts]), 5)
    check("it takes the value -1, and its layer s = 1 is a proper copy of Sp(1)",
          (signed((ONE, 1), (neg(ONE), -1)), signed((I, 1), (J, 1)), signed((I, 1), (I, 1))),
          (-1, HALF, 1))


def main():
    check_arithmetic()
    check_models()
    check_finite_groups()
    check_proof_identities()
    check_moving_part()
    check_sharpness()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
