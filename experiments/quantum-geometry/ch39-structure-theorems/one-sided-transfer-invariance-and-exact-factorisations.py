#!/usr/bin/env python3
"""Finite checks for one-sided-transfer-invariance-and-exact-factorisations.md.

The note studies ternary comparison structures in which only the left transfers
x -> [u,v,x] preserve the reading kappa.  This program tests, on finite
instances, the computational steps of its proofs and its explicit examples.
The letter at the start of a label names the theorem or section of the note.

  B    the Gram matrix of (1+<x,y>)/2 on 1,-1,i,j,k
  7.2  the splitting psi of the quaternions over F_5 (all of F_5^4)
  D    descent along the six quaternions of norm 5, reduced words, 5-integrality,
       rational rotations as quaternions, the rational rank-5 structure
  7.3  the leading-term rule over (Q, v_5) and one instance of the extension
       lemma over Q(t1,t2,t3) with the Gauss valuation
  7.4  the coset count through lines of P^1(F_5)
  E    the rank-7 and rank-8 examples and the instances for 7 <= r <= 17
  A    the Lie subalgebras of so(4) and so(5) used in the proof of Theorem A
  D3   the rank-3 example on the circle
  D4   the rank-4 example on the 2-sphere

All arithmetic is exact: integers, fractions, residues modulo 5, polynomials
with rational coefficients, and the field Q(sqrt2, sqrt3).  The sign of cos 2
is certified by a rational partial sum of its Taylor series with an explicit
remainder bound.  Sample points come from a generator with a fixed seed.
Standard library only; no input files.

Run from the repository root:
    python3 experiments/quantum-geometry/ch39-structure-theorems/one-sided-transfer-invariance-and-exact-factorisations.py
"""

import random
import sys
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, factorial, gcd

CHECKS = 0
FAILURES = 0
RND = random.Random(20261224)


def check(label, got, expected):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + label)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected))


# --------------------------------------------------------------------------
# Quaternions (w, x, y, z) = w + x i + y j + z k over any commutative ring
# --------------------------------------------------------------------------

def qm(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return (a * e - b * f - c * g - d * h,
            a * f + b * e + c * h - d * g,
            a * g - b * h + c * e + d * f,
            a * h + b * g - c * f + d * e)


def qc(q):
    return (q[0], -q[1], -q[2], -q[3])


def norm(q):
    return sum(t * t for t in q)


def ip(p, q):
    return sum(s * t for s, t in zip(p, q))


def qprod(seq):
    r = (1, 0, 0, 0)
    for s in seq:
        r = qm(r, s)
    return r


def content(q):
    g = 0
    for t in q:
        g = gcd(g, abs(t))
    return g


def prim(q):
    """The primitive integral quaternion on the positive ray of an integral q != 0."""
    g = content(q)
    return tuple(t // g for t in q)


def sign_key(q):
    """q up to sign: the representative whose first nonzero coordinate is positive."""
    for t in q:
        if t != 0:
            return q if t > 0 else tuple(-s for s in q)
    return q


def v5(n):
    n = F(n)
    if n == 0:
        return 10 ** 9
    a, b, k = n.numerator, n.denominator, 0
    while a % 5 == 0:
        a //= 5
        k += 1
    while b % 5 == 0:
        b //= 5
        k -= 1
    return k


def rot(q):
    """Matrix of x -> q x q^{-1} on the pure quaternions, for q != 0 (exact)."""
    n = F(norm(q))
    cols = []
    for e in ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)):
        im = qm(qm(q, e), qc(q))
        cols.append([F(t) / n for t in im[1:]])
    return tuple(tuple(cols[j][i] for j in range(3)) for i in range(3))


def matmul(A, B):
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(len(B)))
                       for j in range(len(B[0]))) for i in range(len(A)))


def transpose(A):
    return tuple(tuple(r) for r in zip(*A))


def trace(A):
    return sum(A[i][i] for i in range(len(A)))


IDENTITY3 = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


# --------------------------------------------------------------------------
# Exact linear algebra over the rationals
# --------------------------------------------------------------------------

def rank(rows):
    a = [[F(t) for t in r] for r in rows]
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
                f = a[i][c] / a[r][c]
                a[i] = [x - f * y for x, y in zip(a[i], a[r])]
        r += 1
        if r == len(a):
            break
    return r


def det(rows):
    a = [[F(t) for t in r] for r in rows]
    n = len(a)
    d = F(1)
    for c in range(n):
        p = next((i for i in range(c, n) if a[i][c] != 0), None)
        if p is None:
            return F(0)
        if p != c:
            a[c], a[p] = a[p], a[c]
            d = -d
        d *= a[c][c]
        for i in range(c + 1, n):
            if a[i][c] != 0:
                f = a[i][c] / a[c][c]
                a[i] = [x - f * y for x, y in zip(a[i], a[c])]
    return d


class Span:
    """Incrementally maintained row-echelon basis of a subspace of Q^n."""

    def __init__(self):
        self.rows = []  # list of (pivot, row)

    def add(self, v):
        v = [F(t) for t in v]
        for piv, r in self.rows:
            if v[piv] != 0:
                f = v[piv] / r[piv]
                v = [x - f * y for x, y in zip(v, r)]
        piv = next((i for i, t in enumerate(v) if t != 0), None)
        if piv is None:
            return False
        self.rows.append((piv, v))
        return True

    def dim(self):
        return len(self.rows)


# --------------------------------------------------------------------------
# Theorem B: the Gram matrix of the round reading on 1, -1, i, j, k
# --------------------------------------------------------------------------

def check_round_gram():
    pts = [(1, 0, 0, 0), (-1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    G = [[F(1 + ip(p, q), 2) for q in pts] for p in pts]
    check("B   Gram matrix of (1+<x,y>)/2 on 1,-1,i,j,k has determinant 1/8", det(G), F(1, 8))
    a = F(3, 4)
    G = [[a + (1 - a) * ip(p, q) for q in pts] for p in pts]
    check("B   for a = 3/4 the Gram matrix of a+(1-a)<x,y> on the same points has rank 5",
          rank(G), 5)


# --------------------------------------------------------------------------
# Section 7.2 (Q4): the splitting psi : H(F_5) -> M_2(F_5)
# --------------------------------------------------------------------------

IOTA = 2  # 2^2 = -1 in F_5


def psi(q, p=5):
    w, x, y, z = q
    return (((w + IOTA * x) % p, (y + IOTA * z) % p),
            ((-y + IOTA * z) % p, (w - IOTA * x) % p))


def mm5(A, B):
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(2)) % 5 for j in range(2))
                 for i in range(2))


def det5(A):
    return (A[0][0] * A[1][1] - A[0][1] * A[1][0]) % 5


def adj5(A):
    return ((A[1][1] % 5, -A[0][1] % 5), (-A[1][0] % 5, A[0][0] % 5))


ZERO2 = ((0, 0), (0, 0))
P1F5 = [(1, 0)] + [(t, 1) for t in range(5)]


def kernel_line(A):
    out = [v for v in P1F5
           if (A[0][0] * v[0] + A[0][1] * v[1]) % 5 == 0 and (A[1][0] * v[0] + A[1][1] * v[1]) % 5 == 0]
    return out[0] if len(out) == 1 else None


def image_line(A):
    """The line spanned by the image of a rank-one matrix, as a point of P^1(F_5)."""
    for col in ((A[0][0], A[1][0]), (A[0][1], A[1][1])):
        if col[0] % 5 or col[1] % 5:
            for v in P1F5:
                if (col[0] * v[1] - col[1] * v[0]) % 5 == 0:
                    return v
    return None


def apply5(A, v):
    return ((A[0][0] * v[0] + A[0][1] * v[1]) % 5, (A[1][0] * v[0] + A[1][1] * v[1]) % 5)


def line_of(v):
    for u in P1F5:
        if (u[0] * v[1] - u[1] * v[0]) % 5 == 0:
            return u
    return None


S5 = [(1, 2, 0, 0), (1, -2, 0, 0), (1, 0, 2, 0), (1, 0, -2, 0), (1, 0, 0, 2), (1, 0, 0, -2)]


def check_splitting():
    basis = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    bad = [(a, b) for a in basis for b in basis if mm5(psi(a), psi(b)) != psi(qm(a, b))]
    check("7.2 psi(e)psi(e') = psi(ee') mod 5 for the 16 pairs of basis quaternions", bad, [])
    allq = list(product(range(5), repeat=4))
    bad = [q for q in allq
           if det5(psi(q)) != norm(q) % 5 or (psi(q)[0][0] + psi(q)[1][1]) % 5 != 2 * q[0] % 5]
    check("7.2 det psi(q) = N(q) and tr psi(q) = 2 Re q for all 625 q in F_5^4", bad, [])
    check("7.2 psi(q) = 0 only for q = 0 in F_5^4 (psi is bijective)",
          [q for q in allq if psi(q) == ZERO2], [(0, 0, 0, 0)])
    check("7.2 psi(q*) = adj psi(q) for all q in F_5^4",
          [q for q in allq if psi(qc(q)) != adj5(psi(q))], [])
    kers = [kernel_line(psi(s)) for s in S5]
    check("D   psi of each norm-5 generator is nonzero with determinant 0",
          [s for s in S5 if psi(s) == ZERO2 or det5(psi(s)) != 0], [])
    check("D   kernels of psi(1+2i), psi(1-2i), psi(1+2j), psi(1-2j), psi(1+2k), psi(1-2k)",
          kers, [(1, 0), (0, 1), (3, 1), (2, 1), (1, 1), (4, 1)])
    check("D   these six kernels are the six points of P^1(F_5)", sorted(kers), sorted(P1F5))


# --------------------------------------------------------------------------
# Theorem D, rank 5: descent, reduced words, 5-integrality, factorisation
# --------------------------------------------------------------------------

STAR = {S5[i]: S5[i ^ 1] for i in range(6)}


def left_factors(alpha):
    return [s for s in S5 if all(t % 5 == 0 for t in qm(qc(s), alpha))]


def descent(alpha):
    """alpha primitive -> (word, beta) with alpha = prod(word) * beta and 5 not dividing N(beta)."""
    word, beta = [], alpha
    while norm(beta) % 5 == 0:
        fs = left_factors(beta)
        if len(fs) != 1:
            return None
        s = fs[0]
        beta = tuple(t // 5 for t in qm(qc(s), beta))
        word.append(s)
    return word, beta


def is_reduced(word):
    return all(word[i + 1] != STAR[word[i]] for i in range(len(word) - 1))


def check_descent():
    bad_count, bad_desc, n5 = [], [], 0
    for a in product(range(-7, 8), repeat=4):
        if a == (0, 0, 0, 0) or content(a) != 1:
            continue
        nf = len(left_factors(a))
        if norm(a) % 5 == 0:
            n5 += 1
            if nf != 1:
                bad_count.append(a)
            d = descent(a)
            if d is None or qm(qprod(d[0]), d[1]) != a or norm(d[1]) % 5 == 0 \
                    or content(d[1]) != 1 or not is_reduced(d[0]):
                bad_desc.append(a)
        elif nf != 0:
            bad_count.append(a)
    check("D   primitive alpha with |coordinates| <= 7: exactly one s in S_5 with s* alpha = 0 mod 5 "
          "when 5 | N(alpha), none otherwise (%d with 5 | N)" % n5, bad_count, [])
    check("D   descent writes each such alpha as (reduced word) * beta, beta primitive, 5 not dividing N(beta)",
          bad_desc, [])

    words, allw = [[]], []
    for L in range(1, 6):
        words = [w + [s] for w in words for s in S5 if not (w and s == STAR[w[-1]])]
        allw += words
    keys, bad = set(), []
    for w in allw:
        om = qprod(w)
        if content(om) != 1 or norm(om) != 5 ** len(w):
            bad.append(w)
        keys.add(sign_key(om))
    check("D   all %d reduced words of length 1..5 are primitive of norm 5^L" % len(allw), bad, [])
    check("D   they give %d pairwise distinct rotations, none of them the identity" % len(allw),
          (len(keys), (1, 0, 0, 0) in keys), (len(allw), False))

    bad = []
    for a in product(range(-5, 6), repeat=4):
        if a == (0, 0, 0, 0) or content(a) != 1:
            continue
        integral = all(v5(t) >= 0 for row in rot(a) for t in row)
        if integral != (norm(a) % 5 != 0):
            bad.append(a)
    check("D   primitive alpha with |coordinates| <= 5: [alpha] is 5-integral iff 5 does not divide N(alpha)",
          bad, [])

    bad, count, halfturns = [], 0, 0
    for trial in range(300):
        n = tuple(F(RND.randint(-9, 9), RND.randint(1, 6)) for _ in range(3))
        if trial % 3 == 0:
            u = tuple(F(RND.randint(-9, 9), RND.randint(1, 6)) for _ in range(3))
            m = (n[1] * u[2] - n[2] * u[1], n[2] * u[0] - n[0] * u[2], n[0] * u[1] - n[1] * u[0])
        else:
            m = tuple(F(RND.randint(-9, 9), RND.randint(1, 6)) for _ in range(3))
        if ip(n, n) == 0 or ip(m, m) == 0:
            continue
        count += 1
        refl = lambda v: tuple(tuple((1 if i == j else 0) - 2 * v[i] * v[j] / ip(v, v)
                                     for j in range(3)) for i in range(3))
        R = matmul(refl(n), refl(m))
        if 1 + trace(R) != 0:
            q = (1 + trace(R), R[2][1] - R[1][2], R[0][2] - R[2][0], R[1][0] - R[0][1])
        else:
            halfturns += 1
            col = next(c for c in range(3) if any(R[i][c] + (1 if i == c else 0) != 0 for i in range(3)))
            q = (F(0),) + tuple(R[i][col] + (1 if i == col else 0) for i in range(3))
        if rot(q) != R:
            bad.append(R)
    check("D   %d products of two rational reflections (%d of them half-turns) are [q] for the "
          "rational quaternion read off from the matrix" % (count, halfturns), bad, [])


def ray(q):
    return prim(q)


def factor(m):
    w, beta = descent(m)
    return prim(qprod(w)), beta


def star(m1, m2):
    b1, r1 = factor(m1)
    return ray(qprod([b1, m2, r1]))


def inv(m):
    b, r = factor(m)
    return ray(qm(qc(b), qc(r)))


def tri(x, y, z):
    return star(star(x, inv(y)), z)


def cos_key(p, q):
    """<p,q>/(|p||q|) encoded exactly by its sign and its square."""
    t = ip(p, q)
    return (0 if t == 0 else (1 if t > 0 else -1), F(t * t, norm(p) * norm(q)))


def rand_ray(B):
    while True:
        a = tuple(RND.randint(-B, B) for _ in range(4))
        if a != (0, 0, 0, 0):
            return prim(a)


def rand_reduced_word(maxlen):
    w = []
    for _ in range(RND.randint(0, maxlen)):
        s = RND.choice([s for s in S5 if not (w and s == STAR[w[-1]])])
        w.append(s)
    return w


def check_rational_structure():
    one = (1, 0, 0, 0)
    bad = []
    for _ in range(1500):
        x, y, z = rand_ray(12), rand_ray(12), rand_ray(12)
        if star(star(x, y), z) != star(x, star(y, z)):
            bad.append((x, y, z))
    check("D   (M,*) is associative on 1500 random triples of rational directions", bad, [])
    bad = []
    for _ in range(500):
        x = rand_ray(12)
        if not (star(one, x) == x == star(x, one) and star(x, inv(x)) == one == star(inv(x), x)):
            bad.append(x)
    check("D   1 is a two-sided unit and inv(x) a two-sided inverse in (M,*) (500 samples)", bad, [])
    bad = []
    for _ in range(300):
        x, y, z, u, v = (rand_ray(6) for _ in range(5))
        if not (tri(x, x, z) == z and tri(x, z, z) == x
                and tri(tri(x, y, z), u, v) == tri(x, y, tri(z, u, v))):
            bad.append((x, y, z, u, v))
    check("D   law (I) for [x,y,z] = x*y^-1*z on 300 random 5-tuples", bad, [])
    bad = []
    for _ in range(1000):
        x, y, u, v = (rand_ray(8) for _ in range(4))
        if cos_key(tri(u, v, x), tri(u, v, y)) != cos_key(x, y):
            bad.append((x, y, u, v))
    check("D   left invariance kappa([u,v,x],[u,v,y]) = kappa(x,y), exactly, on 1000 random quadruples",
          bad, [])
    bad, count = [], 0
    for _ in range(300):
        b = qprod(rand_reduced_word(4))
        r = rand_ray(6)
        if norm(r) % 5 == 0:
            continue
        count += 1
        if factor(ray(qm(b, r))) != (prim(b), r):
            bad.append((b, r))
    check("D   the factorisation m = b r (b a reduced word, 5 not dividing N(r)) is recovered "
          "from the product (%d samples)" % count, bad, [])
    x, y, j = (1, 2, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0)
    check("D   x = (1+2i)/sqrt5, y = i: x*j = (j+2k)/sqrt5 and y*j = -k",
          (star(x, j), star(y, j)), ((0, 0, 1, 2), (0, 0, 0, -1)))
    check("D   cos(x*j, y*j) = -2/sqrt5 but cos(x, y) = 2/sqrt5, so (R) fails",
          (cos_key(star(x, j), star(y, j)), cos_key(x, y)), ((-1, F(4, 5)), (1, F(4, 5))))
    fails = 0
    for _ in range(200):
        x, y, u, v = (rand_ray(6) for _ in range(4))
        if cos_key(tri(x, u, v), tri(y, u, v)) != cos_key(x, y):
            fails += 1
    check("D   right transfers change kappa on some of 200 random quadruples (%d of them)" % fails,
          fails > 0, True)
    check("D   -1 lies in M, kappa(1,-1) = 0, and (M,*) is nonabelian",
          (ray((-1, 0, 0, 0)), cos_key(one, (-1, 0, 0, 0)),
           star((1, 2, 0, 0), (1, 0, 2, 0)) != star((1, 0, 2, 0), (1, 2, 0, 0))),
          ((-1, 0, 0, 0), (-1, F(1)), True))
    check("D   x -> -x is the transfer by (b,r) = (1,-1): (-1)*z = -z on 100 samples",
          [z for z in (rand_ray(9) for _ in range(100)) if star((-1, 0, 0, 0), z) != tuple(-t for t in z)],
          [])


# --------------------------------------------------------------------------
# Section 7.3: the leading-term rule over (Q, v_5)
# --------------------------------------------------------------------------

def mu(q):
    return min(v5(c) for c in q)


def residue_matrix(q):
    """psi of the residue of q / q_j, where q_j is a coordinate of least valuation."""
    m = mu(q)
    j = next(i for i in range(4) if v5(q[i]) == m)
    red = []
    for c in q:
        c = F(c) / F(q[j])
        red.append(c.numerator * pow(c.denominator, -1, 5) % 5)
    return psi(tuple(red))


def check_leading_term():
    bad, nz, z = [], 0, 0
    for _ in range(1500):
        m = RND.randint(1, 3)
        cs = []
        for _ in range(m):
            while True:
                c = tuple(F(RND.randint(-30, 30), 5 ** RND.randint(0, 2)) for _ in range(4))
                if any(c) and mu(c) < 0:
                    break
            cs.append(c)
        while True:
            a = tuple(RND.randint(-6, 6) for _ in range(4))
            if norm(a) % 5 != 0:
                break
        eps = [RND.choice([1, -1]) for _ in range(m)]
        P = (F(1), F(0), F(0), F(0))
        lead = ((1, 0), (0, 1))
        for c, e in zip(cs, eps):
            ae = a if e == 1 else qc(a)
            P = qm(qm(P, ae), c)
            lead = mm5(mm5(lead, psi(ae)), residue_matrix(c))
        tr = (lead[0][0] + lead[1][1]) % 5
        total = sum(mu(c) for c in cs)
        if tr != 0:
            nz += 1
            if not (v5(P[0]) == total and mu(P) == total):
                bad.append((cs, a, eps))
        else:
            z += 1
            if not v5(P[0]) > total:
                bad.append((cs, a, eps))
    check("7.3 leading-term rule on 1500 random products a^(+-1) c_1 ... a^(+-1) c_m over (Q, v_5): "
          "nonzero residue trace gives v(Re P) = mu(P) = sum mu(c_i) (%d cases), "
          "zero trace gives v(Re P) > sum mu(c_i) (%d cases)" % (nz, z),
          (bad, nz > 500, z > 50), ([], True, True))


# --------------------------------------------------------------------------
# Section 7.3: the extension lemma over Q(t1,t2,t3) with the Gauss valuation
# --------------------------------------------------------------------------

def padd(p, q, s=1):
    r = dict(p)
    for m, c in q.items():
        r[m] = r.get(m, 0) + s * c
        if r[m] == 0:
            del r[m]
    return r


def pmul(p, q):
    r = {}
    for m1, c1 in p.items():
        for m2, c2 in q.items():
            m = tuple(x + y for x, y in zip(m1, m2))
            r[m] = r.get(m, 0) + c1 * c2
    return {m: c for m, c in r.items() if c != 0}


def pconst(c, nvar=3):
    return {(0,) * nvar: F(c)} if c else {}


def gauss_v(p):
    return min((v5(c) for c in p.values()), default=10 ** 9)


def pq_mul(P, Q):
    a, b, c, d = P
    e, f, g, h = Q

    def S(*terms):
        r = {}
        for sgn, x, y in terms:
            r = padd(r, pmul(x, y), sgn)
        return r
    return (S((1, a, e), (-1, b, f), (-1, c, g), (-1, d, h)),
            S((1, a, f), (1, b, e), (1, c, h), (-1, d, g)),
            S((1, a, g), (-1, b, h), (1, c, e), (1, d, f)),
            S((1, a, h), (1, b, g), (-1, c, f), (1, d, e)))


def pq_conj(P):
    return (P[0],) + tuple({m: -c for m, c in p.items()} for p in P[1:])


def check_extension_lemma():
    # a = Cayley(t1 i + t2 j + t3 k) without its denominator 1 + t1^2 + t2^2 + t3^2,
    # which has Gauss valuation 0 and is positive; it does not change any valuation of a real part.
    t = [{(1, 0, 0): F(1)}, {(0, 1, 0): F(1)}, {(0, 0, 1): F(1)}]
    ssq = padd(padd(pmul(t[0], t[0]), pmul(t[1], t[1])), pmul(t[2], t[2]))
    a = (padd(pconst(1), ssq, -1), pmul(pconst(2), t[0]), pmul(pconst(2), t[1]), pmul(pconst(2), t[2]))

    def ratq(*c):
        return tuple(pconst(F(x)) for x in c)
    f, g = ratq(F(3, 5), F(4, 5), 0, 0), ratq(F(3, 5), 0, F(4, 5), 0)
    b = pq_mul(g, a)
    one = ratq(1, 0, 0, 0)

    def power(x, n):
        r = one
        for _ in range(abs(n)):
            r = pq_mul(r, x if n > 0 else pq_conj(x))
        return r

    fr, gr = (F(3, 5), F(4, 5), F(0), F(0)), (F(3, 5), F(0), F(4, 5), F(0))

    def rpow(x, n):
        r = (F(1), F(0), F(0), F(0))
        for _ in range(abs(n)):
            r = qm(r, x if n > 0 else qc(x))
        return r

    def predicted(syllables):
        """sum of mu(c_i) for the cyclic word b^n1 f^m1 ... b^nl f^ml (note, Section 7.3)."""
        letters = []
        for n, m in syllables:
            e = 1 if n > 0 else -1
            for k in range(abs(n)):
                letters.append((e, (F(1), F(0), F(0), F(0)) if k < abs(n) - 1 else rpow(fr, m)))
        tot = 0
        for i, (e1, fi) in enumerate(letters):
            e2 = letters[(i + 1) % len(letters)][0]
            if (e1, e2) == (1, 1):
                c = qm(fi, gr)
            elif (e1, e2) == (-1, -1):
                c = qm(qc(gr), fi)
            elif (e1, e2) == (1, -1):
                c = fi
            else:
                c = qm(qm(qc(gr), fi), gr)
            tot += mu(c)
        return tot

    bad, count = [], 0
    for _ in range(120):
        syl = [(RND.choice([-2, -1, 1, 2]), RND.choice([-2, -1, 1, 2])) for _ in range(RND.randint(1, 3))]
        if sum(abs(n) for n, _ in syl) > 5:
            continue
        w = one
        for n, m in syl:
            w = pq_mul(pq_mul(w, power(b, n)), power(f, m))
        vre = gauss_v(w[0])
        if not (vre < 0 and vre == predicted(syl)):
            bad.append(syl)
        count += 1
    check("7.3 F = <-1,(3+4i)/5>, g = (3+4j)/5, generic a over Q(t1,t2,t3): %d cyclically reduced words "
          "in f and b = g a have v(Re) = sum mu(c_i) < 0" % count, (bad, count > 50), ([], True))
    check("7.3 the powers b^n for n = 1, 2, 3, -4 have v(Re) < 0",
          [n for n in (1, 2, 3, -4) if not gauss_v(power(b, n)[0]) < 0], [])


# --------------------------------------------------------------------------
# Section 7.4: distinct cosets from lines of P^1(F_5)
# --------------------------------------------------------------------------

def check_cosets():
    q0 = (1, 2, 0, 0)
    ell = image_line(psi(q0))
    bad, lines = [], set()
    for u in product(range(-4, 5), repeat=4):
        if u == (0, 0, 0, 0) or content(u) != 1 or norm(u) % 5 == 0:
            continue
        U = psi(u)
        moved = line_of(apply5(U, ell)) != ell
        conj_zero = all(t % 5 == 0 for t in qm(qm(qc(q0), u), q0))
        if moved == conj_zero:
            bad.append(u)
        lines.add(line_of(apply5(U, ell)))
    check("7.4 q0 = 1+2i, u primitive with |coordinates| <= 4 and 5 not dividing N(u): "
          "q0* u q0 = 0 mod 5 iff psi(u) fixes the line im psi(q0)", bad, [])
    check("7.4 the lines psi(u)(im psi(q0)) run through all six points of P^1(F_5)",
          sorted(lines), sorted(P1F5))


# --------------------------------------------------------------------------
# Theorem E: left-invariant readings of every rank r >= 7
# --------------------------------------------------------------------------

def rat_unit():
    """A rational unit quaternion, through the Cayley parametrisation."""
    u = [F(RND.randint(-9, 9), RND.randint(1, 9)) for _ in range(3)]
    n = 1 + sum(t * t for t in u)
    return ((1 - sum(t * t for t in u)) / n, 2 * u[0] / n, 2 * u[1] / n, 2 * u[2] / n)


def rand_rot():
    return rot(rat_unit())


def check_rank_seven():
    Pi = ((1, 0, 0), (0, 1, 0), (0, 0, 0))

    def k7(R, S):
        return F(1, 2) + F(trace(matmul(Pi, matmul(transpose(R), S))), 4)
    rots = [rand_rot() for _ in range(12)]
    check("E   kappa = 1/2 + tr(Pi R^T S)/4, Pi = diag(1,1,0): Gram matrix on 12 rational rotations has rank 7",
          rank([[k7(R, S) for S in rots] for R in rots]), 7)
    G = rots[0]
    check("E   it is left invariant: kappa(GR, GS) = kappa(R, S) on all 144 pairs",
          all(k7(matmul(G, R), matmul(G, S)) == k7(R, S) for R in rots for S in rots), True)
    check("E   it is not right invariant: kappa(RG, SG) != kappa(R, S) for some pair",
          any(k7(matmul(R, G), matmul(S, G)) != k7(R, S) for R in rots for S in rots), True)
    check("E   kappa(I, diag(-1,-1,1)) = 0, so the reading touches zero",
          k7(IDENTITY3, ((-1, 0, 0), (0, -1, 0), (0, 0, 1))), 0)
    check("E   on the samples kappa >= 0, and kappa = 1 only on the diagonal",
          (all(k7(R, S) >= 0 for R in rots for S in rots),
           all((k7(R, S) == 1) == (R == S) for R in rots for S in rots)), (True, True))


def check_rank_eight():
    lam, a8 = F(1, 2), F(9, 25)
    i_ = (0, 1, 0, 0)

    def adi(g):
        return qm(qm(g, i_), qc(g))[1:]

    def ip8(g, h):
        return lam * ip(adi(g), adi(h)) + (1 - lam) * ip(g, h)

    def k8(g, h):
        return a8 + (1 - a8) * ip8(g, h)
    U = [rat_unit() for _ in range(14)]
    check("E   SU(2) on V3 + V4 with w = (i/sqrt2, 1/sqrt2): Gram matrix on 14 rational unit quaternions "
          "has rank 8", rank([[k8(g, h) for h in U] for g in U]), 8)
    # f(c) = (2c^2 - 1 + c)/2 is the least value of the centred reading at real part c
    cs = [F(n, 40) for n in range(-40, 41)]
    check("E   (2c^2-1+c)/2 + 9/16 = (c+1/4)^2 at 81 points of [-1,1] (identity of quadratics)",
          all((2 * c * c - 1 + c) / 2 + F(9, 16) == (c + F(1, 4)) ** 2 for c in cs), True)
    bad = []
    for _ in range(300):
        g = rat_unit()
        if ip8((1, 0, 0, 0), g) < (2 * g[0] ** 2 - 1 + g[0]) / 2:
            bad.append(g)
    check("E   centred reading at g is >= (2c^2-1+c)/2 with c = Re g (300 samples)", bad, [])
    # value at g = (-1/4, 0, y, 0) with y^2 = 15/16; the centred reading depends on y only through y^2
    y2 = F(15, 16)
    val = lam * (1 - 2 * y2) + (1 - lam) * F(-1, 4)
    check("E   the value -9/16 is attained at g = (-1/4, 0, sqrt15/4, 0), and a = 9/25 gives inf kappa = 0",
          (val, a8 + (1 - a8) * val), (F(-9, 16), 0))
    check("E   it is left invariant on all 196 pairs of samples",
          all(k8(qm(U[0], g), qm(U[0], h)) == k8(g, h) for g in U for h in U), True)
    w2 = (F(3, 5), 0, 0, F(4, 5))
    check("E   it is not right invariant: kappa(w, i w) differs for w = 1 and w = (3+4k)/5",
          k8((1, 0, 0, 0), qm(i_, (1, 0, 0, 0))) != k8(w2, qm(i_, w2)), True)


def ppow(p, n):
    r = {(0, 0, 0): F(1)}
    for _ in range(n):
        r = pmul(r, p)
    return r


def act_poly(Rm, p):
    """(R.p)(x) = p(R^T x) for a polynomial p on R^3."""
    RT = transpose(Rm)
    L = [{(1, 0, 0): F(RT[i][0]), (0, 1, 0): F(RT[i][1]), (0, 0, 1): F(RT[i][2])} for i in range(3)]
    out = {}
    for m, c in p.items():
        t = pmul(pmul(ppow(L[0], m[0]), ppow(L[1], m[1])), ppow(L[2], m[2]))
        for mm, cc in t.items():
            out[mm] = out.get(mm, 0) + c * cc
    return out


def fischer(p, q):
    return sum(c * q.get(m, 0) * factorial(m[0]) * factorial(m[1]) * factorial(m[2])
               for m, c in p.items())


def harmonic(l):
    """Re (x + i y)^l, a harmonic polynomial of degree l."""
    return {(l - k, k, 0): F(comb(l, k) * (-1) ** (k // 2)) for k in range(0, l + 1, 2)}


def laplacian(p):
    r = {}
    for m, c in p.items():
        for i in range(3):
            if m[i] >= 2:
                mm = list(m)
                mm[i] -= 2
                mm = tuple(mm)
                r[mm] = r.get(mm, 0) + c * m[i] * (m[i] - 1)
    return {m: c for m, c in r.items() if c != 0}


def monomials(l):
    return [m for m in product(range(l + 1), repeat=3) if sum(m) == l]


def xpoly(l):
    if l == 2:  # traceless symmetric matrix [[1,1,0],[1,0,0],[0,0,-1]], distinct eigenvalues
        return {(2, 0, 0): F(1), (0, 0, 2): F(-1), (1, 1, 0): F(2)}
    return harmonic(l)


def instance(d):
    """Group and blocks of W for dim W = d: ('M', U) is V3 (x) R^m with V3-component U (3 x m),
    ('H', h) is V4 = H with left multiplication, ('P', l) is V_{2l+1} = harmonic polynomials."""
    E12 = [[1, 0], [0, 1], [0, 0]]
    if d == 6:
        return 'SO3', [('M', E12)]
    if d == 7:
        return 'SU2', [('M', [[1], [0], [0]]), ('H', (1, 0, 0, 0))]
    if d == 8:
        return 'SO3', [('M', [[1], [2], [3]]), ('P', 2)]
    if d == 9:
        return 'SO3', [('M', [[1, 0, 0], [0, 1, 0], [0, 0, 2]])]
    if d == 10:
        return 'SU2', [('M', E12), ('H', (1, 0, 0, 0))]
    if d % 2 == 1:
        return 'SO3', [('M', E12), ('P', (d - 7) // 2)]
    return 'SU2', [('M', [[1], [0], [0]]), ('H', (1, 0, 0, 0)), ('P', (d - 8) // 2)]


def block_dim(b):
    return 3 * len(b[1][0]) if b[0] == 'M' else 4 if b[0] == 'H' else 2 * b[1] + 1


def features(group, blocks, g):
    Rm = rot(g) if group == 'SU2' else g
    out = [F(1)]
    for b in blocks:
        if b[0] == 'M':
            out += [t for row in matmul(Rm, b[1]) for t in row]
        elif b[0] == 'H':
            out += list(qm(g, b[1]))
        else:
            p = act_poly(Rm, xpoly(b[1]))
            out += [p.get(m, F(0)) for m in monomials(b[1])]
    return out


def psi_w(group, blocks, g):
    """<w, g w> for the invariant inner product of W."""
    Rm = rot(g) if group == 'SU2' else g
    s = F(0)
    for b in blocks:
        if b[0] == 'M':
            U = b[1]
            RU = matmul(Rm, U)
            s += sum(U[i][j] * RU[i][j] for i in range(3) for j in range(len(U[0])))
        elif b[0] == 'H':
            s += ip(b[1], qm(g, b[1]))
        else:
            P0 = xpoly(b[1])
            s += fischer(P0, act_poly(Rm, P0))
    return s


def check_all_ranks():
    check("E   the vectors X of V_5, V_7, V_9 used below, x^2+2xy-z^2, Re(x+iy)^3 and Re(x+iy)^4, are harmonic",
          [l for l in (2, 3, 4) if laplacian(xpoly(l)) != {}], [])
    for d in range(6, 17):
        group, blocks = instance(d)
        dims = sum(block_dim(b) for b in blocks)
        el = (lambda: rat_unit()) if group == 'SU2' else rand_rot
        mul = (lambda g, h: qm(g, h)) if group == 'SU2' else matmul
        ginv = qc if group == 'SU2' else transpose
        pts = [el() for _ in range(d + 4)]
        rk = rank([features(group, blocks, g) for g in pts])
        witness = None
        for _ in range(40):
            g, h = el(), el()
            if psi_w(group, blocks, mul(mul(h, g), ginv(h))) != psi_w(group, blocks, g):
                witness = (g, h)
                break
        check("E   r = %d: %s on W of dimension %d; the features of %d sample points span R^%d, and "
              "<w,gw> is not a class function, so (R) fails" % (d + 1, group, d, d + 4, d + 1),
              (dims, rk, witness is not None), (d, d + 1, True))


# --------------------------------------------------------------------------
# Theorem A: Lie subalgebras of so(4) and so(5)
# --------------------------------------------------------------------------

def E(n, a, b):
    M = [[0] * n for _ in range(n)]
    M[a][b] = 1
    M[b][a] = -1
    return tuple(tuple(r) for r in M)


def madd(*terms):
    """Linear combination sum c_k M_k of square matrices given as (c, M) pairs."""
    n = len(terms[0][1])
    return tuple(tuple(sum(c * M[i][j] for c, M in terms) for j in range(n)) for i in range(n))


def bracket(X, Y):
    return madd((1, matmul(X, Y)), (-1, matmul(Y, X)))


def flat(M):
    return [t for r in M for t in r]


def closure_dim(gens):
    sp, basis = Span(), []
    for g in gens:
        if sp.add(flat(g)):
            basis.append(g)
    changed = True
    while changed:
        changed = False
        for X, Y in combinations(list(basis), 2):
            Z = bracket(X, Y)
            if sp.add(flat(Z)):
                basis.append(Z)
                changed = True
    return sp.dim()


def check_lie_algebras():
    # so(5) with E = P1 + P2 + R e5, P1 = <e0,e1>, P2 = <e2,e3>, e5 = e4
    X1, X2 = E(5, 0, 1), E(5, 2, 3)
    W1, W2 = [E(5, 0, 4), E(5, 1, 4)], [E(5, 2, 4), E(5, 3, 4)]
    P12 = [E(5, 0, 2), E(5, 0, 3), E(5, 1, 2), E(5, 1, 3)]
    t5 = [X1, X2]

    def ad2(X, Y):
        return bracket(X, bracket(X, Y))
    eig = []
    for name, space, ev in (("t", t5, (0, 0)), ("W1", W1, (-1, 0)), ("W2", W2, (0, -1)),
                            ("P1^P2", P12, (-1, -1))):
        ok = all(ad2(X1, Y) == madd((ev[0], Y)) and ad2(X2, Y) == madd((ev[1], Y)) for Y in space)
        eig.append((name, ok))
    check("A   so(5): ad(X1)^2, ad(X2)^2 act on t, W1, W2, P1^P2 by (0,0), (-1,0), (0,-1), (-1,-1)",
          eig, [("t", True), ("W1", True), ("W2", True), ("P1^P2", True)])
    e5 = (0, 0, 0, 0, 1)
    check("A   so(5): t and P1^P2 annihilate e5",
          all(all(sum(Y[i][k] * e5[k] for k in range(5)) == 0 for i in range(5)) for Y in t5 + P12), True)
    check("A   so(5): t + W1 generates so(Q) + so(P2), of dimension 4", closure_dim(t5 + W1), 4)
    check("A   so(5): t + W1 + W2 generates so(5), of dimension 10", closure_dim(t5 + W1 + W2), 10)
    QP = [E(5, a, b) for a in (0, 1, 4) for b in (2, 3)]
    mixes = [madd((1, QP[0])), madd((1, QP[5])), madd((2, QP[1]), (-3, QP[4])),
             madd(*[(c, M) for c, M in zip((1, -2, 3, 1, -1, 2), QP)])]
    check("A   so(5): so(Q) + so(P2) and any one of four nonzero elements of Q^P2 generate so(5)",
          [closure_dim(t5 + W1 + [Y]) for Y in mixes], [10, 10, 10, 10])

    # so(4) through left and right quaternion multiplications
    basis = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]

    def Lq(p):
        return transpose(tuple(qm(p, e) for e in basis))

    def Rq(p):
        return transpose(tuple(qm(e, qc(p)) for e in basis))
    iL, jL, kL = Lq(basis[1]), Lq(basis[2]), Lq(basis[3])
    iR, jR, kR = Rq(basis[1]), Rq(basis[2]), Rq(basis[3])
    eig = []
    for name, space, ev in (("t", [iL, iR], (0, 0)), ("C_L", [jL, kL], (-4, 0)), ("C_R", [jR, kR], (0, -4))):
        ok = all(ad2(iL, Y) == madd((ev[0], Y)) and ad2(iR, Y) == madd((ev[1], Y)) for Y in space)
        eig.append((name, ok))
    check("A   so(4): ad(L_i)^2, ad(R_i)^2 act on t, C_L, C_R by (0,0), (-4,0), (0,-4)",
          eig, [("t", True), ("C_L", True), ("C_R", True)])
    check("A   so(4): t, t + L_j, t + R_j, t + L_j + R_j, t + (L_j + R_k) generate dimensions 2, 4, 4, 6, 6",
          [closure_dim([iL, iR]), closure_dim([iL, iR, jL]), closure_dim([iL, iR, jR]),
           closure_dim([iL, iR, jL, jR]), closure_dim([iL, iR, madd((1, jL), (1, kR))])],
          [2, 4, 4, 6, 6])


# --------------------------------------------------------------------------
# Theorem D, rank 3: the orbit of 1 rad on the circle
# --------------------------------------------------------------------------

def check_circle():
    # A point eps*1 + 2*pi*t of the orbit is stored as (eps, t mod 1); h = (eps, s) acts by
    # theta -> eps*theta + 2*pi*s.
    def act(h, p):
        return (h[0] * p[0], (h[0] * p[1] + h[1]) % 1)

    def hmul(h1, h2):
        return (h1[0] * h2[0], (h1[0] * h2[1] + h1[1]) % 1)
    bad = []
    for _ in range(500):
        h1, h2, p = [(RND.choice([1, -1]), F(RND.randint(-50, 50), RND.randint(1, 30)) % 1) for _ in range(3)]
        if act(hmul(h1, h2), p) != act(h1, act(h2, p)):
            bad.append((h1, h2, p))
    check("D3  the action composes, (h1 h2) p = h1 (h2 p), on 500 samples", bad, [])
    # base point e = (1, 0); sigma(p) = p; x * w = sigma(x) w
    x, y, w = (1, F(0)), (-1, F(0)), (1, F(1, 4))
    xw, yw = act(x, w), act(y, w)

    def half_difference(p, q):
        """(p - q)/2 = (p_eps - q_eps)/2 rad + pi (p_t - q_t), as (radians, multiple of pi mod 1)."""
        return (F(p[0] - q[0], 2), (p[1] - q[1]) % 1)
    check("D3  x = 1, y = -1, w = 1 + pi/2: (x-y)/2 = 1 and (x*w - y*w)/2 = 1 + pi/2",
          (half_difference(x, y), half_difference(xw, yw)), ((1, 0), (1, F(1, 2))))
    # so kappa(x,y) = cos^2(1) and kappa(x*w, y*w) = cos^2(1 + pi/2) = sin^2(1);
    # they differ iff cos 2 = cos^2 1 - sin^2 1 != 0.
    s, n = F(0), 0
    while True:
        term = F((-1) ** n * 4 ** n, factorial(2 * n))
        nxt = F(4 ** (n + 1), factorial(2 * n + 2))
        s += term
        n += 1
        if n >= 2 and nxt < F(1, 10 ** 6):
            break
    check("D3  cos 2 <= %s + %s < 0 (Taylor partial sum and alternating remainder bound), "
          "so kappa(x*w, y*w) != kappa(x, y)" % (float(s), float(nxt)), s + nxt < 0, True)

    # feature rank 3: (1, cos t, sin t) at t = 1, 1 + pi/2, 1 + pi have determinant 2(c^2+s^2) = 2
    c, sn = {(1, 0): F(1)}, {(0, 1): F(1)}
    neg = lambda p: {m: -v for m, v in p.items()}
    onep = {(0, 0): F(1)}
    rows = [[onep, c, sn], [onep, neg(sn), c], [onep, neg(c), neg(sn)]]
    detp = {}
    for perm in permutations(range(3)):
        sg = 1
        for i in range(3):
            for j in range(i + 1, 3):
                if perm[i] > perm[j]:
                    sg = -sg
        term = pmul(pmul(rows[0][perm[0]], rows[1][perm[1]]), rows[2][perm[2]])
        detp = padd(detp, term, sg)
    check("D3  det[(1,c,s),(1,-s,c),(1,-c,-s)] = 2(c^2+s^2), which is 2 for c = cos 1, s = sin 1",
          detp, {(2, 0): F(2), (0, 2): F(2)})


# --------------------------------------------------------------------------
# Theorem D, rank 4: the SO(3,Q)-orbit of (1, sqrt2, sqrt3)/sqrt6
# --------------------------------------------------------------------------

class Q23:
    """a + b sqrt2 + c sqrt3 + d sqrt6 with rational a, b, c, d."""

    def __init__(self, a=0, b=0, c=0, d=0):
        self.v = (F(a), F(b), F(c), F(d))

    def __add__(self, o):
        o = o if isinstance(o, Q23) else Q23(o)
        return Q23(*[x + y for x, y in zip(self.v, o.v)])

    __radd__ = __add__

    def __mul__(self, o):
        o = o if isinstance(o, Q23) else Q23(o)
        a, b, c, d = self.v
        e, f, g, h = o.v
        return Q23(a * e + 2 * b * f + 3 * c * g + 6 * d * h,
                   a * f + b * e + 3 * c * h + 3 * d * g,
                   a * g + c * e + 2 * b * h + 2 * d * f,
                   a * h + d * e + b * g + c * f)

    __rmul__ = __mul__

    def __neg__(self):
        return Q23(*[-x for x in self.v])

    def __eq__(self, o):
        o = o if isinstance(o, Q23) else Q23(o)
        return self.v == o.v

    def __repr__(self):
        return "Q23%r" % (tuple(str(x) for x in self.v),)


def check_sphere_orbit():
    vp = (Q23(1), Q23(0, 1), Q23(0, 0, 1))  # sqrt6 * v

    def apply(R, u):
        return tuple(sum((R[i][k] * u[k] for k in range(3)), Q23()) for i in range(3))

    def dot(u, w):
        return sum((s * t for s, t in zip(u, w)), Q23())
    R, S, T = rot((1, 2, 0, 0)), rot((1, 0, 2, 0)), rot((1, 0, 0, 2))
    check("D4  |v|^2 = 1 for v = (1, sqrt2, sqrt3)/sqrt6", dot(vp, vp) * F(1, 6), Q23(1))
    check("D4  R = [1+2i]: <v, Rv> = -1/3", dot(vp, apply(R, vp)) * F(1, 6), Q23(F(-1, 3)))
    Sv = apply(S, vp)
    check("D4  S = [1+2j]: <Sv, RSv> = (1 - 32 sqrt3)/125, which differs from -1/3, so (R) fails",
          dot(Sv, apply(R, Sv)) * F(1, 6), Q23(F(1, 125), 0, F(-32, 125)))
    rows = [[Q23(0, 0, 0, 1)] + list(apply(M, vp)) for M in (IDENTITY3, R, S, T)]
    detv = Q23()
    for perm in permutations(range(4)):
        sg = 1
        for i in range(4):
            for j in range(i + 1, 4):
                if perm[i] > perm[j]:
                    sg = -sg
        term = Q23(sg)
        for i in range(4):
            term = term * rows[i][perm[i]]
        detv = detv + term
    check("D4  the features (1, x) at v, Rv, Sv, [1+2k]v are linearly independent (feature rank 4)",
          detv == Q23(), False)


def main():
    check_round_gram()
    check_splitting()
    check_descent()
    check_rational_structure()
    check_leading_term()
    check_extension_lemma()
    check_cosets()
    check_rank_seven()
    check_rank_eight()
    check_all_ranks()
    check_lie_algebras()
    check_circle()
    check_sphere_orbit()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
