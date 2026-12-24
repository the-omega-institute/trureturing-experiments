#!/usr/bin/env python3
"""Finite checks for 2x2 digit matrices whose fractional map has no rational fixed point.

A matrix is the tuple (a, b, c, d) with rows (a, b) and (c, d).  It is live if
its characteristic polynomial x^2 - (a+d)x + (ad-bc) has no rational root.  The
statements and the proofs are in digit-matrices-without-rational-fixed-points.md.

All arithmetic is exact: integers, fractions and residues.  Nothing is random.

Run: python3 experiments/quantum-geometry/ch39-structure-theorems/digit-matrices-without-rational-fixed-points.py
"""
import sys
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import gcd, isqrt

CHECKS = 0
FAILURES = 0


def check(label, got, expected):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + label)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected))


# --------------------------------------------------------------------------
# Elementary functions
# --------------------------------------------------------------------------

def primes_below(n):
    sieve = bytearray([1]) * n
    sieve[0:2] = b"\0\0"
    for i in range(2, isqrt(n) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(range(i * i, n, i)))
    return [i for i in range(n) if sieve[i]]


def is_square(n):
    return n >= 0 and isqrt(n) ** 2 == n


def det(m):
    a, b, c, d = m
    return a * d - b * c


def disc(m):
    a, b, c, d = m
    return (a - d) ** 2 + 4 * b * c


def live(m):
    """No rational root, decided by the discriminant (Lemma 1(a))."""
    return not is_square(disc(m))


def live_by_roots(m):
    """The definition: a rational root of a monic integer polynomial is an
    integer that divides the constant term."""
    t, n = m[0] + m[3], det(m)
    if n == 0:
        return False
    return not any(n % r == 0 and r * r - t * r + n == 0
                   for r in range(-abs(n), abs(n) + 1) if r)


def irreducible(m, q):
    """No root modulo q, by trying all residues."""
    t, n = m[0] + m[3], det(m)
    return all((x * x - t * x + n) % q for x in range(q))


def inert(dd, q):
    """The same from the discriminant (Lemma 1(c))."""
    if q == 2:
        return dd % 8 == 5
    return dd % q != 0 and pow(dd % q, (q - 1) // 2, q) == q - 1


def jacobi(a, n):
    """Jacobi symbol (a/n) for odd n > 0."""
    a %= n
    s = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                s = -s
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            s = -s
        a %= n
    return s if n == 1 else 0


def odd_primes_of(n):
    n = abs(n)
    while n % 2 == 0:
        n //= 2
    out, r = [], 3
    while r * r <= n:
        if n % r == 0:
            out.append(r)
            while n % r == 0:
                n //= r
        r += 2
    return out + ([n] if n > 1 else [])


def matmul(x, y, q):
    a, b, c, d = x
    e, f, g, h = y
    return ((a * e + b * g) % q, (a * f + b * h) % q,
            (c * e + d * g) % q, (c * f + d * h) % q)


def matrices(digits):
    return product(digits, repeat=4)


def projective_action(m, q):
    """Permutation of the points 'inf', 0, ..., q-1 of the line over F_q."""
    a, b, c, d = m

    def value(num, den):
        return "inf" if den % q == 0 else num * pow(den % q, -1, q) % q

    return tuple([value(a, c)] + [value(a * x + b, c * x + d) for x in range(q)])


def cycle_type(perm, points):
    image = dict(zip(points, perm))
    seen, out = set(), []
    for x in points:
        n = 0
        while x not in seen:
            seen.add(x)
            x = image[x]
            n += 1
        if n:
            out.append(n)
    return tuple(sorted(out, reverse=True))


# --------------------------------------------------------------------------
# Lemma 1
# --------------------------------------------------------------------------

def check_lemma_1():
    box = list(matrices(range(-4, 5)))
    check("L1(a): on [-4,4]^4 no integer root <=> D is not a square",
          [m for m in box if live(m) != live_by_roots(m)][:3], [])
    small = list(matrices(range(-2, 3)))
    check("L1(b): on [-2,2]^4 irreducible mod q (q < 30) => live, bc != 0, q does not divide det",
          [(m, q) for m in small for q in primes_below(30)
           if irreducible(m, q) and not (live(m) and m[1] * m[2] and det(m) % q)][:3], [])
    check("L1(c): on [-2,2]^4 and q < 30 root search agrees with the discriminant test, q = 2 included",
          [(m, q) for m in small for q in primes_below(30)
           if irreducible(m, q) != inert(disc(m), q)][:3], [])


# --------------------------------------------------------------------------
# Theorem 1: digits 0 and 1
# --------------------------------------------------------------------------

I, T, X, L, F, G = (1, 0, 0, 1), (1, 1, 0, 1), (0, 1, 1, 0), (1, 0, 1, 1), (1, 1, 1, 0), (0, 1, 1, 1)
NAME = {I: "I", T: "T", X: "X", L: "L", F: "F", G: "G"}


def names(collection):
    return "".join(sorted(NAME[m] for m in collection))


def fate(m):
    """The four fates as the book defines them, from (c, d-a, -b) and D."""
    a, b, c, d = m
    k = (c, d - a, -b)
    out = []
    if k == (0, 0, 0):
        out.append("empty")
    if k == (0, 0, -1):
        out.append("dead")
    if disc(m) in (0, 4) and k not in ((0, 0, 0), (0, 0, -1)):
        out.append("collapse")
    if disc(m) == 5:
        out.append("live")
    return out


def order_mod(m, q):
    one, p, n = (1, 0, 0, 1), m, 1
    while p != one:
        p, n = matmul(p, m, q), n + 1
    return n


def conjugation_orbits(group, acting):
    inverse = {g: h for g in group for h in group if matmul(g, h, 2) == I}
    return sorted({names({matmul(matmul(g, m, 2), inverse[g], 2) for g in acting}) for m in group})


def f4_mul(u, v):
    """u = (x, y) stands for x + y w with w^2 = w + 1."""
    return ((u[0] * v[0] + u[1] * v[1]) % 2, (u[0] * v[1] + u[1] * v[0] + u[1] * v[1]) % 2)


def f4_matrix(z, basis):
    def coordinates(v):
        return next((s, t) for s in (0, 1) for t in (0, 1)
                    if ((s * basis[0][0] + t * basis[1][0]) % 2,
                        (s * basis[0][1] + t * basis[1][1]) % 2) == v)
    p, q = coordinates(f4_mul(z, basis[0])), coordinates(f4_mul(z, basis[1]))
    return (p[0], q[0], p[1], q[1])


def check_theorem_1():
    s2 = [m for m in matrices((0, 1)) if det(m)]
    check("Thm 1.1: the nonsingular 0/1 matrices are I, T, X, L, F, G", names(s2), "FGILTX")
    check("Thm 1.1: they are exactly the 0/1 matrices with odd determinant",
          s2, [m for m in matrices((0, 1)) if det(m) % 2])
    pts = ("inf", 0, 1)
    act = {m: projective_action(m, 2) for m in s2}
    check("Thm 1.1: they give all 6 permutations of {inf, 0, 1}",
          sorted(act.values(), key=str), sorted(permutations(pts), key=str))
    check("Thm 1.1: composition of permutations is the matrix product mod 2",
          [(x, y) for x in s2 for y in s2
           if act[matmul(x, y, 2)] != tuple(act[x][pts.index(p)] for p in act[y])], [])
    check("Thm 1.1: T, X, L are transpositions that fix inf, 1, 0",
          [[p for p, r in zip(pts, act[m]) if p == r] for m in (T, X, L)], [["inf"], [1], [0]])
    check("Thm 1.1: F is inf -> 1 -> 0 -> inf and G is inf -> 0 -> 1 -> inf",
          (act[F], act[G]), ((1, "inf", 0), (0, 1, "inf")))
    check("Thm 1: discriminants of I, T, X, L, F, G", [disc(m) for m in (I, T, X, L, F, G)], [0, 0, 4, 0, 5, 5])
    check("Thm 1: every one of the six has exactly one fate: empty, dead, collapse, collapse, live, live",
          [fate(m) for m in (I, T, X, L, F, G)],
          [["empty"], ["dead"], ["collapse"], ["collapse"], ["live"], ["live"]])
    check("Thm 1.2: conjugacy classes", conjugation_orbits(s2, s2), ["FG", "I", "LTX"])
    stab = [m for m in s2 if act[m][0] == "inf"]
    check("Thm 1.2: the stabiliser of inf", names(stab), "IT")
    check("Thm 1.2: orbits of conjugation by the stabiliser of inf are the four fates",
          conjugation_orbits(s2, stab), sorted({names(m for m in s2 if fate(m) == fate(k)) for k in s2}))
    check("Thm 1.2: X T X = L mod 2, so dead and collapse are conjugate",
          matmul(matmul(X, T, 2), X, 2), L)

    def clauses(m):
        a, b, c, d = m
        t, n = (a + d) % 2, det(m) % 2
        return (live(m), disc(m) == 5, (t, n) == (1, 1), irreducible(m, 2),
                m in (f4_matrix((0, 1), ((1, 0), (0, 1))), f4_matrix((1, 1), ((1, 0), (0, 1)))))

    check("Thm 1.3: live, D = 5, x^2+x+1, irreducible mod 2, multiplication by w or w^2 agree on all 16 matrices",
          [m for m in matrices((0, 1)) if len(set(clauses(m))) != 1], [])
    check("Thm 1.3: trace odd, order 3, no fixed point agree with live on the six",
          [NAME[m] for m in s2 if {(m[0] + m[3]) % 2 == 1, order_mod(m, 2) == 3,
                                   all(p != r for p, r in zip(pts, act[m]))} != {live(m)}], [])
    check("Thm 1.3: number of singular 0/1 matrices with odd trace (none is live)",
          sum(1 for m in matrices((0, 1)) if det(m) == 0 and (m[0] + m[3]) % 2), 6)
    f4 = [(1, 0), (0, 1), (1, 1)]
    check("Thm 1.3: in all 6 ordered bases of F_4 multiplication by w and w^2 is the pair F, G",
          {names((f4_matrix((0, 1), (u, v)), f4_matrix((1, 1), (u, v)))) for u in f4 for v in f4 if u != v}, {"FG"})
    check("Thm 1.3: in the basis (1, w) multiplication by w is G and by w^2 is F",
          (NAME[f4_matrix((0, 1), ((1, 0), (0, 1)))], NAME[f4_matrix((1, 1), ((1, 0), (0, 1)))]), ("G", "F"))
    # Z[phi], phi^2 = phi + 1, elements written (x, y) = x + y phi
    phi1, phi_phi = (0, 1), (1, 1)
    check("golden ring: multiplication by phi is F in the basis (phi, 1) and G in the basis (1, phi)",
          ((phi_phi[1], phi1[1], phi_phi[0], phi1[0]), (phi1[0], phi_phi[0], phi1[1], phi_phi[1])), (F, G))


# --------------------------------------------------------------------------
# Theorem 2: counts for every prime
# --------------------------------------------------------------------------

def product_counts(n):
    return Counter(b * c for b in range(1, n) for c in range(1, n))


def w_sum(n):
    """W(n): sum over 1 <= b, c < n and uv = bc of max(0, n - |u-v|)."""
    total = 0
    for m, mult in product_counts(n).items():
        for u in range(1, isqrt(m) + 1):
            if m % u == 0:
                v = m // u
                weight = max(0, n - (v - u))
                total += mult * (weight if u == v else 2 * weight)
    return total


LIVE = {2: 2, 3: 22, 5: 282, 7: 1338, 11: 9958, 13: 20446, 17: 64216, 19: 102804}
SINGULAR_MOD_P = {}


def check_theorem_2():
    counts = {}
    for p in LIVE:
        poly_irreducible = {(t, n) for t in range(p) for n in range(p)
                            if all((x * x - t * x + n) % p for x in range(p))}
        per_poly, per_bc = Counter(), Counter()
        n_live = n_irr = n_sing = nonzero_bc = 0
        bad = 0
        for m in matrices(range(p)):
            a, b, c, d = m
            key = ((a + d) % p, (a * d - b * c) % p)
            lv, ir = live(m), key in poly_irreducible
            n_live += lv
            n_sing += lv and key[1] == 0
            nonzero_bc += b * c != 0
            if ir:
                n_irr += 1
                per_poly[key] += 1
                per_bc[b, c] += 1
                bad += not (lv and b * c and a * d != b * c)
        counts[p] = (n_live, n_irr)
        SINGULAR_MOD_P[p] = n_sing
        check("Thm 2.1: p = %d, irreducible mod p => live, bc != 0, det != 0" % p, bad, 0)
        check("Thm 2.2: p = %d, number of irreducible quadratics %d, each for exactly p(p-1) = %d matrices"
              % (p, p * (p - 1) // 2, p * (p - 1)),
              (len(per_poly), set(per_poly.values())), (p * (p - 1) // 2, {p * (p - 1)}))
        check("Thm 2.2: p = %d, irreducible matrices are half of those with bc != 0: %d" % (p, n_irr),
              (2 * n_irr, nonzero_bc), ((p * p - p) ** 2, (p * p - p) ** 2))
        if p > 2:
            check("Thm 2.3: p = %d, p(p - ((-bc)/p))/2 irreducible pairs (a,d) for each b, c != 0" % p,
                  [(b, c) for b in range(1, p) for c in range(1, p)
                   if 2 * per_bc[b, c] != p * (p - jacobi(-b * c, p))], [])
        check("Thm 2.4: p = %d, number of live matrices %d = p^2(p-1)^2 - W(p)" % (p, LIVE[p]),
              (n_live, (p * p - p) ** 2 - w_sum(p)), (LIVE[p], LIVE[p]))
    check("Thm 2.5: live but reducible mod p for p = 2, 3, 5, 7, 11, 13, 17, 19",
          [counts[p][0] - counts[p][1] for p in LIVE], [0, 4, 82, 456, 3908, 8278, 27224, 44322])
    check("Thm 2.4: W(n) for n = 1..12", [w_sum(n) for n in range(1, 13)],
          [0, 2, 14, 46, 118, 220, 426, 648, 1024, 1488, 2142, 2750])
    check("Thm 2.4: the count n^2(n-1)^2 - W(n) agrees with enumeration for every n = 1..16",
          [n for n in range(1, 17)
           if sum(map(live, matrices(range(n)))) != (n * n - n) ** 2 - w_sum(n)], [])


# --------------------------------------------------------------------------
# Theorem 3 and Proposition 1: the converse
# --------------------------------------------------------------------------

def check_theorem_3():
    odd = primes_below(20000)[1:]
    bad = []
    for p in odd:
        m = (2, p - 1, 1, 0)
        if not (max(m) < p and disc(m) == 4 * p and live(m) and det(m) == 1 - p
                and (m[0] + m[3] - 2) % p == 0 and (det(m) - 1) % p == 0):
            bad.append(p)
    check("Thm 3.1: R_p = (2,p-1;1,0) is live with D = 4p and polynomial (x-1)^2 mod p for all %d odd primes < 20000"
          % len(odd), bad, [])
    check("Thm 3.1: R_2 = (2,1;1,0) is live and reducible mod 2, but 2 is not a digit",
          (live((2, 1, 1, 0)), irreducible((2, 1, 1, 0), 2)), (True, False))
    check("Thm 3.1: the four matrices over {0,1,2} that are live and reducible mod 3",
          sorted(m for m in matrices(range(3)) if live(m) and not irreducible(m, 3)),
          [(0, 1, 2, 2), (0, 2, 1, 2), (2, 1, 2, 0), (2, 2, 1, 0)])
    bad = []
    for p in odd[1:]:
        m = ((p + 1) // 2, 1, 1, 2)
        if not (max(m) < p and det(m) == p and live(m)):
            bad.append(p)
    check("Thm 3.2: Q_p = ((p+1)/2,1;1,2) is live with determinant p for 5 <= p < 20000", bad, [])
    check("Thm 3.2: number of live matrices that are singular mod p, p = 2, 3, 5, 7",
          [SINGULAR_MOD_P[p] for p in (2, 3, 5, 7)], [0, 0, 10, 64])
    check("Thm 3.3: live discriminants over {0,1} and over {0,1,2}",
          [live_discriminants(n) for n in (2, 3)], [[5], [5, 8, 12, 17, 20]])

    ws = {n: w_sum(n) for n in range(1, 151)}
    harmonic = [Fraction(0)]
    for k in range(1, 151):
        harmonic.append(harmonic[-1] + Fraction(1, k))
    check("Thm 3.4: n <= W(n) <= 8 n^3 (1 + 1/2 + ... + 1/(n-1)) for 2 <= n <= 150",
          [n for n in range(2, 151) if not n <= ws[n] <= 8 * n ** 3 * harmonic[n - 1]], [])
    quadruples = 0
    n = 24
    for m, mult in product_counts(n).items():
        quadruples += mult * sum(1 for u in range(1, m + 1) if m % u == 0 and abs(u - m // u) < n)
    images = []
    for x in range(1, n):
        for y in range(1, n):
            if gcd(x, y) == 1:
                for g in range(1, (n - 1) // x + 1):
                    for h in range(1, (n - 1) // y + 1):
                        if abs(g * y - x * h) < n:
                            images.append((g * x, y * h, g * y, x * h))
    check("Thm 3.4: n = 24, the parametrisation (x,y,g,h) hits each quadruple bc = uv once",
          (len(images), len(set(images))), (quadruples, quadruples))
    totient = [0] + [sum(1 for j in range(1, k + 1) if gcd(j, k) == 1) for k in range(1, 76)]
    bad = []
    for n in range(2, 151):
        s = sum(Fraction(totient[k], k * k) for k in range(1, n // 2 + 1))
        if not (ws[n] >= Fraction(n ** 3, 32) * s and 2 * s >= harmonic[n // 2]):
            bad.append(n)
    check("Prop. 1: W(n) >= (n^3/32) sum phi(k)/k^2 >= (n^3/64) sum 1/k over k <= n/2, for 2 <= n <= 150", bad, [])
    shares = [Fraction((p * p - p) ** 2 // 2, LIVE[p]) for p in LIVE]
    check("Thm 3.4: the share of irreducible matrices among the live ones is 1 at p = 2 and falls from 9/11 at p = 3 to 0.568... at p = 19",
          (shares[0], shares[1], shares == sorted(shares, reverse=True), int(1000 * shares[-1])),
          (1, Fraction(9, 11), True, 568))


# --------------------------------------------------------------------------
# Theorem 4: which prime decides which digits
# --------------------------------------------------------------------------

def live_discriminants(n):
    return sorted({dd for dd in (k * k + 4 * b * c for k in range(n) for b in range(n) for c in range(n))
                   if not is_square(dd)})


def check_theorem_4():
    ps = primes_below(3000)
    check("Thm 4: for digits 0..3 and q < 60 the direct test agrees with the test on discriminants",
          [q for q in ps if q < 60 for n in (2, 3, 4)
           if all(live(m) == irreducible(m, q) for m in matrices(range(n)))
           != all(inert(dd, q) for dd in live_discriminants(n))], [])
    deciding = {n: [q for q in ps if all(inert(dd, q) for dd in live_discriminants(n))] for n in range(2, 13)}
    check("Thm 4.1: q < 3000 decides {0,1} exactly for q = +-2 mod 5",
          deciding[2], [q for q in ps if q % 5 in (2, 3)])
    check("Thm 4.2: witnesses for D = 5, 8, 12, 17, 20",
          [disc(m) for m in ((1, 1, 1, 0), (1, 2, 1, 1), (2, 1, 2, 0), (1, 2, 2, 0), (2, 2, 2, 0))],
          [5, 8, 12, 17, 20])
    check("Thm 4.2: q < 3000 decides {0,1,2} exactly under the congruences mod 8, 12, 5, 17", deciding[3],
          [q for q in ps if q % 8 in (3, 5) and q % 12 in (5, 7) and q % 5 in (2, 3)
           and q % 17 in (3, 5, 6, 7, 10, 11, 12, 14)])
    check("Thm 4.2: the first five are 163, 173, 197, 283, 317", deciding[3][:5], [163, 173, 197, 283, 317])
    check("Thm 4.2: 163 decides all 81 matrices over {0,1,2} by root search",
          [m for m in matrices(range(3)) if live(m) != irreducible(m, 163)], [])
    units = [r for r in range(2040) if gcd(r, 2040) == 1]
    classes = {r for r in units if r % 24 in (5, 19) and r % 5 in (2, 3) and jacobi(r, 17) == -1}
    check("Thm 4.2: they are 32 of the 512 classes of units mod 2040", (len(classes), len(units)), (32, 512))
    many = primes_below(200000)
    hits = [q for q in many if q > 2 and all(inert(dd, q) for dd in (5, 8, 12, 17))]
    check("Thm 4.2: for q < 200000 the 32 classes give exactly the deciding primes",
          hits, [q for q in many if q % 2040 in classes])
    check("Thm 4.2: number of deciding primes below 200000 (1/16 of all 17984 primes would be 1124)",
          (len(hits), len(many)), (1140, 17984))
    check("remark on 163: every prime r < 41 is a non-residue mod 163, and 41 is a residue",
          ([r for r in primes_below(41) if jacobi(r, 163) != -1], jacobi(41, 163)), ([], 1))
    check("Thm 4.3: digits 0..n-1 with 4 <= n <= 12 are decided by no prime q < 3000",
          [deciding[n] for n in range(4, 13)], [[]] * 9)
    check("Thm 4.3: (2,1;1,0), (2,2;1,0), (0,3;2,0) are live with D = 8, 12, 24",
          [(live(m), disc(m)) for m in ((2, 1, 1, 0), (2, 2, 1, 0), (0, 3, 2, 0))],
          [(True, 8), (True, 12), (True, 24)])
    check("Thm 4.4: among p < 100 only p = 2 decides its own digits 0..p-1",
          [p for p in primes_below(100) if all(inert(dd, p) for dd in live_discriminants(p))], [2])


# --------------------------------------------------------------------------
# Theorem 5: some prime always works
# --------------------------------------------------------------------------

def crt(conditions):
    x, m = 0, 1
    for r, q in conditions:
        x += m * ((r - x) * pow(m, -1, q) % q)
        m *= q
    return x


def construct_prime(dd, extra):
    """The prime of the proof of Theorem 5: q outside extra with (dd/q) = -1."""
    e, r = dd, 2
    while r * r <= abs(e):
        while e % (r * r) == 0:
            e //= r * r
        r += 1
    sigma = sorted(set(odd_primes_of(dd)) | set(extra))
    if e not in (-1, 2, -2):
        ell = odd_primes_of(e)[0]
        s = next(x for x in range(2, ell) if jacobi(x, ell) == -1)
        conditions = [(1, 8)] + [(s if r == ell else 1, r) for r in sigma]
    else:
        conditions = [(7 if e == -1 else 5, 8)] + [(1, r) for r in sigma]
    big = crt(conditions)
    symbol = jacobi(e, big)
    q = next((q for q in odd_primes_of(big) if jacobi(e, q) == -1), None)
    return symbol, q, q is not None and q not in sigma and inert(dd, q)


def check_theorem_5():
    ps = primes_below(200)
    least = {}
    for dd in range(-2000, 2001):
        if dd % 4 in (0, 1) and not is_square(dd):
            least[dd] = next((q for q in ps if inert(dd, q)), None)
    check("Thm 5: each of the %d non-square discriminants |D| <= 2000 has an inert prime, the least one at most 37"
          % len(least), max(q or 10 ** 9 for q in least.values()), 37)
    tested = [dd for dd in range(-400, 401) if dd % 4 in (0, 1) and not is_square(dd)]
    result = [construct_prime(dd, (3, 5, 7)) for dd in tested]
    check("Thm 5: the construction of the proof gives an inert prime outside {3,5,7} and D for %d discriminants"
          % len(tested), [dd for dd, r in zip(tested, result) if not (r[0] == -1 and r[2])], [])


# --------------------------------------------------------------------------
# Theorem 6: digit matrices that fill GL_k(F_p)
# --------------------------------------------------------------------------

def determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1) ** j * rows[0][j] * determinant([r[:j] + r[j + 1:] for r in rows[1:]])
               for j in range(len(rows)) if rows[0][j])


def nonsingular_count(k, digits):
    """Number of k x k matrices over the digits with nonzero determinant."""
    if k == 1:
        return sum(1 for x in digits if x)
    if k == 2:
        prod = Counter(x * y for x in digits for y in digits)
        return sum(m * n for x, m in prod.items() for y, n in prod.items() if x != y)
    rows = list(product(digits, repeat=3))
    cross = Counter((b * f - c * e, c * d - a * f, a * e - b * d)
                    for a, b, c in rows for d, e, f in rows)
    return sum(mult for (u, v, w), mult in cross.items() for x, y, z in rows if u * x + v * y + w * z)


def gl_order(k, p):
    out = 1
    for i in range(k):
        out *= p ** k - p ** i
    return out


def padded(rows, k):
    n = len(rows)
    return [[rows[i][j] if i < n and j < n else int(i == j) for j in range(k)] for i in range(k)]


def check_theorem_6():
    table = {}
    for p in (2, 3, 5, 7):
        h = (p - 1) // 2
        for kind, digits in (("standard", range(p)), ("balanced", range(-h, h + 1))):
            if kind == "balanced" and p == 2:
                continue
            for k in (1, 2, 3):
                if k < 3 or p < 7:
                    table[k, p, kind] = (nonsingular_count(k, digits), gl_order(k, p))
    check("Thm 6.1: the number of nonsingular digit matrices is |GL_k(F_p)| only for k = 1, (2,2) standard, (2,3) balanced"
          " (k <= 3, p <= 5 and k <= 2, p = 7)",
          sorted(key for key, (m, n) in table.items() if m == n),
          sorted([key for key in table if key[0] == 1] + [(2, 2, "standard"), (2, 3, "balanced")]))
    check("Thm 6.1: no digit system gives fewer matrices than |GL_k(F_p)|",
          [key for key, (m, n) in table.items() if m < n], [])
    check("Thm 6.1: 174 nonsingular 3x3 matrices over {0,1} against 168; 11808 over {-1,0,1} against 11232",
          (table[3, 2, "standard"], table[3, 3, "balanced"]), ((174, 168), (11808, 11232)))
    j3, k3 = [[0, 1, 1], [1, 0, 1], [1, 1, 0]], [[1, 1, 1], [1, -1, 0], [1, 0, -1]]
    check("Thm 6.1: the two 3x3 witnesses have determinants 2 and 3, also after padding up to k = 6",
          {(determinant(padded(j3, k)), determinant(padded(k3, k))) for k in range(3, 7)}, {(2, 3)})
    bad = []
    for p in primes_below(600)[1:]:
        h = (p - 1) // 2
        std, bal = [[(p + 1) // 2, 1], [1, 2]], [[h, 1], [-1, 2]]
        if any(determinant(padded(std, k)) != p for k in range(2, 6)):
            bad.append(p)
        if p >= 5 and (h < 2 or any(determinant(padded(bal, k)) != p for k in range(2, 6))):
            bad.append(p)
    check("Thm 6.1: the 2x2 witnesses have determinant p for all odd p < 600, padded up to k = 5", bad, [])

    ternary = [m for m in matrices((-1, 0, 1)) if det(m)]
    points = ("inf", 0, 1, 2)
    perms = {m: projective_action(m, 3) for m in ternary}
    check("Thm 6.2: 48 nonsingular matrices over {-1,0,1}, all nonsingular mod 3",
          (len(ternary), [m for m in ternary if det(m) % 3 == 0]), (48, []))
    check("Thm 6.2: they give all 24 permutations of the 4 points, each from a pair M, -M",
          (len(set(perms.values())), set(Counter(perms.values()).values()),
           all(perms[m] == perms[tuple(-x for x in m)] for m in ternary)), (24, {2}, True))
    dictionary = Counter((cycle_type(perms[m], points), disc(m), abs(det(m)),
                          m[1] == m[2] == 0 and m[0] == m[3]) for m in ternary)
    check("Thm 6.2: cycle type, D, |det|, scalar or not, with the number of matrices", dictionary, Counter({
        ((1, 1, 1, 1), 0, 1, True): 2,
        ((3, 1), 0, 1, False): 8, ((3, 1), -3, 1, False): 8,
        ((2, 1, 1), 4, 1, False): 12,
        ((2, 2), 8, 2, False): 4, ((2, 2), -4, 1, False): 2,
        ((4,), 5, 1, False): 8, ((4,), -4, 2, False): 4}))
    irr = [m for m in ternary if irreducible(m, 3)]
    alive = [m for m in matrices((-1, 0, 1)) if live(m)]
    check("Thm 6.3: 18 matrices over {-1,0,1} are irreducible mod 3, exactly those with D in {-4, 5, 8}",
          (len(irr), irr == [m for m in ternary if disc(m) in (-4, 5, 8)]), (18, True))
    check("Thm 6.3: 26 are live, exactly those with D in {-4, -3, 5, 8}",
          (len(alive), alive == [m for m in matrices((-1, 0, 1)) if disc(m) in (-4, -3, 5, 8)]), (26, True))
    check("Thm 6.3: the 8 live matrices that are reducible mod 3 have D = -3",
          Counter(disc(m) for m in alive if not irreducible(m, 3)), Counter({-3: 8}))
    bad = []
    for p in primes_below(20000)[1:]:
        h = (p - 1) // 2
        m = (1, 1, -1, 0) if p == 3 else (1, 2, h, -1)
        if not (max(map(abs, m)) <= h and live(m) and disc(m) == (-3 if p == 3 else 4 * p)):
            bad.append(p)
    check("Thm 6.4: the balanced witnesses are live with D divisible by p for all odd p < 20000", bad, [])


def main():
    check_lemma_1()
    check_theorem_1()
    check_theorem_2()
    check_theorem_3()
    check_theorem_4()
    check_theorem_5()
    check_theorem_6()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
