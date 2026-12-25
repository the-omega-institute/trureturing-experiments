"""Finite replay for norm-decided-quaternion-guards.md: when the reduced norm decides a quaternion guard.

An element of the quaternion algebra (a,b)_Q is a 4-tuple of Fractions in the basis 1, i, j, k with
i^2 = a, j^2 = b, ij = -ji = k.  An order is given by a Z-basis e_1..e_4, and an element of the order
by its integer coordinate vector in that basis.  Sublattices of an order are kept in Hermite normal
form.  Two sets that are both unions of cosets of mO (a guard, a principal ideal, a set
{x : n | N(x)}) are compared exactly by running over all m^4 cosets.  Refutations are explicit
elements, checked exactly.

  Part 1  six maximal orders: maximality, ramified primes, Lemmas 14 and 15, Theorem 1 for 80 elements b
  Part 2  the left ideals of small norm in an order of discriminant 11 (Theorem 2)
  Part 3  fraction guards in four maximal orders (Theorem 3)
  Part 4  the Hurwitz order: Lemmas 9, 16, 17, 18, Theorems 4 and 5, Proposition 6
  Part 5  the Lipschitz order (Lemma 19, Theorem 7)

The numbers refer to the note.  Theorem 8 (number fields) is not tested.  "Sampled" marks inputs from a
fixed generator.
Standard library only, no input.

Run:
    python3 experiments/quantum-geometry/ch38-structure-theorems/norm-decided-quaternion-guards.py
"""

import itertools
import math
import sys
from fractions import Fraction as Fr

FAILURES = 0
CHECKS = 0


def check(label, got, expected):
    global FAILURES, CHECKS
    CHECKS += 1
    if got == expected:
        print("ok   " + label)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected))


class Generator:
    """64-bit linear congruential generator, so that samples do not depend on the Python version."""

    def __init__(self, seed):
        self.state = seed

    def below(self, n):
        self.state = (self.state * 6364136223846793005 + 1442695040888963407) % 2 ** 64
        return (self.state >> 33) % n

    def between(self, lo, hi):
        return lo + self.below(hi - lo + 1)

    def choice(self, items):
        return items[self.below(len(items))]


# ---------------------------------------------------------------------------
# Arithmetic
# ---------------------------------------------------------------------------

def factor(n):
    n, out, p = abs(n), {}, 2
    while p * p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def primes_upto(n):
    return [p for p in range(2, n + 1) if all(p % r for r in range(2, math.isqrt(p) + 1))]


def is_pow2(n):
    return n > 0 and n & (n - 1) == 0


def sigma(n):
    return sum(t for t in range(1, n + 1) if n % t == 0)


def odd_part(n):
    while n % 2 == 0:
        n //= 2
    return n


def hilbert(a, b, p):
    """The Hilbert symbol (a, b)_p for nonzero integers a, b and a prime p."""
    def split(x):
        v = 0
        while x % p == 0:
            x //= p
            v += 1
        return v, x
    al, u = split(a)
    be, v = split(b)
    if p != 2:
        def leg(x):
            return 1 if pow(x % p, (p - 1) // 2, p) == 1 else -1
        return (-1) ** ((al * be * (p - 1) // 2) % 2) * leg(u) ** be * leg(v) ** al

    def eps(x):
        return ((x - 1) // 2) % 2

    def om(x):
        return ((x * x - 1) // 8) % 2
    return (-1) ** ((eps(u) * eps(v) + al * om(v) + be * om(u)) % 2)


def ramified_primes(a, b):
    return sorted(p for p in factor(2 * a * b) if hilbert(a, b, p) == -1)


def det(M):
    M = [[Fr(x) for x in row] for row in M]
    n, d = len(M), Fr(1)
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c] != 0), None)
        if piv is None:
            return Fr(0)
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            d = -d
        d *= M[c][c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            M[r] = [s - f * t for s, t in zip(M[r], M[c])]
    return d


def inverse(M):
    n = len(M)
    A = [[Fr(x) for x in row] + [Fr(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    for c in range(n):
        piv = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[piv] = A[piv], A[c]
        pv = A[c][c]
        A[c] = [x / pv for x in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [row[n:] for row in A]


def hnf(rows):
    """Row Hermite normal form of the Z-span of integer vectors of length 4 (nonzero rows only)."""
    M = [list(r) for r in rows if any(r)]
    r0 = 0
    for c in range(4):
        while True:
            nz = [i for i in range(r0, len(M)) if M[i][c] != 0]
            if not nz:
                break
            p = min(nz, key=lambda i: abs(M[i][c]))
            M[r0], M[p] = M[p], M[r0]
            clean = True
            for i in range(r0 + 1, len(M)):
                if M[i][c]:
                    f = M[i][c] // M[r0][c]
                    M[i] = [x - f * y for x, y in zip(M[i], M[r0])]
                    clean = clean and M[i][c] == 0
            if clean:
                break
        if r0 < len(M) and M[r0][c] != 0:
            if M[r0][c] < 0:
                M[r0] = [-x for x in M[r0]]
            for i in range(r0):
                f = M[i][c] // M[r0][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[r0])]
            r0 += 1
        M = M[:r0] + [r for r in M[r0:] if any(r)]
    return tuple(tuple(r) for r in M[:r0])


def lcm_all(xs):
    out = 1
    for x in xs:
        out = out * x // math.gcd(out, x)
    return out


# ---------------------------------------------------------------------------
# Quaternion algebras and orders
# ---------------------------------------------------------------------------

class Algebra:
    def __init__(self, a, b):
        self.a, self.b = a, b

    def mul(self, x, y):
        a, b = self.a, self.b
        x0, x1, x2, x3 = x
        y0, y1, y2, y3 = y
        return (x0 * y0 + a * x1 * y1 + b * x2 * y2 - a * b * x3 * y3,
                x0 * y1 + x1 * y0 - b * x2 * y3 + b * x3 * y2,
                x0 * y2 + x2 * y0 + a * x1 * y3 - a * x3 * y1,
                x0 * y3 + x3 * y0 + x1 * y2 - x2 * y1)

    def norm(self, x):
        return x[0] ** 2 - self.a * x[1] ** 2 - self.b * x[2] ** 2 + self.a * self.b * x[3] ** 2

    @staticmethod
    def trace(x):
        return 2 * x[0]

    @staticmethod
    def conj(x):
        return (x[0], -x[1], -x[2], -x[3])

    def inv(self, x):
        n = Fr(self.norm(x))
        return tuple(Fr(t) / n for t in self.conj(x))

    def power(self, x, k):
        r = (1, 0, 0, 0)
        for _ in range(k):
            r = self.mul(r, x)
        return r


def add(x, y):
    return tuple(u + v for u, v in zip(x, y))


def scale(c, x):
    return tuple(c * u for u in x)


class Order:
    def __init__(self, name, a, b, basis):
        self.name, self.A = name, Algebra(a, b)
        self.E = [tuple(Fr(t) for t in e) for e in basis]
        self.Einv = inverse(self.E)
        self.ram = ramified_primes(a, b)
        E, A = self.E, self.A
        self.g = [[int(A.norm(E[i])) if i == j else
                   int(A.norm(add(E[i], E[j])) - A.norm(E[i]) - A.norm(E[j])) for j in range(4)]
                  for i in range(4)]
        self.trv = [int(A.trace(e)) for e in E]

    def coords(self, x):
        return tuple(sum(Fr(x[r]) * self.Einv[r][c] for r in range(4)) for c in range(4))

    def contains(self, x):
        return all(t.denominator == 1 for t in self.coords(x))

    def elt(self, c):
        return tuple(sum(Fr(c[r]) * self.E[r][k] for r in range(4)) for k in range(4))

    def icoords(self, x):
        c = self.coords(x)
        assert all(t.denominator == 1 for t in c)
        return tuple(int(t) for t in c)

    def qform(self, c):
        """N(sum c_i e_i) as an integer quadratic form in the coordinates."""
        g = self.g
        return (sum(g[i][i] * c[i] * c[i] for i in range(4))
                + sum(g[i][j] * c[i] * c[j] for i in range(4) for j in range(i + 1, 4)))

    def tr_c(self, c):
        return sum(t * x for t, x in zip(self.trv, c))

    def right_matrix(self, y):
        """Rows: coordinates of e_a y.  Coordinates of x y are c . R for x with coordinates c."""
        return [self.coords(self.A.mul(e, y)) for e in self.E]

    def left_matrix(self, y):
        """Rows: coordinates of y e_a.  Coordinates of y x are c . R."""
        return [self.coords(self.A.mul(y, e)) for e in self.E]

    def is_maximal_order(self):
        A, E = self.A, self.E
        ring = (self.contains((1, 0, 0, 0))
                and all(self.contains(A.mul(e, f)) for e in E for f in E)
                and all(Fr(A.norm(e)).denominator == 1 and Fr(A.trace(e)).denominator == 1 for e in E))
        disc = math.prod(self.ram)
        T = [[A.trace(A.mul(e, f)) for f in E] for e in E]
        return ring, abs(det(T)), disc * disc

    # lattices of the order, in coordinates
    def lattice_nrd(self, L):
        """gcd of the norms of the elements of the lattice with basis rows L."""
        vals = [self.qform(v) for v in L]
        for i in range(len(L)):
            for j in range(i + 1, len(L)):
                vals.append(self.qform(add(L[i], L[j])) - vals[i] - vals[j])
        g = 0
        for v in vals:
            g = math.gcd(g, v)
        return g

    def principal(self, b):
        return hnf([self.icoords(self.A.mul(e, b)) for e in self.E])

    def guard(self, q, side="left"):
        """Basis (HNF) of {x in O : x q in O} (left) or {x in O : q x in O} (right)."""
        R = self.right_matrix(q) if side == "left" else self.left_matrix(q)
        D = lcm_all([t.denominator for row in R for t in row])
        gens = [tuple(D * int(i == j) for j in range(4)) for i in range(4)]
        gens += [tuple(int(R[i][j] * D) for i in range(4)) for j in range(4)]
        W = hnf(gens)
        Winv = inverse(W)
        dual = [tuple(D * Winv[i][k] for k in range(4)) for i in range(4)]
        assert all(t.denominator == 1 for r in dual for t in r)
        return hnf([tuple(int(t) for t in r) for r in zip(*dual)])

    def guard_test(self, q, side="left"):
        """(m, A) with x q in O  <=>  (c . A) = 0 mod m for x with coordinates c."""
        R = self.right_matrix(q) if side == "left" else self.left_matrix(q)
        m = lcm_all([t.denominator for row in R for t in row])
        return m, [[int(t * m) for t in row] for row in R]


def vec_mat_mod(c, A, m):
    return all(sum(c[r] * A[r][k] for r in range(4)) % m == 0 for k in range(4))


def coset_vectors(m):
    return itertools.product(range(m), repeat=4)


h, q4 = Fr(1, 2), Fr(1, 4)
ORDERS = [
    Order("Hurwitz order of (-1,-1)", -1, -1, [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (h, h, h, h)]),
    Order("Z<1,i,(1+j)/2,(i+k)/2> in (-1,-3)", -1, -3, [(1, 0, 0, 0), (0, 1, 0, 0), (h, 0, h, 0), (0, h, 0, h)]),
    Order("Z<(1+j+k)/2,(i+2j+k)/4,j,k> in (-2,-5)", -2, -5, [(h, 0, h, h), (0, q4, h, q4), (0, 0, 1, 0), (0, 0, 0, 1)]),
    Order("Z<1,i,j,(1+i+j+k)/2> in (-1,3)", -1, 3, [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (h, h, h, h)]),
    Order("Z<1,i,(1+j)/2,(i+k)/2> in (-1,-7)", -1, -7, [(1, 0, 0, 0), (0, 1, 0, 0), (h, 0, h, 0), (0, h, 0, h)]),
    Order("M_2(Z) in (1,1)", 1, 1, [(h, h, 0, 0), (h, -h, 0, 0), (0, 0, h, h), (0, 0, h, -h)]),
]
EXPECTED_RAM = [[2], [3], [5], [2, 3], [7], []]

# ---------------------------------------------------------------------------
# Part 1: Theorem 1 in six maximal orders
# ---------------------------------------------------------------------------

PI = {}  # (order index, p) -> an element pi with p | N(pi), p not dividing tr(pi), or None


def find_pi(oi, O, p):
    """An element pi of O with p | N(pi) and p not dividing tr(pi), searched by growing coordinates."""
    if (oi, p) not in PI:
        PI[oi, p] = None
        for R in range(1, p // 2 + 2):
            c = next((c for c in itertools.product(range(-R, R + 1), repeat=4)
                      if O.qform(c) % p == 0 and O.tr_c(c) % p != 0), None)
            if c is not None:
                PI[oi, p] = O.elt(c)
                break
    return PI[oi, p]


for oi, O in enumerate(ORDERS):
    ring, dt, d2 = O.is_maximal_order()
    check("(T1) %s: an order with |det tr(e_a e_b)| = %d = disc^2, ramified primes %s, so maximal"
          % (O.name, dt, O.ram), (ring, dt, O.ram), (True, d2, EXPECTED_RAM[oi]))
    found = []
    for p in primes_upto(13):
        pi = next((c for c in coset_vectors(p) if O.qform(c) % p == 0 and O.tr_c(c) % p != 0), None)
        PI[oi, p] = None if pi is None else O.elt(pi)
        found.append(pi is not None)
    check("(T1, L14, L15) %s: modulo pO, an x with p | N(x) and p not dividing tr(x) exists exactly at the "
          "split primes p <= 13" % O.name, found, [p not in O.ram for p in primes_upto(13)])


def theorem1_on(oi, O):
    """Theorem 1 for all 80 nonzero b with coordinates in {-1,0,1}; returns (bad, counts)."""
    A = O.A
    bad, counts = 0, {"(ii) holds": 0, "(ii) fails": 0, "N(b)=0": 0}
    for cb in itertools.product((-1, 0, 1), repeat=4):
        if not any(cb):
            continue
        b = O.elt(cb)
        n = int(A.norm(b))
        if n == 0:
            counts["N(b)=0"] += 1
            # (ii) fails: every prime divides 0 and none ramifies; (iii) fails at every p <= 13;
            # conj(cb) has norm 0 and is not in Ob, because y conj(b) = 0 for y in Ob.
            c = next(e for e in O.E if A.trace(A.mul(e, b)) != 0)
            psi = A.conj(A.mul(c, b))
            bad += not (O.ram == [] and all(PI[oi, p] is not None for p in primes_upto(13))
                        and O.contains(psi) and A.norm(psi) == 0 and any(A.mul(psi, A.conj(b))))
            continue
        ps = sorted(factor(n))
        Rb = [[int(t) for t in row] for row in O.right_matrix(A.conj(b))]   # x in Ob <=> x conj(b) in nO
        if all(p in O.ram for p in ps):
            counts["(ii) holds"] += 1
            m = abs(n)
            for c in coset_vectors(m):     # (i): Ob = {x : n | N(x)}, both unions of cosets of nO
                if vec_mat_mod(c, Rb, m) != (O.qform(c) % m == 0):
                    bad += 1
                    break
            bad += any(PI[oi, p] is not None for p in ps)   # (iii) holds exactly modulo pO
            continue
        counts["(ii) fails"] += 1
        p = next(p for p in ps if p not in O.ram)
        pi = find_pi(oi, O, p)
        if pi is None:
            bad += 1
            continue
        k = factor(n)[p]
        n1 = n // p ** k

        def in_Ob(x):
            return O.contains(A.mul(x, A.inv(b)))
        # not (iii): pi.  not (i): the trace-trick pair, whose sum is an integer prime to p.
        plus, minus = scale(n1, A.power(pi, k)), scale(n1, A.power(A.conj(pi), k))
        s = add(plus, minus)
        bad += not (A.norm(pi) % p == 0 and A.trace(pi) % p != 0)
        bad += not (O.contains(plus) and O.contains(minus) and A.norm(plus) % n == 0
                    and A.norm(minus) % n == 0 and s[1] == s[2] == s[3] == 0 and s[0] % p != 0
                    and not (in_Ob(plus) and in_Ob(minus)))
        # not (i'): two elements of equal norm, one in Ob and one not
        if O.contains(scale(Fr(1, p), b)):
            psi = scale(Fr(1, p), A.mul(A.mul(pi, pi), b))
            mate = scale(Fr(A.norm(pi), p), b)
        else:
            x = next((e for e in O.E if A.trace(A.mul(e, b)) % p != 0), None)
            if x is None:
                bad += 1
                continue
            mate = A.mul(x, b)
            psi = A.conj(mate)
        bad += not (O.contains(psi) and A.norm(psi) == A.norm(mate) and in_Ob(mate) and not in_Ob(psi))
    return bad, counts


for oi, O in enumerate(ORDERS):
    bad, counts = theorem1_on(oi, O)
    check("(T1) %s: all 80 nonzero b with coordinates in {-1,0,1}: if (ii) holds, Ob = {x : N(b) | N(x)} "
          "on all cosets of N(b)O and (iii) holds modulo pO; if (ii) fails, explicit elements refute (i), "
          "(i') and (iii); counts %s" % (O.name, counts), bad, 0)

# ---------------------------------------------------------------------------
# Part 2: Theorem 2 in the order of discriminant 11
# ---------------------------------------------------------------------------

O11 = Order("Z<1,i,(1+j)/2,(i+k)/2> in (-1,-11)", -1, -11, [(1, 0, 0, 0), (0, 1, 0, 0), (h, 0, h, 0), (0, h, 0, h)])
ring, dt, d2 = O11.is_maximal_order()
check("(T2) %s: maximal order, |det tr(e_a e_b)| = %d, ramified primes %s" % (O11.name, dt, O11.ram),
      (ring, dt, O11.ram), (True, 121, [11]))

LEFT = [[[int(t) for t in row] for row in O11.left_matrix(e)] for e in O11.E]


def planes(p):
    """All 2-dimensional subspaces of F_p^4, in reduced row echelon form."""
    for i, j in itertools.combinations(range(4), 2):
        free1 = [t for t in range(i + 1, 4) if t != j]
        free2 = list(range(j + 1, 4))
        for f1 in itertools.product(range(p), repeat=len(free1)):
            for f2 in itertools.product(range(p), repeat=len(free2)):
                v1, v2 = [0] * 4, [0] * 4
                v1[i], v2[j] = 1, 1
                for t, x in zip(free1, f1):
                    v1[t] = x
                for t, x in zip(free2, f2):
                    v2[t] = x
                yield (i, j, tuple(v1), tuple(v2))


def in_plane(P, c, p):
    i, j, v1, v2 = P
    return all((c[t] - c[i] * v1[t] - c[j] * v2[t]) % p == 0 for t in range(4))


def left_ideals_mod(p):
    """Left ideals I with pO <= I <= O and [O : I] = p^2, as planes of O/pO."""
    out = []
    for P in planes(p):
        stable = all(in_plane(P, tuple(sum(v[r] * Lm[r][k] for r in range(4)) for k in range(4)), p)
                     for v in (P[2], P[3]) for Lm in LEFT)
        if stable:
            out.append(P)
    return out


def ideal_basis(P, p):
    return hnf([P[2], P[3]] + [tuple(p * int(s == t) for t in range(4)) for s in range(4)])


IDEALS = {p: left_ideals_mod(p) for p in (2, 3, 5, 7, 11)}
check("(T2) %s: numbers of left ideals I with pO <= I and [O:I] = p^2 for p = 2, 3, 5, 7, 11 (p+1 at split p, "
      "1 at the ramified prime)" % O11.name, [len(IDEALS[p]) for p in (2, 3, 5, 7, 11)], [3, 4, 6, 8, 1])
nrds = [O11.lattice_nrd(ideal_basis(P, p)) == p and abs(det(ideal_basis(P, p))) == p * p
        for p in IDEALS for P in IDEALS[p]]
check("(T2) each of these 22 ideals has reduced norm p (gcd of the norms of its elements)", all(nrds), True)
eq = {p: [all(in_plane(P, c, p) == (O11.qform(c) % p == 0) for c in coset_vectors(p)) for P in IDEALS[p]]
      for p in IDEALS}
check("(T2) an ideal of prime norm p equals {x : p | N(x)} (tested on all cosets of pO) exactly when p = 11",
      {p: eq[p] for p in eq}, {2: [False] * 3, 3: [False] * 4, 5: [False] * 6, 7: [False] * 8, 11: [True]})

# which ideals are principal: the norm form is positive definite, so elements of norm p are finite in number
Ginv = inverse([[Fr(O11.g[i][j]) if i == j else Fr(O11.g[min(i, j)][max(i, j)], 2) for j in range(4)]
                for i in range(4)])


def elements_of_norm(O, Gi, n):
    bounds = [math.isqrt(int(n * Gi[i][i])) + 1 for i in range(4)]
    return [c for c in itertools.product(*[range(-B, B + 1) for B in bounds]) if O.qform(c) == n]


units = elements_of_norm(O11, Ginv, 1)
principal = {}
for p in (2, 3, 5, 7):
    gens = elements_of_norm(O11, Ginv, p)
    principal[p] = sum(any(in_plane(P, tuple(x % p for x in g), p) for g in gens) for P in IDEALS[p])
    principal["count %d" % p] = len(gens) // len(units)
pr = [principal[p] for p in (2, 3, 5, 7)]
check("(T2) %s has %d units; of the 3, 4, 6, 8 ideals of norm 2, 3, 5, 7 exactly %s are principal "
      "(= elements of norm p / units), so some are not" % (O11.name, len(units), pr),
      ([principal[p] for p in (2, 3, 5, 7)] == [principal["count %d" % p] for p in (2, 3, 5, 7)],
       any(principal[p] < len(IDEALS[p]) for p in (2, 3, 5, 7))), (True, True))

# composite norms 6 = 2*3 (exact) and 22 = 2*11 (witness)
bad = 0
for P2 in IDEALS[2]:
    for P3 in IDEALS[3]:
        same = all((in_plane(P2, c, 2) and in_plane(P3, c, 3)) == (O11.qform(c) % 6 == 0) for c in coset_vectors(6))
        bad += same
    y = next(c for c in coset_vectors(2) if O11.qform(c) % 2 == 0 and not in_plane(P2, c, 2))
    psi = tuple(11 * t for t in y)     # 22 | N(psi), but psi is not in I_2, hence not in I_2 n I_11
    bad += not (O11.qform(psi) % 22 == 0 and not in_plane(P2, psi, 2))
check("(T2) none of the 12 ideals I_2 n I_3 of norm 6 equals {x : 6 | N(x)} (all cosets of 6O), and none of "
      "the 3 ideals of norm 22 equals {x : 22 | N(x)} (explicit element)", bad, 0)


def in_lattice(K, c):
    Kinv = inverse(K)
    return all(sum(Fr(c[r]) * Kinv[r][k] for r in range(4)).denominator == 1 for k in range(4))


def crt_lattice(parts):
    """The left ideal {x : x mod p in P for each (P, p)} for distinct primes p, as an HNF basis."""
    M = math.prod(p for _, p in parts)
    gens = [tuple(M * int(s == t) for t in range(4)) for s in range(4)]
    for P, p in parts:
        r = M // p
        e = r * pow(r % p, -1, p)
        gens += [tuple(e * x for x in P[2]), tuple(e * x for x in P[3])]
    return hnf(gens)


def refute_norm_decided(O, K, p, pi):
    """Theorem 2, proof of (b) => (c): two elements of O of equal norm, the first in the left ideal K and the
    second not, for a split prime p dividing nrd(K)."""
    A = O.A
    m = 0
    while all(t % p ** (m + 1) == 0 for v in K for t in v):
        m += 1
    J = [O.elt(tuple(t // p ** m for t in v)) for v in K]
    if O.lattice_nrd([tuple(t // p ** m for t in v) for v in K]) % p == 0:
        y = next((A.mul(o, x) for o in O.E for x in J if A.trace(A.mul(o, x)) % p != 0), None)
        if y is None:
            return False
        inside, outside = scale(p ** m, y), scale(p ** m, A.conj(y))
    else:
        j = next(x for x in J + [add(x, y) for x, y in itertools.combinations(J, 2)] if A.norm(x) % p != 0)
        inside = scale(p ** m * Fr(A.norm(pi), p), j)
        outside = scale(Fr(p) ** (m - 1), A.mul(A.mul(pi, pi), j))
    return (O.contains(inside) and O.contains(outside) and A.norm(inside) == A.norm(outside)
            and in_lattice(K, O.coords(inside)) and not in_lattice(K, O.coords(outside)))


tests = [(ideal_basis(P, p), p) for p in (2, 3, 5, 7) for P in IDEALS[p]]
tests += [(crt_lattice([(P2, 2), (P3, 3)]), 2) for P2 in IDEALS[2] for P3 in IDEALS[3]]
tests += [(crt_lattice([(P2, 2), (IDEALS[11][0], 11)]), 2) for P2 in IDEALS[2]]
tests += [(hnf([tuple(2 * t for t in v) for v in ideal_basis(P, p)]), 2) for p in (2, 3) for P in IDEALS[p]]
tests += [(hnf([tuple(p * int(s == t) for t in range(4)) for s in range(4)]), p) for p in (2, 3, 5)]
ok = [refute_norm_decided(O11, K, p, find_pi(-1, O11, p)) and abs(det(K)) == O11.lattice_nrd(K) ** 2
      for K, p in tests]
check("(T2) no left ideal with a split prime p | nrd(I) is norm-decided: explicit pairs of equal norm, one in I and "
      "one not, for the 21 ideals of norm 2, 3, 5, 7, the 12 of norm 6, the 3 of norm 22, 2I for the 7 ideals I "
      "of norm 2, 3, and 2O, 3O, 5O (%d ideals)" % len(tests), ok, [True] * len(tests))

# ---------------------------------------------------------------------------
# Part 3: Theorem 3, fraction guards
# ---------------------------------------------------------------------------

gen = Generator(20261224)


def random_element(O, R):
    while True:
        x = O.elt(tuple(gen.between(-R, R) for _ in range(4)))
        if O.A.norm(x) != 0:
            return x


def denominator_primes(O, q):
    out = set()
    for t in O.coords(q):
        out |= set(factor(t.denominator))
    return out


def fraction_guard_case(O, q, side):
    """Returns (I_q = S_q on cosets, inclusion I_q <= S_q, nrd(I_q), [O : I_q])."""
    A = O.A
    dq = Fr(A.norm(q)).denominator
    m, Amat = O.guard_test(q, side)
    M = m * dq // math.gcd(m, dq)
    equal, incl = True, True
    for c in coset_vectors(M):
        g = vec_mat_mod(c, Amat, m)
        s = O.qform(c) % dq == 0
        if g and not s:
            incl = False
        if g != s:
            equal = False
    K = O.guard(q, side)
    ideal = all(in_lattice(K, O.coords(A.mul(e, O.elt(v)) if side == "left" else A.mul(O.elt(v), e)))
                for e in O.E for v in K)
    return equal and ideal, incl and ideal, O.lattice_nrd(K), abs(det(K)), dq


for oi in (0, 3, 5, 4):
    O = ORDERS[oi]
    A = O.A
    tally = {"equal": 0, "unequal": 0}
    bad = 0
    tested = 0
    while tested < 24:
        if tested % 2 == 0 and O.ram:
            r = gen.choice(O.ram)
            q = scale(Fr(1, r ** gen.between(1, 2)), random_element(O, 2))
        else:
            q = A.mul(random_element(O, 1), A.inv(random_element(O, 1)))
        dq = Fr(A.norm(q)).denominator
        m = O.guard_test(q)[0]
        if A.norm(q) == 0 or m * dq // math.gcd(m, dq) > 10:
            continue
        tested += 1
        loc = denominator_primes(O, q) <= set(O.ram)
        for side in ("left", "right"):
            equal, incl, n, idx, d = fraction_guard_case(O, q, side)
            ram_ok = all(p in O.ram for p in factor(n))
            bad += not (incl and idx == n * n and equal == ram_ok == loc and (not equal or n == d))
        tally["equal" if loc else "unequal"] += 1
    check("(T3) %s: 24 sampled q, left and right guards: I_q is a one-sided ideal, I_q <= S_q, "
          "[O:I_q] = nrd(I_q)^2, and "
          "[I_q = S_q] <=> [nrd(I_q) has only ramified primes] <=> [q integral at the split primes], "
          "then nrd(I_q) = d(q); %s" % (O.name, tally), bad, 0)

# ---------------------------------------------------------------------------
# Part 4: the Hurwitz order
# ---------------------------------------------------------------------------

H = ORDERS[0]
QA = H.A
OMEGA = (h, h, h, h)


def hurwitz_by_norm(maxn):
    """n -> list of Hurwitz elements of norm n, in doubled integer coordinates (all of one parity)."""
    R = math.isqrt(4 * maxn)
    out = {n: [] for n in range(maxn + 1)}
    for X in itertools.product(range(-R, R + 1), repeat=4):
        if len({t % 2 for t in X}) == 1:
            s = X[0] ** 2 + X[1] ** 2 + X[2] ** 2 + X[3] ** 2
            if s <= 4 * maxn:
                out[s // 4].append(X)
    return out


BYN = hurwitz_by_norm(40)


def undouble(X):
    return tuple(Fr(t, 2) for t in X)


def dmul(X, Y):
    Z = QA.mul(X, Y)
    return tuple(z // 2 for z in Z)


def d_in_H(X):
    return len({t % 2 for t in X}) == 1


# Lemma 16: the order, its units, parity
units = BYN[1]
closed = all(H.contains(QA.mul(e, f)) for e in H.E for f in H.E)
parity = all(
    (not all(t.denominator == 1 for t in H.elt(c))) <= (H.qform(c) % 2 == 1)
    and (H.qform(c) % 2 == 0) <= (all(t.denominator == 1 for t in H.elt(c)) and sum(H.elt(c)) % 2 == 0)
    for c in coset_vectors(2))
check("(L16) H is closed under products, has 24 units, half-integral elements have odd norm, elements of "
      "even norm lie in L with even coordinate sum (all 16 cosets of 2H)", (closed, len(units), parity), (True, 24, True))

# Lemma 17: the prime 2
one_i = (1, 1, 0, 0)
ok = []
for k in range(5):
    Rk = [[int(t) for t in row] for row in H.right_matrix(QA.power(QA.conj(one_i), k))]   # x (1-i)^k
    ok.append(all(vec_mat_mod(c, Rk, 2 ** k) == (H.qform(c) % 2 ** k == 0) for c in coset_vectors(2 ** k)))
check("(L17) H(1+i)^k = {x in H : 2^k | N(x)} for k = 0..4, on all 16^k cosets of 2^k H; (1+i)^2 = 2i; "
      "H(1+i) = (1+i)H", (ok, QA.mul(one_i, one_i), H.principal(one_i) == hnf([H.icoords(QA.mul(one_i, e)) for e in H.E])),
      ([True] * 5, (0, 2, 0, 0), True))
R2 = True
for X in itertools.product(range(-4, 5), repeat=4):
    for s in (1, 3, 5):
        for D in (1, 2, 4, 8):
            x = tuple(Fr(t, s * D) for t in X)
            if any(X) and Fr(QA.norm(x)).denominator % 2 == 1:
                R2 = R2 and H.contains(scale(s, x))
check("(L17) (R_2) for H: every x = X/(sD), |X_t| <= 4, s in {1,3,5}, D in {1,2,4,8}, with N(x) in Z_(2) "
      "has sx in H", R2, True)

# Lemma 9: the trace congruence
bad = 0
for _ in range(300):
    pi = tuple(gen.between(-9, 9) for _ in range(4))
    n, t = QA.norm(pi), QA.trace(pi)
    for p in (factor(n) if n else {}):
        bad += any((QA.trace(QA.power(pi, k)) - t ** k) % p for k in range(1, 9))
check("(L9) tr(pi^k) = tr(pi)^k mod p for every prime p | N(pi), k <= 8, 300 sampled pi in L", bad, 0)

# Lemma 18 (odd primes): pi = 1 + x i + y j with p | N(pi)
bad = 0
for p in primes_upto(200)[1:]:
    x, y = next((x, y) for x in range(p) for y in range(p) if (1 + x * x + y * y) % p == 0)
    bad += (1 + x * x + y * y) % p != 0
check("(L18) for each odd prime p < 200 there are x, y with p | 1 + x^2 + y^2", bad, 0)


def hurwitz_guard(q):
    """(K, n, b) with K the guard of q in coordinates, n = nrd(K), b in K of norm n, or None."""
    K = H.guard(q)
    n = H.lattice_nrd(K)
    b = next((undouble(X) for X in BYN.get(n, []) if H.contains(QA.mul(undouble(X), q))), None)
    return K, n, b


def same_norm_pair(b, member):
    """Proposition 11(b): an element of K and one outside K of equal norm, K = Hb, N(b) with an odd prime."""
    n = int(QA.norm(b))
    p = next(p for p in sorted(factor(n)) if p != 2)
    x, y = next((x, y) for x in range(p) for y in range(p) if (1 + x * x + y * y) % p == 0)
    pi = (1, x, y, 0)
    if H.contains(scale(Fr(1, p), b)):
        psi, mate = scale(Fr(1, p), QA.mul(QA.mul(pi, pi), b)), scale(Fr(QA.norm(pi), p), b)
    else:
        e = next(e for e in H.E if QA.trace(QA.mul(e, b)) % p != 0)
        mate = QA.mul(e, b)
        psi = QA.conj(mate)
    return QA.norm(psi) == QA.norm(mate) and member(mate) and not member(psi) and H.contains(psi), pi, p


def in_H_half(q):
    return all(is_pow2(Fr(t).denominator) for t in q)


bad, tally, nonhalf = 0, {"N(b_q) = 2^k": 0, "N(b_q) not a power of 2": 0}, []
tested = 0
while tested < 60:
    Aq = undouble(gen.choice(BYN[gen.between(1, 9)]))
    Bq = undouble(gen.choice(BYN[gen.choice([1, 2, 4, 8] if tested % 3 == 0 else list(range(1, 11)))]))
    q = QA.mul(Aq, QA.inv(Bq))
    K, n, b = hurwitz_guard(q)
    if b is None:
        continue
    tested += 1

    def member(x, q=q):
        return H.contains(QA.mul(x, q))
    principal_ok = H.principal(b) == K
    d = Fr(QA.norm(q)).denominator
    a_ = is_pow2(n)
    e_ = in_H_half(q)
    m, Amat = H.guard_test(q)
    M = m * d // math.gcd(m, d)
    d_ = all(vec_mat_mod(c, Amat, m) == (H.qform(c) % d == 0) for c in coset_vectors(M))
    if a_:
        k = n.bit_length() - 1
        c_ = K == H.principal(QA.power(one_i, k)) and (n > 8 or all(
            vec_mat_mod(c, Amat, m) == (H.qform(c) % n == 0) for c in coset_vectors(n)))
        b_ = c_
        extra = n == d == 2 ** k
    else:
        okpair, pi, p = same_norm_pair(b, member)
        b_ = not okpair
        kk = factor(n)[p]
        n1 = n // p ** kk
        plus, minus = scale(n1, QA.power(pi, kk)), scale(n1, QA.power(QA.conj(pi), kk))
        c_ = not (QA.norm(plus) % n == 0 and QA.norm(minus) % n == 0 and not (member(plus) and member(minus)))
        extra = True
        nonhalf.append((q, okpair))
    bad += not (principal_ok and n % d == 0 and a_ == b_ == c_ == d_ == e_ and extra)
    tally["N(b_q) = 2^k" if a_ else "N(b_q) not a power of 2"] += 1
check("(T4) 60 sampled q = A B^-1 in H: I_q = H b_q with N(b_q) = nrd(I_q), d(q) | N(b_q), and (a) N(b_q) = 2^k, "
      "(b) norm-decided, (c) I_q = {N(b_q) | N}, (d) I_q = S_q, (e) q in H[1/2] agree; then I_q = H(1+i)^k and "
      "N(b_q) = 2^k = d(q); %s" % tally, bad, 0)

check("(T5) each of the %d sampled q not in H[1/2] has two states of equal norm of which one fires (q) and one "
      "does not, so (q) projects onto no scalar program" % len(nonhalf), all(ok for _, ok in nonhalf), True)


class Inst:
    """q = A B^-1 with A, B Hurwitz elements in doubled coordinates."""

    def __init__(self, A2, B2):
        self.A2, self.Bc2 = A2, QA.conj(B2)
        self.nB = sum(t * t for t in B2) // 4
        self.N = Fr(sum(t * t for t in A2) // 4, self.nB)
        self.q = QA.mul(undouble(A2), QA.inv(undouble(B2)))

    def apply(self, X):
        Z = QA.mul(QA.mul(X, self.A2), self.Bc2)       # 8 x A conj(B)
        mm = 4 * self.nB
        if any(z % mm for z in Z):
            return None
        W = tuple(z // mm for z in Z)
        return W if d_in_H(W) else None


def step_Q(Q, X):
    for i, ins in enumerate(Q):
        W = ins.apply(X)
        if W is not None:
            return i, W
    return None, X


def step_P(P, n):
    for i, r in enumerate(P):
        if (n * r).denominator == 1:
            return i, n * r
    return None, n


def dnorm(X):
    return sum(t * t for t in X) // 4


bad = 0
for _ in range(25):
    Q = [Inst(gen.choice(BYN[gen.between(1, 12)]), gen.choice(BYN[gen.choice([1, 2, 4, 8, 16])]))
         for _ in range(gen.between(1, 4))]
    P = [ins.N for ins in Q]
    bad += not all(in_H_half(ins.q) for ins in Q)
    for nn in range(1, 31):
        for X in BYN[nn][::5]:
            v = Fr(nn)
            for _ in range(10):
                i1, X = step_Q(Q, X)
                i2, v = step_P(P, v)
                bad += i1 != i2 or Fr(dnorm(X)) != v
                if i1 is None:
                    break
check("(T5) 25 sampled programs with 1 to 4 instructions in H[1/2]: fired index and norm agree with the "
      "scalar program N(Q) for 10 steps from every fifth state of norm <= 30", bad, 0)

one2 = (2, 0, 0, 0)
I5 = Inst(one2, (2, 0, 4, 0))
Q1 = [Inst(one2, one2), I5]
bad = 0
for nn in range(1, 31):
    for X in BYN[nn]:
        i1, Y = step_Q(Q1, X)
        i2, v = step_P([1, Fr(1, 5)], Fr(nn))
        bad += not (i1 == i2 == 0 and Fr(dnorm(Y)) == v)
K5, n5, b5 = hurwitz_guard(I5.q)
check("(T5) the program (1, (1+2j)^-1) projects onto (1, 1/5) on all states of norm <= 30, although its second "
      "guard has norm 5", (bad, n5), (0, 5))

I1 = Inst((2, 4, 0, 0), (2, 0, 4, 0))
K1, n1, b1 = hurwitz_guard(I1.q)
fires = sum(I1.apply(X) is not None for X in BYN[5])
normkeep = all(dnorm(step_Q([I1], X)[1]) == nn for nn in range(1, 31) for X in BYN[nn])
check("(T5) q = (1+2i)(1+2j)^-1 = (1+2i-2j-4k)/5: N(q) = 1, N(T(x)) = N(x) for all states of norm <= 30, "
      "its guard has norm 5, it fires on 24 of the 144 states of norm 5, on 1-2i (giving 1-2j) and not on 1+2i",
      (I1.q, I1.N, normkeep, n1, fires, len(BYN[5]), I1.apply((2, -4, 0, 0)), I1.apply((2, 4, 0, 0))),
      ((Fr(1, 5), Fr(2, 5), Fr(-2, 5), Fr(-4, 5)), 1, True, 5, 24, 144, (2, 0, -4, 0), None))
check("(T5) (1+2i)q = (-3+4i+6j-8k)/5", QA.mul((1, 2, 0, 0), I1.q), (Fr(-3, 5), Fr(4, 5), Fr(6, 5), Fr(-8, 5)))

Qb = [Inst(one2, (2, 0, 4, 0)), Inst(one2, (2, 4, 0, 0))]
Pb = [ins.N for ins in Qb]


def trajectory(Q, P, X):
    """The pairs (index fired by Q, index fired by P) until one of the two halts, and the last state."""
    idx = []
    v = Fr(dnorm(X))
    while True:
        i, X = step_Q(Q, X)
        j, v = step_P(P, v)
        idx.append((i, j))
        if i is None or j is None:
            return idx, X


tXY = trajectory(Qb, Pb, (2, 4, 4, 8))
tYX = trajectory(Qb, Pb, (2, 4, 4, -8))
t102 = trajectory(Qb, Pb, (2, 0, 0, 4))
check("(T5) book table Q = ((1-2j)/5, (1-2i)/5): from (1,2,2,4) the rules fired are 1, 2, from (1,2,2,-4) they "
      "are 2, 1, the scalar program (1/5, 1/5) fires 1, 1 from 25; from (1,0,0,2) the quaternion program halts "
      "while the scalar program sends 5 to 1",
      ([i for i, _ in tXY[0]], [i for i, _ in tYX[0]], [j for _, j in tXY[0]], t102[0][0]),
      ([0, 1, None], [1, 0, None], [0, 0, None], (None, 0)))

# Proposition 6: counts
bad = 0
cls = {}
for nn in range(1, 41):
    seen, reps = set(), []
    for X in BYN[nn]:
        if X in seen:
            continue
        reps.append(X)
        for U in units:
            seen.add(dmul(U, X))
    cls[nn] = reps
    bad += len(BYN[nn]) != 24 * sigma(odd_part(nn)) or len(reps) != sigma(odd_part(nn))
check("(P6) for n <= 40: 24 sigma(n_odd) elements of norm n and sigma(n_odd) left ideals Hb of norm n", bad, 0)
check("(P6) numbers of guards of norm n = 2..14", [len(cls[nn]) for nn in range(2, 15)],
      [1, 4, 1, 6, 4, 8, 1, 13, 6, 12, 4, 14, 8])
decided = []
for nn in range(1, 25):
    cnt = 0
    for X in cls[nn]:
        b = undouble(X)

        def member(x, b=b):
            return H.contains(QA.mul(x, QA.inv(b)))
        if is_pow2(nn):
            cnt += H.principal(b) == H.principal(QA.power(one_i, nn.bit_length() - 1))
        else:
            cnt -= not same_norm_pair(b, member)[0]
    decided.append(cnt)
check("(P6) for n <= 24 the number of norm-decided guards of norm n is 1 for n = 2^k (the ideal H(1+i)^k) and 0 "
      "otherwise (explicit pairs of equal norm)", decided, [1 if is_pow2(nn) else 0 for nn in range(1, 25)])

# ---------------------------------------------------------------------------
# Part 5: the Lipschitz order
# ---------------------------------------------------------------------------

LIP = Order("Lipschitz order Z<1,i,j,k>", -1, -1, [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)])
par = all(((LIP.contains(QA.mul(OMEGA, LIP.elt(c)))) == (LIP.qform(c) % 2 == 0)
           and (LIP.contains(QA.mul(LIP.elt(c), OMEGA))) == (LIP.qform(c) % 2 == 0)) for c in coset_vectors(2))
check("(L19) for y in L: omega y in L <=> N(y) even <=> y omega in L (all 16 cosets of 2L)", par, True)

bad, count = 0, 0
for X in itertools.product(range(-5, 6), repeat=4):
    nb = sum(t * t for t in X)
    if not 2 <= nb <= 30:
        continue
    count += 1
    b = X

    def member(x, b=b):
        return LIP.contains(QA.mul(x, QA.inv(b)))
    if nb % 2 == 0:
        w = QA.mul(OMEGA, b)
        bad += not (LIP.contains(w) and QA.norm(w) == nb and not member(w))
    else:
        p = next(p for p in sorted(factor(nb)))
        if LIP.contains(scale(Fr(1, p), b)):
            x, y = next((x, y) for x in range(p) for y in range(p) if (1 + x * x + y * y) % p == 0)
            pi = (1, x, y, 0)
            psi, mate = scale(Fr(1, p), QA.mul(QA.mul(pi, pi), b)), scale(Fr(QA.norm(pi), p), b)
        else:
            e = next(e for e in LIP.E if QA.trace(QA.mul(e, b)) % p != 0)
            mate = QA.mul(e, b)
            psi = QA.conj(mate)
        bad += not (LIP.contains(psi) and QA.norm(psi) == QA.norm(mate) and member(mate) and not member(psi))
check("(T7) all %d elements b of L with 2 <= N(b) <= 30: Lb is not norm-decided (omega b for even N(b), a pair "
      "from Proposition 11 for odd N(b))" % count, bad, 0)

Jw = LIP.guard(OMEGA)
mw, Aw = LIP.guard_test(OMEGA)
jw_even = all(vec_mat_mod(c, Aw, mw) == (LIP.qform(c) % 2 == 0) for c in coset_vectors(2 * mw))
dets = []
for _ in range(20):
    c = random_element(LIP, 3)
    dets.append(abs(det(LIP.right_matrix(c))) == QA.norm(c) ** 2)
check("(T7) J_omega = {x in L : N(x) even} on all cosets, index [L:J_omega] = 2, nrd(J_omega) = 2, and "
      "[L:Lc] = N(c)^2 for 20 sampled c, so J_omega is not principal",
      (jw_even, abs(det(Jw)), LIP.lattice_nrd(Jw), all(dets)), (True, 2, 2, True))
check("(T7) the state 1 does not fire (omega), the state 1+i does, with N((1+i)omega) = 2; N(omega) = 1, omega "
      "is not in L, and tr(L) lies in 2Z",
      (LIP.contains(OMEGA), LIP.contains(QA.mul((1, 1, 0, 0), OMEGA)), QA.norm(QA.mul((1, 1, 0, 0), OMEGA)),
       QA.norm(OMEGA), all(t % 2 == 0 for t in LIP.trv)), (False, True, 2, 1, True))

bad, tally, tested = 0, {"q in L": 0, "q not in L": 0}, 0
while tested < 60:
    if tested % 3 == 0:
        q = undouble(gen.choice(BYN[gen.between(1, 6)]))
    else:
        q = QA.mul(undouble(gen.choice(BYN[gen.between(1, 6)])), QA.inv(undouble(gen.choice(BYN[gen.between(1, 6)]))))
    d = Fr(QA.norm(q)).denominator
    m, Amat = LIP.guard_test(q)
    M = m * d // math.gcd(m, d)
    if M > 12:
        continue
    tested += 1
    equal = all(vec_mat_mod(c, Amat, m) == (LIP.qform(c) % d == 0) for c in coset_vectors(M))
    inL = all(Fr(t).denominator == 1 for t in q)
    bad += equal != inL
    tally["q in L" if inL else "q not in L"] += 1
check("(T7) 60 sampled q: the Lipschitz guard of q equals {x in L : d(q) | N(x)} (all cosets) exactly when q "
      "is in L; %s" % tally, bad, 0)

print("%d checks, %d failures" % (CHECKS, FAILURES))
sys.exit(1 if FAILURES else 0)
