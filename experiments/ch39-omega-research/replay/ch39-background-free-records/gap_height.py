#!/usr/bin/env python3
"""How small the gap of a record can be when the gates have bounded height.

Setting (the same as register_pairs.py).  Cells 1, 2 are the recorded pair.
2m further cells sit pairwise in singlets (the blank register R0).  The writing
gates are D_a(z) = g(x) on cells (1, 2, a) with x = (x0; x1, -x1, 0) and
z = x0 - sqrt(-2) x1, |z| = 1.  Each commutes with S_12.  For a product U,

    A = prod(z_j) * <up up, R0| U |up up, R0> / |R0|^2

is the overlap of the register states of the two branches.  The register tells
S_12 = +1 from S_12 = -1 with certainty exactly when A = 0.

A ray q = (q0; q1, -q1, 0) with coprime integers has N = q0^2 + 2 q1^2.  This
script takes rays whose N is a perfect square n^2, so that x = q/n is rational
and z = w/n with w = q0 - sqrt(-2) q1 in Z[sqrt(-2)].

Checked here, all with exact integer arithmetic:

 1. two gates on one pair: A = z z'(2 + 4z + 4z' - z z')/9, and
    n n' * 81 |A|^2 = 37 n n' + 8 q0 n' + 8 q0' n + 28 q0 q0' + 72 q1 q1'.
 2. that integer is positive and odd for every pair of rays with n, n' <= 400,
    so |A|^2 >= 1/(81 n n'); it equals 1 only for (-7; 40, -40, 0)/57 with its
    conjugate.
 3. the Pell family: X^2 - 126 Y^2 = 1, odd powers of 449 + 40 sqrt(126), give
    q0 = (8 - X)/63, q1 = Y, n = 1 - 8 q0 with q0^2 + 2 q1^2 = n^2, and the two
    gates D_3(z) D_4(conj z) have A = 1/(9n) exactly.
 4. L gates on m pairs: 3^L * prod(conj w_j) * A lies in Z[sqrt(-2)] and is
    not zero, so |A|^2 >= 1/(9^L prod N_j).

 5. the conjugate pair on any rational ray, N a square or not:
    A = (sqrt(N) + 8 q0)/(9 sqrt(N)), and (sqrt(N) + 8 q0)(sqrt(N) - 8 q0)
    = 2 q1^2 - 63 q0^2 =: k.  The integer k is never 0, 1 or -1, so
    |A| >= 2/(81 N).  k = 2 exactly on q0 = +-2t, q1 = +-s with
    s^2 - 126 t^2 = 1, and there |A| is about 1/(9N).

Pure standard library.  Prints JSON and exits 0 when every check passes.
"""
import itertools
import json
import math
import random
import sys
from fractions import Fraction as Fr

RESULT = {}
FAILED = []


def check(name, ok, value=None):
    RESULT[name] = {"ok": bool(ok)}
    if value is not None:
        RESULT[name]["value"] = value
    if not ok:
        FAILED.append(name)


# ---------- Z[sqrt(-2)] : (m, n) = m + n sqrt(-2) ----------

def r_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def r_mul(a, b):
    return (a[0] * b[0] - 2 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def r_conj(a):
    return (a[0], -a[1])


def r_norm(a):
    return a[0] * a[0] + 2 * a[1] * a[1]


def c_mul(a, b):
    return (a[0] * b[0] - 2 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])


class Cells:
    """the states of n cells with k cells down, basis = k-subsets"""

    def __init__(self, n, k):
        self.basis = [frozenset(c) for c in itertools.combinations(range(1, n + 1), k)]
        self.idx = {b: i for i, b in enumerate(self.basis)}
        self.N = len(self.basis)
        self._swap = {}

    def swap(self, a, b):
        key = (min(a, b), max(a, b))
        if key not in self._swap:
            f = lambda c: b if c == a else a if c == b else c
            self._swap[key] = [self.idx[frozenset(f(c) for c in s)] for s in self.basis]
        return self._swap[key]

    def gate(self, a, b, c, x):
        """g(x) on cells a, b, c for rational x with odd denominators:
        3 g = (1 + 2 x0) + (1 - x0 - s) C + (1 - x0 + s) C^-1
              - sqrt(-2) [(x1 - x2) S_ab + (x2 - x3) S_bc + (x3 - x1) S_ca]"""
        x0, x1, x2, x3 = x
        assert x0 * x0 + x1 * x1 + x2 * x2 + x3 * x3 == 1
        s = x1 + x2 + x3
        co = [1 + 2 * x0, 1 - x0 - s, 1 - x0 + s, -(x1 - x2), -(x2 - x3), -(x3 - x1)]
        den = 1
        for t in co:
            den = den * Fr(t).denominator // math.gcd(den, Fr(t).denominator)
        assert den % 2 == 1
        co = [int(Fr(t) * den) for t in co]
        Sab, Sbc, Sca = self.swap(a, b), self.swap(b, c), self.swap(c, a)
        C = [Sab[Sbc[i]] for i in range(self.N)]
        Ci = [Sbc[Sab[i]] for i in range(self.N)]
        Id = list(range(self.N))
        return (3 * den, [((co[0], 0), Id), ((co[1], 0), C), ((co[2], 0), Ci),
                          ((0, co[3]), Sab), ((0, co[4]), Sbc), ((0, co[5]), Sca)])

    def apply(self, g, v):
        dg, terms = g
        dv, x = v
        y = [(0, 0)] * self.N
        nz = [i for i in range(self.N) if x[i] != (0, 0)]
        for c, p in terms:
            if c != (0, 0):
                for i in nz:
                    j = p[i]
                    y[j] = r_add(y[j], r_mul(c, x[i]))
        den = dg * dv
        common = den
        for m, n in y:
            common = math.gcd(common, math.gcd(m, n))
        return (den // common, tuple((m // common, n // common) for m, n in y))

    def blank(self, pairs):
        x = [(0, 0)] * self.N
        for signs in itertools.product((0, 1), repeat=len(pairs)):
            x[self.idx[frozenset(p[b] for p, b in zip(pairs, signs))]] = ((-1) ** sum(signs), 0)
        return (1, tuple(x))

    def herm(self, u, v):
        s = (0, 0)
        for a, b in zip(u[1], v[1]):
            if a != (0, 0) and b != (0, 0):
                s = r_add(s, r_mul(r_conj(a), b))
        return u[0] * v[0], s


def overlap(m, word):
    """A for the product of D gates in `word` = [(cell, (q0, q1, n)), ...],
    first entry acting first.  Returns A as a pair of fractions u + v sqrt(-2)."""
    n_cells = 2 + 2 * m
    sp = Cells(n_cells, m)
    pairs = [(3 + 2 * i, 4 + 2 * i) for i in range(m)]
    start = sp.blank(pairs)
    u = start
    phase = (Fr(1), Fr(0))
    for cell, (q0, q1, n) in word:
        x0, x1 = Fr(q0, n), Fr(q1, n)
        u = sp.apply(sp.gate(1, 2, cell, (x0, x1, -x1, Fr(0))), u)
        phase = c_mul(phase, (x0, -x1))
    den, s = sp.herm(start, u)
    nu = 2 ** m
    return c_mul(phase, (Fr(s[0], den * nu), Fr(s[1], den * nu)))


def square_rays(nmax):
    """coprime (q0, q1) with q0^2 + 2 q1^2 = n^2, n <= nmax, all signs"""
    out = []
    for n in range(1, nmax + 1, 2):
        for q1 in range(0, n):
            r = n * n - 2 * q1 * q1
            if r < 0:
                break
            q0 = math.isqrt(r)
            if q0 * q0 == r and math.gcd(q0, q1) == 1:
                for s0 in ((1, -1) if q0 else (1,)):
                    for s1 in ((1, -1) if q1 else (1,)):
                        out.append((s0 * q0, s1 * q1, n))
    return out


def gap_integer(r, t):
    (a, b, n), (c, d, k) = r, t
    return 37 * n * k + 8 * a * k + 8 * c * n + 28 * a * c + 72 * b * d


# ---------- part 1: the two-gate formula ----------

SMALL = square_rays(20)
ok = True
count = 0
for r in SMALL:
    for t in SMALL:
        z = (Fr(r[0], r[2]), Fr(-r[1], r[2]))
        zp = (Fr(t[0], t[2]), Fr(-t[1], t[2]))
        zz = c_mul(z, zp)
        inner = (2 + 4 * z[0] + 4 * zp[0] - zz[0], 4 * z[1] + 4 * zp[1] - zz[1])
        want = c_mul(zz, (inner[0] / 9, inner[1] / 9))
        got = overlap(1, [(3, r), (4, t)])
        ok &= got == want
        a2 = got[0] * got[0] + 2 * got[1] * got[1]
        ok &= a2 * 81 * r[2] * t[2] == gap_integer(r, t)
        count += 1
check("two_gates.formula_and_integer", ok, {"rays": len(SMALL), "pairs_of_rays": count})

# ---------- part 2: the integer is positive and odd; where it is 1 ----------

RAYS = square_rays(400)
ok = True
smallest = None
where = []
values = {}
for r in RAYS:
    for t in RAYS:
        g = gap_integer(r, t)
        ok &= g > 0 and g % 2 == 1
        values[g] = values.get(g, 0) + 1
        if smallest is None or g < smallest:
            smallest, where = g, []
        if g == smallest:
            where.append([list(r), list(t)])
ok &= smallest == 1 and sorted(where) == [[[-7, -40, 57], [-7, 40, 57]], [[-7, 40, 57], [-7, -40, 57]]]
check("two_gates.integer_positive_odd", ok,
      {"rays": len(RAYS), "pairs_of_rays": len(RAYS) ** 2, "smallest": smallest, "attained_at": sorted(where),
       "five_smallest_values": sorted(values)[:5]})

ok = True
for r in RAYS:
    conj = (r[0], -r[1], r[2])
    ok &= gap_integer(r, conj) == (r[2] + 8 * r[0]) ** 2
check("two_gates.conjugate_pair_is_a_square", ok, {"rays": len(RAYS)})

# ---------- part 3: the Pell family ----------

ok = True
family = []
X, Y = 449, 40
for k in range(1, 8):
    ok &= X * X - 126 * Y * Y == 1
    if k % 2 == 1:
        ok &= (8 - X) % 63 == 0
        q0, q1 = (8 - X) // 63, Y
        n = 1 - 8 * q0
        ok &= q0 * q0 + 2 * q1 * q1 == n * n and math.gcd(q0, q1) == 1 and n % 2 == 1
        A = overlap(1, [(3, (q0, q1, n)), (4, (q0, -q1, n))])
        ok &= A == (Fr(1, 9 * n), Fr(0))
        family.append({"q0": str(q0), "q1": str(q1), "n": str(n), "overlap": "1/%d" % (9 * n)})
    else:
        ok &= X % 63 == 1
    X, Y = 449 * X + 126 * 40 * Y, 40 * X + 449 * Y
check("pell.family", ok, {"members": family})

# ---------- part 4: L gates on m pairs ----------

def run_words(m, trials, maxlen, seed):
    rnd = random.Random(seed)
    pool = [r for r in square_rays(60) if r[2] > 1 or r[0] == -1]
    cells = list(range(3, 3 + 2 * m))
    ok = True
    smallest_ratio = None
    for _ in range(trials):
        word = [(rnd.choice(cells), rnd.choice(pool)) for _ in range(rnd.randint(1, maxlen))]
        A = overlap(m, word)
        alpha = (A[0] * 3 ** len(word), A[1] * 3 ** len(word))
        height = 9 ** len(word)
        for _, (q0, q1, n) in word:
            alpha = c_mul(alpha, (Fr(q0), Fr(q1)))          # conj w = q0 + sqrt(-2) q1
            height *= n * n
        ok &= alpha[0].denominator == 1 and alpha[1].denominator == 1
        ok &= (int(alpha[0]) % 2 == 1)                     # alpha = 1 modulo sqrt(-2)
        a2 = A[0] * A[0] + 2 * A[1] * A[1]
        ok &= a2 * height >= 1 and a2 <= 1
        ratio = a2 * height
        if smallest_ratio is None or ratio < smallest_ratio:
            smallest_ratio = ratio
    return ok, {"cells": 2 + 2 * m, "words": trials, "smallest_overlap_squared_times_bound": str(smallest_ratio)}


for m, trials, maxlen, seed in ((1, 300, 6, 21), (2, 300, 6, 22), (3, 150, 5, 23)):
    ok, info = run_words(m, trials, maxlen, seed)
    check("words.height_bound.pairs_%d" % m, ok, info)

# ---------- part 5: the conjugate pair on any rational ray ----------
# Elements of Z[sqrt(-2)][sqrt(N)] are 4-tuples (a0, a1, b0, b1)
# = a0 + a1 sqrt(-2) + (b0 + b1 sqrt(-2)) sqrt(N).

def e_add(u, v):
    return tuple(x + y for x, y in zip(u, v))


def e_mul(u, v, N):
    a, b, c, d = u[:2], u[2:], v[:2], v[2:]
    lo = r_add(r_mul(a, c), tuple(N * t for t in r_mul(b, d)))
    hi = r_add(r_mul(a, d), r_mul(b, c))
    return lo + hi


def conjugate_pair_overlap(q0, q1):
    """<up up, R0| 3 sqrt(N) D_4(conj z) * 3 sqrt(N) D_3(z) |up up, R0> on four cells,
    as an element of Z[sqrt(-2)][sqrt(N)].  A is this divided by 9 N * 2."""
    N = q0 * q0 + 2 * q1 * q1
    sp = Cells(4, 1)
    zero = (0, 0, 0, 0)

    def scaled_gate(cell, p1):
        S12, S2a, Sa1 = sp.swap(1, 2), sp.swap(2, cell), sp.swap(cell, 1)
        C = [S12[S2a[i]] for i in range(sp.N)]
        Ci = [S2a[S12[i]] for i in range(sp.N)]
        Id = list(range(sp.N))
        return [((2 * q0, 0, 1, 0), Id), ((-q0, 0, 1, 0), C), ((-q0, 0, 1, 0), Ci),
                ((0, -2 * p1, 0, 0), S12), ((0, p1, 0, 0), S2a), ((0, p1, 0, 0), Sa1)]

    def apply(terms, x):
        y = [zero] * sp.N
        for c, p in terms:
            for i in range(sp.N):
                if x[i] != zero:
                    y[p[i]] = e_add(y[p[i]], e_mul(c, x[i], N))
        return y

    start = [(a[0], a[1], 0, 0) for a in sp.blank([(3, 4)])[1]]
    u = apply(scaled_gate(4, -q1), apply(scaled_gate(3, q1), start))
    total = zero
    for a, b in zip(start, u):
        if a != zero:
            total = e_add(total, tuple(a[0] * t for t in b))     # start has real integer entries
    return N, total


ok = True
sample = [(-5, 28), (-80, 449), (1, 1), (0, 1), (3, 2), (-2, 11), (-3, 17), (-7, 40), (-1, 0), (-4, 23), (5, -6), (-9, 50)]
for q0, q1 in sample:
    N, total = conjugate_pair_overlap(q0, q1)
    ok &= total == (2 * N, 0, 16 * q0, 0)                        # A = (N + 8 q0 sqrt(N)) / (9 N)
check("conjugate_pair.any_ray_formula", ok, {"rays": len(sample)})

ok = True
count = 0
smallest = None
k_two = []
k_values = {}
for q0 in range(0, 401):
    for q1 in range(0, 3001):
        if (q0, q1) == (0, 0) or math.gcd(q0, q1) != 1:
            continue
        count += 1
        k = 2 * q1 * q1 - 63 * q0 * q0
        ok &= k not in (0, 1, -1)
        if abs(k) <= 8:
            k_values[k] = k_values.get(k, 0) + 1
        if k == 2:
            k_two.append([q0, q1])
        if smallest is None or abs(k) < smallest:
            smallest = abs(k)
        N = q0 * q0 + 2 * q1 * q1
        # |A| >= 2/(81 N) for the ray (-q0; q1, -q1, 0), the sign that brings A near zero:
        # 81 N (sqrt(N) - 8 q0)^2 >= 4, i.e. 81 N (N + 64 q0^2) - 4 >= 1296 N q0 sqrt(N)
        lhs = 81 * N * (N + 64 * q0 * q0) - 4
        ok &= lhs > 0 and lhs * lhs >= 1296 * 1296 * N ** 3 * q0 * q0
ok &= smallest == 2
ok &= all(a % 2 == 0 and b * b - 126 * (a // 2) ** 2 == 1 for a, b in k_two)
ok &= [0, 1] in k_two and [80, 449] in k_two
check("conjugate_pair.integer_k", ok,
      {"rays_up_to_sign": count, "smallest_abs_k": smallest, "k_equal_2_at": k_two,
       "values_with_abs_k_at_most_8": {str(k): v for k, v in sorted(k_values.items())}})

ok = True
bounds = []
for q0 in range(-57, 1):
    for q1 in range(0, 41):
        N = q0 * q0 + 2 * q1 * q1
        if N == 0 or N > 3249 or math.gcd(q0, q1) != 1:
            continue
        # A^2 = k^2 / (81 N (sqrt(N) - 8 q0)^2); bracket it between two rational numbers
        k = 2 * q1 * q1 - 63 * q0 * q0
        root = math.isqrt(N)
        lo = Fr(k * k, 81 * N * (root + 1 - 8 * q0) ** 2)
        hi = Fr(k * k, 81 * N * (root - 8 * q0) ** 2)
        bounds.append((hi, lo, q0, q1, N, k))
bounds.sort()
hi, lo, q0, q1, N, k = bounds[0]
ok &= (q0, q1, N, k) == (-5, 28, 1593, -7)
ok &= all(hi < other[1] for other in bounds[1:])            # strictly closer than every other ray
ok &= Fr(1, 17000000) < lo and hi < Fr(1, 16000000)
check("conjugate_pair.closest_with_N_at_most_3249", ok,
      {"rays_with_q0_at_most_0": len(bounds), "q0": q0, "q1": q1, "N": N, "k": k,
       "overlap_squared_between": [str(lo), str(hi)], "runner_up": list(bounds[1][2:])})

print(json.dumps({"ok": not FAILED, "failed": FAILED, "checks": RESULT}, indent=1, sort_keys=True))
sys.exit(1 if FAILED else 0)
