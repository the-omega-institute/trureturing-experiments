#!/usr/bin/env python3
"""Finite checks for the pi-flux hopping operator on Klein-bottle and torus grids.

Operators are assembled from the cells of the grid (vertices, edges, squares)
and the glueing rule only.  The real pi-flux weights are found by linear algebra
over F_2 with random vertex signs, never from the formulas they are compared with.

Spectra are compared as characteristic polynomials in F_p[x] for one prime p of
about 370 bits that contains the roots of unity needed.  For integer matrices with
at most 144 rows and entries bounded as here, all coefficients are smaller than p/2
in absolute value, so equality mod p is equality over the integers.  The program
proves the primality of p by Pocklington's criterion.  For complex weights the
comparison is made mod p only.  Closed formulas for the gap are compared with the
minimum over the explicit spectrum in floating point.
The statements and proofs are in klein-bottle-pi-flux-spectrum.md.

Run: python3 experiments/quantum-geometry/ch38-structure-theorems/klein-bottle-pi-flux-spectrum.py
"""
import math
import random
import sys
from collections import Counter
from fractions import Fraction
from operator import mul as times

CHECKS = 0
FAILURES = 0
RNG = random.Random(3834)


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
# A proven prime p = c M + 1 and a root of unity of order ORDER in F_p
# --------------------------------------------------------------------------

ORDER = 24 * 27720                                   # divisible by 24 m and 2 n for n, m <= 12
SMALL = (2, 3, 5, 7, 11)                             # the primes dividing M


def find_prime():
    """Pocklington: if M | p-1, M > sqrt(p) and for every prime q | M some a has
    a^(p-1) = 1 and gcd(a^((p-1)/q) - 1, p) = 1, then p is prime."""
    m = ORDER << 340
    c = 0
    while True:
        c += 1
        p = c * m + 1
        if pow(2, p - 1, p) != 1:
            continue
        for a in range(2, 200):
            if pow(a, p - 1, p) == 1 and all(math.gcd(pow(a, (p - 1) // q, p) - 1, p) == 1 for q in SMALL):
                if m * m > p:
                    return p, pow(a, (p - 1) // ORDER, p)


P, ZETA = find_prime()
POWERS = {}


def root(num, den):
    """The element of F_p that plays the role of exp(2 pi i num / den)."""
    e = num * ORDER
    if e % den:
        raise ValueError("root of unity not available")
    e = e // den % ORDER
    if e not in POWERS:
        POWERS[e] = pow(ZETA, e, P)
    return POWERS[e]


def inv(x):
    return pow(x, -1, P)


# --------------------------------------------------------------------------
# Polynomials and matrices over F_p
# --------------------------------------------------------------------------

def charpoly(a):
    """Coefficients (constant term first) of det(x - A) over F_p, by Hessenberg reduction."""
    n = len(a)
    h = [[x % P for x in row] for row in a]
    for m in range(1, n - 1):
        piv = next((i for i in range(m, n) if h[i][m - 1]), None)
        if piv is None:
            continue
        if piv != m:
            h[piv], h[m] = h[m], h[piv]
            for row in h:
                row[piv], row[m] = row[m], row[piv]
        top = h[m]
        w = inv(top[m - 1])
        use, factors = [], []
        for i in range(m + 1, n):
            x = h[i][m - 1]
            if x:
                u = x * w % P
                h[i] = h[i][:m - 1] + [(y - u * z) % P for y, z in zip(h[i][m - 1:], top[m - 1:])]
                use.append(i)
                factors.append(u)
        if use:
            for row in h:
                row[m] = (row[m] + sum(map(times, factors, [row[i] for i in use]))) % P
    polys = [[1]]
    for k in range(1, n + 1):
        prev = polys[-1]
        acc = [0] + prev
        d = h[k - 1][k - 1]
        for j, x in enumerate(prev):
            acc[j] -= d * x
        t = 1
        for i in range(k - 1, 0, -1):
            t = t * h[i][i - 1] % P
            if not t:
                break
            c = t * h[i - 1][k - 1] % P
            if c:
                for j, x in enumerate(polys[i - 1]):
                    acc[j] -= c * x
        polys.append([x % P for x in acc])
    return polys[-1]


def poly_mul(f, g):
    out = [0] * (len(f) + len(g) - 1)
    for i, x in enumerate(f):
        if x:
            for j, y in enumerate(g):
                out[i + j] += x * y
    return [x % P for x in out]


def poly_from(quads, lines):
    """prod (x^2 - mu) prod (x - lam)."""
    f = [1]
    for mu in quads:
        f = poly_mul(f, [-mu % P, 0, 1])
    for lam in lines:
        f = poly_mul(f, [-lam % P, 1])
    return f


def zero_multiplicity(f):
    return next(i for i, x in enumerate(f) if x)


def kernel_mod(a):
    """Basis of the kernel over F_p, entries lifted to the symmetric range."""
    n = len(a)
    a = [[x % P for x in row] for row in a]
    r, piv = 0, []
    for c in range(n):
        i = next((i for i in range(r, n) if a[i][c]), None)
        if i is None:
            continue
        a[r], a[i] = a[i], a[r]
        w = inv(a[r][c])
        a[r] = [x * w % P for x in a[r]]
        for i in range(n):
            if i != r and a[i][c]:
                f = a[i][c]
                a[i] = [(x - f * y) % P if y else x for x, y in zip(a[i], a[r])]
        piv.append(c)
        r += 1
    basis = []
    for c in range(n):
        if c not in piv:
            x = [0] * n
            x[c] = 1
            for i, q in enumerate(piv):
                x[q] = -a[i][c] % P
            basis.append([y - P if y > P // 2 else y for y in x])
    return basis


def rank_q(rows):
    """Rank over the rationals."""
    m = [[Fraction(x) for x in row] for row in rows]
    r = 0
    for c in range(len(m[0]) if m else 0):
        i = next((i for i in range(r, len(m)) if m[i][c]), None)
        if i is None:
            continue
        m[r], m[i] = m[i], m[r]
        for i in range(r + 1, len(m)):
            if m[i][c]:
                f = m[i][c] / m[r][c]
                m[i] = [x - f * y for x, y in zip(m[i], m[r])]
        r += 1
    return r


# --------------------------------------------------------------------------
# Grids
# --------------------------------------------------------------------------

class Grid:
    """Klein bottle: (u,m) ~ (-u,0).  Torus: (u,m) ~ (u,0).  Edges keep their multiplicity."""

    def __init__(self, n, m, klein=True):
        self.n, self.m, self.klein, self.size = n, m, klein, n * m
        self.edges, self.hor, self.ver = [], {}, {}
        for v in range(m):
            for u in range(n):
                self.hor[u, v] = len(self.edges)
                self.edges.append((self.index(u, v), self.index(u + 1, v)))
        for v in range(m):
            for u in range(n):
                self.ver[u, v] = len(self.edges)
                self.edges.append((self.index(u, v), self.index(u, v + 1)))
        # bottom, right, top, left; the flag says that the top edge is stored in reverse
        self.faces = []
        for v in range(m):
            for u in range(n):
                if v + 1 < m:
                    top, rev = self.hor[u, v + 1], False
                elif klein:
                    top, rev = self.hor[(-u - 1) % n, 0], True
                else:
                    top, rev = self.hor[u, 0], False
                self.faces.append((self.hor[u, v], self.ver[(u + 1) % n, v], top, self.ver[u, v], rev))

    def index(self, u, v):
        if v == self.m:
            u, v = (-u if self.klein else u), 0
        return u % self.n + self.n * v

    def colour(self, p):
        return (p % self.n + p // self.n) % 2

    def matrix(self, w, back=None):
        """w[e] on the stored direction of edge e, back[e] on the reverse one."""
        back = w if back is None else back
        d = [[0] * self.size for _ in range(self.size)]
        for (a, b), x, y in zip(self.edges, w, back):
            d[a][b] += x
            d[b][a] += y
        return d


def reduce_f2(rows, basis=None):
    basis = {} if basis is None else basis
    new = []
    for r in rows:
        x = r
        while x:
            b = x.bit_length() - 1
            if b not in basis:
                basis[b] = x
                new.append(r)
                break
            x ^= basis[b]
    return basis, new


def real_classes(g):
    """Representatives of all real pi-flux weights modulo vertex signs, or None."""
    e = len(g.edges)
    rows = []
    for f in g.faces:
        r = 1                                        # bit 0 is the right-hand side
        for x in f[:4]:
            r ^= 1 << (x + 1)
        rows.append(r)
    basis, _ = reduce_f2(rows)
    if 0 in basis:
        return None
    pivots = sorted(basis)

    def solve(x, rhs):
        for b in pivots:
            r = basis[b]
            val = ((r >> 1) & x & ~(1 << (b - 1))).bit_count() + (r & 1 if rhs else 0)
            x = x | 1 << (b - 1) if val & 1 else x & ~(1 << (b - 1))
        return x

    base = solve(0, True)
    null = [solve(1 << i, False) for i in range(e) if i + 1 not in basis]
    vertex = []
    for p in range(g.size):
        r = 0
        for i, (a, b) in enumerate(g.edges):
            if (a == p) != (b == p):
                r ^= 1 << i
        vertex.append(r)
    span, _ = reduce_f2(vertex)
    _, extra = reduce_f2(null, span)
    reps = []
    for mask in range(1 << len(extra)):
        x = base
        for i, z in enumerate(extra):
            if mask >> i & 1:
                x ^= z
        for r in vertex:
            if RNG.random() < 0.5:
                x ^= r
        reps.append([-1 if x >> i & 1 else 1 for i in range(e)])
    return reps


def holonomies(g, s):
    rows = []
    for v in range(g.m):
        x = 1
        for u in range(g.n):
            x *= s[g.hor[u, v]]
        rows.append(x)
    k = 1
    for v in range(g.m):
        k *= s[g.ver[0, v]]
    return rows, k


def flux_ok(g, w, back):
    return all(w[f[0]] * w[f[1]] * (w[f[2]] if f[4] else back[f[2]]) * back[f[3]] % P == P - 1 for f in g.faces)


# --------------------------------------------------------------------------
# The spectrum formulas
# --------------------------------------------------------------------------

def angles(n, h, k):
    """Theta(k) as integers j with theta = pi j / n."""
    js = [j for j in range(n + 1) if (-1) ** j == h]
    return js if k % 2 == 0 else [j for j in js if 0 < j < n]


def klein_factors(n, m, h, a):
    """Spec D_{h,kappa}, kappa = exp(2 pi i a/24), as (mu with +-sqrt(mu), simple values) in F_p."""
    quads, lines = [], []
    for k in range(2 * m if n % 2 == 0 else m):
        y = root(a + 12 * k, 24 * m)
        c = (y + inv(y)) % P                         # 2 cos phi_k
        for j in angles(n, h, k):
            if n % 2 == 0 and 2 * j == n:
                lines.append(c if k % 2 == 0 else -c)
            elif n % 2 == 1 or 2 * j < n:
                z = root(j, 2 * n)
                quads.append(((z + inv(z)) ** 2 + c * c) % P)
    return quads, lines


def klein_spectrum(n, m, h, alpha):
    out = []
    for k in range(2 * m if n % 2 == 0 else m):
        c = math.cos((alpha + math.pi * k) / m)
        for j in angles(n, h, k):
            if n % 2 == 0 and 2 * j == n:
                out.append((-1) ** k * 2 * c)
            elif n % 2 == 1 or 2 * j < n:
                x = 2 * math.hypot(math.cos(math.pi * j / n), c)
                out += [x, -x]
    return sorted(out)


def klein_gap(n, m, h, alpha):
    if n % 2:
        a = math.sin(math.pi / (2 * n))
    else:
        a = 0.0 if h == (-1) ** (n // 2) else math.sin(math.pi / n)
    d = (alpha - math.pi * m / 2) % math.pi
    return 2 * math.hypot(a, math.sin(min(d, math.pi - d) / m))


# --------------------------------------------------------------------------
# Checks
# --------------------------------------------------------------------------

def check_brute_force():
    for klein in (True, False):
        for n, m in ((2, 2), (2, 3), (3, 2), (3, 3), (2, 4), (4, 2), (2, 5), (5, 2)):
            g = Grid(n, m, klein)
            masks = [sum(1 << x for x in set(f[:4]) if f[:4].count(x) == 1) for f in g.faces]
            count = 0
            for s in range(1 << len(g.edges)):
                for f in masks:
                    if not (s & f).bit_count() & 1:
                        break
                else:
                    count += 1
            check("%s %dx%d: %d of %d sign choices have product -1 on every square"
                  % ("Klein bottle" if klein else "torus", n, m, count, 1 << len(g.edges)),
                  count, 0 if n * m % 2 else 4 * 2 ** (g.size - 1))


def check_klein_real():
    odd = Bad()
    for n in range(3, 13, 2):
        for m in range(3, 13, 2):
            odd.test(real_classes(Grid(n, m)) is None, (n, m))
    check("no real pi-flux weight for n, m odd, 3 <= n, m <= 11", odd, [])
    for n in range(2, 11):
        classes, spectra, nullity, modes = Bad(), Bad(), Bad(), Bad()
        operators = 0
        for m in range(2, 11):
            if n * m % 2:
                continue
            g = Grid(n, m)
            reps = real_classes(g)
            seen = []
            for s in reps:
                rows, kappa = holonomies(g, s)
                h = rows[0]
                seen.append((h, kappa))
                classes.test(all(r == (-1) ** (n * v) * h for v, r in enumerate(rows)), (n, m, rows))
                d = g.matrix(s)
                f = charpoly(d)
                spectra.test(f == poly_from(*klein_factors(n, m, h, 0 if kappa == 1 else 12)), (n, m, h, kappa))
                singular = n % 2 == 0 and m % 2 == 0 and h == (-1) ** (n // 2)
                nullity.test(zero_multiplicity(f) == (2 if singular else 0), (n, m, h, kappa))
                operators += 1
                if singular:
                    ker = kernel_mod(d)
                    exact = all(all(sum(map(times, row, x)) == 0 for row in d) for x in ker)
                    support = set()
                    for x in ker:
                        on = [p for p in range(g.size) if x[p]]
                        res = {(p % n % 2, p // n % 2) for p in on}
                        exact = exact and len(res) == 1 and len(on) == n * m // 4 and {abs(x[p]) for p in on} == {1}
                        support |= res
                    want = {(0, 0), (0, 1)} if kappa == (-1) ** (m // 2) else {(1, 0), (1, 1)}
                    modes.test(exact and len(ker) == 2 and support == want, (n, m, h, kappa))
            classes.test(sorted(seen) == [(-1, -1), (-1, 1), (1, -1), (1, 1)], (n, m, seen))
        ms = "m = 2..10" if n % 2 == 0 else "m = 2, 4, ..., 10"
        check("n=%d, %s: 4 real classes labelled by (h, kappa), row products (-1)^(nv) h" % (n, ms), classes, [])
        check("n=%d, %s: characteristic polynomials over Z, %d operators" % (n, ms, operators), spectra, [])
        check("n=%d, %s: nullity 2 iff n, m even and h = (-1)^(n/2), else 0" % (n, ms), nullity, [])
        if n % 2 == 0:
            check("n=%d: kernel = two +-1 modes on the stated residue classes mod 2, one on each sublattice" % n,
                  modes, [])
    for n, m in ((12, 12), (12, 11), (11, 12)):
        g = Grid(n, m)
        s = RNG.choice(real_classes(g))
        rows, kappa = holonomies(g, s)
        check("n=%d, m=%d, (h,kappa)=(%d,%d): characteristic polynomial over Z" % (n, m, rows[0], kappa),
              charpoly(g.matrix(s)) == poly_from(*klein_factors(n, m, rows[0], 0 if kappa == 1 else 12)), True)


def check_sixteen():
    g = Grid(4, 4)
    want = {(1, 1): [8] * 2 + [4] * 3 + [2] * 2 + [0], (1, -1): [6] * 4 + [4] + [2] * 2 + [0],
            (-1, 1): [6] * 2 + [4] * 4 + [2] * 2, (-1, -1): [6] * 2 + [4] * 4 + [2] * 2}
    names = {(1, 1): "x^2 (x^2-2)^2 (x^2-4)^3 (x^2-8)^2", (1, -1): "x^2 (x^2-2)^2 (x^2-4) (x^2-6)^4",
             (-1, 1): "(x^2-2)^2 (x^2-4)^4 (x^2-6)^2", (-1, -1): "(x^2-2)^2 (x^2-4)^4 (x^2-6)^2"}
    got = {}
    for s in real_classes(g):
        rows, kappa = holonomies(g, s)
        got[rows[0], kappa] = charpoly(g.matrix(s))
    for key in sorted(want, reverse=True):
        check("16 vertices, (h,kappa)=(%d,%d): %s" % (key + (names[key],)), got[key], poly_from(want[key], []))
    fixed = [(u, v) for u in range(4) for v in range(4) if -u % 4 == u]
    check("16 vertices: (u,v) -> (-u,v) fixes 8 vertices, 4 of each colour",
          Counter((u + v) % 2 for u, v in fixed), {0: 4, 1: 4})
    check("16 vertices: that permutation has eigenspaces of dimension 12 and 4",
          (len(fixed) + (16 - len(fixed)) // 2, (16 - len(fixed)) // 2), (12, 4))


def twisted(g, s, a):
    """The real weight s with kappa changed to exp(2 pi i a/24) and random vertex phases, in F_p."""
    _, kappa = holonomies(g, s)
    w = [x % P for x in s]
    for u in range(g.n):
        w[g.ver[u, g.m - 1]] = w[g.ver[u, g.m - 1]] * kappa * root(a, 24) % P
    phase = [root(RNG.randrange(24), 24) for _ in range(g.size)]
    w = [phase[p] * x * inv(phase[q]) % P for (p, q), x in zip(g.edges, w)]
    return w, [inv(x) for x in w]


def check_klein_phases():
    for n, m in ((2, 2), (2, 5), (4, 2), (4, 3), (4, 4), (6, 3), (6, 4), (8, 5), (3, 4), (5, 4), (5, 2)):
        g = Grid(n, m)
        reps = {}
        for s in real_classes(g):
            reps[holonomies(g, s)[0][0]] = s
        bad, zero = Bad(), Bad()
        for h in (1, -1):
            for a in range(24):
                w, back = twisted(g, reps[h], a)
                f = charpoly(g.matrix(w, back))
                bad.test(flux_ok(g, w, back) and f == poly_from(*klein_factors(n, m, h, a)), (h, a))
                hit = n % 2 == 0 and h == (-1) ** (n // 2) and a % 12 == (0 if m % 2 == 0 else 6)
                zero.test(zero_multiplicity(f) == (2 if hit else 0), (h, a))
        check("n=%d, m=%d: characteristic polynomial mod p for h=+-1 and kappa = all 24th roots of unity" % (n, m),
              bad, [])
        check("n=%d, m=%d: zero modes iff n even, h=(-1)^(n/2), kappa^2=(-1)^m; then two" % (n, m), zero, [])


def check_explicit_kernels():
    """The listed modes, tested on the plane in the reference gauge s0 (n even)."""
    c = [1, 0, -1, 0]                                # cos(pi x/2)
    s = [0, 1, 0, -1]                                # sin(pi x/2)
    power = [1, 1j, -1, -1j]                         # i^x; Gaussian integers, exact in floating point
    bad = Bad()
    for n in range(2, 13, 2):
        h = (-1) ** (n // 2)
        for m in range(2, 13):
            cases = []
            if m % 2 == 0:
                e = (-1) ** (m // 2)
                cases += [(e, lambda u, v, q=q: c[u % 4] * q[v % 4]) for q in (c, s)]
                cases += [(-e, lambda u, v, q=q: s[u % 4] * q[v % 4]) for q in (s, c)]
            else:
                sigma = (-1) ** ((m - 1) // 2)
                for t in (1, -1):
                    cases.append((1j * t * sigma, lambda u, v, t=t: c[u % 4] * power[t * v % 4]))
                    cases.append((1j * t * sigma, lambda u, v, t=t: s[u % 4] * power[-t * v % 4]))
            for kappa, f in cases:
                for u in range(-n, n):
                    for v in range(-m, m):
                        bad.test(f(u + n, v) == h * f(u, v) and f(-u, v + m) == kappa * f(u, v), (n, m, kappa))
                        hop = f(u + 1, v) + f(u - 1, v) + (-1) ** u * (f(u, v + 1) + f(u, v - 1))
                        bad.test(hop == 0, (n, m, kappa))
    check("explicit zero modes in the reference gauge, n = 2..12 even, m = 2..12, both kinds of m", bad, [])


def check_gap():
    real, phase, multiplicity, two = Bad(), Bad(), Bad(), Bad()
    for n in range(2, 41):
        for m in range(2, 41):
            if n * m % 2:
                continue
            for h in (1, -1):
                for a in range(0, 24, 1 if n * m <= 200 else 12):
                    alpha = math.pi * a / 12
                    ev = klein_spectrum(n, m, h, alpha)
                    low = min(map(abs, ev))
                    if n >= 3:
                        (real if a % 12 == 0 else phase).test(
                            len(ev) == n * m and abs(low - klein_gap(n, m, h, alpha)) < 1e-11, (n, m, h, a))
                    if a % 12 == 0 and n % 2 == 0 and m % 2 == 0 and h == -(-1) ** (n // 2):
                        if n >= 4:
                            g = 2 * math.sin(math.pi / n)
                            near = [x for x in ev if abs(abs(x) - g) < 1e-9]
                            multiplicity.test(abs(low - g) < 1e-11 and sum(x > 0 for x in near) == 2
                                              and len(near) == 4, (n, m, a))
                        else:
                            kappa = 1 if a == 0 else -1
                            want = 2.0 if kappa == (-1) ** (m // 2) else 2 * math.hypot(1, math.sin(math.pi / m))
                            two.test(abs(low - want) < 1e-11, (m, kappa))
    check("gap formula = minimum over the spectrum, real classes, 3 <= n <= 40, 2 <= m <= 40", real, [])
    check("gap formula, kappa a 24th root of unity, nm <= 200", phase, [])
    check("n >= 4, n and m even: nonsingular real classes have +-2 sin(pi/n), each twice, and nothing smaller",
          multiplicity, [])
    check("n = 2: gap 2 or 2 sqrt(1 + sin^2(pi/m))", two, [])
    shift, differ = Bad(), Bad()
    for n in range(2, 21, 2):
        for m in range(2, 21, 2):
            x, y = klein_spectrum(n, m, -1, 0.0), klein_spectrum(n, m, -1, math.pi)
            shift.test(max(abs(p - q) for p, q in zip(x, y)) < 1e-11, (n, m))
            differ.test(abs(klein_spectrum(n, m, 1, 0.0)[-1] - math.sqrt(8)) < 1e-12
                        and klein_spectrum(n, m, 1, math.pi)[-1] < math.sqrt(8) - 1e-3, (n, m))
    check("n, m even: the classes (-1,1) and (-1,-1) are isospectral", shift, [])
    check("n, m even: the classes (1,1) and (1,-1) are not isospectral", differ, [])


def check_torus():
    for n in range(2, 9, 2):
        spectra, nullity, gap = Bad(), Bad(), Bad()
        for m in range(2, 9, 2):
            g = Grid(n, m, klein=False)
            reps = real_classes(g)
            singular = 0
            for s in reps:
                rows, k = holonomies(g, s)
                h = rows[0]
                d = g.matrix(s)
                f = charpoly(d)
                quads, values = [], []
                for i in range(n):
                    x = root(2 * i + (h < 0), 2 * n)
                    for j in range(m):
                        y = root(2 * j + (k < 0), 2 * m)
                        quads.append(((x + inv(x)) ** 2 + (y + inv(y)) ** 2) % P)
                        values.append(2 * math.hypot(math.cos((2 * i + (h < 0)) * math.pi / n),
                                                     math.cos((2 * j + (k < 0)) * math.pi / m)))
                spectra.test(poly_mul(f, f) == poly_from(quads, []), (n, m, h, k))
                hit = h == (-1) ** (n // 2) and k == (-1) ** (m // 2)
                singular += hit
                ok = zero_multiplicity(f) == (4 if hit else 0)
                if hit:
                    ker = kernel_mod(d)
                    ok = ok and all(all(sum(map(times, row, x)) == 0 for row in d) for x in ker)
                    sides = [{g.colour(p) for p in range(g.size) if x[p]} for x in ker]
                    ok = ok and sorted(map(sorted, sides)) == [[0], [0], [1], [1]]
                nullity.test(ok, (n, m, h, k))
                a = 0.0 if h == (-1) ** (n // 2) else math.sin(math.pi / n)
                b = 0.0 if k == (-1) ** (m // 2) else math.sin(math.pi / m)
                gap.test(abs(min(values) - 2 * math.hypot(a, b)) < 1e-11, (n, m, h, k))
            nullity.test(len(reps) == 4 and singular == 1, (n, m, singular))
        check("torus n=%d, m = 2, 4, 6, 8: squared characteristic polynomial over Z, 4 classes each" % n, spectra, [])
        check("torus n=%d: one singular class, 4 zero modes, two on each sublattice" % n, nullity, [])
        check("torus n=%d: gap 2 sqrt(a^2 + b^2)" % n, gap, [])


def check_double_cover():
    bad = Bad()
    for n, m in ((2, 3), (4, 2), (4, 3), (6, 2), (3, 2), (5, 2)):
        g, cover = Grid(n, m), Grid(n, 2 * m, klein=False)
        reps = {holonomies(g, s)[0][0]: s for s in real_classes(g)}
        up = {}
        for s in real_classes(cover):
            up[holonomies(cover, s)[0][0]] = s
        for h in (1, -1):
            for a in (0, 1, 5, 6, 10):
                w, back = twisted(cover, up[h], 2 * a)
                one = charpoly(g.matrix(*twisted(g, reps[h], a)))
                two = charpoly(g.matrix(*twisted(g, reps[h], a + 12)))
                bad.test(charpoly(cover.matrix(w, back)) == poly_mul(one, two), (n, m, h, a))
    check("the n x 2m torus with holonomies (h, kappa^2) splits into (h, kappa) and (h, -kappa), 6 grids", bad, [])


def generalised_kernel_trace(d, b):
    """Trace of diag(1^b, (-1)^w) on the union of ker D^j, exactly over Q; D anticommutes with it."""
    n = len(d)
    q = [row[:] for row in d]
    for _ in range(n.bit_length()):
        cols = list(zip(*q))
        q = [[sum(map(times, row, c)) for c in cols] for row in q]
    upper = [row[:b] for row in q[:b]]
    lower = [row[b:] for row in q[b:]]
    return (b - rank_q(upper)) - (n - b - rank_q(lower))


def check_index():
    size = 8
    hop = [[0] * (2 * size) for _ in range(2 * size)]
    for i in range(size):
        hop[size + i][i] = 1
    check("one-way hop on 8 + 8 vertices: ker D is the white sublattice, so tr(P | ker D) = -8",
          (rank_q(hop), all(not any(row[size:]) for row in hop)), (8, True))
    check("one-way hop: the trace of P on the generalised kernel is 0", generalised_kernel_trace(hop, size), 0)
    bad = Bad()
    for b, w in ((8, 8), (7, 4), (3, 6), (5, 5), (9, 2)):
        for r in (0, 1, 2, 9):
            d = [[0] * (b + w) for _ in range(b + w)]
            for lo, hi, left, right in ((0, b, b, b + w), (b, b + w, 0, b)):
                k = min(r, b, w)
                x = [[RNG.randint(-2, 2) for _ in range(k)] for _ in range(lo, hi)]
                y = [[RNG.randint(-2, 2) for _ in range(left, right)] for _ in range(k)]
                for i in range(lo, hi):
                    for j in range(left, right):
                        d[i][j] = sum(x[i - lo][t] * y[t][j - left] for t in range(k))
            bad.test(generalised_kernel_trace(d, b) == b - w, (b, w, r))
    check("20 random non-Hermitian odd integer matrices: that trace is dim V+ - dim V-", bad, [])

    corners = [(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1)]
    sides = [(axis, s) for axis in range(3) for s in (0, 1)]
    block = [[RNG.randint(1, 50) if c[axis] == s else 0 for axis, s in sides] for c in corners]
    edges = sum(x > 0 for row in block for x in row)
    check("rhombic dodecahedron: V - E + F = 2 and |B| - |W| = 2",
          (len(corners) + len(sides) - edges + edges // 2, len(corners) - len(sides)), (2, 2))
    check("rhombic dodecahedron, random weights: dim ker - dim coker = 2",
          (8 - rank_q(list(zip(*block)))) - (6 - rank_q(block)), 2)
    got = []
    for target in range(-5, 6):
        g = Grid(4, 4)
        colour = [g.colour(p) for p in range(g.size)]
        edge, faces = list(g.edges), len(g.faces)
        for i in range(abs(target)):
            v, u = divmod(i, g.n)
            c = [g.index(u, v), g.index(u + 1, v), g.index(u + 1, v + 1), g.index(u, v + 1)]
            want = 1 if target > 0 else 0            # colour of the two corners that are joined
            pair = (c[0], c[2]) if colour[c[0]] == want else (c[1], c[3])
            colour.append(1 - colour[pair[0]])
            edge += [(pair[0], len(colour) - 1), (pair[1], len(colour) - 1)]
            faces += 1
        degree = Counter(p for e in edge for p in e)
        curvature = sum((4 - degree[p]) * (-1) ** colour[p] for p in range(len(colour)))
        proper = all(colour[a] != colour[b] for a, b in edge)
        euler = len(colour) - len(edge) + faces
        got.append((colour.count(0) - colour.count(1), curvature, proper, euler, len(edge) - 2 * faces))
    check("Klein-bottle quadrangulations with |B| - |W| = -5..5 = signed curvature / 4",
          got, [(d, 4 * d, True, 0, 0) for d in range(-5, 6)])


def check_no_protection():
    bad = Bad()
    for n in range(2, 9, 2):
        for m in range(2, 9, 2):
            g = Grid(n, m)
            w = [0] * len(g.edges)
            for v in range(m):
                for u in range(0, n, 2):
                    w[g.hor[u, v]] = 1
            bad.test(charpoly(g.matrix(w)) == poly_from([1] * (n * m // 2), []), ("matching", n, m))
            f = charpoly(g.matrix([RNG.randint(1, 99) for _ in g.edges]))
            bad.test(f[0] != 0, ("random", n, m))
    check("n, m = 2..8 even: a perfect matching and random positive integer weights give invertible operators",
          bad, [])
    for num, den in ((1, 100), (1, 3), (-1, 2), (1, 1)):
        poly, gap = Bad(), Bad()
        delta = num * inv(den) % P
        for n, m in ((2, 4), (4, 2), (4, 4), (6, 4), (4, 6), (8, 6)):
            g = Grid(n, m)
            for s in real_classes(g):
                rows, kappa = holonomies(g, s)
                if rows[0] != (-1) ** (n // 2):
                    continue
                w = [x % P for x in s]
                for v in range(m):
                    for u in range(n):
                        w[g.ver[u, v]] = w[g.ver[u, v]] * (1 + (-1) ** v * delta) % P
                f = charpoly(g.matrix(w))
                a = 0 if kappa == 1 else 12
                quads, low = [], []
                for k in range(2 * m):
                    y = root(a + 12 * k, 24 * m)
                    c = (y + inv(y)) ** 2 % P
                    for j in angles(n, rows[0], k):
                        z = root(j, 2 * n)
                        quads.append(((z + inv(z)) ** 2 + 4 * delta * delta + (1 - delta * delta) * c) % P)
                        t = num / den
                        low.append(4 * math.cos(math.pi * j / n) ** 2 + 4 * t * t
                                   + 4 * (1 - t * t) * math.cos(math.pi * (a + 12 * k) / (12 * m)) ** 2)
                poly.test(poly_mul(f, f) == poly_from(quads, []) and f[0] != 0, (n, m, kappa))
                gap.test(abs(math.sqrt(min(low)) - 2 * abs(num / den)) < 1e-11, (n, m, kappa))
        check("dimerisation %d/%d: squared characteristic polynomial mod p, 6 grids, both singular classes"
              % (num, den), poly, [])
        check("dimerisation %d/%d: smallest absolute eigenvalue 2|delta|" % (num, den), gap, [])


def check_pin():
    i = root(1, 4)
    one = ((1, 0), (0, 1))
    g1 = ((0, 1), (1, 0))
    g2 = ((0, -i % P), (i, 0))

    def mm(x, y):
        return tuple(tuple(sum(x[r][k] * y[k][c] for k in range(2)) % P for c in range(2)) for r in range(2))

    def scale(t, x):
        return tuple(tuple(t * y % P for y in row) for row in x)

    for n, m in ((2, 2), (2, 3), (2, 4), (4, 2), (4, 3), (4, 4), (4, 5), (6, 3), (6, 4)):
        spectra, zero, hermitian = Bad(), Bad(), Bad()
        for eps in (1, -1):
            for a in (0, 1, 2, 3):                   # c = i^a; pin+ for even a, pin- for odd a
                lift = scale(root(a, 4), g2)
                back = scale(root(-a, 4), g2)        # inverse of c gamma_2

                def at(u, v):
                    """Psi(u,v) = L Psi(representative)."""
                    left = one
                    if v == m:
                        u, v, left = -u, 0, lift
                    elif v == -1:
                        u, v, left = -u, m - 1, back
                    q, u = divmod(u, n)
                    return u + n * v, scale(eps ** (q % 2), left)

                d = [[0] * (2 * n * m) for _ in range(2 * n * m)]
                for v in range(m):
                    for u in range(n):
                        p = u + n * v
                        for gam, du, dv in ((g1, 1, 0), (g2, 0, 1)):
                            for sign in (1, -1):
                                q, left = at(u + sign * du, v + sign * dv)
                                x = scale(-i * sign, mm(gam, left))
                                for r in range(2):
                                    for t in range(2):
                                        d[2 * p + r][2 * q + t] += x[r][t]
                f = charpoly(d)
                h = eps * (-1) ** (n // 2)
                first = (6 * a - 6 * m) % 24         # kappa = c i^(-m) as a 24th root of unity
                second = (first + 12) % 24 if m % 2 == 0 else first
                want = poly_mul(poly_from(*klein_factors(n, m, h, first)), poly_from(*klein_factors(n, m, h, second)))
                spectra.test(f == want, (eps, a))
                zero.test(zero_multiplicity(f) == (4 if eps == 1 and a % 2 == 0 else 0), (eps, a))
        check("naive Dirac operator n=%d, m=%d: spectrum is that of the two staggered operators, 8 pin structures"
              % (n, m), spectra, [])
        check("naive Dirac operator n=%d, m=%d: 4 zero modes iff pin+ and periodic fibre" % (n, m), zero, [])


def matchings(g):
    """Number of perfect matchings, edges counted with multiplicity."""
    d = g.matrix([1] * len(g.edges))
    black = [p for p in range(g.size) if g.colour(p) == 0]
    white = [p for p in range(g.size) if g.colour(p) == 1]
    states = {0: 1}
    for p in black:
        new = {}
        for used, count in states.items():
            for j, q in enumerate(white):
                if d[p][q] and not used >> j & 1:
                    key = used | 1 << j
                    new[key] = new.get(key, 0) + count * d[p][q]
        states = new
    return states[(1 << len(white)) - 1]


class ShiftedKlein(Grid):
    """The other glueing, (u,m) ~ (-u-1,0), used by Lu and Wu."""

    def index(self, u, v):
        return super().index(u + 1, v) if v == self.m else super().index(u, v)


def check_matchings():
    check("4x4 grid: 264 perfect matchings for the glueing u -> -u", matchings(Grid(4, 4)), 264)
    check("4x4 grid: 196 perfect matchings for the glueing u -> -u-1", matchings_any(ShiftedKlein(4, 4)), 196)
    bad = Bad()
    for n, m in ((2, 2), (4, 2), (2, 4), (4, 4), (6, 2), (6, 4), (4, 6)):
        total = 0.0
        for h in (1, -1):
            total += math.sqrt(math.prod(map(abs, klein_spectrum(n, m, h, math.pi / 2))))
        count = matchings(Grid(n, m))
        bad.test(abs(total - count) < 1e-9 * count, (n, m, count, total))
    check("observation, not proved: matchings of K_{n,m} = |det B| at (1,i) + |det B| at (-1,i), 7 grids", bad, [])


def matchings_any(g):
    """Perfect matchings of a small graph that need not be bipartite."""
    d = g.matrix([1] * len(g.edges))
    memo = {(1 << g.size) - 1: 1}

    def count(used):
        if used not in memo:
            p = next(p for p in range(g.size) if not used >> p & 1)
            memo[used] = sum(d[p][q] * count(used | 1 << p | 1 << q)
                             for q in range(p + 1, g.size) if d[p][q] and not used >> q & 1)
        return memo[used]

    return count(0)


def main():
    check("p is larger than 2 * 5^144, the bound for integer characteristic polynomials", P > 2 * 5 ** 144, True)
    check("the chosen root of unity has order %d in F_p" % ORDER,
          (pow(ZETA, ORDER, P), all(pow(ZETA, ORDER // q, P) != 1 for q in SMALL)), (1, True))
    check_brute_force()
    check_klein_real()
    check_sixteen()
    check_klein_phases()
    check_explicit_kernels()
    check_gap()
    check_torus()
    check_double_cover()
    check_index()
    check_no_protection()
    check_pin()
    check_matchings()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
