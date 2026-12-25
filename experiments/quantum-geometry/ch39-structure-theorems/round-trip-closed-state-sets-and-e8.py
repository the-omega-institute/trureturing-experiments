"""Finite checks for the note round-trip-closed-state-sets-and-e8.md.

A round-trip closed set is a closed set A = -A of unit vectors that contains
s_x(w) = 2<x,w>x - w whenever it contains x and w. The program recomputes the
finite statements of the note: the closure of the 144 tetrahedral products of
two qubits is the E8 root system, three qubits give an overlap 1/4, the lemmas
behind the classification of local sets, the 64 phase patterns on the six
stabiliser rays, the seven finite round-trip closed sets that contain the
tetrahedral states of one qubit, and the finite closures of type B.

All arithmetic is exact: integers, fractions, Z[sqrt 2] and Z[phi]. Only the
standard library is used and no file is read.
"""

import itertools
import sys
from fractions import Fraction as F
from operator import mul

CHECKS = FAILURES = 0


def check(claim, got, expected):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + claim, flush=True)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (claim, got, expected), flush=True)


# --------------------------------------------------------------------------
# Vectors over Z[r], r = sqrt 2 (r^2 = 2) or r = phi (r^2 = r + 1).
# A vector of length n is a tuple of 2n integers: n constant parts, then the n
# coefficients of r. Vectors are stored with a common scale; "sc" is |X|^2.
# --------------------------------------------------------------------------
class Ring:
    def __init__(self, p, q):
        self.p, self.q = p, q                      # r^2 = p r + q

    def dot(self, x, w):
        n = len(x) // 2
        xa, xb, wa, wb = x[:n], x[n:], w[:n], w[n:]
        bb = sum(map(mul, xb, wb))
        return (sum(map(mul, xa, wa)) + self.q * bb,
                sum(map(mul, xa, wb)) + sum(map(mul, xb, wa)) + self.p * bb)

    def reflect(self, k, x, w):
        """k x - w for a scalar k = (k0, k1)."""
        n = len(x) // 2
        k0, k1 = k
        xa, xb = x[:n], x[n:]
        a = [k0 * s + self.q * k1 * t - u for s, t, u in zip(xa, xb, w[:n])]
        b = [k0 * t + k1 * s + self.p * k1 * t - u for s, t, u in zip(xa, xb, w[n:])]
        return tuple(a + b)


R2, PHI = Ring(0, 2), Ring(1, 1)


def neg(v):
    return tuple(-c for c in v)


class Outside(Exception):
    """An overlap outside the allowed list; its value is attached."""


def allowed(sc, kind):
    """Map from scaled overlaps c = sc*t to 2t, for the overlaps t of a type."""
    h = sc // 2
    al = {(0, 0): (0, 0), (h, 0): (1, 0), (-h, 0): (-1, 0), (sc, 0): (2, 0), (-sc, 0): (-2, 0)}
    if kind == "J":                                # also +-1/sqrt 2
        al[(0, h)], al[(0, -h)] = (0, 1), (0, -1)
    if kind == "H4":                               # also +-phi/2, +-(phi-1)/2
        al[(0, h)], al[(0, -h)] = (0, 1), (0, -1)
        al[(-h, h)], al[(h, -h)] = (-1, 1), (1, -1)
    return al


def hull(generators, sc, kind, ring=R2):
    """Round-trip closure. Raises Outside as soon as an overlap leaves the list."""
    al = allowed(sc, kind)
    order = []
    seen = set()
    for g in generators:
        for v in (g, neg(g)):
            if v not in seen:
                seen.add(v)
                order.append(v)
    i = 0
    dot, reflect = ring.dot, ring.reflect
    while i < len(order):
        w = order[i]
        for j in range(i + 1):
            x = order[j]
            c = dot(x, w)
            if c == (0, 0):
                continue
            k = al.get(c)
            if k is None:
                raise Outside(c)
            for y in (reflect(k, x, w), reflect(k, w, x)):
                if y not in seen:
                    seen.add(y)
                    seen.add(neg(y))
                    order.append(y)
                    order.append(neg(y))
        i += 1
    return frozenset(seen)


def round_trip(x, w, sc, kind, ring=R2):
    c = ring.dot(x, w)
    k = allowed(sc, kind).get(c)
    if k is None:
        raise Outside(c)
    return ring.reflect(k, x, w)


def hull_size(generators, sc, kind, ring=R2):
    try:
        return len(hull(generators, sc, kind, ring))
    except Outside:
        return None


def overlaps(vectors, ring=R2):
    vectors = list(vectors)
    return {ring.dot(x, w) for i, x in enumerate(vectors) for w in vectors[:i + 1]}


def connected(vectors, ring=R2):
    vectors = list(vectors)
    left = set(range(1, len(vectors)))
    stack = [0]
    while stack:
        x = vectors[stack.pop()]
        new = [j for j in left if ring.dot(x, vectors[j]) != (0, 0)]
        left.difference_update(new)
        stack.extend(new)
    return not left


P = 2147483647                                     # prime
ROOT2 = pow(2, (P + 1) // 4, P)
assert ROOT2 * ROOT2 % P == 2


def rank_mod(rows):
    rows = [[c % P for c in r] for r in rows]
    rk = 0
    for col in range(len(rows[0])):
        piv = next((i for i in range(rk, len(rows)) if rows[i][col]), None)
        if piv is None:
            continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        inv = pow(rows[rk][col], P - 2, P)
        rows[rk] = [c * inv % P for c in rows[rk]]
        for i in range(len(rows)):
            if i != rk and rows[i][col]:
                f = rows[i][col]
                rows[i] = [(c - f * d) % P for c, d in zip(rows[i], rows[rk])]
        rk += 1
    return rk


def rank2(vectors):
    """Lower bound for the rank over R of vectors over Z[sqrt 2] (reduction mod P)."""
    n = len(vectors[0]) // 2
    return rank_mod([[v[i] + ROOT2 * v[n + i] for i in range(n)] for v in vectors])


# --------------------------------------------------------------------------
# States. A complex amplitude over Z[sqrt 2] is (a, b, c, d) = (a + b r) + i(c + d r).
# --------------------------------------------------------------------------
def cmul(z, w):
    a, b, c, d = z
    e, f, g, h = w
    return (a * e + 2 * b * f - c * g - 2 * d * h, a * f + b * e - c * h - d * g,
            a * g + 2 * b * h + c * e + 2 * d * f, a * h + b * g + c * f + d * e)


def cconj(z):
    return (z[0], z[1], -z[2], -z[3])


def cadd(z, w):
    return tuple(s + t for s, t in zip(z, w))


C0 = (0, 0, 0, 0)


def amplitude(m, e, half):
    """2 i^m omega^e, divided by sqrt 2 if half; omega = exp(i pi/4)."""
    z = {(0, 0): (2, 0, 0, 0), (1, 0): (0, 1, 0, 1), (0, 1): (0, 1, 0, 0), (1, 1): (1, 0, 1, 0)}[(e, half)]
    for _ in range(m % 4):
        z = (-z[2], -z[3], z[0], z[1])
    return z


RAYS = ["0", "1", "+", "-", "+i", "-i"]
RAY_FORM = {"0": (0, None), "1": (None, 0), "+": (0, 0), "-": (0, 2), "+i": (0, 1), "-i": (0, 3)}


def ray_states(ray, e):
    """The four states i^a omega^e |ray>, scaled by 2."""
    p, q = RAY_FORM[ray]
    half = int(p is not None and q is not None)
    return [(C0 if p is None else amplitude(a + p, e, half), C0 if q is None else amplitude(a + q, e, half))
            for a in range(4)]


def local_set(pattern):
    return [v for ray, e in zip(RAYS, pattern) for v in ray_states(ray, e)]


def tensor(*factors):
    out = [(1, 0, 0, 0)]
    for f in factors:
        out = [cmul(z, w) for z in out for w in f]
    return tuple(out)


def real(v):
    """Complex amplitudes -> real coordinates (Re, Im, Re, Im, ...) over Z[sqrt 2]."""
    return tuple([c for z in v for c in (z[0], z[2])] + [c for z in v for c in (z[1], z[3])])


def times(z, v):
    return tuple(cmul(z, c) for c in v)


def herm(x, y):
    s = C0
    for a, b in zip(x, y):
        s = cadd(s, cmul(cconj(a), b))
    return s


def products(*sets):
    return sorted({real(tensor(*xs)) for xs in itertools.product(*sets)})


T_PATTERN = (1, 1, 0, 0, 0, 0)
T = local_set(T_PATTERN)
TR = [real(v) for v in T]


# --------------------------------------------------------------------------
# Standard root systems, scale |X|^2 = 4
# --------------------------------------------------------------------------
def pad(v):
    return tuple(v) + (0,) * len(v)


def lift2(v):
    """v / sqrt 2 * 2 = v * sqrt 2 as a vector over Z[sqrt 2]."""
    return (0,) * len(v) + tuple(v)


def pairs(n):
    out = []
    for i, j in itertools.combinations(range(n), 2):
        for s, t in itertools.product((1, -1), repeat=2):
            v = [0] * n
            v[i], v[j] = s, t
            out.append(tuple(v))
    return out


def axes(n, c=1):
    return [tuple(s * c if k == i else 0 for k in range(n)) for i in range(n) for s in (1, -1)]


def type_a(n):
    out = []
    for i, j in itertools.permutations(range(n + 1), 2):
        v = [0] * (n + 1)
        v[i], v[j] = 1, -1
        out.append(lift2(v))
    return out


def type_d(n):
    return [lift2(v) for v in pairs(n)]


def type_b(n):
    return type_d(n) + [pad(v) for v in axes(n, 2)]


HURWITZ = axes(4, 2) + list(itertools.product((1, -1), repeat=4))       # 24 units, doubled


def type_f4():
    return type_d(4) + [pad(v) for v in HURWITZ]


def type_e8():
    """Scale |X|^2 = 16: the vectors 2 sqrt 2 (+-e_i +- e_j) and sqrt 2 (+-1, ..., +-1)."""
    out = [tuple([0] * 8 + [2 * c for c in v]) for v in pairs(8)]
    out += [tuple([0] * 8 + list(s)) for s in itertools.product((1, -1), repeat=8) if s.count(-1) % 2 == 0]
    return out


def even(perm):
    return sum(1 for i, j in itertools.combinations(range(len(perm)), 2) if perm[i] > perm[j]) % 2 == 0


def icosians(parity_even=True):
    """24 Hurwitz units and the 96 permutations of (phi, 1, 1/phi, 0)/2, doubled, over Z[phi]."""
    out = [pad(v) for v in HURWITZ]
    for perm in itertools.permutations(range(4)):
        if even(perm) != parity_even:
            continue
        for s in itertools.product((1, -1), repeat=3):
            a, b = [0] * 4, [0] * 4
            b[perm[0]] = s[0]                       # +-phi
            a[perm[1]] = s[1]                       # +-1
            a[perm[2]], b[perm[2]] = -s[2], s[2]    # +-(phi - 1)
            out.append(tuple(a + b))
    return out


def is_closed(vectors, sc, kind, ring=R2):
    try:
        return hull(vectors, sc, kind, ring) == frozenset(vectors)
    except Outside:
        return False


# ==========================================================================
def section_general():
    # Rotation formula: (r_y r_x)^k x = cos(2k t) x + sin(2k t) u
    def refl(n, v):
        c = 2 * sum(map(mul, n, v))
        return tuple(a - c * b for a, b in zip(v, n))

    good = True
    for c, s in [(F(3, 5), F(4, 5)), (F(5, 13), F(12, 13)), (F(-8, 17), F(15, 17)), (F(20, 29), F(21, 29))]:
        x, y = (F(1), F(0), F(0)), (c, s, F(0))
        v = x
        co, si = F(1), F(0)
        c2, s2 = c * c - s * s, 2 * s * c
        for _ in range(12):
            v = refl(y, refl(x, v))
            co, si = co * c2 - si * s2, si * c2 + co * s2
            good &= v == (co, si, 0)
        good &= refl(y, refl(x, (F(0), F(0), F(1)))) == (0, 0, 1)
    check("(2): (r_y r_x)^k x is the rotation of x by 2k theta (4 rational angles, k <= 12)", good, True)

    good = True
    for (c, s), (p, q) in itertools.product([(F(3, 5), F(4, 5)), (F(12, 13), F(5, 13)), (F(8, 17), F(15, 17))],
                                            [(F(3, 5), F(4, 5)), (F(-7, 25), F(24, 25)), (F(35, 37), F(12, 37))]):
        # coordinates f, t, e
        a, b = (c, F(0), s), (c * p, c * q, s)
        g = sum(map(mul, a, b))
        left = tuple(v - g * w for v, w in zip(b, a))
        k = c * (1 - p)
        good &= left == (-k * s * s, c * q, k * c * s)
        # a point of the circle through a in the direction t
        point = tuple(p * v + q * w for v, w in zip(a, (F(0), F(1), F(0))))
        good &= point[0] ** 2 + point[1] ** 2 == 1 - (s * p) ** 2 and point[2] == s * p
    check("Lemma 4: the two identities of Step 2 (9 rational cases)", good, True)

    table = [("A4", type_a(4), 4, "S", 20), ("D4", type_d(4), 4, "S", 24), ("B4", type_b(4), 4, "J", 32),
             ("F4", type_f4(), 4, "J", 48), ("A8", type_a(8), 4, "S", 72), ("D8", type_d(8), 4, "S", 112),
             ("B8", type_b(8), 4, "J", 128), ("E8", type_e8(), 16, "S", 240)]
    for name, vecs, sc, kind, n in table:
        good = (len(set(vecs)), is_closed(vecs, sc, kind), connected(vecs),
                overlaps(vecs) == set(allowed(sc, kind)))
        check("type %s: %d unit normals, round-trip closed, connected, overlaps 0, +-1/2, +-1%s"
              % (name, n, ", +-1/sqrt 2" if kind == "J" else ""), good, (n, True, True, True))
    h4 = icosians()
    check("type H4: 120 unit normals, round-trip closed, connected, overlaps 0, +-1/2, +-1, +-phi/2, +-1/(2 phi)",
          (len(set(h4)), is_closed(h4, 4, "H4", PHI), connected(h4, PHI),
           overlaps(h4, PHI) == set(allowed(4, "H4"))), (120, True, True, True))


# ==========================================================================
def section_two():
    check("T has 24 vectors, is round-trip closed, connected and spans R^4",
          (len(set(TR)), is_closed(TR, 4, "S"), connected(TR), rank2(TR)), (24, True, True, 4))
    check("sqrt 2 T is the set of the vectors +-e_a +- e_b",
          (any(any(v[:4]) for v in TR), {v[4:] for v in TR}), (False, set(pairs(4))))
    count = {}
    for x, y in itertools.product(T, T):
        v = real(tensor(x, y))
        count[v] = count.get(v, 0) + 1
    p2 = sorted(count)
    check("576 pairs of states of T give 144 products, each four times",
          (len(p2), set(count.values())), (144, {4}))
    check("the overlaps of the 144 products are 0, +-1/2, +-1", overlaps(p2), set(allowed(16, "S")))
    check("the 144 products are connected and span R^8", (connected(p2), rank2(p2)), (True, 8))
    step = set(p2) | {round_trip(x, w, 16, "S") for x in p2 for w in p2}
    check("one round-trip step from the 144 products gives 240 vectors", len(step), 240)
    e = hull(p2, 16, "S")
    check("these 240 vectors are round-trip closed: E = hull", e == frozenset(step), True)
    # E = (1+i)/2 Phi_E8: (1-i) * psi is a root of norm 2, psi = X/4
    roots = {tuple(2 * c for c in v) for v in pairs(8)} | {s for s in itertools.product((1, -1), repeat=8)
                                                          if s.count(-1) % 2 == 0}
    image = set()
    for v in e:
        assert not any(v[8:])
        w = []
        for k in range(0, 8, 2):                    # (1-i)(a+ib) = (a+b) + i(b-a); 2 (1-i) psi
            a, b = v[k], v[k + 1]
            w += [F(a + b, 2), F(b - a, 2)]
        image.add(tuple(int(c) if c.denominator == 1 else c for c in w))
    check("(1-i) E is the standard set of the 240 roots of E8", image == roots, True)

    def cells(v):
        return [(v[2 * k], v[2 * k + 1]) for k in range(4)]

    def conc2(v):
        """squared concurrence, 4 |psi00 psi11 - psi01 psi10|^2"""
        z = cells(v)
        g = lambda p, q: (p[0] * q[0] - p[1] * q[1], p[0] * q[1] + p[1] * q[0])
        a, b = g(z[0], z[3]), g(z[1], z[2])
        return F(4 * ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2), 4 ** 4)

    conc = {}
    for v in e:
        conc.setdefault(conc2(v), set()).add(v)
    check("concurrence in E: 0 for 144 vectors, 1 for 96", {k: len(s) for k, s in conc.items()}, {0: 144, 1: 96})
    check("the vectors of E with concurrence 0 are the 144 products", conc[0] == set(p2), True)
    support = {}
    for v in e:
        k = sum(1 for z in cells(v) if z != (0, 0))
        support[k] = support.get(k, 0) + 1
    check("families D1, D2, D3: supports 1, 2, 4 occur 16, 96, 128 times", support, {1: 16, 2: 96, 4: 128})
    parity = []
    for m in range(4):
        z = [(1, 0), (0, 1), (-1, 0), (0, -1)][m]
        w = (z[0] + z[1], z[1] - z[0])              # (1-i) i^m
        parity.append(sum(1 for c in w if c < 0))
    check("the numbers of minus signs of (1-i) i^m are 1, 0, 1, 2 for m = 0..3", parity, [1, 0, 1, 2])

    # stabiliser states: orbit of |00> under H, S, CZ, rays normalised to first nonzero amplitude 1
    def g2(p, q):
        return p[0] * q[0] - p[1] * q[1], p[0] * q[1] + p[1] * q[0]

    def canon(v):
        f = next(z for z in v if z != (0, 0))
        n = F(1) / (f[0] * f[0] + f[1] * f[1])
        return tuple(g2(z, (f[0] * n, -f[1] * n)) for z in v)

    def had(q):
        def act(v):
            out = [(0, 0)] * 4
            for k in range(4):
                bit = k >> (1 - q) & 1
                for b in (0, 1):
                    j = k & ~(1 << (1 - q)) | b << (1 - q)
                    s = -1 if bit and b else 1
                    out[j] = (out[j][0] + s * v[k][0], out[j][1] + s * v[k][1])
            return out
        return act

    def phase(q):
        return lambda v: [g2(z, (0, 1)) if k >> (1 - q) & 1 else z for k, z in enumerate(v)]

    gates = [had(0), had(1), phase(0), phase(1), lambda v: [(-z[0], -z[1]) if k == 3 else z for k, z in enumerate(v)]]
    start = canon([(F(1), F(0)), (0, 0), (0, 0), (0, 0)])
    orbit, stack = {start}, [start]
    while stack:
        v = stack.pop()
        for g in gates:
            w = canon(g(v))
            if w not in orbit:
                orbit.add(w)
                stack.append(w)
    rays = {canon([(F(a), F(b)) for a, b in cells(v)]) for v in e}
    check("the Clifford orbit of |00> has 60 rays, and they are the rays of E", (len(orbit), rays == orbit), (60, True))
    rule = set()
    for c in orbit:
        k = {1: 0, 2: 1, 4: 2}[sum(1 for z in c if z != (0, 0))]
        pre = [(4, 0), (2, 2), (0, 2)][k]           # 4 omega^k / 2^(k/2)
        for a in range(4):
            v = [g2(z, pre) for z in c]
            rule.add(tuple(int(t) for z in v for t in z) + (0,) * 8)
            pre = (-pre[1], pre[0])
    check("phase rule: E consists of i^a omega^k 2^(-k/2) c with |supp c| = 2^k", rule == set(e), True)
    return e


# ==========================================================================
def section_three():
    a, b, c = ray_states("0", 1), ray_states("+", 0), ray_states("+i", 0)
    p3 = products(T, T, T)
    check("three qubits: 864 = 4 * 6^3 products", len(p3), 864)
    seen = set()
    for i, x in enumerate(p3):
        for w in p3[i:]:
            seen.add(R2.dot(x, w))
    check("their overlaps are 0, +-1/4, +-1/2, +-1", seen,
          {(64 * n // 4, 0) for n in (0, 1, -1, 2, -2, 4, -4)})
    check("the 864 products are connected and span R^16", (connected(p3), rank2(p3)), (True, 16))
    x, y = real(tensor(a[0], b[0], c[0])), real(tensor(b[0], c[0], a[0]))
    check("Lemma 9: <a.b.c, b.c.a> = 1/4 for a = omega|0>, b = |+>, c = |+i>", R2.dot(x, y), (16, 0))
    x, y = real(tensor(a[0], a[0], a[0])), real(tensor(b[0], b[0], b[0]))
    check("<(omega|0>)^3, |+>^3> = -1/4", R2.dot(x, y), (-16, 0))
    twelve = a + b + c
    check("the 12 states over |0>, |+>, |+i> are connected and span R^4; their hull is T",
          (connected([real(v) for v in twelve]), rank2([real(v) for v in twelve]),
           hull([real(v) for v in twelve], 4, "S") == frozenset(TR)), (True, 4, True))
    good = True
    units = [(F(3, 5), F(4, 5)), (F(-5, 13), F(12, 13)), (F(8, 17), F(-15, 17)), (F(-20, 29), F(-21, 29)), (F(1), F(0))]

    def m(p, q):
        return p[0] * q[0] - p[1] * q[1], p[0] * q[1] + p[1] * q[0]

    for l1, l2, l3 in itertools.product(units, repeat=3):
        va, vb, vc = [l1, (F(0), F(0))], [l2, l2], [l3, m(l3, (F(0), F(1)))]     # norms 1, 2, 2

        def h(u, v):
            z = [m((p[0], -p[1]), q) for p, q in zip(u, v)]
            return sum(t[0] for t in z), sum(t[1] for t in z)
        z = m(m(h(va, vb), h(vb, vc)), h(vc, va))
        good &= (z[0] / 4, z[1] / 4) == (F(1, 4), F(1, 4))
    check("the cyclic product <a|b><b|c><c|a> is (1+i)/4 for 125 choices of rational phases", good, True)


# ==========================================================================
def quat(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return (a * e - b * f - c * g - d * h, a * f + b * e + c * h - d * g,
            a * g - b * h + c * e + d * f, a * h + b * g - c * f + d * e)


def solve3(m, v):
    a = [[F(x) for x in row] + [F(y)] for row, y in zip(m, v)]
    for i in range(3):
        p = next(r for r in range(i, 3) if a[r][i])
        a[i], a[p] = a[p], a[i]
        a[i] = [x / a[i][i] for x in a[i]]
        for r in range(3):
            if r != i:
                a[r] = [x - a[r][i] * y for x, y in zip(a[r], a[i])]
    return [row[3] for row in a]


def section_local(e):
    # Lemma 10
    for name, vecs in (("A4", type_a(4)), ("D4", type_d(4))):
        n = {rank2([w for w in vecs if R2.dot(x, w) == (2, 0)]) for x in vecs}
        check("Lemma 10: in type %s the normals at 60 degrees from any normal have rank 4" % name, n, {4})
    d4 = [pad(v) for v in HURWITZ]
    check("B4, F4 and H4 contain a set of type D4",
          (set(type_d(4)) <= set(type_b(4)), set(type_d(4)) <= set(type_f4()), set(d4) <= set(icosians()),
           is_closed(d4, 4, "S"), len(d4)), (True, True, True, True, 24))
    # Lemma 11, type A4: a = e1-e2, b_k = e1-e_k; v = ia is orthogonal to a and <v, b_k> = sigma_k t
    a = (1, -1, 0, 0, 0)
    bs = [tuple(1 if i == 0 else -1 if i == k else 0 for i in range(5)) for k in (2, 3, 4)]
    w = [tuple(F(x) - F(y, 2) for x, y in zip(b, a)) for b in bs]         # w_k, times sqrt 2
    gram = [[sum(map(mul, x, y)) / 2 for y in w] for x in w]
    check("Lemma 11, type A4: the w_k have squared length 3/4 and mutual products 1/4",
          gram, [[F(3, 4) if i == j else F(1, 4) for j in range(3)] for i in range(3)])
    values = set()
    for sig in itertools.product((1, -1), repeat=3):
        c = solve3(gram, sig)                         # v = t * sum c_k w_k
        values.add(1 / sum(x * s for x, s in zip(c, sig)))
    check("Lemma 11, type A4: |v| = 1 forces t^2 = 5/28 or 5/12", values, {F(5, 28), F(5, 12)})
    ts = {F(1, 4), F(5, 28), F(5, 12)}
    check("t^2 t'^2 = 1/16 with t^2, t'^2 in {1/4, 5/28, 5/12} only for 1/4, 1/4",
          {(p, q) for p in ts for q in ts if p * q == F(1, 16)}, {(F(1, 4), F(1, 4))})
    # Lemma 11, type D4: structures L_u and R_u on the Hurwitz units
    units = [tuple(F(c, 2) for c in v) for v in HURWITZ]
    half = [g for g in units if g[0] == F(1, 2)]

    def constant(u):
        return len({abs(sum(map(mul, u, g[1:]))) for g in half}) == 1

    sphere = set()
    for d in range(1, 16):
        for x in itertools.product(range(-d, d + 1), repeat=2):
            r = d * d - x[0] ** 2 - x[1] ** 2
            if r >= 0 and int(r ** .5 + .5) ** 2 == r:
                z = int(r ** .5 + .5)
                sphere |= {(F(x[0], d), F(x[1], d), F(s * z, d)) for s in (1, -1)}
    axis = {tuple(F(c) for c in v) for v in axes(3)}
    check("Lemma 11, type D4: |<u, Im g>| is constant on Re g = 1/2 only for u = +-i, +-j, +-k "
          "(all 414 rational u of denominator <= 15)", (len(sphere), {u for u in sphere if constant(u)}), (414, axis))

    def matrix(f):
        return tuple(tuple(f(tuple(F(i == k) for i in range(4)))) for k in range(4))      # images of the basis

    structures = {}
    for u in axis:
        q = (F(0),) + u
        structures[matrix(lambda v: quat(q, v))] = ("L", u)
        structures[matrix(lambda v: quat(v, q))] = ("R", u)
    good = True
    for mat in structures:
        def act(v):
            return tuple(sum(v[k] * mat[k][i] for k in range(4)) for i in range(4))
        z = {(sum(map(mul, x, y)), sum(map(mul, act(x), y))) for x in units for y in units}
        good &= {p[0] * q[0] - p[1] * q[1] for p in z for q in z} <= {0, F(1, 2), -F(1, 2), 1, -1}
    check("each of the 12 structures L_u, R_u gives products of two units the overlaps 0, +-1/2, +-1",
          (len(structures), good), (12, True))
    # symmetries of the Hurwitz units: conjugation by (1+u)/sqrt 2 and q -> conj q
    conj = lambda q: (q[0], -q[1], -q[2], -q[3])
    syms = []
    for k in (1, 2, 3):
        p = tuple(F(1) if i in (0, k) else F(0) for i in range(4))
        syms.append((lambda v, p=p: tuple(c / 2 for c in quat(quat(p, v), conj(p))),
                     lambda v, p=p: tuple(c / 2 for c in quat(quat(conj(p), v), p))))
    syms.append((conj, conj))
    keep = all({f(v) for v in units} == set(units) for f, _ in syms)
    start = next(iter(structures))
    orbit, stack = {start}, [start]
    while stack:
        mat = stack.pop()
        for f, finv in syms:
            new = matrix(lambda v: f(tuple(sum(finv(v)[k] * mat[k][i] for k in range(4)) for i in range(4))))
            if new not in orbit:
                orbit.add(new)
                stack.append(new)
    check("symmetries of the Hurwitz units permute the 12 structures transitively",
          (keep, orbit == set(structures)), (True, True))

    def m_doubled(v):
        """2 M x for x in R^4 given as sqrt 2 x: coordinates (Re, Im, Re, Im)."""
        return (v[0] + v[1], v[0] - v[1], v[2] + v[3], v[2] - v[3])

    check("the isometry M sends T onto the 24 Hurwitz units", {m_doubled(v[4:]) for v in TR}, set(HURWITZ))
    img = all(m_doubled(real(times((0, 0, 1, 0), x))[4:])
              == quat((0, -1, 0, 0), m_doubled(real(x)[4:])) for x in T)
    check("M carries multiplication by i to left multiplication by -i", img, True)
    third = {F(1, 8) - F(s * t + s * r + t * r, 8) for s, t, r in itertools.product((1, -1), repeat=3)}
    check("Re z1 z2 z3 = +-1/4 for z = 1/2 +- i/2", third, {F(1, 4), F(-1, 4)})

    # four local states suffice; T lists the states ray by ray, four on each ray
    four = next([T[4 * r + a] for r, a in zip(rays, powers)]
                for rays in itertools.combinations(range(6), 4) for powers in itertools.product(range(4), repeat=4)
                if connected([TR[4 * r + a] for r, a in zip(rays, powers)])
                and rank2([TR[4 * r + a] for r, a in zip(rays, powers)]) == 4)
    simple = [real(v) for v in four]
    check("four independent connected states of T on different rays have the hull T; their 16 products have the hull E",
          (hull(simple, 4, "S") == frozenset(TR), len(products(four, four)),
           hull(products(four, four), 16, "S") == e), (True, 16, True))
    try:
        hull(products(four, four, four), 64, "J")
        found = None
    except Outside as err:
        found = F(err.args[0][0], 64), err.args[0][1]
    check("the closure of their 64 triple products meets an overlap +-1/4",
          (len(products(four, four, four)), found in ((F(1, 4), 0), (F(-1, 4), 0))), (64, True))

    # pairs and triples of phase patterns
    patterns = list(itertools.product((0, 1), repeat=6))
    zset = {}
    for eps in patterns:
        loc = local_set(eps)
        zset[eps] = frozenset(herm(x, y) for x in loc for y in loc)
    al = allowed(16, "J")
    distinct = sorted(set(zset.values()), key=sorted)
    ok2 = {}
    for s, t in itertools.product(distinct, repeat=2):
        ok2[s, t] = all((lambda z: (z[0], z[1]) in al)(cmul(z, w)) for z in s for w in t)
    fine = {(x, y) for x in patterns for y in patterns if ok2[zset[x], zset[y]]}
    tt = {T_PATTERN, tuple(1 - c for c in T_PATTERN)}
    check("Theorem 4(b) for two different patterns: overlaps stay in {0, +-1/2, +-1/sqrt 2, +-1} "
          "for 4 of the 4096 pairs, T or omega T on each site", fine, {(x, y) for x in tt for y in tt})
    al3 = allowed(64, "J")
    bad = 0
    for s, t, r in itertools.combinations_with_replacement(distinct, 3):
        st = {cmul(z, w) for z in s for w in t}
        bad += any(cmul(z, w)[:2] not in al3 for z in st for w in r)
    n = len(distinct)
    check("Theorem 4(a) for three patterns: the 64 patterns have 2 different sets of overlaps, and each "
          "of the 4 triples has an overlap outside that list", (n, bad), (2, 4))
    # different local sets: T and UT with 5U = ((3, 4i), (4i, 3))
    ut = [(cadd(cmul((3, 0, 0, 0), a), cmul((0, 0, 4, 0), b)), cadd(cmul((0, 0, 4, 0), a), cmul((3, 0, 0, 0), b)))
          for a, b in T]
    h = hull(products(T, ut), 400, "S")
    prod = set(products(T, ut))
    split = [x for x in h if (lambda z: cadd(cmul(z[0], z[3]), times((-1, 0, 0, 0), [cmul(z[1], z[2])])[0]))
             ([(x[2 * k], x[8 + 2 * k], x[2 * k + 1], x[9 + 2 * k]) for k in range(4)]) == C0]
    check("T on one qubit and UT on the other, U = (3 + 4i X)/5: hull with 240 vectors, "
          "of which the 144 products are the only product vectors",
          (len(h), len(prod), set(split) == prod), (240, 144, True))

    # hypotheses: real qubits
    zero, one = ray_states("0", 0), ray_states("1", 0)
    plus, minus = ray_states("+", 0), ray_states("-", 0)
    loc = [v[k] for v in (zero, one, plus, minus) for k in (0, 2)]
    h = hull(products(loc, loc), 16, "J")
    check("real local states: 8 vectors of type B2, 32 products of two, hull of type F4 with 48 vectors of rank 4",
          (hull_size([real(v) for v in loc], 4, "J"), len(products(loc, loc)), len(h), rank2(sorted(h))),
          (8, 32, 48, 4))
    basis = zero + one
    check("without connectedness: the states i^a|b> of three qubits are already closed (32 vectors)",
          (len(products(basis, basis, basis)), hull_size(products(basis, basis, basis), 64, "S")), (32, 32))


# ==========================================================================
def section_phases():
    patterns = list(itertools.product((0, 1), repeat=6))
    omega_t = tuple(1 - c for c in T_PATTERN)
    size1, size2, ok = {}, {}, True
    for eps in patterns:
        loc = local_set(eps)
        ok &= len(set(loc)) == 24 and connected([real(v) for v in loc])
        size1[eps] = hull_size([real(v) for v in loc], 4, "J")
        size2[eps] = hull_size(products(loc, loc), 16, "S")
    check("all 64 phase patterns: 24 states, connected", ok, True)
    dist = {}
    for v in size1.values():
        dist[v] = dist.get(v, 0) + 1
    check("Theorem 5, one qubit: hulls of 24, 32, 48 vectors for 2, 18, 44 patterns", dist, {24: 2, 32: 18, 48: 44})
    check("24 vectors only for T and omega T", {k for k, v in size1.items() if v == 24}, {T_PATTERN, omega_t})
    pred = set()
    for base in (T_PATTERN, omega_t):
        for pair in ((0, 1), (2, 3), (4, 5)):
            for flip in ((1, 0), (0, 1), (1, 1)):
                eps = list(base)
                for k, f in zip(pair, flip):
                    eps[k] ^= f
                pred.add(tuple(eps))
    check("32 vectors exactly for the 18 patterns that differ from T or omega T in one orthogonal pair of rays",
          {k for k, v in size1.items() if v == 32}, pred)
    check("Theorem 5, two qubits: finite of type E8 (240 vectors) only for T and omega T",
          {k: v for k, v in size2.items() if v is not None}, {T_PATTERN: 240, omega_t: 240})
    gauss_loc = local_set((0,) * 6)
    x = real(tensor(gauss_loc[0], gauss_loc[8]))
    y = real(tensor(gauss_loc[8], gauss_loc[16]))
    check("phases 1: <|0>|+>, |+>|+i>> = 1/(2 sqrt 2)", R2.dot(x, y), (0, 4))


# ==========================================================================
def section_supersets():
    t = [pad(v) for v in HURWITZ]
    # omega T in Hurwitz coordinates: left multiplication by (1 - i)/sqrt 2
    omega = [lift2(tuple(c // 2 for c in quat((1, -1, 0, 0), v))) for v in HURWITZ]
    check("omega T is the set of the 24 vectors (+-e_a +- e_b)/sqrt 2, that is (t+t')/sqrt 2 with t, t' orthogonal",
          (set(omega) == set(type_d(4)),
           {lift2(tuple((p + q) // 2 for p, q in zip(x, y))) for x in HURWITZ for y in HURWITZ
            if sum(map(mul, x, y)) == 0} == set(omega)), (True, True))
    # the three orthogonal pairs of rays
    label = {}
    for v in T:
        w = real(v)[4:]
        q = (w[0] + w[1], w[0] - w[1], w[2] + w[3], w[2] - w[3])
        ray = next(r for r in RAYS for u in ray_states(r, T_PATTERN[RAYS.index(r)]) if u == v)
        label[q] = ray
    frames = []
    for pair in (("0", "1"), ("+", "-"), ("+i", "-i")):
        frames.append(frozenset(lift2(tuple(c // 2 for c in quat((1, -1, 0, 0), q)))
                                for q in HURWITZ if label.get(q) in pair))
    check("the three sets omega (T cap (Cr + Cr')) for orthogonal rays r, r' are orthonormal frames with signs",
          [all(R2.dot(x, y) in ((0, 0), (4, 0), (-4, 0)) for x in f for y in f) and len(f) == 8 for f in frames],
          [True] * 3)

    def search(ring, coords, kind):
        al = allowed(4, kind)
        cands = []
        for v in itertools.product(coords, repeat=4):
            w = tuple(c[0] for c in v) + tuple(c[1] for c in v)
            if ring.dot(w, w) == (4, 0) and all(ring.dot(w, x) in al for x in t):
                cands.append(w)
        base = hull(t, 4, kind, ring)
        found, front = {base}, [base]
        while front:
            nxt = []
            for w in front:
                done = set(w)
                for v in cands:
                    if v in done or any(ring.dot(v, x) not in al for x in w):
                        continue
                    try:
                        new = hull(sorted(w) + [v], 4, kind, ring)
                    except Outside:
                        continue
                    if new not in found:
                        found.add(new)
                        nxt.append(new)
            front = nxt
        return len(cands), found

    s2 = [(0, 0), (1, 0), (-1, 0), (2, 0), (-2, 0), (0, 1), (0, -1)]
    n, found = search(R2, s2, "J")
    expected = {frozenset(t), frozenset(t) | frozenset(omega)} | {frozenset(t) | f for f in frames}
    check("Theorem 6, overlaps in {0, +-1/2, +-1/sqrt 2, +-1}: %d candidate vectors; the closed sets are T, "
          "the three sets of 32 vectors and T + omega T" % n, (n, found == expected), (48, True))
    ph = [(0, 0), (1, 0), (-1, 0), (2, 0), (-2, 0), (0, 1), (0, -1), (-1, 1), (1, -1)]
    n, found = search(PHI, ph, "H4")
    expected = {frozenset(t), frozenset(icosians(True)), frozenset(icosians(False))}
    check("Theorem 6, overlaps in the list of H4: %d candidate vectors; the closed sets are T and the two "
          "sets of 120 vectors given by even and by odd permutations" % n, (n, found == expected), (216, True))


# ==========================================================================
def section_b():
    for n in (1, 2, 3):
        r = 2 ** (n + 1)
        gens = set()
        basis = [ray_states("0", 0)[0], ray_states("1", 0)[0]]
        sup = [(amplitude(a, 0, 1), amplitude(c, 0, 1)) for a in range(4) for c in range(4)]
        for bits in itertools.product((0, 1), repeat=n):
            fac = [basis[b] for b in bits]
            for a in range(4):
                gens.add(real(tensor(times((0, 0, 1, 0), fac[0]) if a == 1 else times((-1, 0, 0, 0), fac[0]) if a == 2
                                     else times((0, 0, -1, 0), fac[0]) if a == 3 else fac[0], *fac[1:])))
            for k in range(n):
                for s in sup:
                    gens.add(real(tensor(*(fac[:k] + [s] + fac[k + 1:]))))
        gens = sorted(gens)
        h = hull(gens, 4 ** n, "J")
        scale = 2 ** n
        b = {tuple(scale * c for c in v) + (0,) * r for v in axes(r)}
        b |= {(0,) * r + tuple(scale // 2 * c for c in v) for v in pairs(r)}
        check("Proposition 7, N = %d: %d product states, connected, rank %d, hull of type B%d with %d vectors"
              % (n, 4 * 2 ** n + 8 * n * 2 ** n, r, r, 2 * r * r),
              (len(gens), connected(gens), rank2(gens), h == frozenset(b), len(h)),
              (4 * 2 ** n + 8 * n * 2 ** n, True, r, True, 2 * r * r))


def main():
    e = frozenset()
    for section in (section_general, section_two, section_three, section_local, section_phases,
                    section_supersets, section_b):
        try:
            if section is section_two:
                e = section()
            elif section is section_local:
                section(e)
            else:
                section()
        except Outside as err:
            check("%s runs to its end" % section.__name__, "overlap %r outside the list" % (err.args[0],),
                  "no such overlap")
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
