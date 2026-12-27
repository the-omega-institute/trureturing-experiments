"""Exact and interval checks for waist-clock-windows.md.

Needs numpy and python-flint (tested with 0.9.0).  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/waist-clock-windows.py
"""

from fractions import Fraction as F
from math import factorial, prod

import numpy as np
from flint import acb, arb, ctx

from notes_common import check, finish

ctx.prec = 176
PRIMES = (2, 3, 5, 7, 11, 13)
BITS = [tuple(h >> i & 1 for i in range(6)) for h in range(64)]
ROLE = [(b[0]*b[3] + b[1]*b[4] + b[2]*b[5]) % 2 for b in BITS]
NUMBER = [prod(p for p, x in zip(PRIMES, b) if x) for b in BITS]
RATE = [arb(n).log()/arb.pi() for n in NUMBER]
t2 = (arb.pi()/8).sin()
SMALL = 2*abs(((1 - t2)/(1 + t2)).atan() - t2.atan())/arb.pi()
check("d = %s" % SMALL.str(15, radius=False), abs(SMALL - arb("0.0346439895056925")) < arb("1e-15"))

# --- section 1: the zeros number 270 to 649 -----------------------------------------------------------------------------------
UNIT = 2**55
ZEROS = [z.imag for z in acb.zeta_zeros(270, 380)]


def unit_floor(x):
    return int((x*UNIT).floor().unique_fmpz()) % UNIT


ROWS = np.array([[unit_floor(g*r) for r in RATE] for g in ZEROS], dtype=np.int64)
ROLES = np.array(ROLE, dtype=np.int64)


def shortest(shift, keep):
    """Shortest arc with `keep` of the 64 phases for all pairs i < j; the error is below 4 units."""
    out = []
    for i in range(379):
        x = np.sort((ROWS[i + 1:] - ROWS[i] + shift*ROLES) % UNIT, axis=1)
        out.append((np.concatenate((x, x + UNIT), axis=1)[:, keep - 1:keep + 63] - x).min(axis=1))
    return out


def exact_width(g, d, keep):
    v = []
    for r, b in zip(RATE, ROLE):
        x = g*r + d*b
        v.append(x - int(x.floor().unique_fmpz()))
    v.sort(key=lambda x: x.mid())
    assert all(a < b for a, b in zip(v, v[1:]))
    v += [x + 1 for x in v]
    best = v[keep - 1] - v[0]
    for j in range(1, 64):
        best = best.min(v[j + keep - 1] - v[j])
    return best


small = unit_floor(SMALL)
low = min(int(min(w.min() for w in shortest(s, 37))) for s in (small, -small))
check("equally oriented routes: 37 phases of different zeros never fit into an arc of length d", low - 8 > small)
widths = {q: shortest(UNIT//2, 64 - q) for q in (14, 27)}
for q, pair, value in ((14, (271, 417), "0.121800392245500"), (27, (364, 413), "0.0733512652832250634")):
    flat = sorted((int(w), 270 + i, 271 + i + j) for i, row in enumerate(widths[q]) for j, w in enumerate(row) if w < UNIT//2)
    got = exact_width(ZEROS[pair[1] - 270] - ZEROS[pair[0] - 270], arb(1)/2, 64 - q)/4
    check("reflected route, q = %d: least half-width %s at the zeros %d and %d" % (q, got.str(18, radius=False), *pair),
          flat[0][1:] == pair and flat[1][0] - flat[0][0] > 8 and abs(got - arb(value)) < arb("1e-15") and got < arb(1)/8)

# --- section 2: the volume of P ---------------------------------------------------------------------------------------------------
CHARGES = sorted({tuple(y - x for x, y in zip(BITS[g], BITS[h])) for g in range(64) for h in range(64) if ROLE[g] < ROLE[h]})
AXES = [tuple(s*int(i == k) for i in range(6)) for k in range(6) for s in (1, -1)]
check("%d differences, among them all +-e_i" % len(CHARGES), len(CHARGES) == 498 and set(AXES) <= set(CHARGES))


def corners(charges):
    """Vertices of {v : c.v <= 1} with their tight constraints, by the double description method."""
    found = {}
    for bits in range(64):
        v = tuple(F(1 - 2*(bits >> k & 1)) for k in range(6))
        found[v] = sum(1 << n for n, c in enumerate(charges[:12]) if sum(x*y for x, y in zip(c, v)) == 1)
    for n, c in enumerate(charges[12:], 12):
        rest = {v: 1 - sum(x*y for x, y in zip(c, v) if x) for v in found}
        plus, minus = [v for v in found if rest[v] > 0], [v for v in found if rest[v] < 0]
        new = {}
        masks = list(found.values())
        for u in plus:
            for w in minus:
                common = found[u] & found[w]
                if bin(common).count("1") >= 5 and sum(common & m == common for m in masks) == 2:
                    s = rest[u]/(rest[u] - rest[w])
                    v = tuple(a + s*(b - a) for a, b in zip(u, w))
                    new[v] = new.get(v, 0) | common | 1 << n
        found = {v: m | (1 << n if rest[v] == 0 else 0) for v, m in found.items() if rest[v] >= 0}
        for v, m in new.items():
            found[v] = found.get(v, 0) | m
    return found


def determinant(rows):
    rows, out = [list(r) for r in rows], F(1)
    for i in range(6):
        p = next((r for r in range(i, 6) if rows[r][i]), None)
        if p is None:
            return F(0)
        if p != i:
            rows[i], rows[p], out = rows[p], rows[i], -out
        out *= rows[i][i]
        for r in range(i + 1, 6):
            f = rows[r][i]/rows[i][i]
            if f:
                rows[r] = [x - f*y for x, y in zip(rows[r], rows[i])]
    return out


def volume(charges):
    found = corners(charges)
    points = list(found)
    # tight sets of the original inequalities, recomputed from scratch
    facets = [sum(1 << k for k, v in enumerate(points) if sum(x*y for x, y in zip(c, v)) == 1) for c in charges]
    assert all(sum(x*y for x, y in zip(c, v)) <= 1 for c in charges for v in points)

    def split(face, dim):
        """Simplices of a triangulation of the face, as lists of vertex indices."""
        apex = (face & -face).bit_length() - 1
        if dim == 0:
            yield [apex]
            return
        parts = {face & f for f in facets if face & f not in (0, face)}
        for g in parts:
            if not g >> apex & 1 and not any(g != h and g & h == g for h in parts):
                for s in split(g, dim - 1):
                    yield [apex] + s

    total, count = F(0), 0
    for s in split((1 << len(points)) - 1, 6):
        base = points[s[0]]
        d = determinant([[x - y for x, y in zip(points[k], base)] for k in s[1:]])
        assert d
        total += abs(d)
        count += 1
    return len(points), count, total/factorial(6)


size, simplices, vol = volume(AXES + [c for c in CHARGES if c not in AXES])
check("P has %d vertices, %d simplices, volume %s" % (size, simplices, vol), vol == F(463, 3150))

# --- section 3: neighbouring zeros and blocks ----------------------------------------------------------------------------------------
near = {}
for name, d in (("same", SMALL), ("reflected", arb(1)/2)):
    for sign in ((1, -1) if name == "same" else (1,)):
        got = [exact_width(sign*(b - a), d, 37) for a, b in zip(ZEROS, ZEROS[1:])]
        for k, extra in enumerate((arb(0), arb(1)/256)):
            assert all(w < d + extra or w > d + extra for w in got)
            near[name, sign, k] = sum(w < d + extra for w in got)
check("379 neighbouring pairs, 37 addresses: none for equal orientation, 313 and 318 for the reflected route",
      not any(n for (name, _, _), n in near.items() if name == "same")
      and [near["reflected", 1, k] for k in (0, 1)] == [313, 318])
high, low_ = (sorted(n for n, b in zip(NUMBER, ROLE) if b == k) for k in (1, 0))


def ratio(top, bottom, q):
    return min(F(top[-1 - j], bottom[q - j]) for j in range(q + 1) if j < len(top) and q - j < len(bottom))


r = min(ratio(high, low_, 27), ratio(low_, high, 27))
check("least ratio after 27 deletions: %s" % r, r == F(39, 154))
H = arb(1)/16
c = arb.pi()/(50*(arb(154)/39).log())
for g in (H/7, H/2, H):
    want = arb(1)/2 - g*(arb(154)/39).log()/arb.pi()
    assert exact_width(g, arb(1)/2, 37).overlaps(want)
check("c = %s, 1 - c/H = %s, (1 - c/H)^2 = %s" % tuple(x.str(12, radius=False) for x in (c, 1 - c/H, (1 - c/H)**2)),
      H*arb(30030).log()/arb.pi() < arb(1)/4 and abs(1 - c/H - arb("0.26800912402334105")) < arb("1e-16")
      and abs((1 - c/H)**2 - arb("0.071828890559758605")) < arb("1e-17"))
finish()
