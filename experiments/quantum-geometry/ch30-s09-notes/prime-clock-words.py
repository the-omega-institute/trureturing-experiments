"""Check program for prime-clock-words.md (standard library only)."""
from fractions import Fraction as F
from itertools import product

from exact_tools import add, check, div, finish, log, mul, pi, sub

P = (7, 11, 13)
LOG = {p: log(F(p)) for p in (2, 3, 5, 7, 11, 13)}


def cells(step, m):
    """Arcs between the 2m cuts b - j*step (mod 1) as {word: (length const, length coeff)}.

    The word has bit j set when the clock is in the closed far half circle at exposure j."""
    pts = []
    for j in range(m):
        for b in (F(1, 4), F(3, 4)):
            v = sub(b, mul(j, step))
            n = v[0].__floor__()
            assert n == v[1].__floor__()
            pts.append((b - n, -j))

    def at(e):
        return add(e[0], mul(e[1], step))
    pts.sort(key=lambda e: at(e)[0])
    assert all(at(x)[1] < at(y)[0] for x, y in zip(pts, pts[1:]))      # certified order
    out = {}
    for x, y in zip(pts, pts[1:] + [(pts[0][0] + 1, pts[0][1])]):
        mid = div(add(at(x), at(y)), 2)
        word = 0
        for j in range(m):
            v = add(mid, mul(j, step))
            n = v[0].__floor__()
            f = (v[0] - n, v[1] - n)
            far = F(1, 4) < f[0] and f[1] < F(3, 4)
            near = f[1] < F(1, 4) or (F(3, 4) < f[0] and f[1] < F(5, 4))
            assert far != near
            word |= far << j
        assert word not in out
        out[word] = (y[0] - x[0], y[1] - x[1])
    return out


def parity_words(m):
    w = [cells(LOG[p], m) for p in P]
    return {a ^ b ^ c for a in w[0] for b in w[1] for c in w[2]}


ok = all(len(cells(LOG[p], m)) == 2 * m for p in LOG for m in range(1, 13))
check("each of the six clocks has 2m words for m = 1..12 at step 1", ok)
check("all 16 parity words occur at four exposures", len(parity_words(4)), 16)
missing = sorted(set(range(32)) - parity_words(5))
check("30 parity words at five exposures; missing (first exposure left)",
      [format(w, "05b")[::-1] for w in missing], ["01010", "10101"])

# ---- one height change per exposure ----
E = mul(pi(), sub(1, div(5, mul(2, LOG[13]))))
print(f"      E = {float(E[0]):.14f}")
check("E = 0.07955105 to 8 digits", F("0.07955105") < E[0] and E[1] < F("0.07955106"))


def gap_bound(p, w):
    """max(0, (2 pi/log p)(1/4 - G/2)) with G the largest gap of the centres; also G symbolically."""
    pts = []
    for j in range(5):
        c = F(w >> j & 1, 2)
        v = sub(c, mul(j, LOG[p]))
        n = v[0].__floor__()
        assert n == v[1].__floor__()
        pts.append((c - n, -j))
    val = {e: add(e[0], mul(e[1], LOG[p])) for e in pts}
    pts.sort(key=lambda e: val[e][0])
    gaps = [(sub(add(y[0], mul(y[1], LOG[p])), add(x[0], mul(x[1], LOG[p]))), (y[0] - x[0], y[1] - x[1]))
            for x, y in zip(pts, pts[1:] + [(pts[0][0] + 1, pts[0][1])])]
    best = max(gaps, key=lambda g: g[0][0])
    assert all(g[1] == best[1] or g[0][1] < best[0][0] for g in gaps)
    return mul(div(mul(2, pi()), LOG[p]), sub(F(1, 4), div(best[0], 2))), best[1]


bounds = {(p, w): gap_bound(p, w) for p in P for w in range(32)}
# for p = 13 the bound pi((1/2 - A)/log 13 - B) of the gap A + B log 13 equals E when A = 3, B = -1
equal, above = [], True
for a, b in product(range(32), repeat=2):
    c = 10 ^ a ^ b
    trio = [bounds[7, a][0], bounds[11, b][0], bounds[13, c][0]]
    if bounds[13, c][1] == (F(3), -1) and all(t[1] < E[0] for t in trio[:2]):
        equal.append((a, b, c))
    else:
        above &= any(t[0] > E[1] for t in trio)
check("all 1024 splittings of 01010 need at least E; equality only in clock 13", above and len(equal) > 0)
check("(1, 9, 2) is one of the splittings with bound E", (1, 9, 2) in equal)


def fits(p, w, moves):
    """A positive lower bound for the length of overlap of the five open half circles, or None."""
    cs = [sub(sub(F(w >> j & 1, 2), mul(j, LOG[p])), div(mul(moves[j], LOG[p]), mul(2, pi()))) for j in range(5)]
    cs = [sub(c, cs[0]) for c in cs]
    red = []
    for c in cs:
        n = (c[0] + F(1, 2)).__floor__()
        red.append((c[0] - n, c[1] - n))
    # try each centre as the leftmost one of an arc below 1/2
    for r in red:
        rel = [sub(x, r) for x in red]
        rel = [(x[0] + 1, x[1] + 1) if x[1] < -F(1, 10 ** 30) else x for x in rel]
        span = max(x[1] for x in rel)
        if span < F(1, 2):
            return F(1, 2) - span
    return None


up = mul(E, F(1001, 1000))
moves = (0, 0, 0, up, mul(-1, up))
room = [fits(p, w, moves) for p, w in zip(P, (1, 9, 2))]
check("(1, 9, 2) fits strictly after the changes (0, 0, 0, e, -e) with e = 1.001 E",
      all(r is not None and r > 0 for r in room))
moves = (0, 0, 0, E, mul(-1, E))
room = [fits(p, w, moves) for p, w in zip(P[:2], (1, 9))]
check("at e = E clocks 7 and 11 still have room", all(r is not None and r > F(1, 100) for r in room))

# ---- a common step lam ----
start, end = div(F(21, 8), LOG[13]), div(2, LOG[7])
print(f"      lam_* = {float(start[0]):.14f}, 2/log 7 = {float(end[0]):.14f}")
check("lam_* = 1.02341202 to 8 digits", all(abs(x - F("1.02341202")) < F(1, 2 * 10 ** 8) for x in start))
changes = []
for p, d in product(P, range(1, 5)):
    for h in range(1, 60):
        v = div(F(h, 2 * d), LOG[p])
        assert v[1] < 1 or v[0] > 1
        if v[0] > 1 and v[1] <= end[1]:
            changes.append((p, F(h, 2 * d)))
check("order changes in (1, 2/log 7]", set(changes), {(13, F(21, 8)), (7, F(2))})


def splittings(lam):
    w = [cells(mul(lam, LOG[p]), 5) for p in P]
    return {(a, b, 10 ^ a ^ b): (w[0][a], w[1][b], w[2][10 ^ a ^ b])
            for a in w[0] for b in w[1] if 10 ^ a ^ b in w[2]}


check("no splitting for 1 < lam < lam_*", splittings(F(101, 100)), {})
found = splittings(F(10255, 10000))
check("the eight splittings for lam_* < lam < 2/log 7", set(found),
      {(3, 13, 4), (3, 18, 27), (7, 9, 4), (7, 22, 27), (28, 13, 27), (28, 18, 4), (24, 9, 27), (24, 22, 4)})
check("every splitting has the lengths 2 - lam log 7, 5/2 - lam log 11, 4 lam log 13 - 21/2",
      set(found.values()), {((2, -1), (F(5, 2), -1), (F(-21, 2), 4))})
slope = mul(mul(32, LOG[13]), mul(sub(2, mul(start, LOG[7])), sub(F(5, 2), mul(start, LOG[11]))))
print(f"      slope = {float(slope[0]):.14f}")
check("the slope is 0.03218969 to 8 digits", F("0.03218969") < slope[0] and slope[1] < F("0.03218970"))
finish()
