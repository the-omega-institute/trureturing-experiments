"""Interval checks for waist-exposure-laws.md.

Needs python-flint (tested with 0.9.0) and numpy.  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/waist-exposure-laws.py
"""

import numpy as np
from flint import acb, arb, ctx

from notes_common import check, finish

ctx.prec = 160
K = 1 + arb(2).sqrt()
HALF = arb(1)/2
PRIMES = (2, 3, 5, 7, 11, 13)


class Pair:
    """The two routes with the same end reading t = k tan(e) sin(e); z1, z2 are the normalized readings at the fraction u."""

    def __init__(self, e):
        self.e = e
        self.t = K*e.tan()*e.sin()
        self.p1 = 2*self.t.sqrt().atan()
        self.b = 2*(K*e.tan()).atan()
        self.p2 = e + self.b/2
        self.a = (e/2).tan()
        self.m = 1/(1 + e.cos())
        self.corner = e/(2*self.p2)

    def z1(self, u):
        return arb(0) if u <= HALF else (self.p1*(u - HALF)).tan()/self.t.sqrt()

    def z2(self, u):
        s = 2*self.p2*u
        if s <= self.e:
            return arb(0)
        if s <= self.e + self.b:
            return self.a*((s - self.e)/2).tan()/self.t
        y = ((s - self.e - self.b)/2).tan()
        big = self.m*self.t
        c, d, j = self.e.cos()*self.b.sin(), 1 + self.e.cos()*self.b.cos(), self.e.sin()
        return (big*(d + y*j) + y*c)/(d + y*j - big*y*c)/self.t


# --- section 1: densities and total variation -------------------------------------------------------------------------------------
def sinc(x):
    """sin(x)/x; for a cell, which may contain 0, the enclosure [1 - x^2/6, 1]."""
    return (1 - x*x/6).union(arb(1)) if x.rad() > 1e-9 else x.sin()/x


def atanc(x):
    """arctan(x)/x; for a cell the enclosure [1 - x^2/3, 1]."""
    return (1 - x*x/3).union(arb(1)) if x.rad() > 1e-9 else x.atan()/x


def densities(e, z):
    """f1, f2, f3 with the powers of e removed, so that cells containing e = 0 are allowed."""
    tan = sinc(e)/e.cos()                      # tan(e)/e
    a = sinc(e/2)/(e/2).cos()/2                # tan(e/2)/e
    t = K*tan*sinc(e)                          # t/e^2
    m = 1/(1 + e.cos())
    p1 = 2*t.sqrt()*atanc(e*t.sqrt())          # P1/e
    p2 = 1 + K*tan*atanc(K*e*tan)              # P2/e
    big = m*t                                  # M/e^2
    x = K*e*tan                                # tan(b/2)
    c = e.cos()*2*K*tan/(1 + x*x)              # C/e
    d = 1 + e.cos()*(1 - x*x)/(1 + x*x)
    j = sinc(e)                                # J/e
    f1 = t.sqrt()/(p1*(1 + e*e*t*z*z))
    f2 = t/(a*p2*(1 + (e*t*z/a)**2))
    den = c + e*e*j*big + (e*e*c*big - j)*e*e*t*z
    f3 = t*d*c*(1 + (e*e*big)**2)/(p2*(den**2 + (e*d*(t*z - big))**2))
    return f1, f2, f3


box = None
for i in range(16):
    for j in range(8):
        f = densities((arb(i)/128).union(arb(i + 1)/128), (arb(j)/8).union(arb(j + 1)/8))
        box = f if box is None else [x.union(y) for x, y in zip(box, f)]
check("f3 in (0.279, 0.312), f1 in (0.480, 0.509), f2 > 1.026 for 0 < e <= 1/8",
      0.279 < box[2] < 0.312 and 0.480 < box[0] < 0.509 and box[1] > 1.026)
ok = True
h = arb(10)**-20
for den in (8, 50):
    q = Pair(arb(1)/den)
    for z in (arb(1)/7, arb(2)/7, arb(4)/7, arb(6)/7):
        f = densities(q.e, z)
        for fun, g in ((q.z1, f[0]), (q.z2, f[1] if z < q.m else f[2])):
            lo, hi = arb(0), arb(1)            # invert the reading
            for _ in range(150):
                mid = ((lo + hi)/2).mid()
                if fun(mid) < z:
                    lo = mid
                else:
                    hi = mid
            slope = (fun(lo + h) - fun(lo - h))/(2*h)
            ok = ok and abs(1/slope - g) < arb("1e-12")
    ok = ok and q.z1(arb(1)).overlaps(arb(1)) and abs(q.z2(arb(1)) - 1) < arb("1e-40")
check("the densities are the reciprocal slopes of the readings", ok)


def variation(q):
    return q.b/(2*q.p2) - (q.m*q.t.sqrt()).atan()/q.p1


limit = arb(3)/4 - 1/(1 + K)
check("total variation %s for e = 1/8, %s for e = 1/2048, limit %s" % (variation(Pair(arb(1)/8)).str(9, radius=False),
      variation(Pair(arb(1)/2048)).str(9, radius=False), limit.str(12, radius=False)),
      abs(limit - arb("0.457106781187")) < arb("1e-12") and abs(variation(Pair(arb(1)/2048)) - limit) < arb("1e-6"))

# --- section 3: the zeros number 270 to 649 ---------------------------------------------------------------------------------------
heights = [z.imag for z in acb.zeta_zeros(270, 380)]
N = len(heights)
Q = Pair((arb(2).log()/heights[-1]).atan())


def frac(x):
    n = x.floor().unique_fmpz()
    assert n is not None
    return x - int(n)


theta = {p: [frac(g*arb(p).log()/(2*arb.pi())) for g in heights] for p in PRIMES}
check("the 380 phases of each clock are different", all(all(x < y for x, y in zip(s, s[1:]))
      for s in (sorted(theta[p], key=float) for p in PRIMES)))


def diff(u):
    return Q.z2(u) - Q.z1(u)


low_lobe = -diff(1 - Q.corner)
check("the negative lobe has half the height %s" % (low_lobe/2).str(6, radius=False), low_lobe/2 < arb("0.1037"))


def level(r):
    """The ends l < 1/2 < h of the interval where (Z2 - Z1)/2 > r."""
    out = []
    for a, b in ((Q.corner, HALF), (1 - Q.corner, HALF)):
        for _ in range(100):
            mid = ((a + b)/2).mid()
            if diff(mid) < 2*r:
                a = mid
            else:
                b = mid
        out.append(a.union(b))
    return out


def solve(bad, steps=60):
    """The r with bad(r') true for r' < r and false for r' > r."""
    lo, hi = arb("0.104"), arb("0.1249")
    assert bad(lo) and not bad(hi)
    for _ in range(steps):
        mid = ((lo + hi)/2).mid()
        if bad(mid):
            lo = mid
        else:
            hi = mid
    return lo.union(hi)


def cyclic_gap(points):
    s = sorted(points, key=float)
    return max([y - x for x, y in zip(s, s[1:])] + [1 + s[0] - s[-1]], key=float)


def covered(gap):
    def bad(r):
        l, h = level(r)
        assert gap < h - l or gap > h - l
        return bool(gap < h - l)
    return bad


common = {p: solve(covered(cyclic_gap(theta[p]))) for p in PRIMES}
print("     common origin:", {p: common[p].str(10, radius=False) for p in PRIMES})
check("common origin: clock 5 is best with %s" % common[5].str(12, radius=False),
      all(common[5] > common[p] for p in PRIMES if p != 5) and abs(common[5] - arb("0.12177208097826")) < arb("1e-14"))

# --- section 4: tables for the search with two origins ----------------------------------------------------------------------------
GRID, CELLS, V = 1 << 30, 1 << 17, 10**9
STEP = GRID//CELLS


def floor(x):
    n = x.floor().unique_fmpz()
    assert n is not None
    return int(n)


low = np.zeros((2, CELLS + 1), dtype=np.int64)
ctx.prec = 100
R100 = Pair((arb(2).log()/heights[-1]).atan())
for i in range(1, CELLS):
    u = arb(i)/CELLS
    low[0, i], low[1, i] = floor(R100.z1(u)*V), floor(R100.z2(u)*V)
low[:, CELLS] = V
up = low + 1
up[:, CELLS] = V
ctx.prec = 160
order = {p: sorted((floor(x*GRID), i) for i, x in enumerate(theta[p])) for p in PRIMES}
POS = {p: np.array([x for x, _ in order[p]], dtype=np.int64) for p in PRIMES}
IDS = {p: np.array([i for _, i in order[p]]) for p in PRIMES}
ok = True
for p in PRIMES:
    ok = ok and np.all(np.diff(POS[p]) > 2)
check("the grid of 2^-30 turns separates all phases", ok)


def below(route, x):
    return low[route, np.clip(x, 0, GRID)//STEP]


def above(route, x):
    return up[route, (np.clip(x, 0, GRID) + STEP - 1)//STEP]


def shifts(p):
    """Row i: the grid positions counted from the phase number i in cyclic order."""
    s = np.array([np.roll(POS[p], -i) for i in range(N)])
    return (s - POS[p][:, None]) % GRID


def at_least(p, bound, slack):
    """Certify that every pair of origins at most `slack` grid units apart has a rank with |Z1 - Z2| >= bound/V."""
    sh = shifts(p)
    width = (POS[p] - np.roll(POS[p], 1)) % GRID
    i, j = (x.ravel() for x in np.meshgrid(np.arange(N), np.arange(N), indexing="ij"))
    rects = np.concatenate([np.stack([i, j, 0*i, width[i] + 1, 0*j, width[j] + 1, POS[p][j] - POS[p][i] + turn*GRID], axis=1)
                            for turn in ((-1, 0, 1) if slack is not None else (0,))])
    seen = 0
    while len(rects):
        if slack is not None:
            rects = rects[(rects[:, 6] + rects[:, 2] - rects[:, 5] - 1 <= slack) & (rects[:, 6] + rects[:, 3] - rects[:, 4] + 1 >= -slack)]
        seen += len(rects)
        rest = []
        for block in np.array_split(rects, len(rects)//1500 + 1):
            i, j, a0, a1, b0, b1, _ = block.T
            x, y = sh[i], sh[j]
            gap = np.maximum(below(1, y + b0[:, None] - 1) - above(0, x + a1[:, None] + 1),
                             below(0, x + a0[:, None] - 1) - above(1, y + b1[:, None] + 1)).max(axis=1)
            rest.append(block[gap < bound])
        rects = np.concatenate(rest)
        if not len(rects):
            break
        a_long = rects[:, 3] - rects[:, 2] >= rects[:, 5] - rects[:, 4]
        if np.any(np.maximum(rects[:, 3] - rects[:, 2], rects[:, 5] - rects[:, 4]) < 2):
            return 0
        first, second = rects.copy(), rects.copy()
        ma, mb = (rects[:, 2] + rects[:, 3])//2, (rects[:, 4] + rects[:, 5])//2
        first[a_long, 3], second[a_long, 2] = ma[a_long], ma[a_long]
        first[~a_long, 5], second[~a_long, 4] = mb[~a_long], mb[~a_long]
        rects = np.concatenate([first, second])
    return seen


def radius(p, i, j, a, b):
    """Half of the largest rank difference if zero i (route 1) and zero j (route 2) are exposed first, at a and b grid units."""
    rows = []
    for first, start, z in ((i - 270, a, Q.z1), (j - 270, b, Q.z2)):
        times = [arb(start)/GRID if n == first else frac(x - theta[p][first] + arb(start)/GRID) for n, x in enumerate(theta[p])]
        assert all(x > times[first] for n, x in enumerate(times) if n != first)
        rows.append([z(u) for u in sorted(times, key=float)])
    return max((abs(x - y)/2 for x, y in zip(*rows)), key=float)


def turn_distance(p, i, j, a, b):
    x = frac(theta[p][j - 270] - theta[p][i - 270] + arb(a - b)/GRID)
    return min(x, 1 - x, key=float)


FREE = {2: (559, 485, 5259324, 9020063), 3: (496, 556, 1530210, 73880), 5: (458, 413, 9572, 6895305),
        7: (295, 434, 138235, 1033518), 11: (413, 340, 5723239, 302296), 13: (574, 624, 397288, 690032)}
value = {p: radius(p, *FREE[p]) for p in PRIMES}
print("     two origins, upper bounds:", {p: value[p].str(10, radius=False) for p in PRIMES})
seen = at_least(2, 176708135, None)
check("two origins: clock 2 has a radius in [0.0883540675, 0.0883965675] (%d rectangles)" % seen,
      seen > 0 and value[2] < arb("0.0883965675"))
check("two origins: the other clocks have a radius of at most 0.0789026935",
      all(value[p] < arb("0.0789026935") for p in PRIMES if p != 2))

# --- section 5: the right limit at zero tolerance ---------------------------------------------------------------------------------
right = {}
ok = True
for p in PRIMES:
    q = shifts(p)[:, 1:]
    zero, full = np.zeros((N, 1), dtype=np.int64), np.full((N, 1), V)
    lo = [np.hstack([zero, below(r, q - 1), full]) for r in (0, 1)]
    hi = [np.hstack([zero, above(r, q + 1), full]) for r in (0, 1)]
    cases = []
    for side in (0, 1):                        # side 0: route 1 ends at the cut from below (value 1), route 2 starts there
        a, b = (0, 1) if side == 0 else (1, 0)
        f_lo, f_hi, g_lo, g_hi = lo[a][:, 1:], hi[a][:, 1:], lo[b][:, :-1], hi[b][:, :-1]
        cases.append((np.maximum(f_lo - g_hi, g_lo - f_hi).max(axis=1), np.maximum(f_hi - g_lo, g_hi - f_lo).max(axis=1)))
    best = min(c[1].min() for c in cases)
    found = []
    for side in (0, 1):
        for n in np.nonzero(cases[side][0] <= best)[0]:
            start = theta[p][IDS[p][n]]
            times = sorted((frac(x - start) for m, x in enumerate(theta[p]) if m != IDS[p][n]), key=float)
            a, b = (Q.z1, Q.z2) if side == 0 else (Q.z2, Q.z1)
            f, g = [a(u) for u in times] + [arb(1)], [arb(0)] + [b(u) for u in times]
            found.append((max((abs(x - y)/2 for x, y in zip(f, g)), key=float), int(IDS[p][n]) + 270, side))
    found.sort(key=lambda r: float(r[0]))
    right[p] = found[0][0]
    print("     clock %2d: %s at zero tolerance, right limit %s (zero %d, side %d)"
          % (p, common[p].str(10, radius=False), right[p].str(10, radius=False), found[0][1], found[0][2]))
    ok = ok and right[p] < common[p] and all(right[p] < r[0] for r in found[1:]) and found[0][2] == 0
check("for all six clocks the right limit at zero tolerance is smaller than the value at zero", ok)
check("clock 5 also has the largest right limit", all(right[5] > right[p] for p in PRIMES if p != 5))

# --- section 6: finite tolerances -------------------------------------------------------------------------------------------------
TOLERANCE = {
    1024: (13, 236368209, "0.1170027600", {2: (330, 458, 1847568, 107216), 3: (566, 323, 4470672, 77588), 5: (569, 625, 282571, 23553),
           7: (336, 400, 2431715, 43053), 11: (289, 369, 11453384, 51635), 13: (509, 580, 3591277, 19577)}),
    256: (7, 231194910, "0.1155045170", {2: (472, 330, 10906495, 55483), 3: (472, 481, 2642369, 79878), 5: (597, 363, 216811, 984141),
          7: (336, 533, 2379976, 103117), 11: (406, 514, 4537878, 18407), 13: (580, 366, 4992191, 31140)}),
    16: (13, 203449468, "0.1013626265", {2: (292, 472, 9032659, 6967359), 3: (336, 323, 1927389, 426735), 5: (532, 594, 2233608, 4059011),
         7: (285, 461, 458, 4967038), 11: (342, 310, 6211807, 1756042), 13: (614, 351, 6142338, 11554907)}),
    4: (2, 181221642, "0.0883970585", {2: (273, 485, 4482455, 9373425), 3: (486, 503, 2862169, 507217), 5: (629, 293, 14389, 6892488),
        7: (554, 357, 5567463, 1828472), 11: (509, 410, 2465247, 21610), 13: (295, 378, 29536, 5661797)}),
}
for den, (best, bound, others, rows) in TOLERANCE.items():
    ok = all(turn_distance(p, *rows[p]) < arb(1)/den for p in PRIMES)
    ok = ok and all(radius(p, *rows[p]) < arb(others) for p in PRIMES if p != best)
    top = radius(best, *rows[best])
    seen = at_least(best, bound, GRID//den)
    lower = arb(bound)/(2*V)
    check("tolerance 1/%d: clock %d is best, radius in [%s, %s], others at most %s" % (den, best, lower.str(10, radius=False), top.str(10, radius=False), others),
          ok and seen > 0 and lower > arb(others) and lower < top < lower + arb("0.0000425"))

# --- section 7: the folded shutter ------------------------------------------------------------------------------------------------
folded = {}
for p in PRIMES:
    def bad(r, p=p):
        l, h = level(r)
        w = (h - l)/2
        gap = cyclic_gap([frac(x - y) for x in (l/2, 1 - h/2) for y in theta[p]])
        assert gap < w or gap > w
        return bool(gap < w)
    folded[p] = solve(bad, 50)
print("     folded shutter:", {p: folded[p].str(12, radius=False) for p in PRIMES})
check("folded shutter: clock 3 is best with %s" % folded[3].str(12, radius=False),
      all(folded[3] > folded[p] for p in PRIMES if p != 3) and abs(folded[3] - arb("0.121436086173")) < arb("1e-12"))
margin = folded[3] - max((folded[p] for p in PRIMES if p != 3), key=float)
check("folded shutter: clock 3 stays best up to a tolerance of 0.000112 turns", margin > arb("2.1")*arb("0.000112"))

# --- section 8: growing windows ---------------------------------------------------------------------------------------------------
check("half of the largest difference is %s for e = 1/4096" % (Pair(arb(1)/4096).z2(HALF)/2).str(10, radius=False),
      abs(Pair(arb(1)/4096).z2(HALF)/2 - arb(1)/8) < arb("1e-7"))


def discrepancy(points):
    s = sorted(points, key=float)
    n = len(s)
    return max(arb(i + 1)/n - x for i, x in enumerate(s)) - min(arb(i)/n - x for i, x in enumerate(s))


first = [z.imag for z in acb.zeta_zeros(1, 1520)]
for p in PRIMES:
    phases = [frac(g*arb(p).log()/(2*arb.pi())) for g in first]
    print("     clock %2d, discrepancy for the first 380, 760, 1520 zeros:" % p,
          *(discrepancy(phases[:n]).str(5, radius=False) for n in (380, 760, 1520)))
finish()
