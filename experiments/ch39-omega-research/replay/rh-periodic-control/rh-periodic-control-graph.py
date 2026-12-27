"""Finite-state certificates for the periodic control problem on two coarse grids: exact integer replay.

Setting.  x, y >= 0 are 1-Lipschitz, P' = x - y, |P| <= 1/2, and all heights are at most a box height h.  S_h(lambda) is the
supremum of the mean of x^2 - y^2 - lambda x over centred cells.  Sample with time step tau, round (P, x, y) to a grid of
spacing 2 delta, and keep the directed edges
    |dx|, |dy| <= tau + 2 delta,   |dP - (tau/2)(d_i + d_j)| <= tau^2/2 + 2 tau delta + 2 delta,   d = x - y,
with weight = mean reward of the linear interpolation + (4h + lambda)(tau/2 + delta).  A potential pi with
pi_j - pi_i >= w_ij - C on every edge proves S_h(lambda) <= C, and with h = 2R
    M(e) >= [e - C - 1/(lambda R)]/lambda.

What is computed:
 A. The constants of the two edge conditions and of the weight.
 B. Grid 1: delta = 1/40, tau = 1/10, box 1, lambda = 1/2.  The maximal cycle mean of the graph is found exactly.
 C. Grid 2: delta = 1/80, tau = 19/800, box 5/2, lambda = 9/4.  A potential certificate and the resulting lower bounds for M.
 D. A real cycle is sampled and rounded: every step is an edge of grid 2 and its reward is below the edge weight.  Two single
    real steps on the same grid need the allowances 2 tau delta and tau^2/2: without them they would not be edges.
 E. Clipping x + y at 2R on real cycles, and the explicit size of the reverse error estimate.
numpy (64-bit integers) only searches for the potential.  The certificate itself is checked again on every edge with plain
Python integers.  The two grids are coarse, so the bounds are weak; the program prints how weak.
What stays a written argument: that rounding turns every cell into a closed walk of the graph, and the convergence.

Requires: Python 3 and numpy.
No files, no network, no subprocess.  Last line: RESULT.  Exit status 0 only if every check passes."""
import sys
from fractions import Fraction as F
from operator import sub

import numpy as np

FAILS = []


def stopped(kind, value, trace):
    """an exception also ends with the failure line; the interpreter then exits with status 1"""
    sys.__excepthook__(kind, value, trace)
    print('RESULT: FAILED')


sys.excepthook = stopped


def check(name, ok, detail=''):
    print(('  ok    ' if ok else '  FAIL  ') + name + (('  [' + detail + ']') if detail else ''))
    sys.stdout.flush()
    if not ok:
        FAILS.append(name)


def control(name, test, good, bad):
    """`test` has to hold for the stated data and has to fail for the altered data, so no control is empty."""
    fine = bool(test(*good)) and not bool(test(*bad))
    print(('  ok    ' if fine else '  FAIL  ') + 'control, altered statement is rejected: ' + name)
    sys.stdout.flush()
    if not fine:
        FAILS.append('control: ' + name)


floor = lambda q: q.numerator // q.denominator
ceil = lambda q: -((-q.numerator) // q.denominator)


class Grid:
    """N steps of size 2 delta = 1/N across the strip; tau = ratio * delta; box height h; reward parameter lam"""

    def __init__(self, N, ratio, h, lam):
        self.N, self.h, self.lam = N, h, lam
        self.delta = F(1, 2 * N)
        self.tau = ratio * self.delta
        self.H = int(h * N)
        assert self.H == h * N
        self.step = floor((self.tau + 2 * self.delta) * N)                       # largest |dx| in grid units
        self.slack = (self.tau ** 2 / 2 + 2 * self.tau * self.delta + 2 * self.delta) * N
        self.margin = (4 * h + lam) * (self.tau / 2 + self.delta)
        self.unit = 6 * N * N * lam.denominator                                  # weights are integers after this factor
        self.vertices = (N + 1) * (self.H + 1) ** 2

    def weight(self, a, a1, b, b1):
        """unit * mean of x^2 - y^2 - lam x for x from a/N to a1/N and y from b/N to b1/N, without the margin"""
        q, n = self.lam.denominator, self.lam.numerator
        return 2 * q * ((a * a + a * a1 + a1 * a1) - (b * b + b * b1 + b1 * b1)) - 3 * self.N * n * (a + a1)

    def moves(self):
        """(da, db, S, dp from, dp to): S = d_i + d_j in grid units decides which changes of P are allowed"""
        for da in range(-self.step, self.step + 1):
            for db in range(-self.step, self.step + 1):
                yield da, db

    def dp_range(self, S):
        mid = self.tau / 2 * S
        return ceil(mid - self.slack), floor(mid + self.slack)

    def search(self, sweeps=400):
        """longest-path value iteration V' = max(w + V); returns an integer potential, its cycle-mean bound, the sweeps"""
        N, H = self.N, self.H
        A = np.arange(H + 1, dtype=np.int64)
        a, b = A[:, None], A[None, :]
        plan = []
        for da, db in self.moves():
            i0, i1, j0, j1 = max(0, -da), min(H, H - da) + 1, max(0, -db), min(H, H - db) + 1
            w = np.broadcast_to(self.weight(a, a + da, b, b + db), (H + 1, H + 1))
            table = {S: self.dp_range(F(S)) for S in range(-2 * H - 2 * self.step, 2 * H + 2 * self.step + 1)}
            S = 2 * (a - b) + da - db
            lo = np.vectorize(lambda s: table[int(s)][0])(S)
            hi = np.vectorize(lambda s: table[int(s)][1])(S)
            for dp in range(int(lo.min()), int(hi.max()) + 1):
                p0, p1 = max(0, -dp), min(N, N - dp) + 1
                ok = ((dp >= lo) & (dp <= hi))[i0:i1, j0:j1]
                if p1 > p0 and ok.any():
                    plan.append((da, db, dp, i0, i1, j0, j1, p0, p1, np.where(ok, w[i0:i1, j0:j1], -(1 << 50))))
        V = np.zeros((N + 1, H + 1, H + 1), dtype=np.int64)
        best = None
        for sweep in range(1, sweeps + 1):
            new = np.full_like(V, -(1 << 60))
            for da, db, dp, i0, i1, j0, j1, p0, p1, w in plan:
                target = new[p0:p1, i0:i1, j0:j1]
                np.maximum(target, V[p0 + dp:p1 + dp, i0 + da:i1 + da, j0 + db:j1 + db] + w[None], out=target)
            change = new - V
            up = int(change.max())
            if best is None or up < best[0]:
                best = (up, V.copy(), sweep)
            V = new - new.min()
            if up == int(change.min()) or up == 0:                               # up == 0 is optimal: the idle loop has weight 0
                break
        return best[1], best[0], best[2]

    def certify(self, V, C):
        """plain-integer check of V_i - V_j >= w_ij - C on every edge; returns (certificate holds, number of edges)"""
        N, H = self.N, self.H
        pot = np.moveaxis(V, 0, 2).tolist()                                      # pot[a][b][p], Python integers
        edges, good = 0, True
        for da, db in self.moves():
            for a in range(max(0, -da), min(H, H - da) + 1):
                for b in range(max(0, -db), min(H, H - db) + 1):
                    lo, hi = self.dp_range(F(2 * (a - b) + da - db))
                    here, there = pot[a][b], pot[a + da][b + db]
                    need = self.weight(a, a + da, b, b + db) - C
                    for dp in range(max(lo, -N), min(hi, N) + 1):
                        p0, p1 = max(0, -dp), min(N, N - dp) + 1
                        edges += p1 - p0
                        if min(map(sub, here[p0:p1], there[p0 + dp:p1 + dp])) < need:
                            good = False
        return good, edges


# ---------------------------------------------------------------------------------------------- A
print('A. Constants')


def envelope_gap(tau, change):
    """largest possible integral of a 1-Lipschitz function with end values 0 and `change`, minus the trapezoid value"""
    peak = (tau + change) / 2                                                    # rises for this long, then falls
    top = peak * peak / 2 + (tau - peak) * (peak + change) / 2
    return top - tau * change / 2


check('envelope of slopes +-1 exceeds the trapezoid value by (tau^2 - change^2)/4 <= tau^2/4',
      all(envelope_gap(F(t), F(k, 7) * t) == (F(t) ** 2 - (F(k, 7) * t) ** 2) / 4 for t in (1, 2, F(1, 3)) for k in range(-7, 8)))
print('  BY HAND: two coordinates give tau^2/2; rounding d_i and d_j gives (tau/2)(4 delta) = 2 tau delta; rounding P gives 2 delta')
print('  BY HAND: |x - interpolation| <= tau/2 + delta, so x^2 - y^2 - lambda x changes by at most (4h + lambda)(tau/2 + delta)')
check('closing connectors: 2h + 2 sqrt 2 <= 3h + 3, that is (2 sqrt 2)^2 = 8 <= 9', 8 <= 9)

# ---------------------------------------------------------------------------------------------- B
print('B. Grid 1: delta = 1/40, tau = 1/10, box 1, lambda = 1/2')
g1 = Grid(20, F(4), F(1), F(1, 2))
V1, up1, sweeps1 = g1.search()
ok1, edges1 = g1.certify(V1, up1)
C1 = F(up1, g1.unit) + g1.margin
check('potential certificate on every edge, plain integers', ok1,
      '%d vertices, %d edges, %d sweeps' % (g1.vertices, edges1, sweeps1))
loop = [(a, b) for a in range(g1.H + 1) for b in range(g1.H + 1)
        if g1.weight(a, a, b, b) == up1 and g1.dp_range(F(2 * (a - b)))[0] <= 0 <= g1.dp_range(F(2 * (a - b)))[1]]
check('a loop of the graph attains the bound, so the maximal cycle mean is exact: %s without the margin, C = %s = %.4f with it'
      % (F(up1, g1.unit), C1, float(C1)), len(loop) > 0,
      'loop at constant x = %s, y = %s: the allowance for P lets a constant speed difference leak' % (F(loop[0][0], g1.N), F(loop[0][1], g1.N))
      if loop else '')
control('the same potential with C smaller by one unit 1/%d' % g1.unit, lambda C: g1.certify(V1, C)[0], (up1,), (up1 - 1,))

# ---------------------------------------------------------------------------------------------- C
print('C. Grid 2: delta = 1/80, tau = 19/800, box 5/2 (R = 5/4), lambda = 9/4')
g2 = Grid(40, F(19, 10), F(5, 2), F(9, 4))
V2, up2, sweeps2 = g2.search()
ok2, edges2 = g2.certify(V2, up2)
C2 = F(up2, g2.unit) + g2.margin
R = g2.h / 2
check('potential certificate on every edge, plain integers', ok2 and up2 == 0,
      '%d vertices, %d edges, %d sweeps; cycle mean without margin %s, C = %s = %.6f'
      % (g2.vertices, edges2, sweeps2, F(up2, g2.unit), C2, float(C2)))
check('the idle loop x = y = 0 has reward zero, so zero is the exact maximal cycle mean without the margin',
      g2.weight(0, 0, 0, 0) == 0 and g2.dp_range(F(0))[0] <= 0 <= g2.dp_range(F(0))[1])
control('the constant potential in place of the computed one (lambda is below the box height, so the certificate is not trivial)',
        lambda V: g2.certify(V, up2)[0], (V2,), (np.zeros_like(V2),))


def leak_free(lam):
    """the same potential for another lambda: weights only decrease when lambda grows, because x >= 0"""
    return lam >= g2.lam


def lower_bound(e, lam):
    """the bound of the text with this certificate, valid for every lambda >= 9/4"""
    assert leak_free(lam)
    return (e - (4 * g2.h + lam) * (g2.tau / 2 + g2.delta) - 1 / (lam * R)) / lam


e0 = C2 + 1 / (g2.lam * R)
check('M(e) >= (4/9)(e - %s), positive only for e > %.4f' % (e0, float(e0)), lower_bound(e0, g2.lam) == 0)


def exact_M(e):
    """rational enclosure of the exact frontier through c(c^2-3c+4)/(3-c) = e"""
    lo, hi = F(0), F(1)
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if mid * (mid * mid - 3 * mid + 4) / (3 - mid) < e else (lo, mid)
    m = lambda c: 4 * c * (2 - c) ** 2 / (3 * (3 - c) * (1 - c))
    return m(lo), m(hi)


print('  how weak: certificate bound (best of lambda = 9/4, 5/2, 3, 4, 6) against the exact frontier')
weak = True
for e in (F(6, 10), F(7, 10), F(8, 10), F(9, 10), F(95, 100)):
    val, lam = max((lower_bound(e, l), l) for l in (F(9, 4), F(5, 2), F(3), F(4), F(6)))
    weak = weak and val < exact_M(e)[0]
    print('    e = %.2f: M >= %.4f (lambda = %s);  exact M = %.4f;  4e/3 = %.4f' % (float(e), float(val), lam, float(exact_M(e)[0]), float(4 * e / 3)))
check('every certified bound is below the exact frontier, as it has to be', weak)

# ---------------------------------------------------------------------------------------------- D
print('D. A real cycle, sampled and rounded on grid 2')
b, c = F(541, 1000), F(47, 500)
CYCLE = [(b - c, c, b, c, b), (F(1), b, b + 1, b, b), (F(1), b + 1, b, b, b), (b - c, b, c, b, c),
         (c, c, F(0), c, c), (1 / c - c, F(0), F(0), c, c), (c, F(0), c, c, c)]
NODES = [F(0)]
for piece in CYCLE:
    NODES.append(NODES[-1] + piece[0])
LENGTH = NODES[-1]
PRIM = [-F(1, 2)]
for t, x0, x1, y0, y1 in CYCLE:
    PRIM.append(PRIM[-1] + t * (x0 - y0 + x1 - y1) / 2)
assert PRIM[-1] == PRIM[0] and max(PRIM) == F(1, 2)


def state(t):
    t = t - LENGTH * floor(t / LENGTH)
    i = max(k for k in range(len(CYCLE)) if NODES[k] <= t)
    d, x0, x1, y0, y1 = CYCLE[i]
    r = (t - NODES[i]) / d
    x, y = x0 + r * (x1 - x0), y0 + r * (y1 - y0)
    return PRIM[i] + (t - NODES[i]) * (x0 - y0 + x - y) / 2, x, y


def mean_reward(t0, t1, lam):
    """exact mean of x^2 - y^2 - lam x on [t0, t1]"""
    cuts = sorted({t0, t1} | {n + LENGTH * k for n in NODES for k in range(floor(t0 / LENGTH) - 1, floor(t1 / LENGTH) + 2)
                              if t0 < n + LENGTH * k < t1})
    tot = F(0)
    for u, v in zip(cuts, cuts[1:]):
        (_, xu, yu), (_, xv, yv) = state(u), state(v)
        (_, xm, ym) = state((u + v) / 2)
        assert xm == (xu + xv) / 2 and ym == (yu + yv) / 2
        tot += (v - u) * ((xu * xu + xu * xv + xv * xv - yu * yu - yu * yv - yv * yv) / 3 - lam * (xu + xv) / 2)
    return tot / (t1 - t0)


def rounded(t, grid):
    P, x, y = state(t)
    near = lambda q: floor(q * grid.N + F(1, 2))
    p = min(near(P + F(1, 2)), grid.N)
    out = p, near(x), near(y)
    assert max(abs(P + F(1, 2) - F(out[0], grid.N)), abs(x - F(out[1], grid.N)), abs(y - F(out[2], grid.N))) <= grid.delta
    return out


def steps_are_edges(grid, slack):
    """every sampled step, for four phases, is an edge and its true mean reward is at most the edge weight"""
    count = steps_are_edges.count = 0
    for phase in (F(0), F(1, 7), F(2, 5), F(5, 9)):
        t = phase * grid.tau
        i = rounded(t, grid)
        while t < LENGTH + grid.tau:
            j = rounded(t + grid.tau, grid)
            S = (i[1] - i[2]) + (j[1] - j[2])
            if max(abs(j[1] - i[1]), abs(j[2] - i[2])) > grid.step or abs(j[0] - i[0] - grid.tau / 2 * S) > slack:
                return False
            top = F(grid.weight(i[1], j[1], i[2], j[2]), grid.unit) + grid.margin
            if mean_reward(t, t + grid.tau, grid.lam) > top:
                return False
            t, i, count = t + grid.tau, j, count + 1
    steps_are_edges.count = count
    return True


check('the shared-height cycle b = 541/1000, c = 47/500: all sampled steps are edges, true reward below the weight',
      steps_are_edges(g2, g2.slack), '%d steps, four phases' % steps_are_edges.count)
control('the P-condition without its rounding allowance 2 delta', steps_are_edges, (g2, g2.slack), (g2, g2.slack - 2 * g2.delta * g2.N))


def defect(x, y, P, legs):
    """|dP - (tau/2)(d_i + d_j)| in grid units between the rounded ends of one real step on grid 2.  P is counted from the lower
    edge of the strip; legs lists (duration, slope of x, slope of y); the integral of x - y is exact"""
    near = lambda q: floor(q * g2.N + F(1, 2))
    i = near(P), near(x), near(y)
    for t, sx, sy in legs:
        assert abs(sx) <= 1 and abs(sy) <= 1
        P += t * (x - y) + t * t * (sx - sy) / 2
        x, y = x + sx * t, y + sy * t
        assert 0 <= x <= g2.h and 0 <= y <= g2.h and 0 <= P <= 1
    j = near(P), near(x), near(y)
    assert sum(leg[0] for leg in legs) == g2.tau and max(abs(j[1] - i[1]), abs(j[2] - i[2])) <= g2.step
    return abs(j[0] - i[0] - g2.tau / 2 * (i[1] - i[2] + j[1] - j[2]))


CELL, TINY = 2 * g2.delta, F(1, 10 ** 6)
# start just below or on a rounding threshold, so that x and P are rounded down and y is rounded up
RISE = (F(21, 2) * CELL - TINY, F(21, 2) * CELL, F(7, 2) * CELL - TINY, [(g2.tau, 1, 0)])
BUMP = (F(105, 2) * CELL - TINY, F(21, 2) * CELL, F(7, 2) * CELL - TINY, [(g2.tau / 2, 1, -1), (g2.tau / 2, -1, 1)])
print('  two real steps: x rises while y rests, defect %.6f; x up and down while y goes down and up, defect %.6f; allowed %.6f grid units'
      % (float(defect(*RISE)), float(defect(*BUMP)), float(g2.slack)))
keeps = lambda step, slack: defect(*step) <= slack
check('both are edges of grid 2', keeps(RISE, g2.slack) and keeps(BUMP, g2.slack))
control('the P-condition without 2 tau delta drops the first step', keeps, (RISE, g2.slack), (RISE, g2.slack - 2 * g2.tau * g2.delta * g2.N))
control('the P-condition without tau^2/2 drops the second step', keeps, (BUMP, g2.slack), (BUMP, g2.slack - g2.tau ** 2 / 2 * g2.N))
gain, mass = [sum(t * f for t, f in ((p[0], q(p)) for p in CYCLE)) for q in
              (lambda p: (p[1] ** 2 + p[1] * p[2] + p[2] ** 2 - p[3] ** 2 - p[3] * p[4] - p[4] ** 2) / 3, lambda p: (p[1] + p[2]) / 2)]
check('its mean reward is below C on grid 2', (gain - g2.lam * mass) / LENGTH <= C2)

# ---------------------------------------------------------------------------------------------- E
print('E. Removing the height bound, and the size of the reverse estimate')


def clip(cycle, height):
    """replace U = x + y by min(U, 2 height) at fixed x - y; pieces are split where U crosses the level"""
    out, over = [], F(0)
    for t, x0, x1, y0, y1 in cycle:
        u0, u1, d0, d1 = x0 + y0, x1 + y1, x0 - y0, x1 - y1
        cuts = [F(0), F(1)]
        if (u0 - 2 * height) * (u1 - 2 * height) < 0:
            cuts.insert(1, (2 * height - u0) / (u1 - u0))
        for r0, r1 in zip(cuts, cuts[1:]):
            row = [(r1 - r0) * t]
            ends = []
            for r in (r0, r1):
                u, d = min(u0 + r * (u1 - u0), 2 * height), d0 + r * (d1 - d0)
                ends.append(((u + d) / 2, (u - d) / 2))
            out.append((row[0], ends[0][0], ends[1][0], ends[0][1], ends[1][1]))
            if u0 + (r0 + r1) / 2 * (u1 - u0) > 2 * height:
                over += row[0]
    return out, over


def totals(cycle):
    g = sum(p[0] * (p[1] ** 2 + p[1] * p[2] + p[2] ** 2 - p[3] ** 2 - p[3] * p[4] - p[4] ** 2) / 3 for p in cycle)
    return sum(p[0] for p in cycle), sum(p[0] * (p[1] + p[2]) / 2 for p in cycle), g


def tall(bb, cc):
    return [(bb - cc, cc, bb, cc, bb), (F(1), bb, bb + 1, bb, bb), (F(1), bb + 1, bb, bb, bb), (bb - cc, bb, cc, bb, cc),
            (cc, cc, F(0), cc, cc), (1 / cc - cc, F(0), F(0), cc, cc), (cc, F(0), cc, cc, cc)]


def clipping_holds(height, factor):
    for bb, cc in ((F(3), F(1, 2)), (F(2), F(1, 3)), (F(5), F(7, 10))):
        old = tall(bb, cc)
        new, over = clip(old, height)
        (T, m, g), (T2, m2, g2_) = totals(old), totals(new)
        slopes = all(abs(p[2] - p[1]) <= p[0] and abs(p[4] - p[3]) <= p[0] for p in new)
        signs = all(0 <= v <= 2 * height for p in new for v in p[1:])
        if not (T == T2 and slopes and signs and m2 <= m and abs(g - g2_) <= over <= factor * m / height):
            return False
    return True


check('clipping x + y at 2R (R = 1) keeps signs, slopes and x - y, gives heights at most 2R, lowers the mass and changes the '
      'gain by at most mass/R', clipping_holds(F(1), F(1)))
control('mass/R replaced by mass/(4R)', clipping_holds, (F(1), F(1)), (F(1), F(1, 4)))


def reverse_error(h, lam, tau, H):
    """explicit upper bound for C - S on a grid with delta = tau^2 and blocks of length H, from the constants of the text"""
    delta = tau ** 2
    eps = 3 * tau / 2 + 4 * delta + 2 * delta / tau
    shrink = min(1 / (1 + 2 * delta / tau), 1 / (1 + 2 * (H + 2 * h + 2) * eps))
    return (4 * h + lam) * (tau / 2 + delta) + 2 * (h * h + lam * h) * (3 * h + 3) / H + (2 * h * h + lam * h) * (1 - shrink)


vals = [reverse_error(F(1), F(1, 2), F(1, 10 ** (2 * k)), F(10 ** k)) for k in range(1, 7)]
print('  C - S <= ' + ', '.join('%.2e' % float(v) for v in vals) + '  for tau = 10^-2, 10^-4, ..., 10^-12 (box 1, lambda 1/2, H = tau^(-1/2))')
check('the explicit error decreases like tau^(1/2): its product with tau^(-1/2) is below 36 (leading terms 18/H + 35/2 H tau)',
      all(u > v for u, v in zip(vals, vals[1:])) and all(v * 10 ** k < 36 for k, v in enumerate(vals, 1)))

print('RESULT: ' + ('as stated' if not FAILS else 'FAILED'))
sys.exit(1 if FAILS else 0)
