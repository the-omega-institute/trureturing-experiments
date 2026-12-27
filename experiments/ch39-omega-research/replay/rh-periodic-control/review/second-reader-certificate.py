#!/usr/bin/env python3
"""Second reader: finite-state certificates, own graph builder, own potential, checked in plain integers.

Grid of spacing 2 delta (so rounding errs by at most delta) for (P,x,y) in [-1/2,1/2] x [0,H]^2, time step tau.
Edge i -> j when |dx|, |dy| <= tau + 2 delta and |dP - (tau/2)(d_i+d_j)| <= tau^2/2 + 2 tau delta + 2 delta, d = x - y.
Weight: mean of x^2 - y^2 - lambda x on the linear interpolation, plus (4H + lambda)(tau/2 + delta).
Certificate: pi_j - pi_i >= w_ij - C on every edge. Here pi = -U with U(i) = largest total of (w - C) over walks from i.
Consequence used on the page, with H = 2R:  M(e) >= [e - C - 1/(lambda R)]/lambda.
Requires: Python 3 and numpy.
Last line: RESULT: as stated / RESULT: FAILED.   Exit status 0 / 1.
"""
import sys
from fractions import Fraction as Q
from math import ceil, floor

import numpy as np


def stopped(kind, value, trace):
    """an exception also ends with the failure line; the interpreter then exits with status 1"""
    sys.__excepthook__(kind, value, trace)
    print('RESULT: FAILED')


sys.excepthook = stopped

FAILED = []


def check(text, value, note=""):
    ok = bool(value)
    if not ok:
        FAILED.append(text)
    print(("  ok    " if ok else "  FAIL  ") + text + (("   [" + note + "]") if note else ""), flush=True)


def must_fail(text, value):
    check("control, wrong statement is rejected: " + text, not value)


class Graph:
    def __init__(self, n, tau, H, lam):
        """n = 1/(2 delta): coordinates are i/n, j/n, -1/2 + p/n"""
        self.n, self.tau, self.H, self.lam = n, Q(tau), Q(H), Q(lam)
        self.delta = Q(1, 2 * n)
        assert n % 2 == 0 and (self.H * n).denominator == 1
        self.N = int(self.H * n)
        self.margin = (4 * self.H + self.lam) * (self.tau / 2 + self.delta)
        self.reach = floor((self.tau + 2 * self.delta) * n)                  # |dx| <= tau + 2 delta
        self.tol = (self.tau ** 2 / 2 + 2 * self.tau * self.delta + 2 * self.delta) * n
        self.unit = 6 * n * n * self.lam.denominator                         # interpolated mean reward times this is an integer
        N, plan, edges = self.N, [], 0
        for di in range(-self.reach, self.reach + 1):
            for dj in range(-self.reach, self.reach + 1):
                for diff in range(-N, N + 1):
                    i = np.arange(max(0, diff), min(N, N + diff) + 1, dtype=np.int64)
                    j = i - diff
                    ok = (i + di >= 0) & (i + di <= N) & (j + dj >= 0) & (j + dj <= N)
                    i, j = i[ok], j[ok]
                    if not len(i):
                        continue
                    centre = self.tau * (2 * diff + di - dj) / 2
                    q0, q1 = ceil(centre - self.tol), floor(centre + self.tol)
                    i2, j2 = i + di, j + dj
                    w = (2 * (i * i + i * i2 + i2 * i2) - 2 * (j * j + j * j2 + j2 * j2)) * self.lam.denominator - 3 * n * self.lam.numerator * (i + i2)
                    for step in range(max(q0, -n), min(q1, n) + 1):
                        p0, p1 = max(0, -step), min(n, n - step)
                        plan.append((i * (N + 1) + j, i2 * (N + 1) + j2, p0, p1 + 1, step, w[:, None]))
                        edges += len(i) * (p1 - p0 + 1)
        self.plan, self.edges, self.vertices = plan, edges, (n + 1) * (N + 1) ** 2

    def solve(self, level, sweeps):
        """level: the constant C without the margin, as a fraction. Returns (U, scale, sweeps) or None"""
        scale = self.unit * Q(level).denominator
        base = Q(level).denominator
        cost = int(Q(level) * scale)
        U = np.zeros(((self.N + 1) ** 2, self.n + 1), dtype=np.int64)
        for count in range(1, sweeps + 1):
            moved = False
            for a, b, p0, p1, step, w in self.plan:
                new = U[b, p0 + step:p1 + step] + (w * base - cost)
                old = U[a, p0:p1]
                if (new > old).any():
                    moved = True
                    U[a, p0:p1] = np.maximum(new, old)
            if not moved:
                return U, base, cost, count
        return None

    def violated(self, U, base, cost):
        """number of edges with pi_j - pi_i < w_ij - C, pi = -U (plain integers, margin cancels on both sides)"""
        bad = 0
        for a, b, p0, p1, step, w in self.plan:
            bad += int((U[a, p0:p1] - U[b, p0 + step:p1 + step] < w * base - cost).sum())
        return bad


def bound(C, lam, R, e):
    return (e - C - 1 / (lam * R)) / lam


print("1. The first author's grid 1: delta = 1/40, tau = 1/10, box 1, lambda = 1/2")
g = Graph(20, Q(1, 10), 1, Q(1, 2))
sol = g.solve(Q(17, 50), 400)
check("a potential exists for interpolated mean 17/50, C = 17/50 + margin = 271/400", sol and Q(17, 50) + g.margin == Q(271, 400) and g.violated(*sol[:3]) == 0,
      "%d vertices, %d edges, %d sweeps, margin %s" % (g.vertices, g.edges, sol[3], g.margin))
# the loop at constant x = 1, y = 2/5: allowed because the drift tau * 3/5 is within the tolerance
i, j = 20, 8
w = Q(2 * 3 * (i * i - j * j), 6 * 400) - Q(1, 2)
check("the vertex x = 1, y = 2/5 carries a loop of mean 17/50, so no smaller constant works", w == Q(17, 50) and abs(-g.tau * (i - j)) <= g.tol)
must_fail("17/50 - 1/1000 has a potential", g.solve(Q(17, 50) - Q(1, 1000), 400))

print("2. The first author's grid 2: delta = 1/80, tau = 19/800, box 5/2 (R = 5/4), lambda = 9/4")
g = Graph(40, Q(19, 800), Q(5, 2), Q(9, 4))
sol = g.solve(Q(0), 400)
C = g.margin
check("a potential exists for interpolated mean 0, C = margin = 1911/6400", sol and C == Q(1911, 6400) and g.violated(*sol[:3]) == 0,
      "%d vertices, %d edges, %d sweeps" % (g.vertices, g.edges, sol[3]))
lam, R = Q(9, 4), Q(5, 4)
check("C + 1/(lambda R) = 37679/57600, so M(e) >= (4/9)(e - 37679/57600), positive only for e > 0.65415", C + 1 / (lam * R) == Q(37679, 57600), "%.6f" % float(C + 1 / (lam * R)))
check("this line lies below 4e/3 for every 0 < e < 1", bound(C, lam, R, Q(0)) < 0 and bound(C, lam, R, Q(1)) < Q(4, 3))
flat = np.zeros_like(sol[0])
must_fail("the zero potential certifies the same constant", g.violated(flat, *sol[1:3]) == 0)
broken = sol[0].copy()
row = int(np.argmax(broken.max(axis=1)))
broken[row] -= 1
must_fail("the computed potential with one row lowered by a single unit", g.violated(broken, *sol[1:3]) == 0)
del sol, broken, flat

print("3. A grid of my own: delta = 1/100, tau = 1/50, box 2 (R = 1), lambda = 7/4 (below the box height, so the zero potential fails)")
g = Graph(50, Q(1, 50), 2, Q(7, 4))
sol = g.solve(Q(0), 600)
C, lam, R = g.margin, Q(7, 4), Q(1)
total = C + 1 / (lam * R)
check("a potential exists for interpolated mean 0; the conclusion has the same shape", sol and g.violated(*sol[:3]) == 0,
      "%d vertices, %d edges, %d sweeps, C = %s, M(e) >= (4/7)(e - %s) = (4/7)(e - %.4f)" % (g.vertices, g.edges, sol[3], C, total, float(total)))
must_fail("the zero potential on this grid", g.violated(np.zeros_like(sol[0]), *sol[1:3]) == 0)
del sol
print("        the margin alone is (4H + lambda)(tau/2 + delta); for lambda > 3/4 the true support value is 0 because mu >= 4e/3")

print("4. Real trajectories, sampled and rounded, are walks of the graph and are dominated by the weights")
rng = np.random.default_rng(2307)


def trajectory(steps, H, k):
    """lattice trajectory with slopes -1,0,1 on steps of length 1/k, staying in |P| <= 1/2 and 0 <= x,y <= H; brake room d^2/4 kept"""
    i = j = 0
    P = Q(0)
    nodes = [(Q(0), Q(0), Q(0), Q(0))]
    top = int(H * k)
    for s in range(steps):
        moves = []
        for a in (-1, 0, 1):
            for b in (-1, 0, 1):
                if not (0 <= i + a <= top and 0 <= j + b <= top):
                    continue
                d0, d1 = Q(i - j, k), Q(i + a - j - b, k)
                P1 = P + (d0 + d1) / (2 * k)
                if abs(P1 + (d1 * abs(d1)) / 4) <= Q(1, 2) and abs(P1) <= Q(1, 2):
                    moves.append((a, b, P1))
        a, b, P = moves[rng.integers(len(moves))] if rng.random() < 0.6 else max(moves, key=lambda m: (m[0] + m[1], m[0]))
        i, j = i + a, j + b
        nodes.append((Q(s + 1, k), Q(i, k), Q(j, k), P))
    return nodes


def at(nodes, t, k):
    s = min(int(t * k), len(nodes) - 2)
    t0, x0, y0, P0 = nodes[s]
    _, x1, y1, _ = nodes[s + 1]
    z = t - t0
    sx, sy = (x1 - x0) * k, (y1 - y0) * k
    return x0 + sx * z, y0 + sy * z, P0 + (x0 - y0) * z + (sx - sy) * z * z / 2


def reward(nodes, t0, t1, lam, k):
    total, cuts = Q(0), sorted({t0, t1} | {Q(s, k) for s in range(int(t0 * k), int(t1 * k) + 2) if t0 < Q(s, k) < t1})
    for a, b in zip(cuts, cuts[1:]):
        xa, ya, _ = at(nodes, a, k)
        xb, yb, _ = at(nodes, b, k)
        total += (b - a) * ((xa * xa + xa * xb + xb * xb - ya * ya - ya * yb - yb * yb) / 3 - lam * (xa + xb) / 2)
    return total / (t1 - t0)


def sampled(gr, nodes, k, offset, shrink=1):
    near = lambda v: floor(v * gr.n + Q(1, 2))
    pts, t = [], offset
    while t <= nodes[-1][0]:
        x, y, P = at(nodes, t, k)
        pts.append((t, near(x), near(y), near(P + Q(1, 2))))
        t += gr.tau
    good, room, count = True, None, 0
    for (t0, i, j, p), (t1, i2, j2, p2) in zip(pts, pts[1:]):
        count += 1
        if abs(i2 - i) > gr.reach or abs(j2 - j) > gr.reach or abs((p2 - p) - gr.tau * (i - j + i2 - j2) / 2) > gr.tol * shrink:
            good = False
        w = (Q(2 * (i * i + i * i2 + i2 * i2) - 2 * (j * j + j * j2 + j2 * j2), 6 * gr.n ** 2) - gr.lam * Q(i + i2, 2 * gr.n)) + gr.margin
        slack = w - reward(nodes, t0, t1, gr.lam, k)
        room = slack if room is None else min(room, slack)
    return good, room, count


small = Graph(20, Q(1, 10), 1, Q(1, 2))
steps = 0
fine, least = True, None
for run_ in range(12):
    nodes = trajectory(260, Q(1), 13)
    ok, room, cnt = sampled(small, nodes, 13, Q(int(rng.integers(0, 97)), 1000))
    fine, steps = fine and ok, steps + cnt
    least = room if least is None else min(least, room)
check("%d sampled steps on grid 1: every one is an edge and its true mean reward is below the weight" % steps, fine and least > 0, "least room %.4f" % float(least))
steps, fine2, least2 = 0, True, None
for run_ in range(4):
    nodes = trajectory(160, Q(2), 7)
    ok, room, cnt = sampled(g, nodes, 7, Q(int(rng.integers(0, 19)), 1000))
    fine2, steps = fine2 and ok, steps + cnt
    least2 = room if least2 is None else min(least2, room)
check("%d sampled steps on my grid: the same" % steps, fine2 and least2 > 0, "least room %.4f" % float(least2))
flags = []
for run_ in range(6):
    nodes = trajectory(260, Q(1), 13)
    flags.append(sampled(small, nodes, 13, Q(int(rng.integers(0, 97)), 1000), shrink=Q(1, 2))[0])
must_fail("the same with half of the tolerance in the P-condition", all(flags))
print("RESULT: " + ("FAILED" if FAILED else "as stated"))
sys.exit(1 if FAILED else 0)
