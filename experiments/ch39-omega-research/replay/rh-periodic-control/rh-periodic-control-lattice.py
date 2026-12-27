"""The support value of the periodic control problem on lattice controls: exact integer replay, independent of the proof.

Setting.  x, y >= 0 are 1-Lipschitz, P' = x - y, P stays in a strip of width one.  The text proves
    mean(x^2 - y^2) - lambda mean(x) <= c^2,   lambda = 3(1-c)^2/[2(2-c)],   0 < c < 1,
with equality for the shared-height cycle.  Statement checked here, for three rational c and several time steps tau: among all
controls whose values at the multiples of tau are multiples of tau and whose slopes on each step are -1, 0 or 1, with
heights up to a stated box, the largest cycle mean of x^2 - y^2 - lambda x is exactly c^2.

What is computed.  A state is (P, x, y); P is a multiple of tau^2/2.  The program iterates V <- max(V, w + V(next)) from
V = 0 with integer weights w = (reward of the step) - c^2 tau (after clearing denominators).  A fixed point is a potential
that proves "no cycle has mean reward above c^2".  The fixed point is checked again on every edge with plain Python integers.
The shared-height cycle is a lattice cycle for these c and has mean exactly c^2, so the value is attained.
The strip is imposed at the multiples of tau only.  Within a step P may leave it by at most tau^2/4 (x - y runs from tau to
-tau or back).  The controls admitted here therefore include all lattice controls that stay in the strip, and the bound is a
little stronger than stated.
numpy (64-bit integers) performs the iteration.  Nothing here uses the closed form of the proof; only the value c^2 enters.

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


class Lattice:
    """tau = 1/k, heights 0, tau, ..., H tau; the strip has `width` units of tau^2/2 (2k^2 units are width one)"""

    def __init__(self, c, k, box, value=None, width=None):
        self.c, self.k, self.H = c, k, int(box * k)
        self.lam = 3 * (1 - c) ** 2 / (2 * (2 - c))
        self.value = c * c if value is None else value
        self.width = 2 * k * k if width is None else width
        self.q = self.lam.denominator * self.value.denominator
        self.states = (self.width + 1) * (self.H + 1) ** 2

    def weight(self, a, a1, b, b1):
        """6 k^2 q times the mean over one step of x^2 - y^2 - lam x - value, for x from a tau to a1 tau, y from b tau to b1 tau"""
        k, q = self.k, self.q
        return 2 * q * ((a * a + a * a1 + a1 * a1) - (b * b + b * b1 + b1 * b1)) \
            - 3 * k * int(self.lam * q) * (a + a1) - 6 * k * k * int(self.value * q)

    def iterate(self, sweeps):
        """integer potential if a fixed point is reached within the allowed number of sweeps, else None"""
        H, W = self.H, self.width
        heights = np.arange(H + 1, dtype=np.int64)
        a, b = heights[:, None, None], heights[None, :, None]
        p = np.arange(W + 1, dtype=np.int64)[None, None, :]
        plan = []
        for da in (-1, 0, 1):
            for db in (-1, 0, 1):
                dp = 2 * (a - b) + da - db
                good = (a + da >= 0) & (a + da <= H) & (b + db >= 0) & (b + db <= H) & (p + dp >= 0) & (p + dp <= W)
                source = np.nonzero(good.ravel())[0]
                target = ((a + da) * (H + 1) + (b + db)) * (W + 1) + p + dp
                w = np.broadcast_to(self.weight(a, a + da, b, b + db), good.shape)
                plan.append((source, np.broadcast_to(target, good.shape)[good], w[good]))
        self.edges = sum(len(s) for s, _, _ in plan)
        V = np.zeros(self.states, dtype=np.int64)
        for sweep in range(1, sweeps + 1):
            new = V.copy()
            for source, target, w in plan:
                new[source] = np.maximum(new[source], w + V[target])
            if np.array_equal(new, V):
                self.sweeps = sweep
                return V
            V = new
        return None

    def confirm(self, V):
        """plain-integer check of V >= 0 and V(state) >= w + V(next) on every edge"""
        H, W = self.H, self.width
        pot = V.reshape(H + 1, H + 1, W + 1).tolist()
        edges, good = 0, min(min(min(r) for r in t) for t in pot) >= 0
        for a in range(H + 1):
            for b in range(H + 1):
                here = pot[a][b]
                for a1 in range(max(0, a - 1), min(H, a + 1) + 1):
                    for b1 in range(max(0, b - 1), min(H, b + 1) + 1):
                        dp = (a + a1) - (b + b1)
                        p0, p1 = max(0, -dp), min(W, W - dp) + 1
                        if p1 > p0:
                            edges += p1 - p0
                            good = good and min(map(sub, here[p0:p1], pot[a1][b1][p0 + dp:p1 + dp])) >= self.weight(a, a1, b, b1)
        return good and edges == self.edges

    def shared_cycle(self):
        """the shared-height cycle as a list of lattice states; None if it is not a lattice cycle"""
        c, k = self.c, self.k
        b = (F(1, 3) + c ** 2 + 2 * c - F(2, 3) * c ** 3) / (1 - c ** 2)
        parts = [(b - c, 1, 1), (F(1), 1, 0), (F(1), -1, 0), (b - c, -1, -1), (c, -1, 0), (1 / c - c, 0, 0), (c, 1, 0)]
        if any((t * k).denominator != 1 for t, _, _ in parts) or (c * k).denominator != 1:
            return None
        x = y = int(c * k)
        P, path = 0, [(0, x, y)]
        for t, sx, sy in parts:
            for _ in range(int(t * k)):
                P += (2 * x + sx) - (2 * y + sy)
                x, y = x + sx, y + sy
                path.append((P, x, y))
        return path

    def attained(self):
        """the shared-height cycle is closed, stays in the strip and in the box, and its mean reward minus the value is zero"""
        path = self.shared_cycle()
        if path is None or path[0] != path[-1]:
            return False
        inside = all(0 <= p <= self.width and 0 <= x <= self.H and 0 <= y <= self.H for p, x, y in path)
        return inside and sum(self.weight(s[1], t[1], s[2], t[2]) for s, t in zip(path, path[1:])) == 0


CASES = [(F(1, 2), 2, F(4)), (F(1, 2), 4, F(4)), (F(1, 5), 5, F(13, 5)), (F(1, 5), 10, F(5, 2)), (F(1, 3), 9, F(25, 9))]
print('  the best lattice control for e - lambda mu, with no assumption on its shape')
for c, k, box in CASES:
    lat = Lattice(c, k, box)
    V = lat.iterate(2000)
    ok = V is not None and lat.confirm(V)
    check('c = %s, lambda = %s, tau = 1/%d, heights up to %s: no cycle has mean reward above %s' % (c, lat.lam, k, box, lat.value), ok,
          '%d states, %d edges, %d sweeps' % (lat.states, lat.edges, lat.sweeps) if ok else 'no fixed point')
    check('    the shared-height cycle is a lattice cycle and its mean reward is exactly %s' % lat.value, lat.attained())


def value_is_bound(value):
    """no cycle of the lattice c = 1/2, tau = 1/4 has a mean reward above `value`"""
    lat = Lattice(F(1, 2), 4, F(4), value)
    V = lat.iterate(300)
    return V is not None and lat.confirm(V)


def width_is_one(units):
    """the bound 1/4 for c = 1/2, tau = 1/4 on a strip of `units` * tau^2/2"""
    lat = Lattice(F(1, 2), 4, F(4), None, units)
    V = lat.iterate(300)
    return V is not None and lat.confirm(V)


control('the value 1/4 lowered to 249/1000 (the shared-height cycle beats it, so no fixed point exists)', value_is_bound, (F(1, 4),), (F(249, 1000),))
control('a strip of width 9/8 in place of 1', width_is_one, (32,), (36,))

print('RESULT: ' + ('as stated' if not FAILS else 'FAILED'))
sys.exit(1 if FAILS else 0)
