"""From a cycle of the rounding graph back to a real control cell: exact replay on concrete graph cycles.

Setting.  A graph cycle for the grid (tau, delta) is a closed list of grid states (P, x, y) with
    |dx|, |dy| <= tau + 2 delta,   |dP - (tau/2)(d_i + d_j)| <= tau^2/2 + 2 tau delta + 2 delta,   d = x - y,
heights in [0, R] and P in the unit strip.  Such a cycle need not come from a real control.  The text rebuilds a real cell:
take a block of length H with buffers R + 1 on both sides, interpolate x and y linearly, integrate x - y from the first graph
ordinate, multiply everything by
    alpha = min{1/(1 + 2 delta/tau), 1/(1 + 2(H + 2R + 2) eps)},   eps = 3 tau/2 + 4 delta + 2 delta/tau,
and close the inner block with two centring connectors.

What is computed (exact rational arithmetic, standard library only), for graph cycles that carry a deliberate drift and jitter:
 A. The cycles satisfy the edge conditions, and they are not real controls: their P drifts away from the integral of x - y.
 B. The rebuilt primitive stays within (H + 2R + 2) eps of the graph primitive.
 C. After scaling, slopes are at most one and P stays in the strip on the whole extended block.
 D. The two connectors: feasible, height at most R, total time at most 3R + 3.
 E. The mean reward x^2 - y^2 - lambda x of the closed cell differs from that of the block by at most
    2(R^2 + lambda R)(3R + 3)/H + (2R^2 + lambda R)(1 - alpha); the first term is for the connectors, the second for the scaling.
    The drifting cycles use only a small part of it, so one more block, x = y = R with a large lambda, tests each term by itself.

Requires: Python 3, standard library only.
No files, no network, no subprocess.  Fixed random seed.  Last line: RESULT.  Exit status 0 only if every check passes."""
import random
import sys
from fractions import Fraction as F
from math import isqrt

FAILS = []


def stopped(kind, value, trace):
    """an exception also ends with the failure line; the interpreter then exits with status 1"""
    sys.__excepthook__(kind, value, trace)
    print('RESULT: FAILED')


sys.excepthook = stopped


def check(name, ok, detail=''):
    print(('  ok    ' if ok else '  FAIL  ') + name + (('  [' + detail + ']') if detail else ''))
    if not ok:
        FAILS.append(name)


def control(name, test, good, bad):
    """`test` has to hold for the stated data and has to fail for the altered data, so no control is empty."""
    fine = bool(test(*good)) and not bool(test(*bad))
    print(('  ok    ' if fine else '  FAIL  ') + 'control, altered statement is rejected: ' + name)
    if not fine:
        FAILS.append('control: ' + name)


TAU, DELTA, R, LAM = F(1, 100), F(1, 10 ** 5), F(2), F(8, 15)
UNIT = 2 * DELTA                                                     # grid spacing
SLACK = TAU ** 2 / 2 + 2 * TAU * DELTA + 2 * DELTA


def epsilon(tau, delta):
    return 3 * tau / 2 + 4 * delta + 2 * delta / tau


EPS = epsilon(TAU, DELTA)
B, C = F(4, 5), F(1, 5)                                              # shared-height cycle, all breakpoints multiples of tau
PIECES = [(B - C, C, B, C, B), (F(1), B, B + 1, B, B), (F(1), B + 1, B, B, B), (B - C, B, C, B, C),
          (C, C, F(0), C, C), (1 / C - C, F(0), F(0), C, C), (C, F(0), C, C, C)]


def real_states():
    """states of the real cycle at the multiples of tau, P in [0, 1]; all of them are grid points"""
    out, P = [], F(0)
    for t, x0, x1, y0, y1 in PIECES:
        n = int(t / TAU)
        assert n * TAU == t
        for i in range(n):
            r = F(i, n)
            x, y = x0 + r * (x1 - x0), y0 + r * (y1 - y0)
            out.append((P + r * t * (x0 - y0 + x - y) / 2, x, y))
        P += t * (x0 - y0 + x1 - y1) / 2
    assert P == 0
    return out


def snap(q):
    k = q / UNIT + F(1, 2)
    return UNIT * (k.numerator // k.denominator)


def edge(i, j):
    return max(abs(j[1] - i[1]), abs(j[2] - i[2])) <= TAU + 2 * DELTA and \
        abs(j[0] - i[0] - TAU / 2 * (i[1] - i[2] + j[1] - j[2])) <= SLACK


def graph_cycle(drift, seed):
    """the rounded real cycle, with x raised by `drift` and random grid moves that keep every edge condition"""
    rng = random.Random(seed)
    s = [(min(snap(P), F(1)), snap(x + drift), snap(y)) for P, x, y in real_states()]
    n = len(s)
    for _ in range(4000):
        i = rng.randrange(n)
        new = tuple(v + UNIT * rng.randint(-2, 2) for v in s[i])
        if 0 <= new[0] <= 1 and 0 <= new[1] <= R and 0 <= new[2] <= R and edge(s[i - 1], new) and edge(new, s[(i + 1) % n]):
            s[i] = new
    return s


def quad_range(P, d0, d1, t):
    """range of P + d0 u + (d1 - d0) u^2/(2t) on [0, t]"""
    vals = [P, P + t * (d0 + d1) / 2]
    if d0 * d1 < 0:
        u = d0 * t / (d0 - d1)
        vals.append(P + d0 * u + (d1 - d0) * u * u / (2 * t))
    return min(vals), max(vals)


def reward(pieces, lam):
    return sum(t * ((x0 * x0 + x0 * x1 + x1 * x1 - y0 * y0 - y0 * y1 - y1 * y1) / 3 - lam * (x0 + x1) / 2)
               for t, x0, x1, y0, y1 in pieces)


def root_below(q):
    """rational number a little below sqrt(q)"""
    return F(isqrt(q.numerator * 10 ** 12 // q.denominator), 10 ** 6)


def closing(x, y, P):
    """right connector from (x, y) at height P in [-1/2, 1/2]: equalise, lower both to zero, one unit-slope pulse back to P = 0"""
    out, d = [], x - y
    if d:
        m = (x + y) / 2
        out.append((abs(d) / 2, x, m, y, m))
        P += d * abs(d) / 4
        x = y = m
    if x:
        out.append((x, x, F(0), x, F(0)))
    if P:
        h = root_below(abs(P))
        flat = abs(P) / h - h
        for t, u0, u1 in ((h, F(0), h), (flat, h, h), (h, h, F(0))):
            out.append((t, u0, u1, F(0), F(0)) if P < 0 else (t, F(0), F(0), u0, u1))
    return out


def opening(x, y, P):
    """left connector: time reversal exchanges the roles of x and y"""
    return [(t, x1, x0, y1, y0) for t, y0, y1, x0, x1 in reversed(closing(y, x, P))]


def feasible(pieces):
    """from rest to rest, continuous, slopes at most one, heights in [0, R], P from 0 to 0 inside [-1/2, 1/2]"""
    P, x, y = F(0), F(0), F(0)
    for t, x0, x1, y0, y1 in pieces:
        lo, hi = quad_range(P, x0 - y0, x1 - y1, t)
        if t < 0 or (x0, y0) != (x, y) or min(x0, x1, y0, y1) < 0 or max(x0, x1, y0, y1) > R or abs(x1 - x0) > t \
                or abs(y1 - y0) > t or lo < -F(1, 2) or hi > F(1, 2):
            return False
        P, x, y = P + t * (x0 - y0 + x1 - y1) / 2, x1, y1
    return (P, x, y) == (0, 0, 0)


def rebuild(cycle, H, start, with_eps=True, verbose=False, grid=(TAU, DELTA, LAM)):
    """the construction of the text; True if every stated bound holds and the closed cell is feasible.  Leaves in rebuild.used
    which part of each allowance was used: discrepancy of the primitive, connectors, scaling, connectors and scaling together"""
    tau, delta, lam = grid
    n, eps = len(cycle), epsilon(tau, delta)
    reach = H + 2 * R + 2
    steps, before = int(reach / tau), int((R + 1) / tau)
    nodes = [cycle[(start + i) % n] for i in range(steps + 1)]
    pieces, prim, worst = [], [nodes[0][0]], F(0)
    for i, j in zip(nodes, nodes[1:]):
        pieces.append((tau, i[1], j[1], i[2], j[2]))
        d0, d1 = i[1] - i[2], j[1] - j[2]
        g = (j[0] - i[0]) / tau                                      # slope of the graph primitive on this step
        lo, hi = quad_range(prim[-1] - i[0], d0 - g, d1 - g, tau)
        worst = max(worst, abs(lo), abs(hi))
        prim.append(prim[-1] + tau * (d0 + d1) / 2)
    alpha = 1 / (1 + 2 * delta / tau)
    if with_eps:
        alpha = min(alpha, 1 / (1 + 2 * reach * eps))
    scaled = [(t, alpha * x0, alpha * x1, alpha * y0, alpha * y1) for t, x0, x1, y0, y1 in pieces]
    shifted = [alpha * (p - F(1, 2)) for p in prim]
    ranges = [quad_range(p, q[1] - q[3], q[2] - q[4], tau) for p, q in zip(shifted, scaled)]
    strip = max(max(abs(lo), abs(hi)) for lo, hi in ranges)
    slopes = max(max(abs(q[2] - q[1]), abs(q[4] - q[3])) / tau for q in scaled)
    a, z = before, steps - before
    inner = scaled[a:z]
    left = opening(scaled[a][1], scaled[a][3], shifted[a])
    right = closing(scaled[z - 1][2], scaled[z - 1][4], shifted[z])
    cell = left + inner + right
    connector = sum(p[0] for p in left + right)
    block, shrunk, closed = reward(pieces[a:z], lam) / H, reward(inner, lam) / H, reward(cell, lam) / (H + connector)
    joins, scaling = 2 * (R * R + lam * R) * (3 * R + 3) / H, (2 * R * R + lam * R) * (1 - alpha)
    facts = {
        'primitive discrepancy <= (H + 2R + 2) eps': worst <= reach * eps,
        'slopes <= 1 after scaling': slopes <= 1,
        'P in the strip on the extended block': strip <= F(1, 2),
        'closed cell feasible': feasible(cell),
        'connector time <= 3R + 3': connector <= 3 * R + 3,
        'reward changed by the connectors at most 2(R^2 + lambda R)(3R + 3)/H': abs(closed - shrunk) <= joins,
        'reward changed by the scaling at most (2R^2 + lambda R)(1 - alpha)': abs(shrunk - block) <= scaling,
        'reward changed by at most the stated amount': abs(closed - block) <= joins + scaling,
    }
    rebuild.used = (worst / (reach * eps), abs(closed - shrunk) / joins, abs(shrunk - block) / scaling,
                    abs(closed - block) / (joins + scaling))
    if verbose:
        print('    H = %s: discrepancy %.4f (allowed %.4f), alpha = %.4f, connector time %.3f (allowed %s), reward change %.4f (allowed %.4f)'
              % (H, float(worst), float(reach * eps), float(alpha), float(connector), 3 * R + 3, float(abs(closed - block)), float(joins + scaling)))
        for name, ok in facts.items():
            if not ok:
                print('    violated: ' + name)
    return all(facts.values())


print('  tau = 1/100, delta = 10^-5, R = 2, lambda = 8/15, eps = %s = %.5f' % (EPS, float(EPS)))
print('A. Graph cycles')
CYCLES = [graph_cycle(F(0), 1), graph_cycle(F(6, 1000), 2), graph_cycle(F(0), 3)]
CYCLES.append([(1 - P, y, x) for P, x, y in CYCLES[1]])              # exchanged roles: drift in the other direction
check('four cycles of %d steps satisfy every edge condition' % len(CYCLES[0]),
      all(edge(i, j) for cyc in CYCLES for i, j in zip(cyc, cyc[1:] + cyc[:1])))
net = [sum(TAU * (i[1] - i[2] + j[1] - j[2]) / 2 for i, j in zip(cyc, cyc[1:] + cyc[:1])) for cyc in CYCLES]
check('they are not real cycles: the integral of x - y over one period is not zero although P returns',
      all(v != 0 for v in net), ', '.join('%+.4f' % float(v) for v in net))
print('B-E. Rebuilt cells')
good, used = True, []
for number, cyc in enumerate(CYCLES):
    for H, start in ((F(10), 0), (F(20), 123), (F(40), 400), (F(17, 2), 777)):
        good = rebuild(cyc, H, start, True, number in (1, 3)) and good
        used.append(rebuild.used)
check('16 rebuilt cells: discrepancy, slopes, strip, connectors and reward change are all within the stated bounds', good)
control('scaling without the factor that contains eps: the drifting cycle leaves the strip', rebuild,
        (CYCLES[1], F(40), 400, True), (CYCLES[1], F(40), 400, False))
most = [max(u[k] for u in used) for k in range(4)]
print('  part of each allowance used by the 16 cells, at most: discrepancy 1/%.1f, connectors 1/%.0f, scaling 1/%.0f; total reward change'
      ' 1/%.0f to 1/%.0f' % tuple(float(1 / u) for u in most + [min(u[3] for u in used)]))
print('  so their reward change says little about the two constants; the next block, a loop of the graph, is chosen to use them')
HEAVY = (F(1, 1000), F(1, 10 ** 8), F(100))                          # tau, delta, lambda
good = rebuild([(F(1), R, R)], F(40), 0, True, True, HEAVY)
heavy = rebuild.used
check('block x = y = R at the upper edge, lambda = 100, tau = 1/1000, delta = 10^-8, H = 40: all bounds hold', good,
      'used: connectors 1/%.2f, scaling 1/%.2f, both together 1/%.2f' % tuple(float(1 / u) for u in heavy[1:]))
within = lambda part, allowance: part <= allowance
control('discrepancy at most (H + 2R + 2) eps/3', within, (most[0], 1), (most[0], F(1, 3)))
control('connector term divided by six', within, (heavy[1], 1), (heavy[1], F(1, 6)))
control('scaling term divided by two', within, (heavy[2], 1), (heavy[2], F(1, 2)))

print('RESULT: ' + ('as stated' if not FAILS else 'FAILED'))
sys.exit(1 if FAILS else 0)
