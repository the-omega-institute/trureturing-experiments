"""Second-reader check of the physical clock example (kappa = 16.49), written without the author's code.

The first version of the author's program expanded the inverse Finv in a power series and never evaluated the two route
lengths themselves: an altered copy whose cap equation used x in place of y (so that S, not D, had length vT) still printed
"as stated".  The archived version adds a quadrature of its own.  Here the two speed profiles are integrated in closed form
in ball arithmetic, the amplitude s and the cap V are solved for, and the lengths of both routes are then recomputed by an
unrelated Gauss-Legendre rule.  Requires: Python 3 and python-flint.

Setting: A = T = rho = 1, kappa = 16.49, h = Delta = v^3, w = omega v^2, kappa' = omega^2/2 < kappa,
    p = Finv(w s x), q = Finv(w s y),  F(z) = [f(V) - f(V-z)]/f'(V),  f(u) = 1 - sqrt(1-u^2).
Last line: RESULT."""
import random
import sys
from fractions import Fraction as Q

from flint import arb, ctx, fmpq


def stopped(kind, value, trace):
    """an exception also ends with the failure line; the interpreter then exits with status 1"""
    sys.__excepthook__(kind, value, trace)
    print('RESULT: FAILED')


sys.excepthook = stopped

ctx.prec = 640
FAILS = []


def check(name, ok, detail=''):
    print(('  ok    ' if ok else '  FAIL  ') + name + (('  [' + detail + ']') if detail else ''))
    if not ok:
        FAILS.append(name)


def B(q):
    q = Q(q)
    return arb(fmpq(q.numerator, q.denominator))


# ------------------------------------------------------------------ the cell, pieces (duration, x0, x1, y0, y1)
H = Q(1, 2)
b, c = Q(541, 1000), Q(47, 500)
PULSE = [(H, 0, H), (H, H, H), (H, H, 0)]
OPEN = [(t, Q(0), Q(0), Q(u), Q(v)) for t, u, v in PULSE] + [(c, Q(0), c, Q(0), c)]
CYCLE = [(b - c, c, b, c, b), (Q(1), b, b + 1, b, b), (Q(1), b + 1, b, b, b), (b - c, b, c, b, c),
         (c, c, Q(0), c, c), (1 / c - c, Q(0), Q(0), c, c), (c, Q(0), c, c, c)]
CLOSE = [(c, c, Q(0), c, Q(0))] + [(t, Q(u), Q(v), Q(0), Q(0)) for t, u, v in PULSE]


def follow(pieces, P, x, y):
    """end state and the extreme values of P (inner extrema of the parabola included); None if a constraint fails"""
    lo = hi = P
    for t, x0, x1, y0, y1 in pieces:
        if (x0, y0) != (x, y) or min(x0, x1, y0, y1) < 0 or abs(x1 - x0) > t or abs(y1 - y0) > t:
            return None
        d0, d1 = x0 - y0, x1 - y1
        if d0 * d1 < 0:
            u = d0 * t / (d0 - d1)
            inner = P + d0 * u + (d1 - d0) * u * u / (2 * t)
            lo, hi = min(lo, inner), max(hi, inner)
        P += t * (d0 + d1) / 2
        lo, hi, x, y = min(lo, P), max(hi, P), x1, y1
    return P, x, y, lo, hi


class Cell:
    def __init__(self, n):
        self.parts = ((OPEN, 1), (CYCLE, n), (CLOSE, 1))
        a = follow(OPEN, Q(0), Q(0), Q(0))
        m = follow(CYCLE, *a[:3])
        z = follow(CLOSE, *m[:3])
        self.ok = m[:3] == a[:3] and z[:3] == (0, 0, 0) and min(a[3], m[3], z[3]) == -H and max(a[4], m[4], z[4]) == H
        self.time = self.total(lambda p: p[0])
        self.mx = self.total(lambda p: p[0] * (p[1] + p[2]) / 2)
        self.my = self.total(lambda p: p[0] * (p[3] + p[4]) / 2)
        sq = lambda t, u, v: t * (u * u + u * v + v * v) / 3
        self.gain = self.total(lambda p: sq(p[0], p[1], p[2]) - sq(p[0], p[3], p[4]))
        cu = lambda t, u, v: t * (u ** 3 + u * u * v + u * v * v + v ** 3) / 4
        self.cube = self.total(lambda p: cu(p[0], p[1], p[2]) - cu(p[0], p[3], p[4]))
        self.peak = max(max(p[1:]) for part, _ in self.parts for p in part)

    def total(self, f):
        return sum(k * sum(f(p) for p in part) for part, k in self.parts)

    def integral(self, which, phi_piece):
        """sum over the pieces of phi_piece(duration, u0, u1), u = x (which = 0) or y (which = 1)"""
        tot = arb(0)
        for part, k in self.parts:
            for p in part:
                tot += k * phi_piece(p[0], p[1 + 2 * which], p[2 + 2 * which])
        return tot


# ------------------------------------------------------------------ the physical functions, closed forms
def f(u):
    return 1 - (1 - u * u).sqrt()


def fp(u):
    return u / (1 - u * u).sqrt()


def Finv(z, V):
    """V - p is the speed whose f-value is f(V) - f'(V) z"""
    g = (1 - V * V).sqrt()
    u = g + V * z / g
    return V - (1 - u * u).sqrt()


def Phi_difference(z0, z1, V):
    """integral of Finv from z0 to z1 through the antiderivative (u sqrt(1-u^2) + asin u)/2"""
    g = (1 - V * V).sqrt()
    S = lambda u: (u * (1 - u * u).sqrt() + u.asin()) / 2
    return V * (z1 - z0) - g / V * (S(g + V * z1 / g) - S(g + V * z0 / g))


def closed(V, zs):
    def one(t, u0, u1):
        if u0 == u1:
            return B(t) * Finv(zs * B(u0), V)
        return B(t) * Phi_difference(zs * B(u0), zs * B(u1), V) / (zs * B(u1 - u0))
    return one


# ten-point Gauss-Legendre rule on [0,1], nodes and weights computed here in balls from the Legendre polynomial
def legendre(n, t):
    p0, p1 = arb(1), t
    for k in range(1, n):
        p0, p1 = p1, ((2 * k + 1) * t * p1 - k * p0) / (k + 1)
    return p1, n * (t * p1 - p0) / (t * t - 1)


def gauss(n):
    out = []
    for i in range(1, n + 1):
        t = arb((Q(4 * i - 1, 4 * n + 2)).numerator) / (Q(4 * i - 1, 4 * n + 2)).denominator
        t = arb((t * arb.pi()).cos().mid())
        for _ in range(12):
            val, der = legendre(n, t)
            t = arb((t - val / der).mid())
        _, der = legendre(n, t)
        out.append(((1 + t) / 2, 1 / ((1 - t * t) * der * der)))
    return out


GAUSS = gauss(10)


def quadrature(V, zs):
    def one(t, u0, u1):
        tot = arb(0)
        for node, weight in GAUSS:
            tot += weight * Finv(zs * (B(u0) + node * B(u1 - u0)), V)
        return B(t) * tot
    return one


check('the ten-point rule integrates 1, t, ..., t^19 on [0,1] to 10^-60',
      all(abs(sum((w_ * n_ ** k for n_, w_ in GAUSS), arb(0)) - arb(1) / (k + 1)) < arb(10) ** -60 for k in range(20)))


# ------------------------------------------------------------------ solve for the cap and for the amplitude
def solve_cap(v, w, s, K, cell, which=1):
    """ball around the solution V of V = v + w K * integral over one cell of Finv(w s y).
    The map has V-derivative below 1/100 on [v, v+v^2] (checked in `realise`), so the solution is within |map(m)-m|/0.99 of m."""
    step = lambda U: v + w * K * cell.integral(which, closed(U, w * s))
    V = v
    for _ in range(40):
        V = arb(step(V).mid())
    assert abs(step(V) - V) < arb(10) ** -122 and v <= V and V < v + v * v, 'the iteration has not settled'
    return arb(V, arb(10) ** -120)


def net(v, w, s, K, cell, which=1):
    V = solve_cap(v, w, s, K, cell, which)
    return V, w * K * (cell.integral(0, closed(V, w * s)) - cell.integral(1, closed(V, w * s)))


def realise(e, omega, kappa, cell, which=1, amplitude=None, verbose=False):
    v = arb(10) ** -e
    root = arb(10) ** -(e // 2)
    delta = v ** 3
    w = B(omega) * v * v
    if not B(omega) ** 2 / 2 < B(kappa):
        return False
    # my own choice of the number of cells: aim at the amplitude 1 - 2 sqrt v, then solve for the amplitude
    aim = 1 - 2 * root
    V, one = net(v, w, aim, 1, cell, which)
    for _ in range(6):                                                    # the cap depends on K, K on the cap
        K = int(arb((delta / one).mid()).floor().unique_fmpz())
        V = solve_cap(v, w, aim, K, cell, which)
        one = w * (cell.integral(0, closed(V, w * aim)) - cell.integral(1, closed(V, w * aim)))
    lo, hi = 1 - 3 * root, 1 - root
    if amplitude is None:
        a, z = net(v, w, lo, K, cell, which)[1], net(v, w, hi, K, cell, which)[1]
        if not (a < delta and z > delta):
            return False
        # secant steps, then a certified sign change around the root
        s0, s1, g0, g1 = lo, hi, a - delta, z - delta
        for _ in range(9):
            s2 = arb((s1 - g1 * (s1 - s0) / (g1 - g0)).mid())
            g2 = net(v, w, s2, K, cell, which)[1] - delta
            if not abs(g2) > arb(10) ** -95 * delta:
                s1, g1 = s2, g2
                break
            s0, g0, s1, g1 = s1, g1, s2, g2
        width = arb(10) ** -40
        left, right = net(v, w, s1 - width, K, cell, which)[1], net(v, w, s1 + width, K, cell, which)[1]
        crossing = left < delta and right > delta
        s = s1
    else:
        s, crossing = amplitude, True
    V, gained = net(v, w, s, K, cell, which)
    zs = w * s
    pmax = Finv(zs * B(cell.peak), V)
    # lengths of the two routes over [0, 1], by the unrelated quadrature rule
    LD = V - w * K * cell.integral(1, quadrature(V, zs))
    LS = V - w * K * cell.integral(0, quadrature(V, zs))
    coefficient = (V - v) / v ** 2
    duration = w * K * B(cell.time)
    rng = random.Random(230)
    identity = True                                                       # H' = f(V-q) - f(V-p) = f'(V) w s (x-y)
    for part, _ in cell.parts:
        for t, x0, x1, y0, y1 in part:
            r = Q(rng.randint(1, 99), 100)
            x, y = B(x0 + r * (x1 - x0)), B(y0 + r * (y1 - y0))
            direct = f(V - Finv(zs * y, V)) - f(V - Finv(zs * x, V))
            identity = identity and abs(direct - fp(V) * zs * (x - y)) < arb(10) ** -90
    # derivative of Finv(z; V) in V, bounded on z <= w (b+1), v <= V <= v + v^2: |f''(V) z - f'(V) + f'(V-p)|/f'(V-p)
    top = v + v * v
    second = 1 / (1 - top * top) ** 2                                     # f''(u) = (1-u^2)^(-3/2)
    slope_V = w * K * B(cell.time) * second * (w * B(cell.peak) + 2 * pmax) / fp(v - 2 * pmax)
    facts = {
        'cell feasible, equal masses': cell.ok and cell.mx == cell.my,
        'progress difference crosses Delta at the amplitude found': bool(crossing),
        'length of D is v T (quadrature)': bool(abs(LD - v) < arb(10) ** -60),
        'length of S is v T - Delta (quadrature)': bool(abs(LS - (v - delta)) < arb(10) ** -60),
        'clock rate identity at sampled points': identity,
        'clock stays within kappa v^2 h': bool(fp(V) * w * w * s / 2 <= B(kappa) * v ** 2 * delta),
        'slopes of p and q at most A': bool(s * fp(V) / fp(V - pmax) <= 1),
        'speeds positive': bool(pmax < V),
        'all cells before T/2': bool(duration < arb(1) / 2),
        'T(V-v)/v^2 < 1/2': bool(coefficient < arb(1) / 2),
        'V-derivative of the cap map below 1/100 (unique, continuous V)': bool(slope_V < arb(1) / 100),
    }
    if verbose:
        print('    v = 10^-%d: K = %d cells of %d cycles, 1 - s = %.9f sqrt(v), (V-v)/v^2 = %.12f, duration = %.12f'
              % (e, K, cell.parts[1][1], float(((1 - s) / root).mid()), float(coefficient.mid()), float(duration.mid())))
        print('      net arc length of a cell/(s^2 w^3 G/(2v)) - 1 = %.6f v;  max|H|/(kappa v^2 h) = %.9f;  largest slope %.12f'
              % (float(((gained / K / (s ** 2 * w ** 3 * B(cell.gain) / (2 * v)) - 1) / v).mid()),
                 float((fp(V) * w * w * s / 2 / (B(kappa) * v ** 2 * delta)).mid()), float((s * fp(V) / fp(V - pmax)).mid())))
        for name, ok in facts.items():
            if not ok:
                print('      no: ' + name)
    # third-order term: with Finv(z) = z + z^2/(2V(1-V^2)) + z^3/(2V^2(1-V^2)) + ... the relative correction of the net arc length is
    # [omega s cube/gain - (V-v)/v^2] v + O(v^2)
    realise.arc = ((gained / K / (s ** 2 * w ** 3 * B(cell.gain) / (2 * v)) - 1) / v,
                   B(omega) * s * B(cell.cube) / B(cell.gain) - coefficient)
    realise.facts = facts
    return all(facts.values())


OMEGA, KAPPA = Q(57428, 10 ** 4), Q(1649, 100)
CELL = Cell(10 ** 5)
print('kappa = 16.49, omega = 5.7428, kappa\' = %s' % float(OMEGA ** 2 / 2))
arcs = []
for e in (8, 10, 12):
    check('v = 10^-%d: two speed profiles with exact lengths, zero net clock and T(V-v)/v^2 < 1/2 exist' % e, realise(e, OMEGA, KAPPA, CELL, verbose=True))
    arcs.append(realise.arc)
lim_cap, lim_time = 2 * CELL.mx / (OMEGA * CELL.gain), CELL.time / (OMEGA ** 2 / 2 * CELL.gain)
check('limits as v -> 0: cap coefficient 0.499890251, duration 0.499486393',
      abs(lim_cap - Q(499890251, 10 ** 9)) < Q(1, 10 ** 9) and abs(lim_time - Q(499486393, 10 ** 9)) < Q(1, 10 ** 9),
      '%.12f, %.12f' % (float(lim_cap), float(lim_time)))

print('the floating numbers quoted in section 3 of the archive note, from the exact third moments of the cell')
check('net arc length of a cell = first term times 1 + [omega s cube/gain - (V-v)/v^2] v + O(v^2), limit 8.0087',
      all(bool(abs(got - want) < arb(10) ** -5) for got, want in arcs) and abs(OMEGA * CELL.cube / CELL.gain - lim_cap - Q(80087, 10 ** 4)) < Q(1, 10 ** 4),
      'limit %.6f' % float(OMEGA * CELL.cube / CELL.gain - lim_cap))
swap = 2 * OMEGA * CELL.cube / CELL.gain
check('replacing p, q by F(p), F(q) changes the gain by (2 omega cube/gain) v^5 (1 + o(1)): 17.0', abs(swap - 17) < Q(5, 100), 'constant %.6f' % float(swap))

print('controls: each altered statement has to be rejected')
r1 = realise(8, Q(5741, 1000), Q(1648, 100), CELL)
check('kappa = 16.48 with omega = 5.741: rejected because the cap coefficient exceeds 1/2',
      not r1 and [k for k, ok in realise.facts.items() if not ok] == ['T(V-v)/v^2 < 1/2'])
r2 = realise(8, OMEGA, KAPPA, CELL, which=0)
check('cap equation written with x in place of y (the alteration that the first version of the author\'s program did not notice): rejected by the length of D',
      not r2 and 'length of D is v T (quadrature)' in [k for k, ok in realise.facts.items() if not ok],
      ', '.join(k for k, ok in realise.facts.items() if not ok))
r3 = realise(8, OMEGA, KAPPA, CELL, amplitude=arb(1))
check('amplitude s = 1: rejected by the slope limit', not r3 and not realise.facts['slopes of p and q at most A'])
check('the arc-length formula without the term (V-v)/v^2 is rejected', not any(bool(abs(got - want - lim) < arb(10) ** -5)
      for (got, want), lim in zip(arcs, [B(lim_cap)] * 3)))
r4 = realise(8, OMEGA, KAPPA, Cell(500))
check('cells of 500 cycles: rejected', not r4, ', '.join(k for k, ok in realise.facts.items() if not ok))

print('RESULT: ' + ('as stated' if not FAILS else 'FAILED'))
sys.exit(1 if FAILS else 0)
