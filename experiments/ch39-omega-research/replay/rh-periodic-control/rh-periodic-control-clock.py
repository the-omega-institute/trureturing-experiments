"""Exact physical clock recovered from a repeated control cycle: replay with rational intervals.

Setting.  Two routes, S and D, share the time interval [0, T].  Their speeds are V - p and V - q, with a common cap V and
deficits p, q >= 0 whose slopes are at most A.  The proper-time deficit rate is f(u) = 1 - sqrt(1 - u^2).  D has length v T
and S has length v T - Delta, so the progress difference, the integral of p - q, has to end at Delta exactly.  The clock
difference H, with H' = f(V - q) - f(V - p), has to end at zero exactly and has to stay within kappa v^2 h.
A unit-width control cell (x, y) is turned into deficits by
    p = Finv(w s x), q = Finv(w s y), time unit w/A, w = sqrt(2 A kappa' v h), F(z) = [f(V) - f(V - z)]/f'(V), Finv = F^(-1),
and is repeated.  Statement checked, for A = T = 1, h = Delta = v^3 (rho = 1), kappa = 16.49 and kappa' slightly below it:
there are an amplitude s <= 1 - sqrt(v) and a cap V for which every constraint holds exactly, the cells end before T/2, and
T(V - v)/v^2 < 1/(2A).  The cell is the shared-height cycle b = 541/1000, c = 47/500 with centring pulses.

What is computed (rational numbers and rational intervals, together with elementary estimates that are derived by hand and
marked BY HAND; standard library only):
 A. The inverse Finv: closed form, nonnegative expansion and its first three coefficients.
 B. The centred cell: feasibility and the exact integrals of the powers of x and y.
 C. For v = 10^-8, 10^-10, 10^-12: an interval that contains the cap V, a sign change of the progress difference minus Delta
    between two amplitudes, and every constraint.  The two route lengths are then computed once more from the closed form of
    the speeds with other quadrature rules.  That step uses neither the equation that defines V nor the coefficients of Finv,
    only the fact that these coefficients are not negative.
 D. The limits used in the text: net arc length of one cell, total duration, cap coefficient.
What stays a written argument: the geometry that turns these two speed profiles into routes on the waist, and the duration
T/2 + o(1) of the incoming leg.

Requires: Python 3, standard library only.
No files, no network, no subprocess.  Last line: RESULT.  Exit status 0 only if every check passes."""
import sys
from fractions import Fraction as F
from math import comb, isqrt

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


# ---------------------------------------------------------------------------------------------- A
print('A. The inverse of F, for f(u) = 1 - sqrt(1 - u^2), f\'(V) = V/g, g = sqrt(1 - V^2)')
print('  BY HAND: F(p) = z means sqrt(1 - (V-p)^2) = g + V z/g, so p = V - sqrt(1 - (g + V z/g)^2) = V[1 - sqrt(1 - zeta)],')
print('           zeta = 2z/V + z^2/(1 - V^2)')


def closed_form(V, g, sine, cosine):
    """a Pythagorean sample: V - p = sine, sqrt(1 - (V-p)^2) = cosine; every quantity is rational"""
    p = V - sine
    zz = (cosine - g) * g / V                                       # F(p) = [sqrt(1-(V-p)^2) - g]/(V/g)
    zeta = 2 * zz / V + zz * zz / (1 - V * V)
    return V * V + g * g == sine ** 2 + cosine ** 2 == 1 and (1 - p / V) ** 2 == 1 - zeta and p < V


check('closed form on the samples V = 3/5 and V = 8/17 with V - p = 5/13, 7/25',
      all(closed_form(V, g, sn, cs) for V, g in ((F(3, 5), F(4, 5)), (F(8, 17), F(15, 17)))
          for sn, cs in ((F(5, 13), F(12, 13)), (F(7, 25), F(24, 25)))))
CAT = [F(0)] + [F(comb(2 * j, j), 4 ** j * (2 * j - 1)) for j in range(1, 12)]     # 1 - sqrt(1-t) = sum CAT[j] t^j
sq = [F(1)] + [-v for v in CAT[1:]]
check('1 - sqrt(1 - t) = t/2 + t^2/8 + t^3/16 + 5t^4/128 + ... with positive coefficients (square of the series is 1 - t)',
      CAT[1:5] == [F(1, 2), F(1, 8), F(1, 16), F(5, 128)]
      and [sum(sq[i] * sq[n - i] for i in range(n + 1)) for n in range(12)] == [1, -1] + [0] * 10)
ORDER = 5                                                            # powers of zeta kept


def coefficients(V, U, W):
    """coefficients of z, z^2, ... in V * sum_{j<=ORDER} CAT[j] (2 U z + W z^2)^j, with U = 1/V and W = 1/(1-V^2)"""
    out = [F(0)] * (2 * ORDER + 1)
    for j in range(1, ORDER + 1):
        for i in range(j + 1):                                      # (2Uz)^(j-i) (W z^2)^i
            out[j + i] += CAT[j] * comb(j, i) * (2 * U) ** (j - i) * W ** i * (V if j - i == 0 else 1) \
                / (1 if j - i == 0 else U)
    return out


def exact_coefficients(V):
    return coefficients(V, 1 / V, 1 / (1 - V * V))


check('Finv(z) = z + z^2 f\'\'/(2f\') + O(z^3/v^2): coefficients 1, 1/(2V(1-V^2)), 1/(2V^2(1-V^2))',
      all(exact_coefficients(V)[1:4] == [1, 1 / (2 * V * (1 - V * V)), 1 / (2 * V * V * (1 - V * V))]
          for V in (F(1, 7), F(3, 5), F(1, 100))))

# ---------------------------------------------------------------------------------------------- B
print('B. The centred cell: y-only pulse of area 1/2, both up to c, n cycles, both down to 0, x-only pulse of area 1/2')
half = F(1, 2)
pulse = [(half, F(0), half), (half, half, half), (half, half, F(0))]
TOP = 2 * ORDER


def cell_parts(b, c):
    opening = [(t, F(0), F(0), u, v) for t, u, v in pulse] + [(c, F(0), c, F(0), c)]
    cycle = [(b - c, c, b, c, b), (F(1), b, b + 1, b, b), (F(1), b + 1, b, b, b), (b - c, b, c, b, c),
             (c, c, F(0), c, c), (1 / c - c, F(0), F(0), c, c), (c, F(0), c, c, c)]
    closing = [(c, c, F(0), c, F(0))] + [(t, u, v, F(0), F(0)) for t, u, v in pulse]
    return opening, cycle, closing


def walk(pieces, start, P):
    """final (x, y), final P and the range of P; raises if the path is not continuous, 1-Lipschitz and nonnegative"""
    x, y = start
    low = high = P
    for t, x0, x1, y0, y1 in pieces:
        assert t > 0 and (x0, y0) == (x, y) and min(x0, x1, y0, y1) >= 0 and abs(x1 - x0) <= t and abs(y1 - y0) <= t
        assert (x0 - y0) * (x1 - y1) >= 0                           # P is monotone on the piece
        P += t * (x0 - y0 + x1 - y1) / 2
        low, high, x, y = min(low, P), max(high, P), x1, y1
    return (x, y), P, low, high


def moments(pieces, which):
    """integrals of the powers 0, ..., TOP of x (which = 0) or y (which = 1), exact on linear pieces"""
    out = [F(0)] * (TOP + 1)
    for piece in pieces:
        t, u0, u1 = piece[0], piece[1 + 2 * which], piece[2 + 2 * which]
        for k in range(TOP + 1):
            out[k] += t * sum(u0 ** i * u1 ** (k - i) for i in range(k + 1)) / (k + 1)
    return out


class Cell:
    def __init__(self, b, c, n):
        op, cy, cl = cell_parts(b, c)
        at, P1, l1, h1 = walk(op, (F(0), F(0)), F(0))
        back, P2, l2, h2 = walk(cy, at, P1)
        end, P3, l3, h3 = walk(cl, back, P2)
        self.centred = P1 == P2 == -half and back == at and end == (0, 0) and P3 == 0
        self.inside = min(l1, l2, l3) >= -half and max(h1, h2, h3) <= half
        self.X, self.Y = [[u + n * v + w for u, v, w in zip(moments(op, k), moments(cy, k), moments(cl, k))] for k in (0, 1)]
        self.time, self.mass, self.gain = self.X[0], self.Y[1], self.X[2] - self.Y[2]
        self.peak = b + 1
        self.parts = [(op, 1), (cy, n), (cl, 1)]                    # linear pieces and how often each list is run


B0, C0, N0 = F(541, 1000), F(47, 500), 10 ** 5
cell = Cell(B0, C0, N0)
check('feasible: continuous, slopes at most one, nonnegative, P from 0 to 0 inside [-1/2, 1/2], integral of x = integral of y',
      cell.centred and cell.inside and cell.X[1] == cell.Y[1], 'n = %d cycles per cell, independent of v' % N0)

# ---------------------------------------------------------------------------------------------- C
print('C. Physical realisation; T = A = 1, h = Delta = v^3, w = omega v^2, kappa\' = omega^2/2')
OMEGA, KAPPA = F(57428, 10 ** 4), F(1649, 100)
print('  kappa = %s, omega = %s, kappa\' = %s' % (float(KAPPA), float(OMEGA), float(OMEGA ** 2 / 2)))


def integral_finv(V0, V1, z, mom):
    """bounds for the integral over one cell of Finv(z * y) for every cap V in [V0, V1]; mom are the moments of y"""
    lo = coefficients(V0, 1 / V1, 1 / (1 - V0 * V0))
    hi = coefficients(V1, 1 / V0, 1 / (1 - V1 * V1))
    lo[1] = hi[1] = F(1)                                            # the linear coefficient is exactly one
    zeta = 2 * z * cell.peak / V0 + (z * cell.peak) ** 2 / (1 - V1 * V1)
    assert zeta < F(1, 2)
    tail = V1 * CAT[ORDER + 1] * zeta ** (ORDER + 1) / (1 - zeta) * mom[0]
    return sum(lo[k] * z ** k * mom[k] for k in range(1, TOP + 1)), sum(hi[k] * z ** k * mom[k] for k in range(1, TOP + 1)) + tail


def cap(v, w, s, K, cl, which=1):
    """interval that contains every solution V in [v, v + v^2] of  V = v + (w/(A T)) K * integral of Finv(w s y).
    which = 0 puts x in place of y; that is wrong and serves as a control"""
    V0, V1 = v, v + v * v
    for step in range(4):
        lo, hi = integral_finv(V0, V1, w * s, (cl.X, cl.Y)[which])
        n0, n1 = v + w * K * lo, v + w * K * hi
        assert V0 <= n0 and n1 <= V1                                # the map sends the interval into itself: a solution exists
        V0, V1 = rounded(n0, v, False), rounded(n1, v, True)
    return V0, V1


def rounded(t, v, up):
    """outward rounding to a multiple of v * 10^-40, to keep the numbers short"""
    unit = v / 10 ** 40
    q = t / unit
    n = q.numerator // q.denominator
    return (n + (1 if up and n != q else 0)) * unit


def progress(V0, V1, w, s, K, cl):
    """interval for K times the integral of p - q over one cell"""
    lo = coefficients(V0, 1 / V1, 1 / (1 - V0 * V0))
    hi = coefficients(V1, 1 / V0, 1 / (1 - V1 * V1))
    z = w * s
    zeta = 2 * z * cl.peak / V0 + (z * cl.peak) ** 2 / (1 - V1 * V1)
    tail = V1 * CAT[ORDER + 1] * zeta ** (ORDER + 1) / (1 - zeta) * cl.time
    a = b = F(0)                                                    # the linear terms cancel: integral of x = integral of y
    for k in range(2, TOP + 1):
        d = cl.X[k] - cl.Y[k]
        a += min(lo[k] * d, hi[k] * d) * z ** k
        b += max(lo[k] * d, hi[k] * d) * z ** k
    return w * K * (a - tail), w * K * (b + tail)


# a second quadrature: weights at 0, 1/4, 1/2, 3/4, 1 for the mean of a function on [0, 1]
MILNE = (F(0), F(2, 3), F(-1, 3), F(2, 3), F(0))
SIMPSON = (F(1, 6), F(0), F(2, 3), F(0), F(1, 6))
UNIT = 10 ** 90


def rules_enclose(lower, upper):
    """lower rule <= 1/(m+1) <= upper rule on t^m for m < 12.  For m >= 5 this is clear for the two rules below: Simpson's rule
    gives at least 1/6 on t^m and Milne's rule at most (2/3)(3/4)^m"""
    rule = lambda weights, m: sum(a * F(i, 4) ** m for i, a in enumerate(weights))
    return all(rule(lower, m) <= F(1, m + 1) <= rule(upper, m) for m in range(12))


check('second quadrature: Milne\'s open rule <= 1/(m+1) <= Simpson\'s rule for t^m; m < 12 directly, m >= 5 from (2/3)(3/4)^m <= 1/(m+1) <= 1/6',
      rules_enclose(MILNE, SIMPSON) and F(2, 3) * F(3, 4) ** 5 <= F(1, 6) and F(3, 4) * F(7, 6) < 1)
control('the two rules exchanged', rules_enclose, (MILNE, SIMPSON), (SIMPSON, MILNE))


def root(q, up):
    """rational number within 10^-90 of sqrt(q), above it or not above it"""
    return F(isqrt(q.numerator * UNIT ** 2 // q.denominator) + (1 if up else 0), UNIT)


def speed(V0, V1, z):
    """bounds for V - Finv(z) = sqrt(1 - (g + V z/g)^2), g = sqrt(1 - V^2), for every V in [V0, V1]; no expansion"""
    g0, g1 = root(1 - V1 * V1, False), root(1 - V0 * V0, True)
    return root(1 - (g1 + V1 * z / g0) ** 2, False), root(1 - (g0 + V0 * z / g1) ** 2, True)


def route_length(V0, V1, w, s, K, cl, which):
    """bounds for the length over [0, 1] of the route with deficit Finv(w s u), u = x (which = 0) or y (which = 1), in K cells
    and speed V outside them.  Finv has a power series with nonnegative coefficients, so on a linear piece, read in the
    direction in which u grows, the deficit is a series in t with nonnegative coefficients: Milne's rule is below its mean
    and Simpson's rule above.  For the speed V - Finv the two change places."""
    lo = hi = F(0)
    for pieces, times in cl.parts:
        for piece in pieces:
            t, u0, u1 = piece[0], piece[1 + 2 * which], piece[2 + 2 * which]
            f = [speed(V0, V1, w * s * (u0 + F(i, 4) * (u1 - u0))) for i in range(5)]
            lo += times * t * sum(a * f[i][0] for i, a in enumerate(SIMPSON))
            hi += times * t * sum(a * f[i][1 if a > 0 else 0] for i, a in enumerate(MILNE))
    rest = 1 - w * K * cl.time
    return V0 * rest + w * K * lo, V1 * rest + w * K * hi


def realise(v, omega, kappa, cl, verbose=False, which=1):
    """True if an exact physical realisation with all constraints exists for this v; every inequality is rational"""
    r = F(isqrt(v.numerator), isqrt(v.denominator))
    assert r * r == v                                               # sqrt(v)
    h = delta = v ** 3
    w = omega * v * v                                               # w^2 = 2 A kappa' v h
    s1 = 1 - r
    s0 = 1 - 5 * r
    per_cell = s1 ** 2 * w ** 3 * cl.gain / (2 * v)                 # predicted net arc length of one cell
    q = delta / per_cell * (1 + r)                                  # a slight excess of cells
    K = q.numerator // q.denominator + 1
    V00, V01 = cap(v, w, s0, K, cl, which)
    V10, V11 = cap(v, w, s1, K, cl, which)
    Vlo, Vhi = min(V00, V10), max(V01, V11)
    d0, d1 = progress(V00, V01, w, s0, K, cl), progress(V10, V11, w, s1, K, cl)
    duration = w * K * cl.time
    D0, D1 = route_length(V00, V01, w, s0, K, cl, 1), route_length(V10, V11, w, s1, K, cl, 1)
    S0, S1 = route_length(V00, V01, w, s0, K, cl, 0), route_length(V10, V11, w, s1, K, cl, 0)
    # bounds that hold for every cap in [v, v + v^2], with z = w s x and z = w s y at most zmax
    top = v + v * v
    zmax = w * s1 * cl.peak
    pmax = zmax * (1 + 2 * zmax / v)                                # BY HAND: Finv(z) <= z + 2z^2/V when z/V <= 1/8, V^2 <= 1/2
    peak = V11 - speed(V10, V11, zmax)[0]                           # the largest deficit once more, from the closed form
    inside = w * w / 2 + 2 * w ** 3 / v * (cl.X[2] + cl.Y[2])       # BY HAND: partial integral of p - q is (w^2 s/A) P plus
    #                                                                 the integral of [Finv(z)-z] over x minus the one over y
    facts = {
        'the progress difference passes Delta between s0 and s1': d0[1] < delta < d1[0],
        'second quadrature: route D has length v T for both amplitudes, within Delta/10^6':
            all(lo <= v <= hi and hi - lo < delta / 10 ** 6 for lo, hi in (D0, D1)),
        'second quadrature: the length of route S passes v T - Delta between s0 and s1': S0[0] > v - delta > S1[1],
        'peak deficit bound applies: z/V <= 1/8, V^2 <= 1/2': zmax / v <= F(1, 8) and top ** 2 <= half,
        'closed form of the speeds: the largest deficit is within that bound': peak <= pmax,
        # BY HAND: the V-derivative of Finv(z) at fixed z is at most f''(V)(p + z)/f'(V - p) <= 2 f''(V) p/(V - p)
        'the cap equation is a contraction in V, so V is unique in [v, v + v^2] and continuous in s':
            duration * 2 * pmax / ((1 - top ** 2) ** 2 * (v - pmax)) < F(1, 100),
        # BY HAND: Finv' = f'(V)/f'(V - p) <= V/[(V - p)(1 - V^2)]
        'slopes of p and q are at most A': s1 * top / ((v - pmax) * (1 - top ** 2)) <= 1,
        'speeds stay positive and at most V': 0 < pmax < v,
        'net clock of one cell is exactly zero': cl.X[1] == cl.Y[1],
        'inner clock difference s f\'(V) w^2/(2A) <= kappa v^2 h':
            s1 * top * (1 + top ** 2) * w * w / 2 <= kappa * v ** 2 * h and (1 + top ** 2) ** 2 * (1 - top ** 2) >= 1,
        'progress increases from cell to cell': d0[0] > 0,
        'progress fluctuation inside a cell is at most w^2/A, below Delta/1000': inside <= w * w <= delta / 1000,
        'the cells end before T/2': duration < half,
        'T(V-v)/v^2 < 1/(2A)': Vhi - v < v * v / 2,
    }
    if verbose:
        for name, ok in facts.items():
            print('    %-5s %s' % ('ok' if ok else 'no', name))
        print('    cells K = %d, amplitude s in [1 - 5 sqrt v, 1 - sqrt v], (V-v)/v^2 in [%.9f, %.9f], duration %.9f'
              % (K, float((Vlo - v) / v ** 2), float((Vhi - v) / v ** 2), float(duration)))
        print('    progress/Delta - 1 at the two amplitudes: %+.3e, %+.3e' % (float(d0[1] / delta - 1), float(d1[0] / delta - 1)))
        print('    second quadrature: (v T - length of S)/Delta - 1 = %+.3e, %+.3e; the bounds for the length of D are %.1e Delta apart'
              % (float((v - S0[0]) / delta - 1), float((v - S1[1]) / delta - 1), float(max(D0[1] - D0[0], D1[1] - D1[0]) / delta)))
    realise.violated = [name for name, ok in facts.items() if not ok]
    return not realise.violated


for e in (8, 10, 12):
    print('  v = 10^-%d' % e)
    check('exact realisation with cap below v + v^2/2, v = 10^-%d' % e, realise(F(1, 10 ** e), OMEGA, KAPPA, cell, True))
V8 = F(1, 10 ** 8)
control('the same cell at kappa = 16.48 (omega = 5.741)', realise, (V8, OMEGA, KAPPA, cell), (V8, F(5741, 1000), F(1648, 100), cell))
check('omega = 5.741 is admissible there: omega^2/2 < 16.48', F(5741, 1000) ** 2 / 2 < F(1648, 100))
control('cells of 500 cycles only (centring cost not absorbed)', realise, (V8, OMEGA, KAPPA, cell), (V8, OMEGA, KAPPA, Cell(B0, C0, 500)))
control('the cap V taken from the equation with x in place of y', realise, (V8, OMEGA, KAPPA, cell), (V8, OMEGA, KAPPA, cell, False, 0))
check('with that wrong cap exactly the two route lengths fail; every other constraint still passes',
      len(realise.violated) == 2 and all(name.startswith('second quadrature') for name in realise.violated))


def clock_closes(use_inverse, v=V8):
    """total clock error of the repeated cells within the tolerance kappa v^2 h?  Without Finv, p = wsx and q = wsy.
    BY HAND: z^2/(2f') <= z - F(z) <= f''(V) z^2/(2f'), so the integral of F(p) - F(q) is at most
    -(ws)^2 [X2 - f''(V) Y2]/(2 f'(V)), and H = f'(V) times that integral."""
    if use_inverse:
        return cell.X[1] == cell.Y[1]
    w = OMEGA * v * v
    K = v ** 3 / (w ** 3 * cell.gain / (2 * v))
    f2 = 1 / (1 - (2 * v) ** 2) ** 2                                # above f''(V) for V <= 2v
    lost = (w * w * (cell.X[2] - f2 * cell.Y[2]) / 2) * w * K
    return lost <= KAPPA * v ** 5


control('deficits p = w s x, q = w s y used directly, without Finv: the clock no longer closes', clock_closes, (True,), (False,))

# ---------------------------------------------------------------------------------------------- D
print('D. Limits as v -> 0 (amplitude s = 1 - sqrt v)')
target_cap, target_time = 2 * cell.mass / (OMEGA * cell.gain), cell.time / (OMEGA ** 2 / 2 * cell.gain)
print('  predicted: cap coefficient 2 sqrt(rho/(2 A kappa\')) mu_c/e_c = %.9f, duration 1/(A kappa\' e_c) = %.9f'
      % (float(target_cap), float(target_time)))


def limits(target, verbose=False):
    for e in (6, 8, 10, 12, 14):
        v = F(1, 10 ** e)
        r = F(1, 10 ** (e // 2))
        w, s = OMEGA * v * v, 1 - r
        K = v ** 3 * 2 * v / (s * s * w ** 3 * cell.gain)           # real number of cells that supplies Delta to first order
        V0, V1 = cap(v, w, s, K, cell)
        lo, hi = progress(V0, V1, w, s, 1, cell)
        first = s * s * w ** 3 * cell.gain / (2 * v)
        if not (abs(lo / first - 1) < 60 * v and abs(hi / first - 1) < 60 * v):
            return False
        if not (abs((V0 - v) / v ** 2 - target / s) < 60 * v and abs((V1 - v) / v ** 2 - target / s) < 60 * v):
            return False
        if w * K * cell.time != target_time / s ** 2:
            return False
        if verbose and e in (6, 14):
            print('    v = 10^-%d: (net arc length of a cell)/(s^2 w^3 G/(2Av)) = 1 %+.4f v, s (V-v)/v^2 = predicted %+.4f v'
                  % (e, float((lo / first - 1) / v), float(((V0 - v) / v ** 2 * s - target) / v)))
    return True


check('net arc length (1 + O(v)) s^2 w^3 G/(2Av), cap coefficient and duration tend to the predicted values, v = 10^-6..10^-14',
      limits(target_cap, True))
control('cap coefficient larger by one part in ten thousand', limits, (target_cap,), (target_cap * F(10001, 10000),))
check('both predicted limits are below 1/2', target_cap < half and target_time < half)

print('RESULT: ' + ('as stated' if not FAILS else 'FAILED'))
sys.exit(1 if FAILS else 0)
