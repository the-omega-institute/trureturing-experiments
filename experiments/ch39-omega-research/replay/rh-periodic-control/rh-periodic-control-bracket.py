"""First bracket of the transition value of the periodic control problem: exact replay.

Setting.  x, y >= 0 are 1-Lipschitz on [0, l] and vanish at both ends, P' = x - y, P(0) = P(l) = 0 and |P| <= 1/2.
e = mean(x^2 - y^2), mu = mean(x), and M(e) is the least mass rate at gain rate e (closure of all such pairs).
With A = T = rho = 1 the transition value kappa_c is 2/e_c where M(e_c) = sqrt(e_c)/2.
Statements checked:
    e <= 1;   M(e) >= (4/3)e;   M(e) >= j(2j + 4/3)^2 with 3j^2 + (4/3)j = e;   M(e) = (4/3)e + (3/4)e^2 + O(e^3);
    A T kappa_c = (128/9) q + 9/4 + O(1/q) for q = A^2 rho T -> infinity;   16.05 < kappa_c < 16.49.

What is computed (rational numbers, rational functions, truncated power series; standard library only):
 A. Elementary cells and constants of the unit-width problem.
 B. The minimisation behind the lower bound, and its series.
 C. The clipped tent b = 1/3 with a flat return of height eta, and its series: equal to the lower bound through e^2.
 D. The large-parameter expansion of the transition.
 E. The strict inequality at 16.05, from the lower bound.
 F. The strict inequality at 16.49, from an explicit centred cell (b = 541/1000, c = 47/500) that is integrated piece
    by piece, with its opening and closing pulses and an idle stretch.
What stays a written argument: the gain bound e <= 2 sqrt(mu j) - (4/3)j - j^2 (superlevel truncation) used in B and E, and
the strip inequality for general functions.

Requires: Python 3, standard library only.
No files, no network, no subprocess.  Last line: RESULT.  Exit status 0 only if every check passes."""
import sys
from fractions import Fraction as F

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


# ------------------------------------------------------------------ rational functions in named variables
def padd(p, q, sign=1):
    r = dict(p)
    for k, v in q.items():
        w = r.get(k, 0) + sign * v
        if w:
            r[k] = w
        else:
            r.pop(k, None)
    return r


def pmul(p, q):
    r = {}
    for a, u in p.items():
        for b_, v in q.items():
            k = dict(a)
            for name, power in b_:
                k[name] = k.get(name, 0) + power
            k = tuple(sorted(k.items()))
            r[k] = r.get(k, 0) + u * v
    return {k: v for k, v in r.items() if v}


ONE = {(): F(1)}


class Q:
    """num/den with polynomial num, den; equality is decided by cross-multiplication"""

    def __init__(self, num, den=None):
        self.n, self.d = num, den or ONE

    @staticmethod
    def of(v):
        return v if isinstance(v, Q) else Q({(): F(v)} if v else {})

    def __add__(self, o):
        o = Q.of(o)
        if self.d == o.d:
            return Q(padd(self.n, o.n), self.d)
        return Q(padd(pmul(self.n, o.d), pmul(o.n, self.d)), pmul(self.d, o.d))

    def __neg__(self):
        return Q({k: -v for k, v in self.n.items()}, self.d)

    def __sub__(self, o):
        return self + (-Q.of(o))

    def __rsub__(self, o):
        return Q.of(o) - self

    def __mul__(self, o):
        o = Q.of(o)
        return Q(pmul(self.n, o.n), pmul(self.d, o.d))

    def __truediv__(self, o):
        o = Q.of(o)
        assert o.n
        return Q(pmul(self.n, o.d), pmul(self.d, o.n))

    def __rtruediv__(self, o):
        return Q.of(o) / self

    def __pow__(self, k):
        r = Q.of(1)
        for _ in range(k):
            r = r * self
        return r

    def __eq__(self, o):
        o = Q.of(o)
        return not padd(pmul(self.n, o.d), pmul(o.n, self.d), -1)

    __radd__, __rmul__, __hash__ = __add__, __mul__, None

    def poly(self, name):
        """coefficients (low to high) in `name` of a polynomial in that single variable"""
        assert set(self.d) == {()}
        out = {}
        for k, v in self.n.items():
            assert all(nm == name for nm, _ in k)
            out[sum(pw for _, pw in k)] = v / self.d[()]
        return [out.get(i, F(0)) for i in range(max(out, default=0) + 1)]

    def cancel(self, name):
        """divide numerator and denominator by the highest common power of the variable `name`"""
        k = min(dict(key).get(name, 0) for p in (self.n, self.d) for key in p)
        low = lambda p: {tuple((nm, q - k) if nm == name else (nm, q) for nm, q in key if nm != name or q > k): v
                         for key, v in p.items()}
        return Q(low(self.n), low(self.d))

    def at(self, **val):
        """value or partial substitution; values may be numbers or Q"""
        def ev(p):
            tot = Q.of(0)
            for k, v in p.items():
                term = Q.of(v)
                for nm, pw in k:
                    term = term * (Q.of(val[nm]) if nm in val else var(nm)) ** pw
                tot = tot + term
            return tot
        r = ev(self.n) / ev(self.d)
        if set(r.n) <= {()} and set(r.d) == {()}:
            return r.n.get((), F(0)) / r.d[()]
        return r

    def diff(self, name):
        def dp(p):
            r = {}
            for k, v in p.items():
                kd = dict(k)
                pw = kd.get(name, 0)
                if pw:
                    kd[name] = pw - 1
                    if not kd[name]:
                        del kd[name]
                    key = tuple(sorted(kd.items()))
                    r[key] = r.get(key, 0) + pw * v
            return r
        return Q(padd(pmul(dp(self.n), self.d), pmul(self.n, dp(self.d)), -1), pmul(self.d, self.d))


def var(name):
    return Q({((name, 1),): F(1)})

# ------------------------------------------------------------------ truncated power series, coefficients low to high
N = 6


def smul(p, q):
    return [sum((p[i] * q[n - i] for i in range(n + 1)), F(0)) for n in range(N)]


def sinv(p):
    out = [1 / p[0]]
    for n in range(1, N):
        out.append(-sum((p[i] * out[n - i] for i in range(1, n + 1)), F(0)) / p[0])
    return out


def compose(p, q):
    assert q[0] == 0
    out = [F(0)] * N
    for v in reversed(p):
        out = smul(out, q)
        out[0] += v
    return out


def revert(p):
    assert p[0] == 0 and p[1] != 0
    out = [F(0), 1 / p[1]] + [F(0)] * (N - 2)
    for n in range(2, N):
        out[n] = -compose(p, out)[n] / p[1]
    return out


def series(expr, name):
    def co(p):
        out = [F(0)] * N
        for k, v in p.items():
            pw = dict(k).get(name, 0)
            if pw < N:
                out[pw] += v
        return out
    return smul(co(expr.n), sinv(co(expr.d)))


# ------------------------------------------------------------------ piecewise linear cells
# a piece is (duration, x at start, x at end, y at start, y at end); entries are Fractions or rational functions
def integrals(pieces, zero):
    T = mx = my = g = zero
    for t, x0, x1, y0, y1 in pieces:
        T, mx, my = T + t, mx + t * (x0 + x1) / 2, my + t * (y0 + y1) / 2
        g = g + t * ((x0 * x0 + x0 * x1 + x1 * x1) - (y0 * y0 + y0 * y1 + y1 * y1)) / 3
    return T, mx, my, g


Z = Q.of(0)
b, c, h, e, z, a = map(var, ('b', 'c', 'h', 'e', 'z', 'a'))
tent = [(Q.of(1), b, b + 1, b, b), (Q.of(1), b + 1, b, b, b)]                # x makes a unit tent above y = b
rise, fall = [(b, Z, b, Z, b)], [(b, b, Z, b, Z)]                             # both together, from and to rest

# ---------------------------------------------------------------------------------------------- A
print('A. Elementary facts about the unit-width problem')
unit_return = [(Q.of(1), Z, Z, Z, Q.of(1)), (Q.of(1), Z, Z, Q.of(1), Z)]
T, mx, my, g = integrals(rise + tent + fall + unit_return, Z)
check('clipped tent plus unit return tent: gain 2b, duration 2b + 4, rate b/(b+2), mass (b+1)^2 for both deficits',
      g == 2 * b and T == 2 * b + 4 and g / T == b / (b + 2) and mx == my == (b + 1) ** 2)
check('b/(b+2) = 1 - 2/(b+2) tends to one', b / (b + 2) == 1 - 2 / (b + 2))
D = var('D')
check('a speed difference D reached and left with slope two sweeps D^2/4 on each side; D^2/2 <= 1 gives |x-y| <= sqrt 2',
      2 * (D * (D / 2) / 2) == D ** 2 / 2 and 2 * D ** 2 / 4 == D ** 2 / 2)
sample = [(F(1), F(0), F(1), F(0), F(1, 3)), (F(1, 2), F(1), F(1, 2), F(1, 3), F(2, 3)), (F(3, 4), F(1, 2), F(1, 4), F(2, 3), F(1, 2)),
          (F(1, 2), F(1, 4), F(0), F(1, 2), F(0))]


def by_parts(pieces):
    """gain against -integral of P (x+y)' with P(0) = 0, plus the boundary term P(x+y); exact on each quadratic piece of P"""
    P, tot = F(0), F(0)
    for t, x0, x1, y0, y1 in pieces:
        d0, d1 = x0 - y0, x1 - y1
        intP = t * P + t * t * (2 * d0 + d1) / 6
        tot -= intP * ((x1 + y1) - (x0 + y0)) / t
        P += t * (d0 + d1) / 2
    return tot


check('gain = -integral of P (x+y)\' on a sample cell with x + y = 0 at both ends, so |P| <= 1/2 and |(x+y)\'| <= 2 give e <= 1',
      by_parts(sample) == integrals(sample, F(0))[3])

a1, d1 = var('a1'), var('d1')
check('strip inequality behind M(e) >= (4/3)e: 3/4 (A + 2d + d^2) - (2A/3 + 2d) = (A - 1)/12 + (3/4)(d - 1/3)^2, A >= 1 per plateau',
      F(3, 4) * (a1 + 2 * d1 + d1 ** 2) - (F(2, 3) * a1 + 2 * d1) == (a1 - 1) / 12 + F(3, 4) * (d1 - F(1, 3)) ** 2)
j1 = var('j1')


def averaged(k):
    """the same after averaging: j = mean clipped area, d = mean level measure, and the squares sum to at least d^2/j"""
    return F(3, 4) * (j1 + 2 * d1 + d1 ** 2 / j1) - (F(2, 3) * j1 + 2 * d1) == (j1 - k * d1) ** 2 / (12 * j1)


check('the averaged form used in the text: (3/4)(j + 2d + d^2/j) - (2/3)j - 2d = (j - 3d)^2/(12j) >= 0', averaged(3))
control('the averaged form with (j - 2d)^2 in place of (j - 3d)^2', averaged, (3,), (2,))

# ---------------------------------------------------------------------------------------------- B
print('B. The finite-duration lower bound')
print('  given: e <= 2 sqrt(mu z) - (4/3)z - z^2 for some z > 0, that is mu >= (e + 4z/3 + z^2)^2/(4z)')


def minimum_is(k):
    """(e + 4z/3 + z^2)^2 - 4z a(2a + 4/3)^2 = (z-a)^2 (z^2 + (2a+8/3)z + (3a+4/3)^2) for e = 3a^2 + k a"""
    ee = 3 * a ** 2 + k * a
    return (ee + F(4, 3) * z + z ** 2) ** 2 - 4 * z * a * (2 * a + F(4, 3)) ** 2 \
        == (z - a) ** 2 * (z ** 2 + (2 * a + F(8, 3)) * z + (3 * a + F(4, 3)) ** 2)


check('with e = 3a^2 + (4/3)a the minimum over z > 0 is a(2a + 4/3)^2, taken only at z = a (complete square, positive cofactor)',
      minimum_is(F(4, 3)))
control('the same with e = 3a^2 + a', minimum_is, (F(4, 3),), (F(1),))
check('it improves (4/3)e: j(2j+4/3)^2 - (4/3)(3j^2 + (4/3)j) = 4j^3 + (4/3)j^2 > 0',
      a * (2 * a + F(4, 3)) ** 2 - F(4, 3) * (3 * a ** 2 + F(4, 3) * a) == 4 * a ** 3 + F(4, 3) * a ** 2)
j_of_e = revert([F(0), F(4, 3), F(3)] + [F(0)] * (N - 3))
lower = compose([F(0), F(16, 9), F(16, 3), F(4)] + [F(0)] * (N - 4), j_of_e)
check('j(2j+4/3)^2 = (16/9)j + (16/3)j^2 + 4j^3', a * (2 * a + F(4, 3)) ** 2 == F(16, 9) * a + F(16, 3) * a ** 2 + 4 * a ** 3)
check('series of the lower bound: (4/3)e + (3/4)e^2 + ...', lower[:3] == [F(0), F(4, 3), F(3, 4)], 'next coefficient %s' % lower[3])

# ---------------------------------------------------------------------------------------------- C
print('C. Clipped tent b = 1/3 with a flat-topped return of height h')
flat_return = [(h, Z, Z, Z, h), (1 / h - h, Z, Z, h, h), (h, Z, Z, h, Z)]
T, mx, my, g = integrals(rise + tent + fall + flat_return, Z)
T, mx, my, g = [v.at(b=F(1, 3)) for v in (T, mx, my, g)]
check('mass 16/9 for both deficits, gain 4/3 - h + h^3/3, duration 8/3 + 1/h + h',
      mx == my == F(16, 9) and g == F(4, 3) - h + h ** 3 / 3 and T == F(8, 3) + 1 / h + h)
rate_h, mass_h = series((g / T).cancel('h'), 'h'), series((mx / T).cancel('h'), 'h')
h_of_e = revert(rate_h)
check('h = 3e/4 + O(e^2) makes the gain rate equal to e', h_of_e[1] == F(3, 4), 'h = 3e/4 + (%s)e^2 + ...' % h_of_e[2])
upper = compose(mass_h, h_of_e)


def agree(second):
    return lower[:3] == upper[:3] == [F(0), F(4, 3), second]


check('series of this upper bound: (4/3)e + (3/4)e^2 + ..., the same through e^2', agree(F(3, 4)),
      'next coefficients: lower %s, upper %s' % (lower[3], upper[3]))
control('second coefficient 4/5', agree, (F(3, 4),), (F(4, 5),))
Ec, Mc = c * (c ** 2 - 3 * c + 4) / (3 - c), 4 * c * (2 - c) ** 2 / (3 * (3 - c) * (1 - c))
exact = compose(series(Mc, 'c'), revert(series(Ec, 'c')))
check('the closed form of the exact frontier has the same two coefficients and its third lies between the two bounds',
      exact[:3] == [F(0), F(4, 3), F(3, 4)] and lower[3] < exact[3] < upper[3], 'third coefficient %s' % exact[3])

# ---------------------------------------------------------------------------------------------- D
print('D. The transition for large q = A^2 rho T')
print('  equal caps: 4 q M(e)^2 = e, so 1/q = 4 M(e)^2/e, and A T kappa_c = 2/e')


def large(third):
    """coefficients (k1, k0, k_{-1}) of A T kappa_c = k1 q + k0 + k_{-1}/q + ... for M = 4e/3 + 3e^2/4 + third*e^3"""
    m1 = [F(4, 3), F(3, 4), third, F(0), F(0), F(0)]                # M/e
    inv_q = smul([F(0), F(4)] + [F(0)] * (N - 2), smul(m1, m1))     # 4 e (M/e)^2
    e_of = revert(inv_q)                                            # e as a series in 1/q
    return [2 * v for v in sinv(e_of[1:] + [F(0)])][:3]


k_exact = large(exact[3])


def leading(k1, k0):
    return all(large(F(t))[:2] == [k1, k0] for t in (0, 1, exact[3]))


check('A T kappa_c = (128/9) q + 9/4 + O(1/q), whatever the e^3 coefficient of M is', leading(F(128, 9), F(9, 4)),
      'with the exact frontier the next term is (%s)/q' % k_exact[2])
control('constant term 2', leading, (F(128, 9), F(9, 4)), (F(128, 9), F(2)))
A, T0, rho = var('A'), var('T'), var('rho')
check('divided by A T: 128 A rho/9 + 9/(4 A T)', (F(128, 9) * A ** 2 * rho * T0 + F(9, 4)) / (A * T0) == F(128, 9) * A * rho + F(9, 4) / (A * T0))


def kappa_enclosure(q, bits=220):
    """rational bounds for A T kappa_c from the exact transition equation 64 q c(2-c)^4 = 9(3-c)(1-c)^2(c^2-3c+4)"""
    f = lambda t: 64 * q * t * (2 - t) ** 4 - 9 * (3 - t) * (1 - t) ** 2 * (t * t - 3 * t + 4)
    lo, hi = F(0), F(1)
    for _ in range(bits):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
    k = lambda t: 2 * (3 - t) / (t * (t * t - 3 * t + 4))
    return k(hi), k(lo)


def remainder(k0):
    """q * (A T kappa_c - 128q/9 - k0) stays within 1/q of the predicted coefficient at q = 10, 10^2, 10^4, 10^6"""
    return all(abs(q * (v - F(128, 9) * q - k0) - k_exact[2]) < F(1, q)
               for q in (10, 10 ** 2, 10 ** 4, 10 ** 6) for v in kappa_enclosure(F(q)))


check('confirmed on the exact equation: q times the remainder tends to that coefficient at q = 10, 10^2, 10^4, 10^6', remainder(F(9, 4)))
control('the same with 11/5 in place of 9/4', remainder, (F(9, 4),), (F(11, 5),))

# ---------------------------------------------------------------------------------------------- E
print('E. 16.05 < kappa_c for A = T = rho = 1')


def lower_beats_cap(kappa):
    """a rational number below j(2j+4/3)^2 is still above sqrt(e)/2 at e = 2/kappa"""
    ee = 2 / kappa
    lo, hi = F(0), F(1)
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if 3 * mid * mid + F(4, 3) * mid < ee else (lo, mid)
    return (lo * (2 * lo + F(4, 3)) ** 2) ** 2 > ee / 4


check('at e = 2/16.05 = 40/321: M(e) >= j(2j+4/3)^2 > sqrt(e)/2', 2 / F(1605, 100) == F(40, 321) and lower_beats_cap(F(1605, 100)))
control('the same bound at 16.06', lower_beats_cap, (F(1605, 100),), (F(1606, 100),))

# ---------------------------------------------------------------------------------------------- F
print('F. kappa_c < 16.49 for A = T = rho = 1')
bb, cc = F(541, 1000), F(47, 500)


def shared_cycle(b_, c_):
    """from x = y = c on the lower edge: up to b together, unit tent on x, down to c together, then y = c until area one is returned"""
    return [(b_ - c_, c_, b_, c_, b_), (F(1), b_, b_ + 1, b_, b_), (F(1), b_ + 1, b_, b_, b_), (b_ - c_, b_, c_, b_, c_),
            (c_, c_, F(0), c_, c_), (1 / c_ - c_, F(0), F(0), c_, c_), (c_, F(0), c_, c_, c_)]


one = shared_cycle(bb, cc)
Lc, mc, myc, Gc = integrals(one, F(0))
check('cycle: masses (b+1)^2 = %s, gain 2b + 2/3 - c - c^3/3 = %s, duration 2(b+1) + 1/c - c = %s' % (mc, Gc, Lc),
      mc == myc == (bb + 1) ** 2 and Gc == 2 * bb + F(2, 3) - cc - cc ** 3 / 3 and Lc == 2 * (bb + 1) + 1 / cc - cc)
check('squared loss of the return is c + c^3/3', -integrals(one[4:], F(0))[3] == cc + cc ** 3 / 3)


def two_inequalities(kappa):
    ee = 2 / kappa
    return Gc / Lc > ee and 4 * ee * mc ** 2 < Gc ** 2


check('at e = 2/16.49 = 200/1649: G/L > e and 4 e m^2 < G^2', 2 / F(1649, 100) == F(200, 1649) and two_inequalities(F(1649, 100)))
control('the same cycle at 16.48', two_inequalities, (F(1649, 100),), (F(1648, 100),))

print('  an explicit centred cell: y-only pulse of area 1/2, both up to c, n cycles, both down to 0, x-only pulse of area 1/2, idle')
half = F(1, 2)
pulse = [(half, F(0), half), (half, half, half), (half, half, F(0))]         # height 1/2, flat top 1/2, area 1/2


def centred_cell(n, ee):
    opening = [(t, F(0), F(0), u, v) for t, u, v in pulse] + [(cc, F(0), cc, F(0), cc)]
    closing = [(cc, cc, F(0), cc, F(0))] + [(t, u, v, F(0), F(0)) for t, u, v in pulse]
    idle = n * Gc / ee - (n * Lc + 2 * cc + 3)
    return opening + one * n + closing + [(idle, F(0), F(0), F(0), F(0))]


def feasible(pieces):
    """nonnegative, continuous, slopes at most one, at rest at both ends, P from 0 to 0 inside [-1/2, 1/2]"""
    P, px, py = F(0), F(0), F(0)
    for t, x0, x1, y0, y1 in pieces:
        if t < 0 or (x0, y0) != (px, py) or min(x0, x1, y0, y1) < 0 or abs(x1 - x0) > t or abs(y1 - y0) > t:
            return False
        if (x0 - y0) * (x1 - y1) < 0:                                        # P would turn inside the piece
            return False
        P += t * (x0 - y0 + x1 - y1) / 2
        if abs(P) > half:
            return False
        px, py = x1, y1
    return (px, py, P) == (0, 0, 0)


def cell_wins(n, kappa):
    ee = 2 / kappa
    cell = centred_cell(n, ee)
    T, mx, my, g = integrals(cell, F(0))
    return feasible(cell) and g / T == ee and mx == my and 4 * (mx / T) ** 2 < ee


check('n = 1000 cycles: feasible, gain rate exactly 200/1649, and mass rate < sqrt(e)/2', cell_wins(1000, F(1649, 100)))
control('n = 200 cycles (the opening and closing cost is not yet absorbed)', cell_wins, (1000, F(1649, 100)), (200, F(1649, 100)))
print('  so M(e) > sqrt(e)/2 at 2/e = 16.05 and M(e) < sqrt(e)/2 at 2/e = 16.49; M(e)/sqrt(e) increases, hence the bracket')

print('RESULT: ' + ('as stated' if not FAILS else 'FAILED'))
sys.exit(1 if FAILS else 0)
