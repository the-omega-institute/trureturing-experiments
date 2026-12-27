"""The periodic frontier near unit gain, and the transition for a small parameter: exact replay.

Setting.  M(e) is the least mass rate of the unit-width periodic control problem at gain rate e.  On the exact frontier
    e = c(c^2 - 3c + 4)/(3 - c),   M = 4c(2-c)^2/[3(3-c)(1-c)],   0 < c < 1.
Statements checked, with d = 1 - e:
    2/(3d) - 2d/3 < M(e) < 2/(3d) - d/2 for 0 < e < 1,   M(e) = 2/(3d) - d/2 - d^2/3 + O(d^3) as e -> 1,
and, with r = A^2 rho T and kappa_c the clock budget at which the two cap coefficients agree,
    A T kappa_c = 2 + (8/3) r^(1/2) + (16/3) r + (80/9) r^(3/2) + O(r^2) as r -> 0.

What is computed (rational functions, truncated power series and rational bisection; standard library only):
 A. The substitution z = 1 - c, the closed form of the ratio [2/(3d) - M]/d and the signs of the two numerators.
 B. The power series of M in d.
 C. The power series of A T kappa_c in r^(1/2), by inverting x = d - d^2/2 + (5/8)d^3 + ...
 D. The remainder at sample values of r, from rational enclosures of the root of the exact transition equation, and a
    comparison with the expansion for large r: which of the two sums is closer changes several times with r.

Requires: Python 3, standard library only.
No files, no network, no subprocess.  Last line: RESULT.  Exit status 0 only if every check passes."""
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
N = 9


def smul(p, q):
    return [sum((p[i] * q[n - i] for i in range(n + 1)), F(0)) for n in range(N)]


def sinv(p):
    out = [1 / p[0]]
    for n in range(1, N):
        out.append(-sum((p[i] * out[n - i] for i in range(1, n + 1)), F(0)) / p[0])
    return out


def ssqrt(p):
    """square root of a series with constant term 1"""
    assert p[0] == 1
    out = [F(1)]
    for n in range(1, N):
        out.append((p[n] - sum((out[i] * out[n - i] for i in range(1, n)), F(0))) / 2)
    return out


def compose(p, q):
    """p(q(t)) for q without constant term"""
    assert q[0] == 0
    out = [F(0)] * N
    for v in reversed(p):
        out = smul(out, q)
        out[0] += v
    return out


def revert(p):
    """inverse series of p = p1 t + ..., p1 != 0"""
    assert p[0] == 0 and p[1] != 0
    out = [F(0), 1 / p[1]] + [F(0)] * (N - 2)
    for n in range(2, N):
        out[n] = -compose(p, out)[n] / p[1]
    return out


def series(expr, name):
    """expansion at 0 of a rational function in `name` whose denominator does not vanish there"""
    def co(p):
        out = [F(0)] * N
        for k, v in p.items():
            pw = dict(k).get(name, 0)
            if pw < N:
                out[pw] += v
        return out
    return smul(co(expr.n), sinv(co(expr.d)))


T1 = [F(0), F(1)] + [F(0)] * (N - 2)
c, z = var('c'), var('z')
E = c * (c ** 2 - 3 * c + 4) / (3 - c)
M = 4 * c * (2 - c) ** 2 / (3 * (3 - c) * (1 - c))
Ez, Mz = E.at(c=1 - z), M.at(c=1 - z)
d = 1 - Ez

# ---------------------------------------------------------------------------------------------- A
print('A. Two-sided bounds, z = 1 - c')
check('d = 1 - e = z(2 + z^2)/(2 + z)', d == z * (2 + z ** 2) / (2 + z))
ratio = ((2 / (3 * d) - Mz) / d).cancel('z')


def ratio_is(k):
    return ratio == 4 * (k + z + z ** 2 + z ** 3) / (3 * (2 + z ** 2) ** 2)


check('[2/(3d) - M]/d = 4(3/2 + z + z^2 + z^3)/[3(2 + z^2)^2]', ratio_is(F(3, 2)))
control('the same with 4/3 in place of 3/2', ratio_is, (F(3, 2),), (F(4, 3),))
den = 6 * (2 + z ** 2) ** 2
check('excess over 1/2: numerator z(8 - 4z + 8z^2 - 3z^3) over the positive 6(2 + z^2)^2',
      (ratio - F(1, 2)) * den == z * (8 - 4 * z + 8 * z ** 2 - 3 * z ** 3))
check('8 - 4z + 8z^2 - 3z^3 = 4 + 4(1-z) + 5z^2 + 3z^2(1-z) >= 4 on [0,1]',
      8 - 4 * z + 8 * z ** 2 - 3 * z ** 3 == 4 + 4 * (1 - z) + 5 * z ** 2 + 3 * z ** 2 * (1 - z))
check('deficit from 2/3: numerator 2(1-z)^2(1+z^2) over the positive 3(2 + z^2)^2',
      (F(2, 3) - ratio) * 3 * (2 + z ** 2) ** 2 == 2 * (1 - z) ** 2 * (1 + z ** 2))
check('hence 2/(3d) - 2d/3 < M < 2/(3d) - d/2 for 0 < e < 1; the ratio is 1/2 at z = 0 and 2/3 at z = 1',
      ratio.at(z=F(0)) == F(1, 2) and ratio.at(z=F(1)) == F(2, 3))


def bounds_hold(lo, hi):
    """lo < ratio < hi at the sample points c = i/200, by direct substitution into e and M"""
    for i in range(1, 200):
        e, mu = E.at(c=F(i, 200)), M.at(c=F(i, 200))
        if not 2 / (3 * (1 - e)) - hi * (1 - e) < mu < 2 / (3 * (1 - e)) - lo * (1 - e):
            return False
    return True


check('direct substitution at c = 1/200, ..., 199/200 confirms both strict bounds', bounds_hold(F(1, 2), F(2, 3)))
control('lower constant 1/2 raised to 51/100 (the constant is attained in the limit e -> 1)', bounds_hold,
        (F(1, 2), F(2, 3)), (F(51, 100), F(2, 3)))
control('upper constant 2/3 lowered to 33/50 (the constant is attained in the limit e -> 0)', bounds_hold,
        (F(1, 2), F(2, 3)), (F(1, 2), F(33, 50)))

# ---------------------------------------------------------------------------------------------- B
print('B. Expansion of M at unit gain')
d_of_z = series(d, 'z')
z_of_d = revert(d_of_z)
check('z = d + d^2/2 + O(d^3), so z = d + O(d^2)', z_of_d[1:3] == [F(1), F(1, 2)])
ratio_d = compose(series(ratio, 'z'), z_of_d)
check('ratio = 1/2 + d/3 + O(d^2)', ratio_d[:2] == [F(1, 2), F(1, 3)], 'next coefficient %s' % ratio_d[2])


def m_series(a, b):
    """M = 2/(3d) - a d - b d^2 + O(d^3): the remainder divided by d^3 tends to -ratio_d[2]"""
    k = F(1, 10 ** 6)                                               # z = 10^-6
    e, mu = E.at(c=1 - k), M.at(c=1 - k)
    dd = 1 - e
    rest = (mu - (2 / (3 * dd) - a * dd - b * dd ** 2)) / dd ** 3
    return abs(rest + ratio_d[2]) < F(1, 1000)


check('M = 2/(3d) - d/2 - d^2/3 + O(d^3), confirmed at c = 1 - 10^-6: remainder/d^3 is within 1/1000 of %s' % (-ratio_d[2]),
      m_series(F(1, 2), F(1, 3)))
control('d^2 coefficient 1/4 in place of 1/3', m_series, (F(1, 2), F(1, 3)), (F(1, 2), F(1, 4)))

# ---------------------------------------------------------------------------------------------- C
print('C. Expansion of the transition for small r = A^2 rho T')
print('  equal caps: 1/(2A) = sqrt(rho T) M/sqrt(e), that is sqrt(r) = sqrt(e)/(2M); x = (4/3) sqrt(r) = 2 sqrt(e)/(3M)')
x2_over_z2 = series((4 * Ez / (9 * Mz ** 2 * z ** 2)).cancel('z'), 'z')     # (x/z)^2, constant term 1
x_of_z = smul(T1, ssqrt(x2_over_z2))
x_of_d = compose(x_of_z, z_of_d)
check('x = d - d^2/2 + (5/8)d^3 + O(d^4)', x_of_d[:4] == [F(0), F(1), F(-1, 2), F(5, 8)])
d_of_x = revert(x_of_d)
check('d = x + x^2/2 - x^3/8 + O(x^4)', d_of_x[:4] == [F(0), F(1), F(1, 2), F(-1, 8)])
one_minus_d = [F(1)] + [-v for v in d_of_x[1:]]
kap_x = [2 * v for v in sinv(one_minus_d)]                          # A T kappa_c = 2/e = 2/(1-d)
kap = [v * F(4, 3) ** i for i, v in enumerate(kap_x)]               # in powers of sqrt(r)


def kappa_coeffs(k1, k2, k3):
    return kap[:4] == [F(2), k1, k2, k3]


PAGE = (F(8, 3), F(16, 3), F(80, 9))
check('A T kappa_c = 2 + (8/3) r^(1/2) + (16/3) r + (80/9) r^(3/2) + O(r^2)', kappa_coeffs(*PAGE),
      'next coefficients %s r^2, %s r^(5/2)' % (kap[4], kap[5]))
control('last coefficient 79/9', kappa_coeffs, PAGE, (F(8, 3), F(16, 3), F(79, 9)))

# ---------------------------------------------------------------------------------------------- D
print('D. The exact transition equation 64 r c(2-c)^4 = 9(3-c)(1-c)^2(c^2-3c+4) at sample parameters')


def kappa_enclosure(r, bits=200):
    """rational bounds for A T kappa_c = 2/e(c); the left side minus the right side increases from negative to positive"""
    f = lambda t: 64 * r * t * (2 - t) ** 4 - 9 * (3 - t) * (1 - t) ** 2 * (t * t - 3 * t + 4)
    lo, hi = F(0), F(1)
    assert f(lo) < 0 < f(hi)
    for _ in range(bits):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
    k = lambda t: 2 * (3 - t) / (t * (t * t - 3 * t + 4))
    return k(hi), k(lo)


def small_remainder_ok(c3):
    """|remainder/r^2 - next coefficient| <= 40 sqrt(r) at sqrt(r) = 10^-2, ..., 10^-6"""
    for k in range(2, 7):
        q = F(1, 10 ** k)
        lo, hi = kappa_enclosure(q * q)
        head = 2 + PAGE[0] * q + PAGE[1] * q ** 2 + c3 * q ** 3
        if not all(abs((v - head) / q ** 4 - kap[4]) <= 40 * q for v in (lo, hi)):
            return False
    return True


check('remainder/r^2 is within 40 r^(1/2) of %s for r^(1/2) = 10^-2, ..., 10^-6' % kap[4], small_remainder_ok(F(80, 9)))
control('the same with 79/9 as the coefficient of r^(3/2)', small_remainder_ok, (F(80, 9),), (F(79, 9),))
print('  range of use: A T kappa_c, the four-term small-r sum, and 128r/9 + 9/4 for large r')


def errors(r):
    """bounds for A T kappa_c, for the error of the small-r sum and for the error of the large-r sum"""
    n = isqrt(r.numerator * 10 ** 80 // r.denominator)
    q0 = F(n, 10 ** 40)
    q1 = q0 if q0 * q0 == r else F(n + 1, 10 ** 40)                 # q0 <= sqrt(r) <= q1
    small0, small1 = [2 + PAGE[0] * q + PAGE[1] * q ** 2 + PAGE[2] * q ** 3 for q in (q0, q1)]
    large = F(128, 9) * r + F(9, 4)
    lo, hi = kappa_enclosure(r)
    return (lo, hi), (small0 - hi, small1 - lo), (large - hi, large - lo), small0, large


for r in (F(1, 10 ** 6), F(1, 10 ** 4), F(1, 100), F(1, 32), F(1, 16), F(1, 4), F(1), F(4), F(100)):
    exact, small_error, large_error, small, large = errors(r)
    print('    r = %-9s exact %.6f   small-r sum %.6f (error %+.1e)   large-r sum %.6f (error %+.1e)'
          % (r, float(exact[0]), float(small), float(small_error[1]), float(large), float(large_error[1])))
t = var('t')
check('small-r sum minus large-r sum = (t - 1/4)(80t^2/9 - 20t/3 + 1), t = r^(1/2): equal at r = 1/16 and at two more values of r',
      2 + PAGE[0] * t + PAGE[1] * t ** 2 + PAGE[2] * t ** 3 - (F(128, 9) * t ** 2 + F(9, 4))
      == (t - F(1, 4)) * (F(80, 9) * t ** 2 - F(20, 3) * t + 1) and F(20, 3) ** 2 - 4 * F(80, 9) > 0)


def closer(expected):
    """compares the largest possible error of one sum with the smallest possible error of the other"""
    for r, name in expected:
        _, small, large, _, _ = errors(r)
        sizes = {'small': sorted(map(abs, small)), 'large': sorted(map(abs, large))}
        other = 'large' if name == 'small' else 'small'
        if small[0] * small[1] <= 0 or large[0] * large[1] <= 0 or not sizes[name][1] < sizes[other][0]:
            return False
    return True


ORDER = list(zip((F(1, 100), F(1, 32), F(1, 20), F(1, 4), F(3, 10), F(1)), ('small', 'large') * 3))
check('the closer sum at r = 1/100, 1/32, 1/20, 1/4, 3/10, 1 is the small-r, large-r, small-r, large-r, small-r, large-r one', closer(ORDER))
control('the small-r sum is the closer one up to r = 1/16', closer, (ORDER,), ([(F(1, 100), 'small'), (F(1, 32), 'small'), (F(1, 20), 'small')],))
lo, hi = kappa_enclosure(F(1))
check('at r = 1 the enclosure lies in 16.48083314679054794 < kappa_c < 16.48083314679054796',
      F(1648083314679054794, 10 ** 17) < lo <= hi < F(1648083314679054796, 10 ** 17))

print('RESULT: ' + ('as stated' if not FAILS else 'FAILED'))
sys.exit(1 if FAILS else 0)
