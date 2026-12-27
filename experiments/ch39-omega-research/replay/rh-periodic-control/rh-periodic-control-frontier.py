"""The exact frontier of the unit-width periodic control problem: exact replay.

Setting.  x, y >= 0 are 1-Lipschitz and periodic, P' = x - y, and P stays in a strip of width one.  The gain rate is
e = mean(x^2 - y^2) and the mass rate is mu = mean(x).  M(e) is the least mass rate at gain rate e.  Statement checked:
for 0 < c < 1 put
    b = (1/3 + c^2 + 2c - (2/3)c^3)/(1 - c^2),  m = (b+1)^2,  G = 2b + 2/3 - c - c^3/3,  L = 2(b+1) + 1/c - c;
then M(G/L) = m/L.  With both physical cap coefficients equal this fixes the transition value kappa_c.

What is computed (rational numbers and rational functions only; standard library only):
 A. The shared-height cycle is assembled from its verbal description and integrated piece by piece.
 B. The closed forms, and the monotone gain rate.
 C. The support bound e - lambda*mu <= s with s = c^2: the excursion bounds, the degree-four Bernstein coefficients and
    their signs, the two maxima, and the sum of the maxima.
 D. The quintic, its root in (0,1) to twenty decimals, kappa_c to seventeen decimals, and the equation for general A, T, rho.
What stays a written argument: the replacement of y by the minimiser of the second deficit, and the summation of the
excursion bounds over gaps and contacts.  The program checks every formula those arguments use.

Requires: Python 3, standard library only.
No files, no network, no subprocess.  Last line: RESULT.  Exit status 0 only if every check passes."""
import sys
from fractions import Fraction as F
from math import comb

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


# ------------------------------------------------------------------ one-variable polynomials: signs and Sturm counts
def pval(p, t):
    v = F(0)
    for a in reversed(p):
        v = v * t + a
    return v


def pdiff(p):
    return [i * a for i, a in enumerate(p)][1:] or [F(0)]


def prem(a, b):
    a = a[:]
    while len(a) >= len(b) and any(a):
        f, s = a[-1] / b[-1], len(a) - len(b)
        for i, v in enumerate(b):
            a[i + s] -= f * v
        while a and not a[-1]:
            a.pop()
    return a


def roots_between(p, lo, hi):
    """number of distinct real roots in the half-open interval (lo, hi], by a Sturm chain"""
    chain = [p, pdiff(p)]
    while len(chain[-1]) > 1 or chain[-1][0]:
        r = prem(chain[-2], chain[-1])
        if not any(r):
            break
        chain.append([-v for v in r])

    def changes(t):
        s = [v for v in (pval(q, t) for q in chain) if v]
        return sum((u > 0) != (v > 0) for u, v in zip(s, s[1:]))
    return changes(lo) - changes(hi)


def positive_on(p, lo, hi):
    """p > 0 on the closed interval [lo, hi]"""
    return pval(p, lo) > 0 and pval(p, hi) > 0 and roots_between(p, lo, hi) == 0


b, c, r, s, lam, d, a, K = map(var, ('b', 'c', 'r', 's', 'lam', 'd', 'a', 'K'))

# ---------------------------------------------------------------------------------------------- A
print('A. The shared-height cycle, assembled from its description (b and c are free symbols)')
print('  start on the lower edge with x = y = c; both rise to b; x makes a unit tent while y = b; both fall to c;')
print('  y = c is held while x falls to 0, stays there, and returns to c when the return area is one.')


def cycle(flat):
    """pieces (duration, x at start, x at end, y at start, y at end), grouped as ramp, tent, ramp, return"""
    return [[(b - c, c, b, c, b)], [(Q.of(1), b, b + 1, b, b), (Q.of(1), b + 1, b, b, b)], [(b - c, b, c, b, c)],
            [(c, c, Q.of(0), c, c), (flat, Q.of(0), Q.of(0), c, c), (c, Q.of(0), c, c, c)]]


def total(groups, f):
    tot = Q.of(0)
    for g in groups:
        for piece in g:
            tot = tot + f(*piece)
    return tot


lin = lambda t, u, v: t * (u + v) / 2                              # integral of a linear function
sqr = lambda t, u, v: t * (u * u + u * v + v * v) / 3              # integral of its square
TIME = lambda t, x0, x1, y0, y1: t
MASSX = lambda t, x0, x1, y0, y1: lin(t, x0, x1)
MASSY = lambda t, x0, x1, y0, y1: lin(t, y0, y1)
STEP = lambda t, x0, x1, y0, y1: lin(t, x0 - y0, x1 - y1)
GAIN = lambda t, x0, x1, y0, y1: sqr(t, x0, x1) - sqr(t, y0, y1)

FLAT = 1 / c - c
cell = cycle(FLAT)
m, G, L = (b + 1) ** 2, 2 * b + F(2, 3) - c - c ** 3 / 3, 2 * (b + 1) + 1 / c - c


def closes(flat):
    cc = cycle(flat)
    return total(cc[1:2], STEP) == 1 and total(cc[3:], STEP) == -1 and total(cc, STEP) == 0


check('the tent moves P by +1, the return by -1, the shared ramps by 0', closes(FLAT))
check('mass of x = mass of y = (b+1)^2', total(cell, MASSX) == m and total(cell, MASSY) == m)
check('gain = 2b + 2/3 - c - c^3/3 (tent 2b + 2/3, squared loss of the return c + c^3/3)',
      total(cell, GAIN) == G and total(cell[1:2], GAIN) == 2 * b + F(2, 3) and total(cell[3:], GAIN) == -(c + c ** 3 / 3))
check('duration = 2(b+1) + 1/c - c', total(cell, TIME) == L)
SLOPES = [(p[2] - p[1], p[4] - p[3], p[0]) for g in cell for p in g]
check('every slope of x and of y is -1, 0 or 1',
      all(any(dx == sg * t for sg in (-1, 0, 1)) and any(dy == sg * t for sg in (-1, 0, 1)) for dx, dy, t in SLOPES))
check('x - y at the breakpoints is 0, 1, 0 on the tent and 0, -c, -c, 0 on the return, so P is monotone there and stays in the strip',
      [p[1] - p[3] for p in cell[1]] + [cell[1][-1][2] - cell[1][-1][4]] == [Q.of(0), Q.of(1), Q.of(0)]
      and [p[1] - p[3] for p in cell[3]] + [cell[3][-1][2] - cell[3][-1][4]] == [Q.of(0), -c, -c, Q.of(0)])
control('the flat part of the return lasts 1/c instead of 1/c - c', closes, (FLAT,), (1 / c,))

# ---------------------------------------------------------------------------------------------- B
print('B. Closed forms on the frontier, b = (1/3 + c^2 + 2c - (2/3)c^3)/(1 - c^2)')


def b_of(third):
    return (F(1, 3) + c ** 2 + 2 * c - third * c ** 3) / (1 - c ** 2)


B = b_of(F(2, 3))
mc, Gc, Lc = m.at(b=B), G.at(b=B), L.at(b=B)
s_c = c ** 2
lam_c = (1 - s_c) / (1 + B)
E = c * (c ** 2 - 3 * c + 4) / (3 - c)                              # gain rate
MU = 4 * c * (2 - c) ** 2 / (3 * (3 - c) * (1 - c))                 # mass rate
check('b - c = (1+c)^2/(3(1-c)) > 0, so the cycle exists for every 0 < c < 1', B - c == (1 + c) ** 2 / (3 * (1 - c)))
check('b + 1 = 2(1+c)(2-c)/(3(1-c)); b = 1/3 at c = 0',
      B + 1 == 2 * (1 + c) * (2 - c) / (3 * (1 - c)) and B.at(c=F(0)) == F(1, 3))
check('G/L = c(c^2 - 3c + 4)/(3 - c)', Gc / Lc == E)
check('m/L = 4c(2-c)^2/[3(3-c)(1-c)]', mc / Lc == MU)
check('lambda = (1 - s)/(1 + b) = 3(1-c)^2/[2(2-c)]', lam_c == 3 * (1 - c) ** 2 / (2 * (2 - c)))
dnum = 12 - 2 * c * (3 - c) ** 2
check('d(G/L)/dc = [12 - 2c(3-c)^2]/(3-c)^2', E.diff('c') == dnum / (3 - c) ** 2)
check('12 - 2c(3-c)^2 = 4 + 2(1-c)^2(4-c) >= 4 on [0,1]', dnum == 4 + 2 * (1 - c) ** 2 * (4 - c))
check('G/L is 0 at c = 0 and 1 at c = 1, so it runs strictly from zero to one', E.at(c=F(0)) == 0 and E.at(c=F(1)) == 1)
check('dM/de = 1/lambda along the curve: the support line at c is tangent there', MU.diff('c') * lam_c == E.diff('c'))
check('d(lambda)/dc = -3(1-c)(3-c)/[2(2-c)^2] < 0, so the slope 1/lambda increases and M is convex',
      lam_c.diff('c') == -3 * (1 - c) * (3 - c) / (2 * (2 - c) ** 2))


def support_identity(third):
    bb = b_of(third)
    return G.at(b=bb) - (1 - s_c) / (1 + bb) * m.at(b=bb) - s_c * L.at(b=bb) == 0


check('G - lambda m - s L = 0 with s = c^2', support_identity(F(2, 3)))
control('b with (1/2)c^3 in place of (2/3)c^3', support_identity, (F(2, 3),), (F(1, 2),))

# ---------------------------------------------------------------------------------------------- C
print('C. The support bound e - lambda*mu <= s')
print('  one sign excursion of x - r on a gap where y = r: magnitude u, peak d, area a <= 1, duration t; K = lambda r + s')
shape = [(d, Q.of(0), d), (a / d - d, d, d), (d, d, Q.of(0))]       # unit-slope trapezoid of peak d and area a
t_, a_, q_ = (sum((f(*p) for p in shape), Q.of(0)) for f in (lambda t, u, v: t, lin, sqr))
check('the unit-slope trapezoid has area a, duration d + a/d and squared integral d a - d^3/3: the two bounds are attained',
      a_ == a and t_ == d + a / d and q_ == d * a - d ** 3 / 3)
ramp = lambda f: f(d) - f(Q.of(0))                                 # integral over one unit ramp via a primitive
check('two unit ramps give integral of (d u - u^2) >= d^3/3 and of (d - u) >= d^2',
      2 * ramp(lambda u: d * u ** 2 / 2 - u ** 3 / 3) == d ** 3 / 3 and 2 * ramp(lambda u: d * u - u ** 2 / 2) == d ** 2)
x_, y_ = var('x'), var('y')
check('for x = r + u, y = r the integrand x^2 - y^2 - lambda x - s is u^2 + (2r - lambda)u - K',
      (r + d) ** 2 - r ** 2 - lam * (r + d) - s == d ** 2 + (2 * r - lam) * d - (lam * r + s))
phi = d - d ** 3 / 3 - K * (d + 1 / d)
check('d - d^3/3 - K(d + 1/d) has derivative (1 - d^2)(1 + K/d^2) >= 0 on 0 < d <= 1',
      phi.diff('d') == (1 - d ** 2) * (1 + K / d ** 2))
KK = lam * r + s
A_r = 2 * r - lam + F(2, 3) - 2 * KK                               # positive excursions: d = 1
D_lo = -2 * r + lam + r - r ** 3 / 3 - KK * (r + 1 / r)            # negative excursions, r <= 1: d_r = r
D_hi = -2 * r + lam + 1 - F(1, 3) - 2 * KK                         # negative excursions, r >= 1: d_r = 1
check('A(r) = 2r - lambda + value at d = 1', A_r == 2 * r - lam + phi.at(d=F(1), K=KK))
check('D(r) = -2r + lambda + value at d = min(r,1)',
      D_lo == -2 * r + lam + phi.at(d=r, K=KK) and D_hi == -2 * r + lam + phi.at(d=F(1), K=KK))


def poly_coeffs(expr, name):
    """coefficients in `name`, each again a polynomial in the other variables"""
    assert set(expr.d) == {()}
    out = {}
    for k, v in expr.n.items():
        pw = dict(k).get(name, 0)
        key = tuple((nm, q) for nm, q in k if nm != name)
        out.setdefault(pw, {})[key] = v / expr.d[()]
    return [Q(out.get(i, {})) for i in range(max(out) + 1)]


poly = (-r * (A_r + D_lo)).cancel('r')                             # the denominator r of D cancels
co = poly_coeffs(poly, 'r')
check('-r(A+D) = r^4/3 + lambda r^3 + (2 lambda + s - 1) r^2 + (2s + lambda - 2/3) r + s for 0 < r <= 1',
      poly == r ** 4 / 3 + lam * r ** 3 + (2 * lam + s - 1) * r ** 2 + (2 * s + lam - F(2, 3)) * r + s and len(co) == 5)
bern = [sum((co[i] * F(comb(k, i), comb(4, i)) for i in range(k + 1)), Q.of(0)) for k in range(5)]


def bernstein_is(k13):
    page = [s, (lam + 6 * s - F(2, 3)) / 4, (5 * lam + k13 * s - 3) / 6, 2 * lam + 3 * s - 1, 4 * (lam + s) - F(4, 3)]
    return all(u == v for u, v in zip(bern, page))


check('its degree-four Bernstein coefficients are s, (lambda+6s-2/3)/4, (5lambda+13s-3)/6, 2lambda+3s-1, 4(lambda+s)-4/3',
      bernstein_is(13))
rebuilt = sum((bern[k] * comb(4, k) * r ** k * (1 - r) ** (4 - k) for k in range(5)), Q.of(0))
check('the Bernstein form reproduces the polynomial', rebuilt == poly)
control('Bernstein coefficient with 12s in place of 13s', bernstein_is, (13,), (12,))
on = lambda ex: ex.at(lam=3 * (1 - c) ** 2 / (2 * (2 - c)), s=c ** 2)
n1 = 1 - 14 * c + 81 * c ** 2 - 36 * c ** 3
n2 = 3 - 24 * c + 67 * c ** 2 - 26 * c ** 3
n3 = 1 - 5 * c + 9 * c ** 2 - 3 * c ** 3
check('cleared numerators: 1-14c+81c^2-36c^3, 3-24c+67c^2-26c^3, 1-5c+9c^2-3c^3 (factors 6(2-c), 2(2-c), 2-c)',
      on(lam + 6 * s - F(2, 3)) * 6 * (2 - c) == n1 and on(5 * lam + 13 * s - 3) * 2 * (2 - c) == n2
      and on(2 * lam + 3 * s - 1) * (2 - c) == n3)
disc = lambda q: q.poly('c')[1] ** 2 - 4 * q.poly('c')[2] * q.poly('c')[0]
half = c ** 2 / 2 - c ** 3                                         # >= 0 on [0, 1/2]
q1, q2, q3 = 1 - 14 * c + 63 * c ** 2, 3 - 24 * c + 54 * c ** 2, 1 - 5 * c + F(15, 2) * c ** 2
check('on [0,1/2] they are quadratics plus a positive multiple of c^2/2 - c^3; discriminants -56, -72, -5',
      n1 == q1 + 36 * half and n2 == q2 + 26 * half and n3 == q3 + 3 * half
      and [disc(q) for q in (q1, q2, q3)] == [-56, -72, -5])
check('on [1/2,1): 6c^2 >= 3/2 > 2/3, 13c^2 >= 13/4 > 3, and the third is (2c-1)(3c-1) + 3c^2(1-c)',
      6 * F(1, 4) == F(3, 2) > F(2, 3) and 13 * F(1, 4) == F(13, 4) > 3
      and n3 == (2 * c - 1) * (3 * c - 1) + 3 * c ** 2 * (1 - c))
check('independent Sturm counts: none of the three numerators has a root in [0,1] and all are positive there',
      all(positive_on(q.poly('c'), F(0), F(1)) for q in (n1, n2, n3)))
check('4(lambda+s) - 4/3 = (4/3)(2 lambda + 3s - 1) + (4/3) lambda > 0, which also gives 4/3 - 4(lambda r + s) <= 0 for r >= 1',
      4 * (lam + s) - F(4, 3) == F(4, 3) * (2 * lam + 3 * s - 1) + F(4, 3) * lam and A_r + D_hi == F(4, 3) - 4 * (lam * r + s))

print('  Psi(r) = lambda r^2 + 2 s r up to R = max(1, b), then linear')
Psi = lam * r ** 2 + 2 * s * r
lam_b = (1 - s) / (1 + b)
top1 = (A_r - Psi).at(lam=lam_b)
max1 = lam_b * b ** 2 + F(2, 3) - lam_b - 2 * s
check('A - Psi = -lambda (r - b)^2 + [lambda b^2 + 2/3 - lambda - 2s]: concave, maximiser b', top1 == -lam_b * (r - b) ** 2 + max1)
Rmax = var('R')
check('beyond R the slope of A - Psi is 2 lambda (b - R) <= 0',
      (A_r.diff('r') - (2 * lam * Rmax + 2 * s)).at(lam=lam_b) == 2 * lam_b * (b - Rmax))
low = D_lo + Psi
check('D + Psi = -r - r^3/3 + s r - s/r for r <= 1, derivative (s - r^2)(1 + r^2)/r^2: maximiser sqrt(s) = c',
      low == -r - r ** 3 / 3 + s * r - s / r and low.diff('r') == (s - r ** 2) * (1 + r ** 2) / r ** 2)
high = D_hi + Psi
check('for 1 <= r <= R the derivative of D + Psi is -2 - 2 lambda + 2 lambda r + 2s, at r = b it is -4 lambda',
      high.diff('r') == -2 - 2 * lam + 2 * lam * r + 2 * s and high.diff('r').at(lam=lam_b, r=b) == -4 * lam_b)
check('if R = 1 the slope of D + Psi beyond one is -2 + 2s < 0', D_hi.diff('r') + 2 * lam + 2 * s == -2 + 2 * s)
max2 = low.at(s=c ** 2, r=c)
check('the second maximum is -2c + (2/3)c^3', max2 == -2 * c + F(2, 3) * c ** 3)
both = max1.at(s=c ** 2) + max2


def sum_of_maxima(weight):
    """max1 + max2 = G - lambda m - (weight) c^2 L as functions of b and c, and it is 0 on the curve"""
    lb = (1 - c ** 2) / (1 + b)
    return both == G - lb * m - weight * c ** 2 * L and both.at(b=B) == 0


check('sum of the two maxima = G - lambda m - s L for all b, c, and it is 0 at b = b(c)', sum_of_maxima(1))
control('sum of the maxima compared with s = 2c^2', sum_of_maxima, (1,), (2,))

# ---------------------------------------------------------------------------------------------- D
print('D. The transition')
print('  the caps agree when 1/(2A) = sqrt(rho T) M(e)/sqrt(e); with q = A^2 rho T this is 4 q M(e)^2 = e')
q = var('q')
left, right = 64 * q * c * (2 - c) ** 4, 9 * (3 - c) * (1 - c) ** 2 * (c ** 2 - 3 * c + 4)
check('4 q M^2 = e  <=>  64 q c (2-c)^4 = 9 (3-c)(1-c)^2 (c^2-3c+4)',
      (4 * q * MU ** 2 - E) * 9 * (3 - c) ** 2 * (1 - c) ** 2 == (left - right) * c)
check('for q = 1 this is 4 m^2 = G L', (4 * mc ** 2 - Gc * Lc) == Lc ** 2 * (4 * MU ** 2 - E))
QUINTIC = [F(v) for v in (-108, 1357, -2444, 1770, -584, 73)]
quintic = sum((v * c ** i for i, v in enumerate(QUINTIC)), Q.of(0))
check('cleared: 73c^5 - 584c^4 + 1770c^3 - 2444c^2 + 1357c - 108', left.at(q=F(1)) - right == quintic)
C0, C1 = F(9465031532071563963, 10 ** 20), F(9465031532071563964, 10 ** 20)


def brackets_root(lo, hi):
    return pval(QUINTIC, lo) < 0 < pval(QUINTIC, hi)


check('sign change between 0.09465031532071563963 and 0.09465031532071563964', brackets_root(C0, C1))
check('Sturm count: exactly one root in (0,1]; it is in that interval',
      roots_between(QUINTIC, F(0), F(1)) == 1 and roots_between(QUINTIC, C0, C1) == 1)
check('no root in (-1000,0], one each in (1,2] and (2,3], outside the range of c; every root is below 1 + 2444/73 in absolute value',
      [roots_between(QUINTIC, F(u), F(v)) for u, v in ((-1000, 0), (1, 2), (2, 3))] == [0, 1, 1] and
      roots_between(QUINTIC, F(-1000), F(1000)) == 3 and 1 + max(abs(v) for v in QUINTIC[:-1]) / QUINTIC[-1] == 1 + F(2444, 73) < 1000)
control('the interval moved by one unit in the twentieth decimal', brackets_root, (C0, C1), (C1, C1 + (C1 - C0)))
lhs1 = left.at(q=F(1))                                             # the equation reads 1/q = lhs1/right
wronskian = lhs1.diff('c') * right - lhs1 * right.diff('c')
check('d/dc of 64c(2-c)^4/[9(3-c)(1-c)^2(c^2-3c+4)] has numerator 1152 (1-c)(2-c)^3 [12 - 2c(3-c)^2] > 0 on (0,1)',
      wronskian == 1152 * (1 - c) * (2 - c) ** 3 * dnum)
check('the quotient is 0 at c = 0 and has a pole at c = 1, so 1/q is taken exactly once: one solution for every A, T, rho',
      lhs1.at(c=F(0)) == 0 and right.at(c=F(0)) > 0 and right.at(c=F(1)) == 0 and lhs1.at(c=F(1)) == 64)
kappa = lambda t: 2 * (3 - t) / (t * (t * t - 3 * t + 4))
check('kappa_c = 2/e = 2(3-c)/[c(c^2-3c+4)], decreasing in c', 2 / E == 2 * (3 - c) / (c * (c ** 2 - 3 * c + 4)))
K0, K1 = F(1648083314679054794, 10 ** 17), F(1648083314679054796, 10 ** 17)


def kappa_inside(lo, hi):
    return lo < kappa(C1) and kappa(C0) < hi


check('16.48083314679054794 < kappa_c < 16.48083314679054796', kappa_inside(K0, K1),
      'the two ends of the root interval give ...%s and ...%s' % (str(int(kappa(C1) * 10 ** 21))[-6:], str(int(kappa(C0) * 10 ** 21))[-6:]))
control('kappa_c below 16.48083314679054795', kappa_inside, (K0, K1), (K0, F(1648083314679054795, 10 ** 17)))
check('the two earlier brackets 16.05 < kappa_c < 16.49 and 16.41229 < kappa_c < 16.4809 contain this interval',
      F(1605, 100) < K0 < K1 < F(1649, 100) and F(1641229, 10 ** 5) < K0 < K1 < F(164809, 10 ** 4))
print('  values at the transition: e = %.12f, M = %.12f, lambda = %.12f, b = %.12f'
      % tuple(float(f.at(c=C0)) for f in (E, MU, lam_c, B)))

print('RESULT: ' + ('as stated' if not FAILS else 'FAILED'))
sys.exit(1 if FAILS else 0)
