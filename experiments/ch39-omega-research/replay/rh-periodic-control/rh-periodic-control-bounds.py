"""Sharper bracket of the transition value of the periodic control problem: exact replay.

Setting.  x, y >= 0 are 1-Lipschitz and periodic, P' = x - y, |P| <= 1/2, e = mean(x^2 - y^2), mu = mean(x).  For A = T = rho = 1
the transition value is kappa_c = 2/e_c, where the least mass rate satisfies M(e_c) = sqrt(e_c)/2.
Statement checked: 16.41229 < kappa_c < 16.4809.  The lower end uses, for a lower clip c and an area threshold B^2, with
s = (x - c)_+, its superlevel truncation r_s, j = mean(s - r_s), k = mean((c - x)_+) and d = (total level measure)/duration,
    (I1) mu >= j + 2Bd + B^2 d^2/j + c - k,   (I2) k <= c(1 - 2j/B - 2d),   (I3) e <= (2B/3)j + 2d + ck - (j - k)^2.

What is computed (rational numbers and rational functions only; standard library only):
 A. The linear combination of (I1)-(I3): the exact remainder and the three coefficients of the text.
 B. The six rational parameters: signs of the coefficients and the strict bound at mu = sqrt(e)/2, e = 200000/1641229.
 C. The upper end from the shared-height cycle b = 53583/10^5, c = 9465/10^5, including a finite centred cell with idling.
 D. The truncation itself, carried out exactly on concrete feasible cycles with one, two and three branches: (I1)-(I3)
    are evaluated there, and the elementary length and area facts behind them.
What stays a written argument: (I1)-(I3) for an arbitrary cycle, and the passage from polygonal to Lipschitz functions.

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

# ---------------------------------------------------------------------------------------------- A
print('A. The linear combination of the three inequalities')
B, c, z, u, lam, eta, mu, j, d, k, D2 = map(var, ('B', 'c', 'z', 'u', 'lam', 'eta', 'mu', 'j', 'd', 'k', 'D2'))
print('  D2 stands for d^2/j; lam multiplies (I1), eta multiplies (I2)')


def combination(third):
    """(I3) right side = lam(mu - c) + eta c + u^2 + coef_j j + coef_d d + coef_k k - (nonnegative remainders)"""
    coef_j = 2 * B / 3 - lam - 2 * eta * c / B - 2 * u + lam * B ** 2 * z ** 2
    coef_d = 2 - 2 * lam * B - 2 * eta * c - 2 * lam * B ** 2 * z
    coef_k = c + lam - eta + third * u
    right = lam * (mu - c) + eta * c + u ** 2 + coef_j * j + coef_d * d + coef_k * k
    remainders = lam * (mu - (j + 2 * B * d + B ** 2 * D2 + c - k)) + eta * (c * (1 - 2 * j / B - 2 * d) - k) \
        + (j - k - u) ** 2 + lam * B ** 2 * (D2 - (2 * z * d - z ** 2 * j))
    return 2 * B / 3 * j + 2 * d + c * k - (j - k) ** 2 == right - remainders


check('the right side of (I3) equals lam(mu-c) + eta c + u^2 + coef_j j + coef_d d + coef_k k minus the four remainders', combination(2))
control('coefficient of k with u in place of 2u', combination, (2,), (1,))
check('the remainder d^2/j - (2zd - z^2 j) is (d - zj)^2/j >= 0', d ** 2 / j - (2 * z * d - z ** 2 * j) == (d - z * j) ** 2 / j)
print('  so if the three coefficients are <= 0 then e <= lam(mu - c) + eta c + u^2 (j, d, k >= 0)')

# ---------------------------------------------------------------------------------------------- B
print('B. Lower end: B = 104463/10^5, c = 48548/10^6, z = 39996/10^5, u = 4367811/10^8')
PB, PC, PZ, PU = F(104463, 10 ** 5), F(48548, 10 ** 6), F(39996, 10 ** 5), F(4367811, 10 ** 8)


def parameters(b_, c_, z_, u_):
    l_ = (1 - c_ * (c_ + 2 * u_)) / (b_ + c_ + b_ * b_ * z_)
    return l_, c_ + l_ + 2 * u_


def coefficients(b_, c_, z_, u_):
    l_, h_ = parameters(b_, c_, z_, u_)
    return (2 * b_ / 3 - l_ - 2 * h_ * c_ / b_ - 2 * u_ + l_ * b_ ** 2 * z_ ** 2,
            2 - 2 * l_ * b_ - 2 * h_ * c_ - 2 * l_ * b_ ** 2 * z_, c_ + l_ - h_ + 2 * u_)


PL, PH = parameters(PB, PC, PZ, PU)
c1, c2, c3 = coefficients(PB, PC, PZ, PU)
check('lambda and eta are positive; the coefficients of d and k vanish exactly, that of j is negative',
      PL > 0 and PH > 0 and c2 == 0 and c3 == 0 and c1 < 0, 'lambda = %.9f, eta = %.9f, coefficient of j = %.3e' % (float(PL), float(PH), float(c1)))
control('B = 1.04464 in place of 1.04463 with the same c, z, u', lambda *p: max(coefficients(*p)) <= 0, (PB, PC, PZ, PU),
        (F(104464, 10 ** 5), PC, PZ, PU))


def excluded(kappa):
    """the bound at mu = sqrt(e)/2 is below e = 2/kappa; it increases with mu, so all mu <= sqrt(e)/2 are excluded"""
    e = 2 / kappa
    room = e + PL * PC - PH * PC - PU ** 2                          # lam sqrt(e)/2 < room, both sides positive
    return room > 0 and PL ** 2 * e / 4 < room ** 2


check('2/16.41229 = 200000/1641229', 2 / F(1641229, 10 ** 5) == F(200000, 1641229))
check('lambda(sqrt(e)/2 - c) + eta c + u^2 < e there, so M(e) > sqrt(e)/2 and kappa_c > 16.41229', excluded(F(1641229, 10 ** 5)))
control('the same parameters at 16.4123', excluded, (F(1641229, 10 ** 5),), (F(164123, 10 ** 4),))

# ---------------------------------------------------------------------------------------------- C
print('C. Upper end: shared-height cycle b = 53583/10^5, c = 9465/10^5')
half = F(1, 2)


def shared_cycle(b_, c_):
    return [(b_ - c_, c_, b_, c_, b_), (F(1), b_, b_ + 1, b_, b_), (F(1), b_ + 1, b_, b_, b_), (b_ - c_, b_, c_, b_, c_),
            (c_, c_, F(0), c_, c_), (1 / c_ - c_, F(0), F(0), c_, c_), (c_, F(0), c_, c_, c_)]


def integrals(pieces):
    T = mx = my = g = F(0)
    for t, x0, x1, y0, y1 in pieces:
        T, mx, my = T + t, mx + t * (x0 + x1) / 2, my + t * (y0 + y1) / 2
        g += t * ((x0 * x0 + x0 * x1 + x1 * x1) - (y0 * y0 + y0 * y1 + y1 * y1)) / 3
    return T, mx, my, g


def walk(pieces, P):
    """checks continuity, slopes, signs and the strip; returns the final state and P"""
    x, y = pieces[0][1], pieces[0][3]
    for t, x0, x1, y0, y1 in pieces:
        ok = t >= 0 and (x0, y0) == (x, y) and min(x0, x1, y0, y1) >= 0 and abs(x1 - x0) <= t and abs(y1 - y0) <= t \
            and (x0 - y0) * (x1 - y1) >= 0
        P += t * (x0 - y0 + x1 - y1) / 2
        if not ok or abs(P) > half:
            return None
        x, y = x1, y1
    return x, y, P


b1, h1 = F(53583, 10 ** 5), F(9465, 10 ** 5)
L1, m1, my1, G1 = integrals(shared_cycle(b1, h1))
check('integrated piece by piece: m = (b+1)^2, G = 2b + 2/3 - c - c^3/3, L = 2(b+1) - c + 1/c',
      m1 == my1 == (b1 + 1) ** 2 and G1 == 2 * b1 + F(2, 3) - h1 - h1 ** 3 / 3 and L1 == 2 * (b1 + 1) - h1 + 1 / h1)


def two_inequalities(kappa):
    e = 2 / kappa
    return G1 / L1 > e and 4 * e * m1 ** 2 < G1 ** 2


UP = F(164809, 10 ** 4)
check('at e = 20000/164809 = 2/16.4809: G/L > e and 4 e m^2 < G^2', 2 / UP == F(20000, 164809) and two_inequalities(UP))
control('the same cycle at 16.4808', two_inequalities, (UP,), (F(164808, 10 ** 4),))
pulse = [(half, F(0), half), (half, half, half), (half, half, F(0))]
opening = [(t, F(0), F(0), p0, p1) for t, p0, p1 in pulse] + [(h1, F(0), h1, F(0), h1)]
closing = [(h1, h1, F(0), h1, F(0))] + [(t, p0, p1, F(0), F(0)) for t, p0, p1 in pulse]


def centred_cell(n, kappa):
    """opening pulse, n cycles, closing pulse, idle time so that the gain rate is exactly e: all exact, linear in n"""
    e = 2 / kappa
    a0, a1, a2 = walk(opening, F(0)), walk(shared_cycle(b1, h1), -half), walk(closing, -half)
    if a0 != (h1, h1, -half) or a1 != (h1, h1, -half) or a2 != (0, 0, 0):
        return False
    To, xo, yo, go = [p + q for p, q in zip(integrals(opening), integrals(closing))]
    total = (n * G1 + go) / e
    idle = total - n * L1 - To
    mass = (n * m1 + xo) / total
    return n * m1 + xo == n * my1 + yo and idle >= 0 and 4 * mass ** 2 < e


check('n = 10^7 cycles with centring pulses and idling: gain rate exactly e, mass rate < sqrt(e)/2, so kappa_c < 16.4809',
      centred_cell(10 ** 7, UP))
control('the same with n = 10^4 cycles (centring cost not absorbed)', centred_cell, (10 ** 7, UP), (10 ** 4, UP))

# ---------------------------------------------------------------------------------------------- D
print('D. The superlevel truncation on concrete cycles, exact')


def feasible_cycle(pieces):
    """continuous, slopes at most one, nonnegative, closed, and P has range at most one"""
    x, y, P, low, high = pieces[0][1], pieces[0][3], F(0), F(0), F(0)
    for t, x0, x1, y0, y1 in pieces:
        if t < 0 or (x0, y0) != (x, y) or min(x0, x1, y0, y1) < 0 or abs(x1 - x0) > t or abs(y1 - y0) > t \
                or (x0 - y0) * (x1 - y1) < 0:
            return False
        P += t * (x0 - y0 + x1 - y1) / 2
        low, high, x, y = min(low, P), max(high, P), x1, y1
    return P == 0 and high - low <= 1 and (x, y) == (pieces[0][1], pieces[0][3])


def rational_sqrt(q):
    n, m = isqrt(q.numerator), isqrt(q.denominator)
    assert n * n == q.numerator and m * m == q.denominator, 'threshold level is irrational for this example'
    return F(n, m)


def area_above(nodes, level):
    """integral of (s - level)_+ along the polygonal line through the nodes (t, s)"""
    tot = F(0)
    for (t0, s0), (t1, s1) in zip(nodes, nodes[1:]):
        a0, a1, t = s0 - level, s1 - level, t1 - t0
        if a0 >= 0 and a1 >= 0:
            tot += t * (a0 + a1) / 2
        elif a0 > 0 or a1 > 0:
            tot += t * max(a0, a1) ** 2 / (2 * abs(a1 - a0))
    return tot


def branches(nodes, level):
    """components of {s > level}, each as a list of nodes that starts and ends at the level"""
    out, cur = [], []
    for (t0, s0), (t1, s1) in zip(nodes, nodes[1:]):
        if s0 > level and s1 > level:
            cur.append((t1, s1))
        elif s0 > level or s1 > level:
            cross = t0 + (level - s0) * (t1 - t0) / (s1 - s0)
            if s1 > level:
                cur = [(cross, level), (t1, s1)]
            else:
                out.append(cur + [(cross, level)])
                cur = []
    assert not cur
    return out


def truncate(branch, level, limit, removed):
    """total level measure of the retained branches above `level`; `removed` collects the discarded branches"""
    area = area_above(branch, level)
    if area < limit:
        removed.append((area, branch[-1][0] - branch[0][0], branch, level))
        return F(0)
    heights = sorted({s for _, s in branch if s > level})
    low = level
    for top in heights:
        if area_above(branch, top) >= limit and len(branches(branch, top)) == 1:
            low = top                                               # still one retained branch at this height
            continue
        if area_above(branch, top) < limit:
            # area(y) is quadratic in y on [low, top]: find area = limit
            y0, ym, y1 = low, (low + top) / 2, top
            a0, am, a1 = (area_above(branch, y) for y in (y0, ym, y1))
            w = top - low
            qa = 2 * (a0 - 2 * am + a1) / w ** 2
            qb = (a1 - a0) / w - qa * w                              # derivative at y0
            y = low + (limit - a0) / qb if qa == 0 else low + (-qb - rational_sqrt(qb * qb - 4 * qa * (a0 - limit))) / (2 * qa)
            assert low <= y <= top and area_above(branch, y) == limit
            piece = branches(branch, y)
            assert len(piece) == 1
            removed.append((limit, piece[0][-1][0] - piece[0][0][0], piece[0], y))
            return y - level
        return (top - level) + sum(truncate(p, top, limit, removed) for p in branches(branch, top))
    raise AssertionError


def square_above(nodes, level):
    tot = F(0)
    for (t0, s0), (t1, s1) in zip(nodes, nodes[1:]):
        a0, a1 = s0 - level, s1 - level
        assert a0 >= 0 and a1 >= 0
        tot += (t1 - t0) * (a0 * a0 + a0 * a1 + a1 * a1) / 3
    return tot


def analyse(cycle, limit_root, clip):
    """exact mu, e, j, k, d of a cycle that starts with x = 0, and the elementary facts used for (I1)-(I3)"""
    T, mx, my, g = integrals(cycle)
    t, xs = F(0), [(F(0), cycle[0][1])]
    for piece in cycle:
        t += piece[0]
        xs.append((t, piece[2]))
    assert xs[0][1] == xs[-1][1] == 0 and mx == my
    removed = []
    pieces = branches(xs, clip)
    levels = sum(truncate(p, clip, limit_root ** 2, removed) for p in pieces)
    cut = sum(a for a, _, _, _ in removed)
    below = [(tt, clip - s) for tt, s in xs]
    kk = area_above(below, F(0))
    support = sum(p[-1][0] - p[0][0] for p in pieces)
    squares = sum(square_above(p, y) for _, _, p, y in removed)
    facts = [all(ln ** 2 >= 4 * a and a <= limit_root ** 2 for a, ln, _, _ in removed),       # lengths at least 2 sqrt(a)
             support >= sum(ln for _, ln, _, _ in removed) + 2 * levels,                      # unit slopes elsewhere
             squares <= F(2, 3) * limit_root * cut,                                           # squared part of x - r
             mx == clip * T + sum(area_above(p, clip) for p in pieces) - kk]
    return dict(mu=mx / T, e=g / T, j=cut / T, k=kk / T, d=levels / T, n=len(removed), facts=all(facts))


def three_inequalities(v, limit_root, clip, tilt=F(2, 3)):
    b_, c_, jj, kk, dd = limit_root, clip, v['j'], v['k'], v['d']
    extra = b_ ** 2 * dd ** 2 / jj if jj else F(0)
    slack = (v['mu'] - (jj + 2 * b_ * dd + extra + c_ - kk), c_ * (1 - 2 * jj / b_ - 2 * dd) - kk,
             tilt * b_ * jj + 2 * dd + c_ * kk - (jj - kk) ** 2 - v['e'])
    return slack


def from_rest(cycle):
    """rotate the cycle so that it starts at the first moment with x = 0"""
    i = next(i for i, p in enumerate(cycle) if p[1] == 0)
    return cycle[i:] + cycle[:i]


def together(u0, u1):
    return (abs(u1 - u0), u0, u1, u0, u1)


# example 2: after the return, x and y rise together to b2 and come back: an extra branch of area (b2 + ...)^2 below B^2
def two_branches(b_, c_, b2):
    base = shared_cycle(b_, c_)
    return base[4:] + [together(c_, b2), together(b2, c_)] + base[:4]


# example 3: the tent is followed by a second, lower common bump before the return, so one branch splits at an inner valley
def three_branches(b_, c_, valley, b2, b3):
    base = shared_cycle(b_, c_)
    return base[4:] + [together(c_, b3), together(b3, c_)] + base[:3] + [together(b_, valley), together(valley, b2), together(b2, c_)]


EX = [('the upper-end cycle with the parameters of B', from_rest(shared_cycle(b1, h1)), PB, PC),
      ('two branches, one discarded', from_rest(two_branches(F(3, 5), F(1, 5), F(4, 5))), F(1), F(1, 10)),
      ('two branches, both retained', from_rest(two_branches(F(3, 5), F(1, 5), F(8, 5))), F(1), F(1, 10)),
      ('three branches, one inside a retained one', from_rest(three_branches(F(4, 5), F(1, 5), F(3, 10), F(9, 10), F(3, 5))), F(1), F(1, 10)),
      ('three branches, larger threshold', from_rest(three_branches(F(4, 5), F(1, 5), F(3, 10), F(9, 10), F(3, 5))), F(11, 10), F(1, 5))]
VALS = []
for name, cyc, root, clip in EX:
    v = analyse(cyc, root, clip)
    slack = three_inequalities(v, root, clip)
    VALS.append((v, root, clip))
    check('%s: feasible, elementary facts and (I1)-(I3)' % name, feasible_cycle(cyc) and v['facts'] and min(slack) >= 0,
          'e = %.6f, mu = %.6f, j = %.6f, k = %.6f, d = %.6f, removed pieces %d, slacks %.2e, %.2e, %.2e'
          % (tuple(float(v[q]) for q in ('e', 'mu', 'j', 'k', 'd')) + (v['n'],) + tuple(float(q) for q in slack)))
control('(I3) with B/3 in place of 2B/3 on these cycles', lambda t: all(min(three_inequalities(*w, t)) >= 0 for w in VALS), (F(2, 3),), (F(1, 3),))
v, root, clip = VALS[0]
bound = PL * (v['mu'] - PC) + PH * PC + PU ** 2
check('the final linear bound holds on the upper-end cycle: e <= lambda(mu - c) + eta c + u^2', v['e'] <= bound,
      'e = %.9f, bound = %.9f' % (float(v['e']), float(bound)))

print('RESULT: ' + ('as stated' if not FAILS else 'FAILED'))
sys.exit(1 if FAILS else 0)
