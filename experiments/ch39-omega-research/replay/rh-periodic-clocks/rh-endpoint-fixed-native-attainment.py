"""Native attainment with the direct reading fixed: word action, branch series, second-order coefficients.

Setting.  W = tau(T), D = sum tau(t_i) - W.  The comparable-length branch has four unit quaternions with
common real part a = sqrt(1 - s(1 + k^2 + z^2)) and imaginary parts sqrt(s) times
    (1, k, z), (-z, 1, -k), (z, -1, -k), (-1, -k, z),
mounted by left multiplication by -i.  Native letters act by q -> u q v*, where for an address n
    u = (1 + e2 i + e3 j + e5 k)/2,  v = (1 + e7 i + e11 j + e13 k)/2,  e_p = +1 if p | n, else -1,
and the letters of a word act in the written order, left to right.

What is computed (exact rational arithmetic and formal power series; standard library only):
 A. The words (39), (15, 210), (15) carry each mounted point to the next one, for all parameter values.
 B. The overlaps, the two independent product equations, their Jacobian at (k, z, s) = (1, 0, 0) and the
    branch series k(s), z(s).
 C. L = s + 4s^2, N = 2s + 2s^2, s(W), N - L = W/4 - 9W^2/32, F(1/4) = W/4 - W^2/32, the offset a/T - 1/4,
    the three single-leg errors at spacing (T/4, T/2, T/4) and the excess W^2/6 over D/3.
 D. The midpoint test: 3/16 and 1/(4 sqrt 2), the two scale derivatives, and the count 48*6*2 = 576.

Inputs that are used but not proved here: the cusp expansion of the clock,
    tau = zz + zz^2/2 + O(zz^3),  zz(t) = (t log(1/t)/2 - c0 t + O(t^2))/M,
and the classification of short native triples into the comparable and the thin branch (used for the lower
bound over all native routes).

No files, no network, no subprocess.  Last line: RESULT.  Exit status 0 only if every check passes."""
import sys
from fractions import Fraction as F
from itertools import product

FAILS = []


def check(name, ok, detail=''):
    print(('  ok    ' if ok else '  FAIL  ') + name + (('  [' + detail + ']') if detail else ''))
    if not ok:
        FAILS.append(name)


def control(name, holds):
    """`holds` is the truth value of an altered statement.  It has to be False."""
    print(('  ok    ' if not holds else '  FAIL  ') + 'control, altered statement is rejected: ' + name)
    if holds:
        FAILS.append('control: ' + name)


# ---------------------------------------------------------------------------------------------- A
print('A. The three signed words on the mounted branch')


def qmul(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return (a * e - b * f - c * g - d * h, a * f + b * e + c * h - d * g,
            a * g - b * h + c * e + d * f, a * h + b * g - c * f + d * e)


def letter(n):
    half = lambda p: F(1, 2) if n % p == 0 else F(-1, 2)
    return (F(1, 2), half(2), half(3), half(5)), (F(1, 2), half(7), half(11), half(13))


def act(n, q):
    u, v = letter(n)
    return qmul(qmul(u, q), (v[0], -v[1], -v[2], -v[3]))


def stations(a, X, Y, Z):
    """The four points; they are linear in (a, X, Y, Z) = (a, sqrt s, sqrt s k, sqrt s z)."""
    return [(a, X, Y, Z), (a, -Z, X, -Y), (a, Z, -X, -Y), (a, -X, -Y, Z)]


def words_ok(words, mount=(0, -1, 0, 0)):
    """Both sides are linear in (a, X, Y, Z), so the four basis vectors decide the identity."""
    for basis in ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)):
        Q = [qmul(mount, p) for p in stations(*basis)]
        for start, stop, word in zip(Q, Q[1:], words):
            for n in word:
                start = act(n, start)
            if tuple(start) != tuple(stop):
                return False
    return True


WORDS = [(39,), (15, 210), (15,)]
for n in (39, 15, 210):
    u, v = letter(n)
    print('  letter %3d: u = (%s, %s, %s, %s), v = (%s, %s, %s, %s)' % ((n,) + u + v))
check('words (39), (15,210), (15) give stations 0 -> 1 -> 2 -> 3 for all a, s, k, z', words_ok(WORDS))
control('letters of the middle word in the opposite order (210, 15)', words_ok([(39,), (210, 15), (15,)]))
control('address 330 in place of 210', words_ok([(39,), (15, 330), (15,)]))
control('no mounting', words_ok(WORDS, (1, 0, 0, 0)))

# ---------------------------------------------------------------------------------------------- B
print('B. Overlaps, product equations and the branch through (k, z, s) = (1, 0, 0)')


class Poly:
    """polynomial in (k, z, s) with rational coefficients"""

    def __init__(self, terms):
        self.t = {e: F(c) for e, c in terms.items() if c != 0}

    @staticmethod
    def lift(v):
        return v if isinstance(v, Poly) else Poly({(0, 0, 0): v})

    def __add__(self, o):
        r = dict(self.t)
        for e, c in Poly.lift(o).t.items():
            r[e] = r.get(e, 0) + c
        return Poly(r)

    __radd__ = __add__

    def __neg__(self):
        return Poly({e: -c for e, c in self.t.items()})

    def __sub__(self, o):
        return self + (-Poly.lift(o))

    def __rsub__(self, o):
        return Poly.lift(o) - self

    def __mul__(self, o):
        r = {}
        for e, c in self.t.items():
            for f, d in Poly.lift(o).t.items():
                g = tuple(i + j for i, j in zip(e, f))
                r[g] = r.get(g, 0) + c * d
        return Poly(r)

    __rmul__ = __mul__

    def __eq__(self, o):
        return self.t == Poly.lift(o).t

    def diff(self, i):
        r = {}
        for e, c in self.t.items():
            if e[i]:
                f = list(e)
                f[i] -= 1
                r[tuple(f)] = c * e[i]
        return Poly(r)

    def at(self, *x):
        tot = F(0)
        for e, c in self.t.items():
            for v, n in zip(x, e):
                c = c * F(v) ** n
            tot += c
        return tot


k, z, s = Poly({(1, 0, 0): 1}), Poly({(0, 1, 0): 1}), Poly({(0, 0, 1): 1})
one = Poly.lift(1)
IMAG = [(one, k, z), (-z, one, -k), (z, -one, -k), (-one, -k, z)]
norm2 = one + k * k + z * z


def loss(i, j):
    """(1 - <q_i, q_j>)/s, using a^2 = 1 - s(1 + k^2 + z^2)"""
    return norm2 - sum((p * q for p, q in zip(IMAG[i], IMAG[j])), Poly({}))


a1, a2 = loss(0, 1), loss(1, 2)
check('losses: 1-c01 = 1-c23 = s(1+k^2+z^2-k+z+kz), 1-c12 = s(2+2z^2), 1-c02 = 1-c13, 1-c03 = s(2+2k^2)',
      a1 == loss(2, 3) == norm2 - k + z + k * z and a2 == 2 + 2 * z * z and loss(0, 2) == loss(1, 3)
      and loss(0, 3) == 2 + 2 * k * k and all(loss(i, i) == 0 for i in range(4)))
c = lambda i, j: 1 - s * loss(i, j)
e1 = c(0, 2) - c(0, 1) * c(1, 2)                          # two-leg product
e2 = c(0, 3) - c(0, 1) * c(1, 2) * c(2, 3)                # three-leg product
strip = lambda p: Poly({(i, j, n - 1): -v for (i, j, n), v in p.t.items()})   # divide by -s
E1, E2 = strip(e1), strip(e2)
check('both product equations are divisible by s and hold at (1, 0, 0)',
      s * E1 == -e1 and s * E2 == -e2 and E1.at(1, 0, 0) == E2.at(1, 0, 0) == 0)
JAC = [[E.diff(i).at(1, 0, 0) for i in (0, 1)] for E in (E1, E2)]
DS = [E.diff(2).at(1, 0, 0) for E in (E1, E2)]


def jacobian_is(m):
    return JAC == [[F(x) for x in row] for row in m]


check('(k, z) Jacobian at (1, 0, 0) is ((2, -2), (2, -4)); s-derivatives (%s, %s)' % tuple(DS), jacobian_is([[2, -2], [2, -4]]))
control('Jacobian ((2, -2), (2, -3))', jacobian_is([[2, -2], [2, -3]]))

ORDER = 4                                                   # truncation order of all series in s


def smul(f, g, n=ORDER):
    return [sum((f[i] * g[m - i] for i in range(m + 1)), F(0)) for m in range(n + 1)]


def substitute(p, kk, zz):
    tot = [F(0)] * (ORDER + 1)
    for (i, j, n), v in p.t.items():
        term = [v] + [F(0)] * ORDER
        for f, e in ((kk, i), (zz, j), ([F(0), F(1)] + [F(0)] * (ORDER - 1), n)):
            for _ in range(e):
                term = smul(term, f)
        tot = [x + y for x, y in zip(tot, term)]
    return tot


kk, zz = [F(1)] + [F(0)] * ORDER, [F(0)] * (ORDER + 1)
det = JAC[0][0] * JAC[1][1] - JAC[0][1] * JAC[1][0]
for m in range(1, ORDER + 1):                               # implicit function theorem, one order at a time
    r1, r2 = substitute(E1, kk, zz)[m], substitute(E2, kk, zz)[m]
    kk[m] = (-r1 * JAC[1][1] + r2 * JAC[0][1]) / det
    zz[m] = (-r2 * JAC[0][0] + r1 * JAC[1][0]) / det
check('branch series solve both equations through s^%d' % ORDER,
      not any(substitute(E1, kk, zz)) and not any(substitute(E2, kk, zz)))
check("k'(0) = 1/2, z'(0) = 3/2", (kk[1], zz[1]) == (F(1, 2), F(3, 2)),
      'k = 1 + %s s + %s s^2, z = %s s + %s s^2' % (kk[1], kk[2], zz[1], zz[2]))
control("z'(0) = 1", zz[1] == 1)

# ---------------------------------------------------------------------------------------------- C
print('C. Clock series and the second-order coefficients')


def minus_log_one_minus(f):
    tot, power = [F(0)] * (ORDER + 1), [F(1)] + [F(0)] * ORDER
    for n in range(1, ORDER + 1):
        power = smul(power, f)
        tot = [x + y / n for x, y in zip(tot, power)]
    return tot


shift = lambda f: [F(0)] + f[:-1]                           # multiply by s
L = minus_log_one_minus(shift(substitute(a1, kk, zz)))
N = minus_log_one_minus(shift(substitute(a2, kk, zz)))
check('L = s + 4s^2 + O(s^3), N = 2s + 2s^2 + O(s^3)', L[:3] == [0, 1, 4] and N[:3] == [0, 2, 2],
      's^3 coefficients %s and %s' % (L[3], N[3]))
Wser = [2 * x + y for x, y in zip(L, N)]
# invert W(s) = 4s + 10 s^2 + ... and re-expand
inv = [F(0)] * (ORDER + 1)
for m in range(1, ORDER + 1):
    tot, power = F(0), [F(1)] + [F(0)] * ORDER
    for n in range(1, ORDER + 1):
        power = smul(power, inv)
        tot += Wser[n] * power[m]
    inv[m] += ((1 if m == 1 else 0) - tot) / Wser[1]


def compose(f):
    tot, power = [F(0)] * (ORDER + 1), [F(1)] + [F(0)] * ORDER
    for n in range(1, ORDER + 1):
        power = smul(power, inv)
        tot = [x + f[n] * y for x, y in zip(tot, power)]
    return tot


gap = compose([x - y for x, y in zip(N, L)])
check('s = W/4 - 5W^2/32 + O(W^3) and N - L = W/4 - 9W^2/32 + O(W^3)', inv[1:3] == [F(1, 4), F(-5, 32)] and gap[1:3] == [F(1, 4), F(-9, 32)])

# F(p) = tau((1-2p)T) - tau(pT).  Write Zt = zz(T) and eps = T log 2/(4M).  The cusp gives
# zz(T/2) = Zt/2 + eps + O(T^2) and zz(T/4) = Zt/4 + eps + O(T^2): t log(1/t)/2 at t = T/2^m adds m T log 2/2^(m+1).
eps_half, eps_quarter = F(1) * F(4, 2 ** 2), F(2) * F(4, 2 ** 3)      # coefficients of eps for m = 1, 2
half, quarter = {(1, 0): F(1, 2), (0, 1): eps_half}, {(1, 0): F(1, 4), (0, 1): eps_quarter}


def clock(v):
    """tau = zz + zz^2/2 up to total degree two in (Zt, eps)"""
    r = dict(v)
    for e, c1 in v.items():
        for f, c2 in v.items():
            g = (e[0] + f[0], e[1] + f[1])
            r[g] = r.get(g, F(0)) + c1 * c2 / 2
    return r


tm, to, tW = clock(half), clock(quarter), clock({(1, 0): F(1)})
diff = {e: tm.get(e, F(0)) - to.get(e, F(0)) for e in set(tm) | set(to)}
check('the logarithmic term eps = T log 2/(4M) cancels in tau(T/2) - tau(T/4)', diff[(0, 1)] == 0 and eps_half == eps_quarter == 1)
# Zt = W - W^2/2 + ...;  eps*Zt = o(W^2) because eps/Zt = log 2/(2 log(1/T)) -> 0
F14 = [F(0), diff[(1, 0)], diff[(2, 0)] - diff[(1, 0)] * tW[(2, 0)]]
check('F(1/4) = W/4 - W^2/32 + o(W^2)', F14 == [0, F(1, 4), F(-1, 32)])
slope = F(-2) - F(1)                                        # dF/dp in units of W: -2 T tau'((1-2p)T) - T tau'(pT)
offset = (gap[2] - F14[2]) / slope
check('F(p) = N - L gives a/T = 1/4 + W/12 + o(W)', slope == -3 and gap[1] == F14[1] and offset == F(1, 12))
m_coeff = F14[2] - gap[2]
errors = (F(-1, 3) * m_coeff, F(2, 3) * m_coeff, F(-1, 3) * m_coeff)      # d_i - D/3 in units of W^2


def excess_is(x):
    return max(errors) == x


check('fixed spacing (T/4, T/2, T/4): m = W^2/4, errors D/3 - m/3, D/3 + 2m/3, D/3 - m/3',
      m_coeff == F(1, 4) and sum(errors) == 0 and errors[1] - errors[0] == m_coeff)
check('excess over D/3 is W^2/6; with W ~ T log(1/T)/(2M) the main term is T^2 log^2(1/T)/(24 M^2)',
      excess_is(F(1, 6)) and F(1, 6) * F(1, 2) ** 2 == F(1, 24))
control('excess W^2/7', excess_is(F(1, 7)))
# H/3 = (log 2)/2 and h(1/4)/2 = log 2 - (3/8) log 3 in units T/(2M): H/3 > h/2 iff 3^3 > 2^4
check('complementary bounds B_i/2 stay strictly below D/3 as p -> 1/4 (27 > 16)', 3 ** 3 > 2 ** 4)

# ---------------------------------------------------------------------------------------------- D
print('D. Midpoint test for prescribed signed endpoints (x = sqrt s for the comparable branch)')
# comparable branch: (P + Q)/2 has imaginary part (0, 0, x z), W = 4x^2 + ..., z = (3/2) x^2 + ...
mid = [(p + q) * F(1, 2) for p, q in zip(IMAG[0], IMAG[3])]
check('comparable branch: the midpoint has only the third imaginary coordinate, x z', mid[0] == 0 and mid[1] == 0 and mid[2] == z)
ratio_comparable = zz[1] ** 2 / Wser[1] ** 3                # (x z)^2 / W^3
check('comparable branch: squared limit (3/2)^2/4^3 = (3/16)^2', ratio_comparable == F(3, 16) ** 2)

# thin branch: imaginary parts (z,x,y), (x,y,z), (x,-y,-z), (z,-x,-y) for h = 1; the case h = -1 changes signs of z and y
THIN = 9                                                    # truncation order in x


def xs(terms):
    r = [F(0)] * (THIN + 1)
    for e, v in terms.items():
        r[e] += F(v)
    return r


xadd = lambda f, g, u=1: [p + u * q for p, q in zip(f, g)]
xmul = lambda f, g: smul(f, g, THIN)


def thin_residual(z3, y5):
    """two product equations with z = z3 x^3, y = y5 x^5; returns their lowest coefficients x^4 and x^6"""
    X, Zt, Y = xs({1: 1}), xs({3: z3}), xs({5: y5})
    neg = lambda f: [-p for p in f]
    im = [(Zt, X, Y), (X, Y, Zt), (X, neg(Y), neg(Zt)), (Zt, neg(X), neg(Y))]
    nn = xadd(xadd(xmul(X, X), xmul(Y, Y)), xmul(Zt, Zt))
    dot = lambda i, j: xadd(xadd(xmul(im[i][0], im[j][0]), xmul(im[i][1], im[j][1])), xmul(im[i][2], im[j][2]))
    ov = lambda i, j: xadd(xs({0: 1}), xadd(dot(i, j), nn, -1))
    three = xadd(ov(0, 3), xmul(xmul(ov(0, 1), ov(1, 2)), ov(2, 3)), -1)
    two = xadd(ov(0, 2), xmul(ov(0, 1), ov(1, 2)), -1)
    lossW, lossN = xadd(xs({0: 1}), ov(0, 3), -1), xadd(xs({0: 1}), ov(1, 2), -1)
    return three[:5], two[:7], lossW[:3], lossN[:7]


three, two, lossW, lossN = thin_residual(F(-1, 2), F(1, 4))
check('thin branch: z ~ -x^3/2, y ~ x^5/4 solve the product equations at leading order (x^4 and x^6)',
      not any(three) and not any(two))
check('thin branch: W ~ 2x^2 and middle clock ~ x^6/2 = o(W)', lossW == [0, 0, 2] and lossN == [0] * 6 + [F(1, 2)])
check('thin branch: middle clock / W^3 -> 1/16, so it is o(W)', not any(lossN[:6]) and lossN[6] / lossW[2] ** 3 == F(1, 16))
print('  BY HAND: tau(T/2) ~ W/2 (cusp), so the middle error of the thin branch is ~ W/2, above D/3 = O(T).')
control('thin branch with z ~ -x^3/3', not any(thin_residual(F(-1, 3), F(1, 9))[0]))
ratio_thin = F(1, 2) ** 2 / F(2) ** 3
check('thin branch: squared limit (1/2)^2/2^3 = 1/32 = (1/(4 sqrt 2))^2', ratio_thin == F(1, 32) == F(1, 16 * 2))
control('the two limits agree', ratio_thin == ratio_comparable)
check('scale derivatives: W = 4x^2 + O(x^4) gives 8x, W = 2x^2 + O(x^4) gives 4x', 2 * Wser[1] == 8 and 2 * lossW[2] == 4)

# binary octahedral group over Q(sqrt 2): coordinates are pairs (r, t) for r + t sqrt 2
q2mul = lambda p, q: (p[0] * q[0] + 2 * p[1] * q[1], p[0] * q[1] + p[1] * q[0])
q2add = lambda *v: (sum(p[0] for p in v), sum(p[1] for p in v))
q2neg = lambda p: (-p[0], -p[1])


def qmul2(p, q):
    a, b, c_, d = p
    e, f, g, h = q
    return (q2add(q2mul(a, e), q2neg(q2mul(b, f)), q2neg(q2mul(c_, g)), q2neg(q2mul(d, h))),
            q2add(q2mul(a, f), q2mul(b, e), q2mul(c_, h), q2neg(q2mul(d, g))),
            q2add(q2mul(a, g), q2neg(q2mul(b, h)), q2mul(c_, e), q2mul(d, f)),
            q2add(q2mul(a, h), q2mul(b, g), q2neg(q2mul(c_, f)), q2mul(d, e)))


r0, r12, s12 = (F(0), F(0)), (F(1, 2), F(0)), (F(0), F(1, 2))
gens = [(s12, s12, r0, r0), (r12, r12, r12, r12)]
group, frontier = set(gens), list(gens)
while frontier:
    new = {qmul2(g, h) for g in frontier for h in gens} - group
    group |= new
    frontier = list(new)
check('binary octahedral group has 48 elements; 48 seeds * 6 signed axes * 2 branches = 576', len(group) == 48 and len(group) * 6 * 2 == 576)

print('  NOT CHECKED HERE: the classification that leaves only these two branches for short native triples;')
print('  the lower bound over all native routes and the bound 576 use it.  The RESULT line does not cover it.')
print('RESULT: ' + ('as stated' if not FAILS else 'FAILED'))
sys.exit(1 if FAILS else 0)
