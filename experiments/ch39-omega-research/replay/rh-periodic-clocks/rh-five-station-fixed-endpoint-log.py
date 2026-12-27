"""Five stations, direct reading fixed: the sixteen determinants, the first root and the coefficient 1/6.

Setting.  G is a positive definite 5x5 overlap matrix with positive entries and unit diagonal.  Five real
unit quaternions with the prescribed overlap G_04 fit it with least maximum absolute log error log(u*),
where u* > 1 is the smallest root above one of det H_s(u) over the sixteen sign vectors s with s_0 = 1, and
H_s(u) keeps the diagonal and the direct entry of G and has G_ij u^(-s_i s_j) elsewhere.

What is computed (integers and rationals only; roots are counted with Sturm chains; standard library only):
 A. G_ij = 2^-|i-j|: positive definiteness, the sixteen polynomials det(u H_s(u)), the first root above one
    of each, the minimising signs (+,-,+,-,+), the interval (28201/21482, 6300/4799) and the printed
    degree-eight polynomial.  That polynomial factors, and u* is a root of the quintic factor.
 B. Rank four and positive semidefiniteness at the first root; an enclosure of log(u*).
 C. Exact product-overlap paths with four positive legs: the triangular factor and det = prod (1 - c_i^2).
 D. The small-gap coefficient 1/6: -x'Dx = 2|y|^2 on the zero-sum space, the nonnegative matrix with row
    sums 12, equality at x = (1,-2,2,-2,1), and the same coefficient seen on G = 1 - A|i-j| at A = 1/1000.

No files, no network, no subprocess.  Last line: RESULT.  Exit status 0 only if every check passes."""
import sys
from fractions import Fraction as F
from itertools import permutations, product
from math import gcd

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


# ---------------------------------------------------------------- polynomials: lists, lowest degree first
def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def pmul(p, q):
    r = [F(0)] * (len(p) + len(q) - 1) if p and q else []
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return trim(r)


def ev(p, x):
    v = F(0)
    for a in reversed(p):
        v = v * x + a
    return v


def primitive(p):
    """integer coefficients without common factor, positive leading coefficient"""
    den = 1
    for a in p:
        den = den * F(a).denominator // gcd(den, F(a).denominator)
    ints = [int(a * den) for a in p]
    g = 0
    for a in ints:
        g = gcd(g, a)
    g = g if ints[-1] > 0 else -g
    return [a // g for a in ints]


def rem(p, q):
    p = [F(a) for a in p]
    while len(p) >= len(q):
        c = p[-1] / q[-1]
        for i in range(len(q)):
            p[len(p) - len(q) + i] -= c * q[i]
        p = trim(p[:-1])
    return p


def sturm(p):
    p = primitive(trim(p))
    chain = [p, trim([i * a for i, a in enumerate(p)][1:])]
    while True:
        r = rem(chain[-2], chain[-1])
        if not r:
            return chain
        m = max(abs(a) for a in r)
        chain.append([-a / m for a in r])               # positive scaling keeps the signs


def variations(chain, x):
    """x = None stands for +infinity"""
    signs = [(p[-1] if x is None else ev(p, x)) for p in chain]
    signs = [v > 0 for v in signs if v != 0]
    return sum(a != b for a, b in zip(signs, signs[1:]))


def roots_in(chain, lo, hi):
    """number of distinct real roots in (lo, hi]; hi = None for +infinity"""
    return variations(chain, lo) - variations(chain, hi)


def first_root(p, lo, width):
    """isolating interval (a, b] of the smallest root above lo, or None"""
    ch = sturm(p)
    if roots_in(ch, lo, None) == 0:
        return None
    hi = lo + 1
    while roots_in(ch, lo, hi) == 0:
        hi += 1
    a, b = lo, hi
    while b - a > width or roots_in(ch, a, b) > 1:
        m = (a + b) / 2
        if roots_in(ch, a, m) > 0:
            b = m
        else:
            a = m
    return a, b


SIGNATURE = {}
for perm in permutations(range(5)):
    inv = sum(perm[i] > perm[j] for i in range(5) for j in range(i + 1, 5))
    SIGNATURE[perm] = -1 if inv % 2 else 1


def det_poly(G, s, size=5):
    """det of the leading principal block of u*H_s(u): entries are monomials coefficient*u^e"""
    entry = [[(G[i][j], 1 if i == j or {i, j} == {0, 4} else 1 - s[i] * s[j]) for j in range(5)] for i in range(5)]
    out = [F(0)] * (2 * size + 1)
    for perm in permutations(range(size)):
        c, e = F(SIGNATURE[perm + tuple(range(size, 5))]), 0
        for i, j in enumerate(perm):
            c, e = c * entry[i][j][0], e + entry[i][j][1]
        out[e] += c
    return trim(out)


SIGNS = [(1,) + t for t in product((1, -1), repeat=4)]
show = lambda s: '(' + ','.join('+' if x > 0 else '-' for x in s) + ')'


def poly_text(p):
    return ' '.join('%+d u^%d' % (a, i) for i, a in reversed(list(enumerate(p))) if a)


def positive_definite(M):
    M = [[F(x) for x in row] for row in M]
    for c in range(len(M)):
        if M[c][c] <= 0:
            return False
        for r in range(c + 1, len(M)):
            f = M[r][c] / M[c][c]
            M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return True


# ---------------------------------------------------------------------------------------------- A
print('A. The sixteen determinants for G_ij = 2^-|i-j|')
G = [[F(1, 2 ** abs(i - j)) for j in range(5)] for i in range(5)]
check('G is positive definite with positive entries, G_04 = 1/16', positive_definite(G) and G[0][4] == F(1, 16))
LO, HI = F(28201, 21482), F(6300, 4799)
STAR = (1, -1, 1, -1, 1)
POLY = {s: det_poly(G, s) for s in SIGNS}
FIRST = {}
for s in SIGNS:
    core = primitive(POLY[s])
    FIRST[s] = first_root(POLY[s], F(1), F(1, 10 ** 9))
    r = FIRST[s]
    print('  %s  first root above one: %s   det(u H) ~ %s'
          % (show(s), 'none        ' if r is None else '%.9f ' % float(r[1]), poly_text(core)))
check('all sixteen matrices are positive definite at u = 1', all(ev(POLY[s], F(1)) == ev(POLY[SIGNS[0]], F(1)) > 0 for s in SIGNS))
check('at least one determinant has a root above one; the all-plus determinant has none', any(FIRST.values()) and FIRST[(1,) * 5] is None)


def first_is(signs, lo, hi, polys=None):
    """the determinant of `signs` has exactly one root in (lo, hi) and nothing in (1, lo]; the other fifteen have
    no root in (1, hi]"""
    polys = polys or POLY
    for s, p in polys.items():
        ch = sturm(p)
        if s == signs:
            if roots_in(ch, F(1), lo) != 0 or roots_in(ch, lo, hi) != 1 or ev(p, lo) == 0 or ev(p, hi) == 0:
                return False
        elif roots_in(ch, F(1), hi) != 0:
            return False
    return True


check('first root: signs (+,-,+,-,+) only, one root in (28201/21482, 6300/4799), width %.2e' % float(HI - LO), first_is(STAR, LO, HI))
OCTIC = [10, 0, -245, 6, 1284, 644, -1384, -60, 177]


def octic_ok(p):
    """det(u H_s(u)) is a constant times u times the printed polynomial"""
    return primitive(POLY[STAR]) == primitive([0] + list(p))


check('177u^8-60u^7-1384u^6+644u^5+1284u^4+6u^3-245u^2+10 is that determinant up to a constant and a factor u', octic_ok(OCTIC))
CUBIC, QUINTIC = [5, -20, 0, 3], [2, 8, -17, -68, -20, 59]
check('it factors as (3u^3-20u+5)(59u^5-20u^4-68u^3-17u^2+8u+2); u* is a root of the quintic, not of the cubic',
      pmul([F(a) for a in CUBIC], [F(a) for a in QUINTIC]) == [F(a) for a in OCTIC]
      and roots_in(sturm(QUINTIC), LO, HI) == 1 and roots_in(sturm(CUBIC), LO, HI) == 0)


def irreducible_mod(p, q):
    """no factor of degree <= deg/2 modulo the prime q (trial division over all monic polynomials)"""
    p = [a % q for a in p]
    if p[-1] == 0:
        return False
    for d in range(1, (len(p) - 1) // 2 + 1):
        for low in product(range(q), repeat=d):
            f, r = list(low) + [1], list(p)
            while len(r) >= len(f):
                c = r[-1]
                for i in range(len(f)):
                    r[len(r) - len(f) + i] = (r[len(r) - len(f) + i] - c * f[i]) % q
                r.pop()
            if not any(r):
                return False
    return True


prime = next((q for q in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37) if irreducible_mod(QUINTIC, q)), None)
check('the quintic is irreducible over the rationals (irreducible modulo %s), so it is the minimal polynomial of u*' % prime, prime is not None)
control('177 replaced by 178 in the printed polynomial', octic_ok(OCTIC[:-1] + [178]))
control('the interval (6300/4799, 6301/4799)', first_is(STAR, HI, F(6301, 4799)))
control('minimising signs (+,+,-,+,+)', first_is((1, 1, -1, 1, 1), LO, HI))
G2 = [[F(1, 2 ** abs(i - j)) if {i, j} != {0, 4} else F(1, 15) for j in range(5)] for i in range(5)]
control('direct entry 1/15 in place of 1/16, same interval', first_is(STAR, LO, HI, {s: det_poly(G2, s) for s in SIGNS}))

# ---------------------------------------------------------------------------------------------- B
print('B. The matrix at the first root')
minors = [det_poly(G, STAR, n) for n in range(1, 5)]
check('the leading minors of orders 1..4 keep their positive sign on [1, 6300/4799], so H is positive semidefinite of rank four at u*',
      all(ev(p, F(1)) > 0 and roots_in(sturm(p), F(1), HI) == 0 for p in minors))


def log_bounds(x, terms=12):
    """rational bounds for log x, x > 1: 2 artanh(y), y = (x-1)/(x+1)"""
    y = (x - 1) / (x + 1)
    low = 2 * sum(y ** (2 * n + 1) / (2 * n + 1) for n in range(terms))
    return low, low + 2 * y ** (2 * terms + 1) / ((2 * terms + 1) * (1 - y * y))


fine = first_root(POLY[STAR], F(1), F(1, 10 ** 14))
low, high = log_bounds(fine[0])[0], log_bounds(fine[1])[1]
check('least error: 0.272142063299 < log u* < 0.272142063301 (u* = %.12f...)' % float(fine[0]),
      LO < fine[0] < fine[1] < HI and F(272142063299, 10 ** 12) < low < high < F(272142063301, 10 ** 12))

# ---------------------------------------------------------------------------------------------- C
print('C. Exact product overlaps on four positive legs')


def product_matrix(c):
    M = [[F(1)] * 5 for _ in range(5)]
    for i in range(5):
        for j in range(i + 1, 5):
            M[i][j] = M[j][i] = M[i][j - 1] * c[j - 1]
    return M


def det(M):
    M, d = [row[:] for row in M], F(1)
    for c in range(len(M)):
        piv = next((r for r in range(c, len(M)) if M[r][c] != 0), None)
        if piv is None:
            return F(0)
        if piv != c:
            M[c], M[piv], d = M[piv], M[c], -d
        d *= M[c][c]
        for r in range(c + 1, len(M)):
            f = M[r][c] / M[c][c]
            M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return d


def minors_are_products(n):
    """both sides have degree at most two in every c_i, so agreement on a 3x3x3x3 grid is an identity"""
    for c in product((F(0), F(1, 3), F(1, 2)), repeat=4):
        rhs = F(1)
        for x in c[:n - 1]:
            rhs *= 1 - x * x
        if det([row[:n] for row in product_matrix(c)[:n]]) != rhs:
            return False
    return True


check('leading minors of the product matrix are 1, 1-c1^2, ..., prod(1-ci^2): triangular factor with diagonal 1, sqrt(1-ci^2)',
      all(minors_are_products(n) for n in range(1, 6)))

# ---------------------------------------------------------------------------------------------- D
print('D. The coefficient 1/6 for small equal gaps')
ADJ = [(i, j) for i in range(5) for j in range(i + 1, 5) if (i, j) != (0, 4)]
INC = [[1 if i in (r, r - 1) else 0 for i in range(4)] for r in range(5)]     # rows of I: v_{r-1} + v_r


def b_matrix(pairs):
    return [[sum(INC[i][p] * INC[j][q] + INC[j][p] * INC[i][q] for i, j in pairs) for q in range(4)] for p in range(4)]


B = b_matrix(ADJ)
check('B = I\'JI = %s: nonnegative, all row sums 12' % B, all(x >= 0 for row in B for x in row) and all(sum(row) == 12 for row in B))
dist = [[abs(i - j) for j in range(5)] for i in range(5)]
basis = [[0] * i + [1, -1] + [0] * (3 - i) for i in range(4)]            # y = i-th unit vector
quad = lambda M, x, y: sum(M[i][j] * x[i] * y[j] for i in range(len(x)) for j in range(len(y)))
check('-x\'Dx = 2(y0^2+y1^2+y2^2+y3^2) for zero-sum x (checked on a basis, as a bilinear identity)',
      all(-quad(dist, basis[i], basis[j]) == (2 if i == j else 0) for i in range(4) for j in range(4)))
x = (1, -2, 2, -2, 1)
base, slope = -quad(dist, x, x), sum(2 * abs(x[i] * x[j]) for i, j in ADJ)
check('at x = (1,-2,2,-2,1): the form is %d - %d t, zero exactly at t = 1/6; its signs are the alternating vertex' % (base, slope),
      F(base, slope) == F(1, 6) and all((a > 0) == (b > 0) for a, b in zip(x, STAR)))


def tangent_positive(t):
    """2|v|^2 - t v'Bv > 0 for all v != 0 (row-sum bound is sharp because B has constant row sums)"""
    return positive_definite([[(2 if p == q else 0) - t * B[p][q] for q in range(4)] for p in range(4)])


check('2|v|^2 - t v\'Bv is positive definite at t = 1/6 - 1/1000 and not at t = 1/6', tangent_positive(F(1, 6) - F(1, 1000)) and not tangent_positive(F(1, 6)))
control('positive definite at t = 1/5', tangent_positive(F(1, 5)))
Asmall = F(1, 1000)
Gs = [[1 - Asmall * abs(i - j) for j in range(5)] for i in range(5)]
small = {s: det_poly(Gs, s) for s in SIGNS}


def small_gap(center, margin):
    """the first root of the sixteen determinants lies in (1 + A(center-margin), 1 + A(center+margin)), alternating signs"""
    return first_is(STAR, 1 + Asmall * (center - margin), 1 + Asmall * (center + margin), small)


check('G = 1 - A|i-j|, A = 1/1000: first root with alternating signs and (u*-1)/A within 1/1000 of 1/6',
      positive_definite(Gs) and small_gap(F(1, 6), F(1, 1000)))
control('the same with 1/5 in place of 1/6', small_gap(F(1, 5), F(1, 1000)))

print('RESULT: ' + ('as stated' if not FAILS else 'FAILED'))
sys.exit(1 if FAILS else 0)
