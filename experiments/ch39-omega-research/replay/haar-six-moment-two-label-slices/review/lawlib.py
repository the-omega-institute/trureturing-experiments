"""Second reader's shared library, written from the definitions on the book page (no code taken from the reviewed program).

Labels are rays (nonzero real quaternions up to a real factor).  A law on a label set L is a real function p on L x L
with  sum p(x,y) m(x ybar)/|x ybar|^6 = Haar mean of m  for all 84 monomials m of degree 6.

decide(labels) answers exactly over Q and always returns a certificate that is checked in plain Python integers:
  ('law', w)   : rational weights w on the address rays, all 84 equations verified;
  ('none', F)  : an integer sextic form F (84 coefficients) that vanishes at every address and has nonzero Haar mean.
"""
from fractions import Fraction
from itertools import product
from math import gcd
from flint import fmpz_mat, nmod_mat

BASIS = ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))


def _structure():
    """structure constants c[a][b] = (index, sign) for e_a e_b from ij = k, jk = i, ki = j and squares -1"""
    tab = {}
    for a in range(4):
        tab[0, a] = (a, 1)
        tab[a, 0] = (a, 1)
    for a in (1, 2, 3):
        tab[a, a] = (0, -1)
    for a, b, c in ((1, 2, 3), (2, 3, 1), (3, 1, 2)):
        tab[a, b] = (c, 1)
        tab[b, a] = (c, -1)
    return tab


TAB = _structure()


def mul(p, q):
    r = [0, 0, 0, 0]
    for a in range(4):
        for b in range(4):
            k, s = TAB[a, b]
            r[k] += s * p[a] * q[b]
    return tuple(r)


def bar(q):
    return (q[0], -q[1], -q[2], -q[3])


def nrm(q):
    return q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]


def ray(q):
    """primitive integer representative with positive first nonzero coordinate"""
    d = 0
    for x in q:
        d = gcd(d, abs(x))
    if d == 0:
        raise ValueError('zero quaternion')
    s = 1
    for x in q:
        if x:
            s = 1 if x > 0 else -1
            break
    return tuple(s * x // d for x in q)


V = tuple(BASIS)
U = tuple((1, a, b, c) for a in (1, -1) for b in (1, -1) for c in (1, -1))
T = V + U
N2 = tuple(sorted({ray(tuple(s * (k == a) + t * (k == b) for k in range(4)))
                   for a in range(4) for b in range(a + 1, 4) for s in (1, -1) for t in (1, -1)}))
O24 = T + N2

SEXTIC = [(a, b, c, 6 - a - b - c) for a in range(7) for b in range(7 - a) for c in range(7 - a - b)]
CUBIC_ODD = [m for m in ((a, b, c, 3 - a - b - c) for a in range(4) for b in range(4 - a) for c in range(4 - a - b))
             if (m[1] + m[2] + m[3]) % 2 == 1]


def odd_double_factorial(n):
    r = 1
    while n > 1:
        r *= n
        n -= 2
    return r


def gauss(m):
    """E x^m for four independent standard normal variables"""
    if any(k % 2 for k in m):
        return 0
    r = 1
    for k in m:
        r *= odd_double_factorial(k - 1)
    return r


def haar(m):
    """Haar mean of x^m on S^3: divide the Gaussian moment by E r^{|m|} = 4 * 6 * ... (|m|/2 factors)"""
    d = 1
    for k in range(sum(m) // 2):
        d *= 4 + 2 * k
    return Fraction(gauss(m), d)


HAAR192 = [gauss(m) for m in SEXTIC]            # 192 times the Haar means


def value(m, q):
    r = 1
    for x, k in zip(q, m):
        r *= x ** k
    return r


def column(q):
    return [value(m, q) for m in SEXTIC]


def address_set(labels):
    return sorted({ray(mul(x, bar(y))) for x in labels for y in labels})


def decide_rays(rays, target=None):
    """exact decision for a set of integer address rays, with a verified certificate"""
    tgt = HAAR192 if target is None else target
    cols = [column(a) for a in rays]
    n = len(cols)
    M = fmpz_mat(84, n, [cols[j][i] for i in range(84) for j in range(n)])
    # left kernel of M : sextic forms vanishing at all addresses
    N, nullity = M.transpose().nullspace()
    for j in range(nullity):
        F = [int(N[i, j]) for i in range(84)]
        mean = sum(f * h for f, h in zip(F, tgt))
        if mean:
            g = 0
            for f in F:
                g = gcd(g, abs(f))
            F = [f // g for f in F]
            if any(sum(f * v for f, v in zip(F, c)) for c in cols):
                raise ArithmeticError('certificate check failed (vanishing)')
            if sum(f * h for f, h in zip(F, tgt)) == 0:
                raise ArithmeticError('certificate check failed (mean)')
            return 'none', F
    # every form vanishing at the addresses has mean zero: solve for the weights and verify
    A = fmpz_mat(84, n + 1, [(cols[j][i] if j < n else tgt[i]) for i in range(84) for j in range(n + 1)])
    R, den, rk = A.rref()
    den = int(den)
    w = [Fraction(0)] * n
    for r in range(rk):
        c = next(k for k in range(n + 1) if R[r, k] != 0)
        if c == n:
            raise ArithmeticError('inconsistent decision')
        w[c] = Fraction(int(R[r, n]), den)
    for i in range(84):
        if sum(w[j] * cols[j][i] for j in range(n)) != tgt[i]:
            raise ArithmeticError('certificate check failed (law)')
    # weights for unit addresses: w_j * |a_j|^6 / 192, total 1
    unit = {a: w[j] * nrm(a) ** 3 / 192 for j, a in enumerate(rays)}
    if target is None and sum(unit.values()) != 1:
        raise ArithmeticError('total weight is not 1')
    return 'law', unit


def decide(labels, target=None):
    return decide_rays(address_set(labels), target)


PRIME = 4294967291                               # 2^32 - 5


def no_law_fast(rays):
    """True only when 'no law over Q' is certain: full column rank and a rank jump mod PRIME imply the same over Q.
    Returns None when the modular ranks do not settle the question (then use decide_rays)."""
    cols = [column(a) for a in rays]
    n = len(cols)
    A = nmod_mat(84, n + 1, [(cols[j][i] if j < n else HAAR192[i]) % PRIME for i in range(84) for j in range(n + 1)], PRIME)
    if A.rank() == n + 1:
        return True                              # rank over Q of [M|H] is n+1, so H is not in the span of the n columns
    return None


def rank_int(rows):
    if not rows:
        return 0
    return fmpz_mat(len(rows), len(rows[0]), [int(x) for r in rows for x in r]).rank()


def null_int(rows, n):
    """integer basis (list of vectors) of {v in Q^n : rows v = 0}"""
    if not rows:
        return [[int(i == j) for i in range(n)] for j in range(n)]
    N, k = fmpz_mat(len(rows), n, [int(x) for r in rows for x in r]).nullspace()
    out = []
    for j in range(k):
        v = [int(N[i, j]) for i in range(n)]
        g = 0
        for x in v:
            g = gcd(g, abs(x))
        v = [x // g for x in v]
        if any(sum(a * b for a, b in zip(r, v)) for r in rows):
            raise ArithmeticError('null vector check failed')
        out.append(v)
    return out


class Report:
    def __init__(self, title):
        self.bad = []
        print(title, flush=True)

    def head(self, s):
        print('\n-- ' + s, flush=True)

    def ok(self, name, cond, info=None):
        print(('   ok   ' if cond else '   FAIL ') + name + ('' if info is None else ' | ' + str(info)), flush=True)
        if not cond:
            self.bad.append(name)
        return cond

    def note(self, s):
        print('        ' + s, flush=True)

    def done(self):
        print('\nfailures: %d' % len(self.bad))
        for b in self.bad:
            print('  ' + b)
        print('RESULT: as stated' if not self.bad else 'RESULT: FAILED')
        raise SystemExit(1 if self.bad else 0)
