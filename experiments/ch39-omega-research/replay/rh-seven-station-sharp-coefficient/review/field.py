"""Second reader: own exact arithmetic in Q(t) and own rational interval arithmetic (pure Python, no FLINT).

t = the root of P(x) = 20x^6+60x^5-167x^4-576x^3-375x^2+54x+40 in (0.3159635192, 0.3159635193).

* Q(t): polynomials of degree < 6 with Fraction coefficients, reduced modulo P.
  A reduced polynomial that is 0 represents the number 0.  Conversely a non-zero reduced polynomial represents a
  non-zero number because P is irreducible over Q (checked below without a computer algebra system).
* Intervals: [lo, hi] with integers scaled by 2^PREC, every operation rounded outwards.
"""
from fractions import Fraction as Fr
from math import isqrt, gcd

PC = [40, 54, -375, -576, -167, 60, 20]          # ascending
PREC = 240
ONE = 1 << PREC


def pval(cs, x):
    v = Fr(0)
    for c in reversed(cs):
        v = v * x + c
    return v


# ---- irreducibility of P over Q -------------------------------------------------------------
def factor_degrees_mod(p):
    """degrees of the irreducible factors of P mod p (p not dividing 20 disc); None if not squarefree"""
    def trim(a):
        while a and a[-1] % p == 0:
            a.pop()
        return a

    def pmod(a, b):
        a = [x % p for x in a]
        trim(a)
        inv = pow(b[-1], -1, p)
        while len(a) >= len(b):
            q = a[-1] * inv % p
            s = len(a) - len(b)
            for i, y in enumerate(b):
                a[i + s] = (a[i + s] - q * y) % p
            trim(a)
        return a

    def pgcd(a, b):
        a, b = trim([x % p for x in a]), trim([x % p for x in b])
        while b:
            a, b = b, pmod(a, b)
        inv = pow(a[-1], -1, p)
        return [x * inv % p for x in a]

    def pmul(a, b, m):
        r = [0] * (len(a) + len(b) - 1) if a and b else []
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                r[i + j] = (r[i + j] + x * y) % p
        return pmod(r, m)

    def pdiv(a, b):
        a = [x % p for x in a]
        inv = pow(b[-1], -1, p)
        q = [0] * (len(a) - len(b) + 1)
        for s in range(len(a) - len(b), -1, -1):
            c = a[s + len(b) - 1] * inv % p
            q[s] = c
            for i, y in enumerate(b):
                a[i + s] = (a[i + s] - c * y) % p
        assert not any(a)
        return trim(q)

    f = trim([x % p for x in PC])
    if len(f) != 7:
        return None
    d = trim([(i * c) % p for i, c in enumerate(f)][1:])
    if len(pgcd(f, d)) != 1:
        return None
    degs = []
    x = [0, 1]
    h = x[:]
    k = 0
    while len(f) > 1:
        k += 1
        # h <- h^p mod f
        r, b, e = [1], pmod(h, f), p
        while e:
            if e & 1:
                r = pmul(r, b, f)
            b = pmul(b, b, f)
            e >>= 1
        h = r
        g = h + [0] * (2 - len(h)) if len(h) < 2 else h[:]
        g[1] = (g[1] - 1) % p
        g = trim(g[:])
        g = pgcd(f, g) if g else f[:]
        if len(g) > 1:
            degs += [k] * ((len(g) - 1) // k)
            f = pdiv(f, g)
            if len(f) > 1:
                h = pmod(h, f)
    return sorted(degs)


def irreducible_certificate():
    """a degree-d factor over Q would give, for every good prime, a subset of the factor degrees with sum d."""
    from itertools import combinations
    poss = set(range(1, 6))
    used = []
    p = 7
    while poss and p < 400:
        if all(p % q for q in range(2, int(p ** .5) + 1)):
            dg = factor_degrees_mod(p)
            if dg:
                sums = {sum(s) for r in range(1, len(dg)) for s in combinations(dg, r)}
                new = poss & sums
                if new != poss:
                    used.append((p, dg))
                poss = new
        p += 1
    return not poss, used


# ---- the root t -----------------------------------------------------------------------------
LO, HI = Fr(3159635192, 10 ** 10), Fr(3159635193, 10 ** 10)
assert pval(PC, LO) > 0 > pval(PC, HI)
_D = [i * c for i, c in enumerate(PC)][1:]
_DD = [i * c for i, c in enumerate(_D)][1:]
# P' < 0 on [LO,HI]:  P'(x) <= P'(LO) + (HI-LO) max|P''|,  |P''| <= sum |coefficients| on [0,1]
assert pval(_D, LO) + (HI - LO) * sum(abs(c) for c in _DD) < 0
_a, _b = LO, HI
while _b - _a > Fr(1, 1 << (PREC + 20)):
    _m = (_a + _b) / 2
    if pval(PC, _m) > 0:
        _a = _m
    else:
        _b = _m
TLO, THI = _a, _b


def fdiv(a, b):
    return a // b


def cdiv(a, b):
    return -((-a) // b)


class Iv:
    """closed interval with outward rounding"""
    __slots__ = ("a", "b")

    def __init__(self, a, b=None):
        self.a = a
        self.b = a if b is None else b

    @staticmethod
    def of(x, y=None):
        x = Fr(x)
        y = x if y is None else Fr(y)
        return Iv(fdiv(x.numerator << PREC, x.denominator), cdiv(y.numerator << PREC, y.denominator))

    def __add__(s, o):
        o = _iv(o)
        return Iv(s.a + o.a, s.b + o.b)
    __radd__ = __add__

    def __neg__(s):
        return Iv(-s.b, -s.a)

    def __sub__(s, o):
        o = _iv(o)
        return Iv(s.a - o.b, s.b - o.a)

    def __rsub__(s, o):
        return _iv(o) - s

    def __mul__(s, o):
        o = _iv(o)
        c = (s.a * o.a, s.a * o.b, s.b * o.a, s.b * o.b)
        return Iv(min(c) >> PREC, -((-max(c)) >> PREC))
    __rmul__ = __mul__

    def inv(s):
        assert s.a > 0 or s.b < 0, "interval contains 0"
        n = 1 << (2 * PREC)
        return Iv(min(fdiv(n, s.a), fdiv(n, s.b)), max(cdiv(n, s.a), cdiv(n, s.b)))

    def __truediv__(s, o):
        return s * _iv(o).inv()

    def __rtruediv__(s, o):
        return _iv(o) * s.inv()

    def sqrt(s):
        assert s.a >= 0
        r = isqrt(s.b << PREC)
        return Iv(isqrt(s.a << PREC), r if r * r == s.b << PREC else r + 1)

    def abs(s):
        if s.a >= 0:
            return s
        if s.b <= 0:
            return -s
        return Iv(0, max(-s.a, s.b))

    def sq(s):
        t = s.abs()
        return Iv((t.a * t.a) >> PREC, -((-(t.b * t.b)) >> PREC))

    def lo(s):
        return Fr(s.a, ONE)

    def hi(s):
        return Fr(s.b, ONE)

    def pos(s):
        return s.a > 0

    def neg(s):
        return s.b < 0

    def __float__(s):
        return float(Fr(s.a + s.b, 2 * ONE))

    def __repr__(s):
        return "[%.12g,%.12g]" % (float(s.lo()), float(s.hi()))


def _iv(x):
    return x if isinstance(x, Iv) else Iv.of(x)


TIV = Iv.of(TLO, THI)


class E:
    """element of Q(t)"""
    __slots__ = ("c",)

    def __init__(self, c):
        if isinstance(c, (int, Fr)):
            c = [Fr(c)]
        c = [Fr(x) for x in c]
        # reduce modulo P
        while len(c) > 6:
            q = c[-1] / PC[6]
            n = len(c) - 7
            if q:
                for i in range(7):
                    c[n + i] -= q * PC[i]
            c.pop()
        while c and c[-1] == 0:
            c.pop()
        self.c = c

    def __add__(s, o):
        o = _e(o)
        n = max(len(s.c), len(o.c))
        return E([(s.c[i] if i < len(s.c) else 0) + (o.c[i] if i < len(o.c) else 0) for i in range(n)])
    __radd__ = __add__

    def __neg__(s):
        return E([-x for x in s.c])

    def __sub__(s, o):
        return s + (-_e(o))

    def __rsub__(s, o):
        return _e(o) - s

    def __mul__(s, o):
        o = _e(o)
        if not s.c or not o.c:
            return E([])
        r = [Fr(0)] * (len(s.c) + len(o.c) - 1)
        for i, x in enumerate(s.c):
            for j, y in enumerate(o.c):
                r[i + j] += x * y
        return E(r)
    __rmul__ = __mul__

    def zero(s):
        return not s.c

    def inv(s):
        """solve s * u = 1 as a 6x6 rational linear system"""
        assert s.c
        cols = []
        p = s
        for _ in range(6):
            cols.append([p.c[i] if i < len(p.c) else Fr(0) for i in range(6)])
            p = p * E([0, 1])
        M = [[cols[j][i] for j in range(6)] + [Fr(1 if i == 0 else 0)] for i in range(6)]
        for k in range(6):
            r = next(i for i in range(k, 6) if M[i][k] != 0)
            M[k], M[r] = M[r], M[k]
            iv = 1 / M[k][k]
            M[k] = [x * iv for x in M[k]]
            for i in range(6):
                if i != k and M[i][k]:
                    f = M[i][k]
                    M[i] = [x - f * y for x, y in zip(M[i], M[k])]
        u = E([M[i][6] for i in range(6)])
        assert (s * u - 1).zero()
        return u

    def __truediv__(s, o):
        return s * _e(o).inv()

    def __rtruediv__(s, o):
        return _e(o) * s.inv()

    def iv(s):
        r = Iv(0)
        for x in reversed(s.c):
            r = r * TIV + Iv.of(x)
        return r

    def sign(s):
        if s.zero():
            return 0
        v = s.iv()
        if v.pos():
            return 1
        if v.neg():
            return -1
        raise ArithmeticError("sign not decided at this precision")

    def __float__(s):
        return float(s.iv())


def _e(x):
    return x if isinstance(x, E) else E(x)


T = E([0, 1])


def mm(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(1, len(B))), A[i][0] * B[0][j]) for j in range(len(B[0]))] for i in range(len(A))]


def tr_(A):
    return [list(r) for r in zip(*A)]


def kernel(A):
    """basis (list of vectors) of the right kernel over Q(t), exact"""
    A = [list(map(_e, r)) for r in A]
    n, m = len(A), len(A[0])
    piv = []
    r = 0
    for c in range(m):
        p = next((i for i in range(r, n) if not A[i][c].zero()), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        iv = A[r][c].inv()
        A[r] = [x * iv for x in A[r]]
        for i in range(n):
            if i != r and not A[i][c].zero():
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        piv.append(c)
        r += 1
        if r == n:
            break
    out = []
    for fcol in range(m):
        if fcol in piv:
            continue
        v = [E(0)] * m
        v[fcol] = E(1)
        for i, pc in enumerate(piv):
            v[pc] = -A[i][fcol]
        out.append(v)
    return out, len(piv)


if __name__ == "__main__":
    ok, used = irreducible_certificate()
    print("P irreducible over Q (factor degrees modulo primes exclude every proper degree):", ok, used)
    print("t in", TIV, " width 2^-%d" % (PREC + 20))
    x = E([1, 2, Fr(3, 7)])
    assert (x * x.inv() - 1).zero()
    assert abs(float(x) - (1 + 2 * float(TIV) + 3 / 7 * float(TIV) ** 2)) < 1e-14
    print("RESULT: as stated" if ok else "RESULT: FAIL")
