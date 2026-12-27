"""Rigorous two-sided bounds of G(X) for entrywise non-negative X, own code.

max_j Q^n(X)_jj <= G(X)^(2^n) <= Tr Q^n(X).
Entries are non-negative, one beat is monotone in every entry, so integer lower/upper bounds are
propagated with a common power-of-two exponent:  lo*2^E <= Q^n(X) <= hi*2^E  entrywise.
C is replaced by dyadic lower/upper bounds with `bits`+64 bits.  Logarithms at the very end use
mpmath's interval context (outward rounding).
"""
from fractions import Fraction as F
from mpmath import iv, mp


def lnG_bounds(C, X, beats, bits, stop=None):
    n = len(C)
    k = bits + 64
    Cl = [[(c.numerator << k) // c.denominator for c in r] for r in C]
    Cu = [[-((-c.numerator << k) // c.denominator) for c in r] for r in C]
    lo = [[(x.numerator << k) // x.denominator for x in r] for r in X]
    hi = [[-((-x.numerator << k) // x.denominator) for x in r] for r in X]
    E = -k
    iv.prec = bits + 80
    out = []
    t = 0
    while True:
        ld = max(lo[i][i] for i in range(n))
        ut = sum(hi[i][i] for i in range(n))
        if ld > 0:
            l = (iv.log(iv.mpf(ld)) + E * iv.log(iv.mpf(2))) / iv.mpf(2) ** t
            u = (iv.log(iv.mpf(ut)) + E * iv.log(iv.mpf(2))) / iv.mpf(2) ** t
            out.append((t, l.a, u.b))
        if t == beats:
            return out
        sl = [[Cl[i][j] * lo[i][j] for j in range(n)] for i in range(n)]
        su = [[Cu[i][j] * hi[i][j] for j in range(n)] for i in range(n)]
        l2 = [[sum(sl[i][a] * sl[a][j] for a in range(n)) for j in range(n)] for i in range(n)]
        u2 = [[sum(su[i][a] * su[a][j] for a in range(n)) for j in range(n)] for i in range(n)]
        top = max(u2[i][i] for i in range(n))
        s = max(top.bit_length() - bits, 0)
        lo = [[x >> s for x in r] for r in l2]
        hi = [[-((-x) >> s) for x in r] for r in u2]
        E = 2 * (E - k) + s
        t += 1
