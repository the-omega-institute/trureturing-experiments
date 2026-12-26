"""The matrix of Section 1 of the note, typed in again from the text (not copied from the author's programs).

Entries are exact: `Q` objects are polynomials in a, b, c, d divided by a power of N = |g|^2, or plain rationals when the
quaternion is numeric.  R[i][p] with i = row, p = column; i' = i+1, i'' = i+2 (mod 3)."""
from fractions import Fraction
from flint import fmpq, fmpq_mpoly_ctx

SYM = [(i, j) for i in range(3) for j in range(i, 3)]
OFF = [(p, l) for p in range(3) for l in range(3) if p != l]
ROWS = [(m, i, j) for m in (2, 3, 4) for (i, j) in SYM] + [('G', i, j) for i in range(3) for j in range(3)]


def five(R):
    """Lambda_2, Lambda_3, Lambda_4, B, C from a 3x3 array R whose entries support + - * and Fraction multiples"""
    s = [[R[i][p]*R[i][p] for p in range(3)] for i in range(3)]
    L2, L3, L4, B, C = [[[None]*3 for _ in range(3)] for _ in range(5)]
    for i in range(3):
        i1, i2 = (i + 1) % 3, (i + 2) % 3
        for p in range(3):
            p1, p2 = (p + 1) % 3, (p + 2) % 3
            u = R[i][p]
            L2[i][p] = R[i1][p2]*R[i2][p1]*4
            L3[i][p] = (u*(s[i1][p1] - s[i2][p1] - s[i1][p2] + s[i2][p2])
                        + R[i][p1]*(R[i1][p]*R[i1][p1] - R[i2][p]*R[i2][p1])*2
                        - R[i][p2]*(R[i1][p]*R[i1][p2] - R[i2][p]*R[i2][p2])*2 - u*2)
            L4[i][p] = (u*u*u - u)*5
            B[i][p] = u*(s[i1][p] - s[i2][p])*2
            C[i][p] = u*(s[i][p1] - s[i][p2])*2
    return {2: L2, 3: L3, 4: L4, 'B': B, 'C': C}


def L_of(R, Z):
    """the 27 numbers L_q(Z) in the order ROWS"""
    F = five(R)

    def mm(X, Y):
        return [[sum((X[i][k]*Y[k][j] for k in range(1, 3)), X[i][0]*Y[0][j]) for j in range(3)] for i in range(3)]
    out = []
    for m in (2, 3, 4):
        X = mm(F[m], Z)
        out += [X[i][j] + X[j][i] for (i, j) in SYM]
    X, Y = mm(F['B'], Z), mm(F['C'], Z)
    out += [X[i][j] + Y[j][i] for i in range(3) for j in range(3)]
    return out


class Q:
    """poly / N^k with N = a^2+b^2+c^2+d^2 (exact identity test by cross multiplication)"""
    ctx = fmpq_mpoly_ctx.get(('a', 'b', 'c', 'd'), 'degrevlex')
    N = None
    __slots__ = ('f', 'k')

    def __init__(self, f, k=0):
        self.f, self.k = f, k

    @classmethod
    def lift(cls, x):
        if isinstance(x, Q):
            return x
        if isinstance(x, Fraction):
            x = fmpq(x.numerator, x.denominator)
        return Q(cls.ctx.constant(x), 0)

    def _al(self, o):
        o = Q.lift(o)
        k = max(self.k, o.k)
        return self.f*Q.N**(k - self.k), o.f*Q.N**(k - o.k), k

    def __add__(self, o):
        x, y, k = self._al(o)
        return Q(x + y, k)
    __radd__ = __add__

    def __sub__(self, o):
        x, y, k = self._al(o)
        return Q(x - y, k)

    def __rsub__(self, o):
        return Q.lift(o) - self

    def __neg__(self):
        return Q(-self.f, self.k)

    def __mul__(self, o):
        o = Q.lift(o)
        return Q(self.f*o.f, self.k + o.k)
    __rmul__ = __mul__

    def __pow__(self, n):
        return Q(self.f**n, self.k*n)

    def __eq__(self, o):
        x, y, _ = self._al(o)
        return x == y

    def is_zero(self):
        return self.f == 0


GEN = tuple(Q.ctx.gens())
Q.N = GEN[0]**2 + GEN[1]**2 + GEN[2]**2 + GEN[3]**2


def sym_rot():
    """R_g with symbolic g: columns g i gbar, g j gbar, g k gbar over |g|^2"""
    from mymat import rot
    M = rot(GEN)
    return [[Q(M[i][p], 1) for p in range(3)] for i in range(3)]
