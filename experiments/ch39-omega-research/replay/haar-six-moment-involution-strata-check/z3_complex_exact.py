"""z3: the theorem is false over the complex numbers; exact proof by one explicit family of conjugate points.

g = (1, b, c, d) with  s^2 = 3, I^2 = -1, b^4 - (2s-2) b^2 + 1 = 0,  B = b^2,
      e = -sigma I (1-B)(2+s),  c^2 = C = (1+B+e)/2,  d^2 = D = (1+B-e)/2   (then C D = -B),
      c d = sigma' I b, i.e. d = -sigma' I b c D / B, and 1/B = 2s-2-B.
All these live in the 32-dimensional algebra A = Q[s, I, b, c]/(relations).  An element is a dict over the basis s^i I^j b^k c^l.
The minus part N_- (10 x 6, formulas of the note, and independently my own 27 x 13 matrix) is written over A and replaced by its
regular representation, a rational matrix of 320 x 192 (864 x 416) numbers.  rank_Q = sum over the field factors of A of degree * rank."""
from fractions import Fraction as F
from itertools import product
from math import gcd
from flint import fmpz_mat
import mymat as mm
import notemat as nt

BASIS = [(i, j, k, l) for i in range(2) for j in range(2) for k in range(4) for l in range(2)]
IDX = {m: n for n, m in enumerate(BASIS)}


class A:
    """element of the algebra, dict monomial -> Fraction, always reduced"""
    __slots__ = ('d',)
    SIG = 1

    def __init__(self, d):
        self.d = {m: v for m, v in d.items() if v}

    @staticmethod
    def lift(x):
        return x if isinstance(x, A) else A({(0, 0, 0, 0): F(x)})

    def __add__(self, o):
        o = A.lift(o)
        r = dict(self.d)
        for m, v in o.d.items():
            r[m] = r.get(m, 0) + v
        return A(r)
    __radd__ = __add__

    def __neg__(self):
        return A({m: -v for m, v in self.d.items()})

    def __sub__(self, o):
        return self + (-A.lift(o))

    def __rsub__(self, o):
        return A.lift(o) + (-self)

    def __mul__(self, o):
        if isinstance(o, (int, F)):
            return A({m: v*o for m, v in self.d.items()})
        out = {}
        for m, v in self.d.items():
            for n, w in o.d.items():
                for k, z in MUL(m, n).items():
                    out[k] = out.get(k, 0) + v*w*z
        return A(out)
    __rmul__ = __mul__

    def __pow__(self, n):
        r = A.lift(1)
        for _ in range(n):
            r = r*self
        return r

    def __eq__(self, o):
        return not (self - o).d


CACHE = {}


def reduce_mono(i, j, k, l):
    """s^i I^j b^k c^l -> dict over the basis"""
    todo = {(i, j, k, l): F(1)}
    out = {}
    while todo:
        (i, j, k, l), v = todo.popitem()
        if i >= 2:
            new = {(i - 2, j, k, l): 3*v}
        elif j >= 2:
            new = {(i, j - 2, k, l): -v}
        elif l >= 2:
            # c^2 = (1 + b^2 - sigma I (1 - b^2)(2 + s))/2
            h, t = v/2, -A.SIG*v/2
            new = {}
            for m, w in (((i, j, k, l - 2), h), ((i, j, k + 2, l - 2), h), ((i, j + 1, k, l - 2), 2*t), ((i + 1, j + 1, k, l - 2), t),
                         ((i, j + 1, k + 2, l - 2), -2*t), ((i + 1, j + 1, k + 2, l - 2), -t)):
                new[m] = new.get(m, 0) + w
        elif k >= 4:
            new = {(i + 1, j, k - 2, l): 2*v, (i, j, k - 2, l): -2*v, (i, j, k - 4, l): -v}
        else:
            out[i, j, k, l] = out.get((i, j, k, l), 0) + v
            continue
        for m, w in new.items():
            todo[m] = todo.get(m, 0) + w
    return {m: v for m, v in out.items() if v}


def MUL(m, n):
    key = tuple(x + y for x, y in zip(m, n))
    if key not in CACHE:
        CACHE[key] = reduce_mono(*key)
    return CACHE[key]


def regular(x):
    """32 x 32 matrix of multiplication by x"""
    M = [[F(0)]*32 for _ in range(32)]
    for col, m in enumerate(BASIS):
        for n, v in (x*A({m: F(1)})).d.items():
            M[IDX[n]][col] = v
    return M


def int_rank(rows):
    out = []
    for r in rows:
        den = 1
        for v in r:
            den = den*v.denominator//gcd(den, v.denominator)
        out.append([int(v*den) for v in r])
    return fmpz_mat(out).rank()


def block_rank(mat):
    big = []
    for row in mat:
        reg = [regular(A.lift(x)) for x in row]
        for i in range(32):
            big.append([v for M in reg for v in M[i]])
    return int_rank(big)


def is_unit(x):
    return int_rank(regular(x)) == 32


EPS = (1, -1, -1)
PLUS = [n for n, (_, i, j) in enumerate(nt.ROWS) if EPS[i]*EPS[j] == 1]
MINUS = [n for n, (_, i, j) in enumerate(nt.ROWS) if EPS[i]*EPS[j] == -1]


def cleared_five(M, N):
    """N^3 times the five matrices of the note for R = M/N"""
    s_ = [[M[i][p]*M[i][p] for p in range(3)] for i in range(3)]
    out = {k: [[None]*3 for _ in range(3)] for k in (2, 3, 4, 'B', 'C')}
    for i in range(3):
        for p in range(3):
            i1, i2, p1, p2, u = (i + 1) % 3, (i + 2) % 3, (p + 1) % 3, (p + 2) % 3, M[i][p]
            out[2][i][p] = N*M[i1][p2]*M[i2][p1]*4
            out[3][i][p] = u*(s_[i1][p1] - s_[i2][p1] - s_[i1][p2] + s_[i2][p2]) + M[i][p1]*(M[i1][p]*M[i1][p1] - M[i2][p]*M[i2][p1])*2 \
                - M[i][p2]*(M[i1][p]*M[i1][p2] - M[i2][p]*M[i2][p2])*2 - N*N*u*2
            out[4][i][p] = (u*u*u - N*N*u)*5
            out['B'][i][p] = u*(s_[i1][p] - s_[i2][p])*2
            out['C'][i][p] = u*(s_[i][p1] - s_[i][p2])*2
    return out


def entry(fv, row, z):
    m, i, j = row
    X, Y = (fv['B'], fv['C']) if m == 'G' else (fv[m], fv[m])
    v = A.lift(0)
    if z[1] == j:
        v = v + X[i][z[0]]
    if z[1] == i:
        v = v + Y[j][z[0]]
    return v


for sig, sigp in product((1, -1), repeat=2):
    A.SIG = sig
    CACHE.clear()
    s_, I_, b_, c_ = (A({m: F(1)}) for m in ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)))
    B = b_*b_
    e = I_*(1 - B)*(2 + s_)*(-sig)
    C_, D_ = (1 + B + e)*F(1, 2), (1 + B - e)*F(1, 2)
    Binv = 2*s_ - 2 - B
    d_ = I_*b_*c_*D_*Binv*(-sigp)
    assert B*Binv == 1 and c_*c_ == C_ and C_*D_ == -B and d_*d_ == D_ and c_*d_ == I_*b_*sigp
    g = (A.lift(1), b_, c_, d_)
    N = mm.norm(g)
    units = [is_unit(x) for x in (b_, c_, d_, N)]
    planes = A.lift(1)
    for s1, s2, s3 in product((1, -1), repeat=3):
        planes = planes*(g[0] + b_*s1 + c_*s2 + d_*s3)
    M = mm.rot(g)
    M = [[A.lift(x) for x in r] for r in M]
    sq = [M[i][i]*M[i][i] for i in range(3)]
    Delta = (sq[0] - sq[1])*(sq[0] - sq[1]) + (sq[1] - sq[2])*(sq[1] - sq[2]) + (sq[2] - sq[0])*(sq[2] - sq[0])
    fv = cleared_five(M, N)
    Nm = [[entry(fv, nt.ROWS[r], z) for z in nt.OFF] for r in MINUS]
    rk = block_rank(Nm)
    print(f'sigma = {sig:2d}, sigma\' = {sigp:2d}: b, c, d, |g|^2 units {units}; product of the eight plane forms unit {is_unit(planes)}; '
          f'Delta = 0: {Delta == 0}; s00 - s11 unit {is_unit(sq[0] - sq[1])}; rank_Q of N_- = {rk} = 32 * {F(rk, 32)}', flush=True)
    if rk < 192:
        Np6 = [[entry(fv, nt.ROWS[r], z) for z in nt.OFF] for r in PLUS]
        print('      rank_Q of the first six columns of N_+ =', block_rank(Np6), flush=True)
        for mp in (('I', 'i', 'i'), ('II', 'i', 'j')):
            h = mm.h_of(mp, g)
            qs = [mm.qmul(x, mm.conj(c)) for x in (g, h) for c in mm.C] + [mm.qmul(g, mm.conj(h))]
            cols = []
            for q in qs:
                pw = [[A.lift(1)] for _ in range(4)]
                for t in range(4):
                    for _ in range(6):
                        pw[t].append(pw[t][-1]*q[t])
                mom = [pw[0][m[0]]*pw[1][m[1]]*(pw[2][m[2]]*pw[3][m[3]]) for m in mm.MONS]
                col = []
                for ph in mm.PHI:
                    v = {}
                    for x, y in zip(ph, mom):
                        if x:
                            for k, w in y.d.items():
                                v[k] = v.get(k, 0) + x*w
                    col.append(A(v))
                cols.append(col)
            DD = []
            for r in range(27):
                row = []
                for x in (0, 1):
                    for z in mm.OFF:
                        v = A.lift(0)
                        for m in range(8):
                            if mm.WI[z][m]:
                                v = v + cols[8*x + m][r]*mm.WI[z][m]
                        row.append(v)
                row.append(cols[16][r])
                DD.append(row)
            rk = block_rank(DD)
            print(f'      my own 27 x 13 matrix, {mp}: rank_Q = {rk} = 32 * {F(rk, 32)}  (416 = full)', flush=True)
