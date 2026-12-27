"""Exact arithmetic in Q(t), t = the root of 20t^6+60t^5-167t^4-576t^3-375t^2+54t+40
in (0.3159635192, 0.3159635193).  Signs are decided rigorously with arb balls around an
exactly bracketed rational interval for t; zero is decided exactly (reduced polynomial == 0)."""
import flint
from flint import fmpq, fmpz, fmpq_poly, fmpz_poly, arb, ctx

PZ = fmpz_poly([40, 54, -375, -576, -167, 60, 20])
PQ = fmpq_poly([40, 54, -375, -576, -167, 60, 20])

def _pval(x):  # exact value of P at a rational x
    v = fmpq(0)
    for c in reversed([40, 54, -375, -576, -167, 60, 20]):
        v = v * x + c
    return v

def _dpval(x):
    cs = [54, -750, -1728, -668, 300, 120]  # P'
    v = fmpq(0)
    for c in reversed(cs):
        v = v * x + c
    return v

class TBracket:
    """Rational bracket [lo,hi] of t, refined by exact bisection."""
    def __init__(self):
        self.lo = fmpq(3159635192, 10**10)
        self.hi = fmpq(3159635193, 10**10)
        assert _pval(self.lo) > 0 and _pval(self.hi) < 0, "sign change"
        # P' < 0 on [lo,hi]: P'(x) is a polynomial; bound its variation crudely:
        # |P'(x)-P'(lo)| <= (hi-lo)*max|P''| ; P'' on [0,1] is bounded by sum|coeffs of P''|.
        dd = [-750, -3456, -2004, 1200, 600]
        bound = sum(abs(c) for c in dd)
        assert _dpval(self.lo) + (self.hi - self.lo) * bound < 0, "P' < 0 on bracket"
        self.bits = 0
    def refine(self, bits):
        while (self.hi - self.lo) > fmpq(1, 2**bits):
            m = (self.lo + self.hi) / 2
            v = _pval(m)
            assert v != 0  # P irreducible of degree 6: no rational root
            if v > 0: self.lo = m
            else: self.hi = m
        self.bits = bits
    def ball(self, bits):
        self.refine(bits)
        old = ctx.prec
        ctx.prec = max(old, bits + 64)
        b = arb(( self.lo + self.hi) / 2, (self.hi - self.lo) / 2)
        ctx.prec = old
        return b

TB = TBracket()

class QT:
    __slots__ = ("p",)
    def __init__(self, p):
        if isinstance(p, QT): p = p.p
        elif not isinstance(p, fmpq_poly): p = fmpq_poly([p])
        if p.degree() >= 6: p = p % PQ
        self.p = p
    @staticmethod
    def gen(): return QT(fmpq_poly([0, 1]))
    def __add__(s, o): return QT(s.p + (o.p if isinstance(o, QT) else fmpq_poly([o])))
    __radd__ = __add__
    def __sub__(s, o): return QT(s.p - (o.p if isinstance(o, QT) else fmpq_poly([o])))
    def __rsub__(s, o): return QT(fmpq_poly([o]) - s.p)
    def __neg__(s): return QT(-s.p)
    def __mul__(s, o):
        if isinstance(o, QT): return QT((s.p * o.p) % PQ)
        return QT(s.p * fmpq(o) if not isinstance(o, fmpq) else s.p * o)
    __rmul__ = __mul__
    def inv(s):
        assert not s.is_zero(), "division by zero in Q(t)"
        g, a, b = s.p.xgcd(PQ)
        assert g.degree() == 0
        return QT(a * (1 / g[0]))
    def __truediv__(s, o):
        if isinstance(o, QT): return s * o.inv()
        return QT(s.p / fmpq(o))
    def __rtruediv__(s, o): return QT(fmpq_poly([o])) * s.inv()
    def is_zero(s): return s.p.is_zero()
    def __eq__(s, o): return (s - o).is_zero()
    def arb(s, bits=200):
        x = TB.ball(bits)
        old = ctx.prec; ctx.prec = bits + 64
        v = arb(0)
        cs = [s.p[i] for i in range(s.p.degree() + 1)] if not s.p.is_zero() else [fmpq(0)]
        for c in reversed(cs):
            v = v * x + arb(c)
        ctx.prec = old
        return v
    def sign(s):
        if s.is_zero(): return 0
        bits = 200
        while bits < 20000:
            v = s.arb(bits)
            if v > 0: return 1
            if v < 0: return -1
            bits *= 2
        raise RuntimeError("sign undetermined")
    def __float__(s): return float(s.arb(120).mid())
    def __repr__(s): return "QT(%s)" % s.p

def qmat(rows): return [[x if isinstance(x, QT) else QT(fmpq(x)) for x in r] for r in rows]
def mat_mul(A, B):
    n, m, k = len(A), len(B), len(B[0])
    return [[sum((A[i][l] * B[l][j] for l in range(m)), QT(0)) for j in range(k)] for i in range(n)]
def transpose(A): return [list(r) for r in zip(*A)]
def rref(A):
    """Exact reduced row echelon form over Q(t); returns (R, pivots)."""
    A = [list(r) for r in A]
    n, m = len(A), len(A[0])
    piv = []; r = 0
    for c in range(m):
        pr = None
        for i in range(r, n):
            if not A[i][c].is_zero(): pr = i; break
        if pr is None: continue
        A[r], A[pr] = A[pr], A[r]
        iv = A[r][c].inv()
        A[r] = [x * iv for x in A[r]]
        for i in range(n):
            if i != r and not A[i][c].is_zero():
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        piv.append(c); r += 1
        if r == n: break
    return A, piv
def nullspace(A):
    R, piv = rref(A)
    m = len(A[0]); free = [c for c in range(m) if c not in piv]
    basis = []
    for f in free:
        v = [QT(0) for _ in range(m)]; v[f] = QT(1)
        for i, pc in enumerate(piv): v[pc] = -R[i][f]
        basis.append(v)
    return basis
def rank(A): return len(rref(A)[1])
