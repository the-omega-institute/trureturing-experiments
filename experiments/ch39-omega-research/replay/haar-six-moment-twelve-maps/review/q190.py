"""Second reader's own library.  Written from the definitions, not from the reviewed program.
Quaternions are 4-tuples (a,b,c,d) = a + b i + c j + d k over any commutative ring whose elements support + - *.
R_q has columns q i qbar, q j qbar, q k qbar divided by |q|^2; Mmat(q) = |q|^2 R_q is computed with quaternion products."""
import itertools, math, sys, time
from fractions import Fraction
from flint import fmpz_mpoly_ctx, fmpz_mat, fmpq_mat, fmpq

# ---------------------------------------------------------------- quaternions from the multiplication table
_T = {}
for _x in range(4): _T[(0, _x)] = (_x, 1); _T[(_x, 0)] = (_x, 1)
for _x in (1, 2, 3): _T[(_x, _x)] = (0, -1)
for _x, _y, _z in ((1, 2, 3), (2, 3, 1), (3, 1, 2)): _T[(_x, _y)] = (_z, 1); _T[(_y, _x)] = (_z, -1)
def mul(p, q):
    out = [None]*4
    for (x, y), (z, s) in _T.items():
        t = p[x]*q[y]
        if s < 0: t = -t
        out[z] = t if out[z] is None else out[z] + t
    return tuple(out)
def conj(q): return (q[0], -q[1], -q[2], -q[3])
def norm(q): return q[0]*q[0] + q[1]*q[1] + q[2]*q[2] + q[3]*q[3]
ONE, I, J, K = (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)
E = (0, 1, 1, 0)                                                     # e = i + j
U = [(1, s, t, u) for s in (1, -1) for t in (1, -1) for u in (1, -1)]    # the eight old labels
V = [ONE, I, J, K]
def sigma(q): return (q[0], q[2], q[1], -q[3])                        # (a,b,c,d) -> (a,c,b,-d)
def Mmat(q):
    """|q|^2 R_q, from q e_p qbar."""
    cols = [mul(mul(q, e), conj(q)) for e in (I, J, K)]
    return [[cols[p][i + 1] for p in range(3)] for i in range(3)]
def matmul(A, B):
    n, m, l = len(A), len(B), len(B[0]); out = []
    for i in range(n):
        r = []
        for j in range(l):
            s = A[i][0]*B[0][j]
            for k in range(1, m): s = s + A[i][k]*B[k][j]
            r.append(s)
        out.append(r)
    return out
def transpose(A): return [list(r) for r in zip(*A)]
P = [[0, 1, 0], [1, 0, 0], [0, 0, -1]]                                # claimed R_e
UP1, UP2 = (1, 2, 0), (2, 0, 1)                                       # i' and i''
OFF = [(0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)]
def Rint(c):
    """R_c as an integer matrix for a ray c on which it is a signed permutation."""
    M = Mmat(c); n = norm(c); assert all(v % n == 0 for r in M for v in r); return [[v//n for v in r] for r in M]
def canon(q):
    g = 0
    for x in q: g = math.gcd(g, int(x))
    if g == 0: raise ValueError('zero ray')
    s = next(x for x in q if x); return tuple(int(x)//g*(1 if s > 0 else -1) for x in q)

# ---------------------------------------------------------------- polynomials in a, b, c, d over Z
CTX = fmpz_mpoly_ctx.get(('a', 'b', 'c', 'd'), 'degrevlex'); a_, b_, c_, d_ = CTX.gens(); G = (a_, b_, c_, d_)
PZ = CTX.from_dict({}); PO = CTX.from_dict({(0, 0, 0, 0): 1})
def lift(x): return x if not isinstance(x, int) else PZ + x
def pdict(e): return {tuple(int(t) for t in m): int(v) for m, v in e.to_dict().items()} if e != 0 else {}
NN = norm(G)
def subst(e, q):
    """value of the polynomial e at the 4-tuple q (entries: ints, Fractions, or polynomials of the same context)."""
    tot = None
    for m, v in pdict(e).items():
        t = v
        for x, k in zip(q, m):
            for _ in range(k): t = t*x
        tot = t if tot is None else tot + t
    return 0 if tot is None else tot
def compose(e, q): return e.compose(*[lift(x) for x in q], ctx=CTX) if e != 0 else PZ

# ---------------------------------------------------------------- Haar moments on S^3, from the Gaussian moments
def dfact(n):
    r = 1
    while n > 1: r *= n; n -= 2
    return r
def haar_mono(m):
    """mean of a^m0 b^m1 c^m2 d^m3 over the unit sphere S^3 for even total degree 2t: prod (m_i - 1)!! / (4 * 6 * ... * (2t + 2))."""
    if any(x % 2 for x in m): return Fraction(0)
    num = 1
    for x in m: num *= dfact(x - 1)
    den = 1; t = sum(m)//2
    for s in range(t): den *= 4 + 2*s
    return Fraction(num, den)
def haar(e): return sum((v*haar_mono(m) for m, v in pdict(e).items()), Fraction(0))
MONO6 = [m for m in itertools.product(range(7), repeat=4) if sum(m) == 6]
MONO4 = [m for m in itertools.product(range(5), repeat=4) if sum(m) == 4]
def monoval(q, m):
    t = 1
    for x, k in zip(q, m): t = t*x**k
    return t

# ---------------------------------------------------------------- harmonic polynomials: the four copies of the standard representation of T
XC = fmpz_mpoly_ctx.get(('a', 'b', 'c', 'd', 'x0', 'x1', 'x2'), 'degrevlex'); XG = XC.gens(); XQ = XG[:4]; XX = XG[4:]
def copyforms(x):
    f1 = [x[i] for i in range(3)]; f2 = [x[UP1[i]]*x[UP2[i]] for i in range(3)]
    f3 = [x[i]*(x[UP1[i]]*x[UP1[i]] - x[UP2[i]]*x[UP2[i]]) for i in range(3)]
    f4 = [2*x[i]*x[i]*x[i] - 3*x[i]*(x[UP1[i]]*x[UP1[i]] + x[UP2[i]]*x[UP2[i]]) for i in range(3)]
    return {1: f1, 2: f2, 3: f3, 4: f4}
def xcoef(e, xm):
    """coefficient of x^xm as a polynomial in a, b, c, d."""
    out = {}
    for m, v in e.to_dict().items():
        m = tuple(int(t) for t in m)
        if m[4:] == xm: out[m[:4]] = out.get(m[:4], 0) + int(v)
    return CTX.from_dict(out)
def rho_scaled():
    """raw blocks: dict (al, be) -> 3x3 matrix of polynomials D * N^deg * rho_{al be}, with the scale D returned; F_be,p(R^T x) = sum_i rho[i][p] F_al,i + ..."""
    M = Mmat(XQ); y = [sum((M[i][p]*XX[i] for i in range(3)), XC.from_dict({})) for p in range(3)]          # N R^T x
    F = copyforms(y); out = {}; e = lambda *k: tuple(sum(1 for t in k if t == j) for j in range(3))
    out[(1, 1)] = [[xcoef(F[1][p], e(i)) for p in range(3)] for i in range(3)]                            # * N
    out[(2, 2)] = [[xcoef(F[2][p], e(UP1[i], UP2[i])) for p in range(3)] for i in range(3)]               # * N^2
    def split(H):                                                     # harmonic cubic -> (2 s_i, 2 t_i) with H = sum s_i f_i + t_i ftilde_i + u x0 x1 x2
        s2 = [xcoef(H, e(i, UP1[i], UP1[i])) - xcoef(H, e(i, UP2[i], UP2[i])) for i in range(3)]; t2 = [xcoef(H, e(i, i, i)) for i in range(3)]
        for i in range(3):                                            # consistency: coefficient sum of x_i x_i'^2 and x_i x_i''^2 is -3 * 2 t_i ... (harmonicity)
            assert xcoef(H, e(i, UP1[i], UP1[i])) + xcoef(H, e(i, UP2[i], UP2[i])) == -3*t2[i]
        return s2, t2
    for be in (3, 4):
        cols = [split(F[be][p]) for p in range(3)]
        out[(3, be)] = [[cols[p][0][i] for p in range(3)] for i in range(3)]                              # * 2 N^3
        out[(4, be)] = [[cols[p][1][i] for p in range(3)] for i in range(3)]                              # * 2 N^3
    return out

# ---------------------------------------------------------------- the five matrices, homogenised to degree 6: 2 N^3 (Lam2, Lam3, Lam4, B, C)
def five(q):
    """from the printed formulas of the archived note, section 1 (typed by the second reader)."""
    M = Mmat(q); n = norm(q); n2 = n*n; R = M; s = [[x*x for x in r] for r in M]
    L2, L3, L4, B, C = ([[None]*3 for _ in range(3)] for _ in range(5))
    for i in range(3):
        i1, i2 = UP1[i], UP2[i]
        for p in range(3):
            p1, p2 = UP1[p], UP2[p]; u = R[i][p]
            L2[i][p] = 8*n*R[i1][p2]*R[i2][p1]
            L3[i][p] = 2*(u*(s[i1][p1] - s[i2][p1] - s[i1][p2] + s[i2][p2]) + 2*R[i][p1]*(R[i1][p]*R[i1][p1] - R[i2][p]*R[i2][p1])
                          - 2*R[i][p2]*(R[i1][p]*R[i1][p2] - R[i2][p]*R[i2][p2]) - 2*n2*u)
            L4[i][p] = 10*(u*u*u - n2*u)
            B[i][p] = 4*u*(s[i1][p] - s[i2][p]); C[i][p] = 4*u*(s[i][p1] - s[i][p2])
    return L2, L3, L4, B, C
ROWID = [('S%d' % al, i, j) for al in (2, 3, 4) for i in range(3) for j in range(i, 3)] + [('M', i, j) for i in range(3) for j in range(3)]
def Lz(q, Z, F5=None):
    """the 27 numbers 2 N^3 L_q(Z)."""
    L2, L3, L4, B, C = F5 if F5 is not None else five(q); out = []
    for L in (L2, L3, L4):
        W = matmul(L, Z); out += [W[i][j] + W[j][i] for i in range(3) for j in range(i, 3)]
    W, Y = matmul(B, Z), matmul(C, Z); out += [W[i][j] + Y[j][i] for i in range(3) for j in range(3)]
    return out
def unit(p, l): return [[int((i, j) == (p, l)) for j in range(3)] for i in range(3)]
ID3 = [[int(i == j) for j in range(3)] for i in range(3)]

# ---------------------------------------------------------------- reporting
class Report:
    def __init__(self): self.n = 0; self.bad = []; self.t = time.time()
    def __call__(self, name, ok, info=''):
        self.n += 1
        if not ok: self.bad.append(name)
        print('%s  %s%s   [%.1fs]' % ('PASS' if ok else 'FAIL', name, ('   ' + str(info)) if info != '' else '', time.time() - self.t)); sys.stdout.flush(); return ok
    def end(self):
        print('%d checks, %d failed, %.0f s' % (self.n, len(self.bad), time.time() - self.t))
        for b in self.bad: print('  FAILED:', b)
        print('RESULT: as stated' if not self.bad else 'RESULT: FAILED'); sys.exit(0 if not self.bad else 1)
