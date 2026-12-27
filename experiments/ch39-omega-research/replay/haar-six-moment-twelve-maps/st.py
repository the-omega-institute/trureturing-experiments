"""Involution strata S_sigma = {(g, sigma g)} in P^3, sigma(y) = a y abar v (one representative per class).
Builds the reduced polynomial matrices
    Nm(g) = coordinates of M- = (1 - A) Phi_g in a basis of Q- = ker(A + 1)   (dm x 6, entries sextic in g)
    Np(g) = coordinates of M+ = [(1 + A) Phi_g | psi(g sigma(g)bar)] in a basis of Q+ = ker(A - 1)
                                                                           (dp x 7, sextic / degree-12 column)
with integer coefficients (columns scaled by positive integers, which does not change ranks).
rank D(g, sigma g) = rank Np(g) + rank Nm(g)  (rechecked here at points)."""
import sys, os, itertools, math, random
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'lib144'))
import xcore as X
from flint import fmpz_mpoly_ctx, fmpq_mat, fmpq, fmpz_mat
CTX = fmpz_mpoly_ctx.get(('a', 'b', 'c', 'd'), 'degrevlex')
Y = tuple(CTX.gens())
ZERO = CTX.from_dict({})
def mono_list(deg):
    return [m for m in itertools.product(range(deg + 1), repeat=4) if sum(m) == deg]
MON = {6: mono_list(6), 12: mono_list(12)}
MIDX = {d: {m: k for k, m in enumerate(MON[d])} for d in MON}
def cvec(p, deg):
    v = [0]*len(MON[deg])
    if isinstance(p, int):
        assert p == 0; return v
    for k, c in p.to_dict().items(): v[MIDX[deg][tuple(int(x) for x in k)]] = int(c)
    return v
# psi coefficient matrix, a selection of 27 monomials where it is invertible
_P0 = fmpq_mat([[fmpq(x) for x in cvec(p, 6)] for p in X.psi(Y)])
SEL = []; _cur = 0
for _k in range(_P0.ncols()):
    if fmpq_mat([[_P0[r, c] for c in SEL + [_k]] for r in range(27)]).rank() > _cur: SEL.append(_k); _cur += 1
    if _cur == 27: break
_PSI = fmpq_mat([[_P0[r, c] for c in SEL] for r in range(27)]).inv()
I27 = fmpq_mat([[fmpq(int(i == j)) for j in range(27)] for i in range(27)])
def Amat(a):
    """psi(a y abar) = A psi(y) * N(a)^6, normalised so that A is the action of the rotation R_a."""
    Pa = fmpq_mat([[fmpq(x) for x in cvec(p, 6)] for p in X.psi(X.qmul(X.qmul(a, Y), X.cj(a)))])
    A = fmpq_mat([[Pa[r, c] for c in SEL] for r in range(27)]) * _PSI
    assert A * _P0 == Pa
    return A * fmpq(1, X.nrm(a)**6)
# representatives (class, name, a, v): sigma(y) = a y abar v
REPS = {1: ('h = g v', (1, 0, 0, 0), (0, 1, 0, 0)), 2: ('h = v g vbar', (0, 1, 0, 0), (1, 0, 0, 0)),
        3: ('h = v g', (0, 1, 0, 0), (0, 1, 0, 0)), 4: ('h = v g vbar w', (0, 1, 0, 0), (0, 0, 1, 0)),
        5: ('h = e g ebar, e = i + j', (0, 1, 1, 0), (1, 0, 0, 0))}
def sigma(cls, g, mul=X.qmul, cj=X.cj):
    _, a, v = REPS[cls]
    return mul(mul(mul(a, g), cj(a)), v)
def sigma_matrix(cls):
    """integer 4x4 matrix S with sigma(y) = S y / N(a) (as rays: S y)."""
    cols = [sigma(cls, e) for e in [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]]
    return [[cols[c][r] for c in range(4)] for r in range(4)]
def kernel_basis(M):
    """rational basis (list of column vectors) of ker M, M an fmpq_mat; returned as integer vectors."""
    den = 1
    for i in range(M.nrows()):
        for j in range(M.ncols()): den = den*M[i, j].q // math.gcd(den, M[i, j].q)
    Mz = fmpz_mat([[int(M[i, j]*den) for j in range(M.ncols())] for i in range(M.nrows())])
    Xn, k = Mz.nullspace()
    out = []
    for c in range(k):
        iv = [int(Xn[i, c]) for i in range(M.ncols())]
        gg = 0
        for x in iv: gg = math.gcd(gg, x)
        out.append([x//gg for x in iv])
    return out
def left_inverse(B):
    """B: list of k integer column vectors (27-dim), independent. Return k x 27 rational L with L B = I."""
    k = len(B)
    Bm = fmpq_mat(27, k, [fmpq(B[c][r]) for r in range(27) for c in range(k)])
    G = Bm.transpose()*Bm
    return G.inv()*Bm.transpose()
class Stratum:
    def __init__(self, cls):
        self.cls = cls
        name, a, v = REPS[cls]
        self.name, self.a, self.v = name, a, v
        A = Amat(a); self.A = A
        assert A*A == I27
        self.Bp = kernel_basis(A - I27); self.Bm = kernel_basis(A + I27)
        self.dp, self.dm = len(self.Bp), len(self.Bm)
        assert self.dp + self.dm == 27
        Lp = left_inverse(self.Bp); Lm = left_inverse(self.Bm)
        # (1 + A)/2 restricted: coordinates of a vector w in Q+ are Lp w; for w = (1+A) x, coords = Lp (1+A) x
        self.Pp = Lp*(I27 + A); self.Pm = Lm*(I27 - A)        # dp x 27, dm x 27 rational
        self.S = sigma_matrix(cls)
        self._build()
    def _intmat(self, P):
        den = 1
        for i in range(P.nrows()):
            for j in range(P.ncols()): den = den*P[i, j].q // math.gcd(den, P[i, j].q)
        return [[int(P[i, j]*den) for j in range(P.ncols())] for i in range(P.nrows())], den
    def _build(self):
        U = [[(u if not isinstance(u, int) else ZERO) for u in r] for r in X.Ucols(Y)]      # 27 x 6 sextics
        h = sigma(self.cls, Y)
        pk = X.psi(X.qmul(Y, X.cj(h)))                                                     # 27 degree-12 forms
        pk = [(u if not isinstance(u, int) else ZERO) for u in pk]
        Pm, dmn = self._intmat(self.Pm); Pp, dpn = self._intmat(self.Pp)
        self.Nm = [[sum((Pm[i][r]*U[r][k] for r in range(27) if Pm[i][r]), ZERO) for k in range(6)] for i in range(self.dm)]
        self.Np = [[sum((Pp[i][r]*U[r][k] for r in range(27) if Pp[i][r]), ZERO) for k in range(6)] +
                   [sum((Pp[i][r]*pk[r] for r in range(27) if Pp[i][r]), ZERO)] for i in range(self.dp)]
        # remove common integer content per column (positive scaling of columns keeps ranks)
        for M in (self.Nm, self.Np):
            for k in range(len(M[0])):
                gg = 0
                for i in range(len(M)):
                    if M[i][k] != 0: gg = math.gcd(gg, int(M[i][k].content()))
                if gg > 1:
                    for i in range(len(M)):
                        q, r = divmod(M[i][k], gg); assert r == 0; M[i][k] = q
    def h_of(self, g):
        return sigma(self.cls, g)
    def eval_mat(self, M, g):
        return [[int(e(*g)) if e != 0 else 0 for e in row] for row in M]
    def ranks_at(self, g):
        """exact ranks (rank Np, rank Nm, rank D) at an integer point g."""
        rp = fmpz_mat(self.eval_mat(self.Np, g)).rank(); rm = fmpz_mat(self.eval_mat(self.Nm, g)).rank()
        rD = X.rank(X.Dmat(tuple(g), tuple(self.h_of(tuple(g)))))
        return rp, rm, rD
if __name__ == '__main__':
    rnd = random.Random(1)
    for cls in (2, 4, 5):
        St = Stratum(cls)
        print('class', cls, St.name, 'dim Q+', St.dp, 'dim Q-', St.dm, 'sigma matrix', St.S)
        for _ in range(5):
            g = tuple(rnd.randint(-50, 50) for _ in range(4))
            rp, rm, rD = St.ranks_at(g)
            print('   g', g, 'rank Np', rp, 'rank Nm', rm, 'rank D', rD, 'ok' if rp + rm == rD else 'MISMATCH')
