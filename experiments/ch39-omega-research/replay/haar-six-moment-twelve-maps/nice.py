"""Structural form of the class-5 positive block N+ (exact polynomial identities in Z[a,b,c,d]).

Unknowns: Z (3x3, zero diagonal) and lam.  N+ (Z, lam) = 0 means  L_g(Z) = lam * psi  on the 16 invariant functionals
   S00+S11, S22, S01, S02-S12  (for each of the three symmetric groups Lam2, Lam3, Lam4)
   M00-M11, M01-M10, M02+M12, M20+M21  (last 9 rows).
P = [[0,1,0],[1,0,0],[0,0,-1]], R_h = P R P, R_(g hbar) = (2 n n^T - 1) P with n = R (1,1,0)^T / sqrt2.

Notation: D_i = R_ii^2, p = D_0 - D_2, q = D_1 - D_2, M_i = n_i^2, Om = 4(M0 M1 + M1 M2 + M2 M0) - 1.
All identities below are checked after clearing N = |g|^2 (Z-columns times N^3, psi column times N^6)."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, 'lib144'))
import xcore as X
import st
from flint import fmpq_mat, fmpq
CTX, Yg, ZERO = st.CTX, st.Y, st.ZERO
ONE = CTX.from_dict({(0, 0, 0, 0): 1})
N = X.nrm(Yg)
M = X.Mof(Yg)                                 # N * R
SYM = X.SYMI
def rowS(al, i, j): i, j = min(i, j), max(i, j); return 6*al + SYM.index((i, j))
def rowM(i, j): return 18 + 3*i + j
def functional(d):
    v = [0]*27
    for k, c in d.items(): v[k] += c
    return v
FUN = {}
for al, nm in ((0, '2'), (1, '3'), (2, '4')):
    FUN['D%s' % nm] = functional({rowS(al, 0, 0): 1, rowS(al, 1, 1): 1})
    FUN['A%s' % nm] = functional({rowS(al, 2, 2): 1})
    FUN['K%s' % nm] = functional({rowS(al, 0, 1): 1})
    FUN['R%s' % nm] = functional({rowS(al, 0, 2): 1, rowS(al, 1, 2): -1})
FUN['DM'] = functional({rowM(0, 0): 1, rowM(1, 1): -1})
FUN['KM'] = functional({rowM(0, 1): 1, rowM(1, 0): -1})
FUN['RM1'] = functional({rowM(0, 2): 1, rowM(1, 2): 1})
FUN['RM2'] = functional({rowM(2, 0): 1, rowM(2, 1): 1})
# the 27 x 7 matrix of columns L_g(1_pl) (order Z01 Z02 Z10 Z12 Z20 Z21) and psi, unscaled
U = X.Ucols(Yg)
PK = X.psi(X.qmul(Yg, X.cj(st.sigma(5, Yg))))
COLS = ['Z01', 'Z02', 'Z10', 'Z12', 'Z20', 'Z21']
def lift(u): return u if not isinstance(u, int) else ZERO + u
W27 = [[lift(u) for u in U[r]] + [lift(PK[r])] for r in range(27)]
def apply_fun(v):
    return [sum((W27[r][c]*v[r] for r in range(27) if v[r]), ZERO) for c in range(7)]
ROW = {k: apply_fun(v) for k, v in FUN.items()}           # rows of N+ in the functional basis
def comb(*terms):
    """integer combination of rows."""
    return [sum((ROW[k][c]*w for w, k in terms), ZERO) for c in range(7)]
def check_functionals(A):
    """phi o A = phi for the 16 functionals and they are independent: so they are a basis of the dual of Q+."""
    ok = True
    for v in FUN.values():
        vA = [sum((v[r]*A[r, c] for r in range(27) if v[r]), fmpq(0)) for c in range(27)]
        ok &= vA == [fmpq(x) for x in v]
    return ok and fmpq_mat([[fmpq(x) for x in v] for v in FUN.values()]).rank() == 16
# ---- nice rows, all entries polynomials: Z-columns scaled by N^3, psi column by N^6 (h = e g ebar has |h|^2 = 4N, so
# X.psi(g hbar) is 2 (|g||h|)^6 / ... ; the scale is found from the first identity and then kept fixed)
s = [[M[i][j]*M[i][j] for j in range(3)] for i in range(3)]
D = [s[0][0], s[1][1], s[2][2]]
p, q = D[0] - D[2], D[1] - D[2]                # times N^2
r = [M[i][0] + M[i][1] for i in range(3)]      # sqrt2 N n_i
N2 = N*N
Mt = [ri*ri for ri in r]                       # 2 N^2 M_i
e2t = Mt[0]*Mt[1] + Mt[1]*Mt[2] + Mt[2]*Mt[0]  # 4 N^4 e2
Omt = e2t - N2*N2                              # N^4 Om
nn01 = r[0]*r[1]                               # 2 N^2 n0 n1
def row(**kw):
    return [kw.get(c, ZERO) for c in COLS] + [kw.get('lam', ZERO)]
NICE = {}
# (i)   p (x0 - x1) - q (y0 - y1) = 0;   x0 = R01 Z10, x1 = R12 Z21, y0 = R02 Z20, y1 = R10 Z01
NICE['i'] = row(Z10=p*M[0][1], Z21=-p*M[1][2], Z20=-q*M[0][2], Z01=q*M[1][0])
# (ii)  -q x0 + (q-p) y0 + (p-q) x1 - p y1 = 4 lam n0 n1 Om
NICE['ii'] = row(Z10=-q*M[0][1], Z20=(q - p)*M[0][2], Z21=(p - q)*M[1][2], Z01=-p*M[1][0], lam=2*nn01*Omt)
# (iii) sum (1 - R^2) terms = 4 lam n0 n1 (1 - 4 M0 M1)
NICE['iii'] = row(Z10=(N2 - s[0][1])*M[0][1], Z20=(N2 - s[0][2])*M[0][2], Z21=(N2 - s[1][2])*M[1][2],
                  Z01=(N2 - s[1][0])*M[1][0], lam=2*nn01*(N2*N2 - Mt[0]*Mt[1]))
# (iv)  R10 R22 Z10 + R11 R20 Z20 + R21 R00 Z21 + R22 R01 Z01 = -8 lam n0 n1 M2
NICE['iv'] = row(Z10=N*M[1][0]*M[2][2], Z20=N*M[1][1]*M[2][0], Z21=N*M[2][1]*M[0][0], Z01=N*M[2][2]*M[0][1],
                 lam=-2*nn01*Mt[2]*N2)
# (v)   (2p - q) Q1 + (2q - p) Q2 = 4 lam M2 Om;   Q1 = R00 Z01 + R12 Z20, Q2 = R02 Z21 + R11 Z10
NICE['v'] = row(Z01=(2*p - q)*M[0][0], Z20=(2*p - q)*M[1][2], Z21=(2*q - p)*M[0][2], Z10=(2*q - p)*M[1][1], lam=2*Mt[2]*Omt)
# (vi)  R00 (1-s00) Z01 + R02 (1-s02) Z21 + R11 (1-s11) Z10 + R12 (1-s12) Z20 = 4 lam [ (2M0-1) M0 (1-M0) + (2M1-1) M1 (1-M1) ]
def cub(i): return (Mt[i] - N2)*Mt[i]*(2*N2 - Mt[i])      # (2M-1) M (1-M) * 4 N^6
NICE['vi'] = row(Z01=(N2 - s[0][0])*M[0][0], Z21=(N2 - s[0][2])*M[0][2], Z10=(N2 - s[1][1])*M[1][1],
                 Z20=(N2 - s[1][2])*M[1][2], lam=cub(0) + cub(1))
# (vii) R12 R21 Z01 + R11 R20 Z21 + R20 R02 Z10 + R21 R00 Z20 = -2 lam M2 (1 - 2 M2)
NICE['vii'] = row(Z01=N*M[1][2]*M[2][1], Z21=N*M[1][1]*M[2][0], Z10=N*M[2][0]*M[0][2], Z20=N*M[2][1]*M[0][0],
                  lam=-Mt[2]*(N2 - Mt[2])*N2)
# (vi+viii) (s02 + s10) Q1 + (s01 + s12) Q2 = -16 lam M0 M1 M2
NICE['vi+viii'] = row(Z01=(s[0][2] + s[1][0])*M[0][0], Z20=(s[0][2] + s[1][0])*M[1][2],
                      Z21=(s[0][1] + s[1][2])*M[0][2], Z10=(s[0][1] + s[1][2])*M[1][1], lam=-2*Mt[0]*Mt[1]*Mt[2])
# A rows; X2 = R20 Z02, Y2 = R21 Z12
NICE['A-S'] = row(Z02=(2*q - p)*M[2][0], Z12=(2*p - q)*M[2][1], lam=-2*(N2 - Mt[2])*Omt)
NICE['A-4'] = row(Z02=(N2 - s[2][0])*M[2][0], Z12=(N2 - s[2][1])*M[2][1], lam=(N2 - Mt[2])*Mt[2]*(2*N2 - Mt[2]))
NICE['A-2'] = row(Z02=N*M[0][2]*M[1][1], Z12=N*M[0][0]*M[1][2], lam=(Mt[0] - N2)*(Mt[1] - N2)*N2)
# how each nice row is obtained from the functional rows (integer combinations, up to one positive factor per row)
S_ = lambda k: [(10, k + '2'), (5, k + '3'), (-9, k + '4')]         # 5 S = 10 Lam2 + 5 Lam3 - 9 Lam4
def add(*lists): return [t for l in lists for t in l]
def scale(l, w): return [(w*a, k) for a, k in l]
SRC = {
    # E1 = (B+C)/8 - S/12, E2 = -(B+C)/8 - S/12;  120*(E1_00+E2_11), 120*(E1_11+E2_00); diagonal rows carry a factor 2 for S, M
    'i':   add([(15, 'DM')], scale(S_('D'), -1)),
    'ii':  add([(-15, 'DM')], scale(S_('D'), -1)),
    'iii': [(-1, 'D4')], 'iv': [(1, 'D2')],
    'v':   scale(S_('K'), -1), 'vi': [(-1, 'K4')], 'vii': [(1, 'K2')],
    'vi+viii': [(-4, 'K4'), (5, 'KM')],
    'A-S': scale(S_('A'), -1), 'A-4': [(-1, 'A4')], 'A-2': [(1, 'A2')]}
def proportional(f, g_):
    """constants (cz, cl) with f[c] = cz g_[c] on Z-columns and f[lam] = cl g_[lam]; None if impossible."""
    cz = cl = None
    for c in range(7):
        a, b = f[c], g_[c]
        if a == 0 and b == 0: continue
        if a == 0 or b == 0: return None
        k = next(iter(b.to_dict())); ra = fmpq(int(a.to_dict().get(k, 0)), int(b.to_dict()[k]))
        if a*int(ra.q) != b*int(ra.p): return None
        if c < 6:
            if cz is None: cz = ra
            elif cz != ra: return None
        else: cl = ra
    return cz, cl
if __name__ == '__main__':
    S5 = st.Stratum(5)
    print('16 functionals invariant under A and independent:', check_functionals(S5.A))
    for k in NICE:
        res = proportional(comb(*SRC[k]), NICE[k])
        print('%-8s' % k, 'cz, cl =', res, ' ratio', None if res is None or res[1] is None else res[1]/res[0])
