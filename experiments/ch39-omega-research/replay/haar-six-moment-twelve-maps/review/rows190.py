"""The 16 rows of N_p and the 11 rows of N_m, typed from the printed formulas of section 2 of the note (not from the reviewed program).
Z entries are multiplied by N^3, the lambda entry by N^6, so everything is an integer polynomial in a,b,c,d."""
from q190 import *
COL = ['Z01', 'Z02', 'Z10', 'Z12', 'Z20', 'Z21']; COL7 = COL + ['lam']
def printed_plus(q=G):
    M = Mmat(q); n = norm(q); n2 = n*n; n4 = n2*n2; s = [[x*x for x in r] for r in M]
    p, w = s[0][0] - s[2][2], s[1][1] - s[2][2]                       # N^2 p, N^2 q
    t = [M[i][0] + M[i][1] for i in range(3)]; m = [x*x for x in t]    # sqrt2 N n_i ; 2 N^2 M_i
    nn = lambda i, j: t[i]*t[j]                                       # 2 N^2 n_i n_j
    Om = m[0]*m[1] + m[1]*m[2] + m[2]*m[0] - n4                       # N^4 Omega
    c = lambda i, j: (n2 - s[i][j])*M[i][j]
    Pi = lambda A, i, j: A[UP1[i]][UP2[j]]*A[UP2[i]][UP1[j]]
    be = lambda A, i, j: A[i][j]*(A[UP1[i]][j]*A[UP1[i]][j] - A[UP2[i]][j]*A[UP2[i]][j] - A[i][UP1[j]]*A[i][UP1[j]] + A[i][UP2[j]]*A[i][UP2[j]])
    Rs = matmul([[nn(i, k) - (n2 if i == k else 0) for k in range(3)] for i in range(3)], P)               # N^2 (2 n n^T - 1) P
    r = {}
    r['i'] = dict(Z10=p*M[0][1], Z21=-p*M[1][2], Z20=-w*M[0][2], Z01=w*M[1][0])
    r['ii'] = dict(Z10=-w*M[0][1], Z20=(w - p)*M[0][2], Z21=(p - w)*M[1][2], Z01=-p*M[1][0], lam=2*nn(0, 1)*Om)
    r['iii'] = dict(Z10=c(0, 1), Z20=c(0, 2), Z21=c(1, 2), Z01=c(1, 0), lam=2*nn(0, 1)*(n4 - m[0]*m[1]))
    r['iv'] = dict(Z10=n*M[1][0]*M[2][2], Z20=n*M[1][1]*M[2][0], Z21=n*M[2][1]*M[0][0], Z01=n*M[2][2]*M[0][1], lam=-2*nn(0, 1)*m[2]*n2)
    r['v'] = dict(Z01=(2*p - w)*M[0][0], Z20=(2*p - w)*M[1][2], Z21=(2*w - p)*M[0][2], Z10=(2*w - p)*M[1][1], lam=2*m[2]*Om)
    r['vi'] = dict(Z01=c(0, 0), Z21=c(0, 2), Z10=c(1, 1), Z20=c(1, 2), lam=sum(((m[i] - n2)*m[i]*(2*n2 - m[i]) for i in (0, 1)), PZ if not isinstance(n, int) else 0))
    r['vii'] = dict(Z01=n*M[1][2]*M[2][1], Z21=n*M[1][1]*M[2][0], Z10=n*M[2][0]*M[0][2], Z20=n*M[2][1]*M[0][0], lam=-m[2]*(n2 - m[2])*n2)
    r['vi+viii'] = dict(Z01=(s[0][2] + s[1][0])*M[0][0], Z20=(s[0][2] + s[1][0])*M[1][2], Z21=(s[0][1] + s[1][2])*M[0][2], Z10=(s[0][1] + s[1][2])*M[1][1], lam=-2*m[0]*m[1]*m[2])
    r['A-S'] = dict(Z02=(2*w - p)*M[2][0], Z12=(2*p - w)*M[2][1], lam=-2*(n2 - m[2])*Om)
    r['A-4'] = dict(Z02=c(2, 0), Z12=c(2, 1), lam=(n2 - m[2])*m[2]*(2*n2 - m[2]))
    r['A-2'] = dict(Z02=n*M[0][2]*M[1][1], Z12=n*M[0][0]*M[1][2], lam=(m[0] - n2)*(m[1] - n2)*n2)
    r['R1'] = dict(Z02=(p - w)*M[0][0] + w*M[1][0], Z12=(p - w)*M[1][1] - p*M[0][1], Z10=(p - w)*M[2][1], Z01=(p - w)*M[2][0], Z20=-p*M[2][2], Z21=w*M[2][2], lam=2*Om*(nn(1, 2) - nn(0, 2)))
    r['R2'] = dict(Z02=p*(M[0][0] + M[1][0]), Z10=p*M[2][1], Z21=p*M[2][2], Z12=-w*(M[0][1] + M[1][1]), Z20=-w*M[2][2], Z01=-w*M[2][0])
    r['R3'] = dict(Z02=c(0, 0) - c(1, 0), Z12=c(0, 1) - c(1, 1), Z10=c(2, 1), Z20=c(2, 2), Z01=-c(2, 0), Z21=-c(2, 2), lam=2*(nn(1, 2)*(n4 - m[1]*m[2]) - nn(0, 2)*(n4 - m[0]*m[2])))
    r['R4'] = dict(Z02=n*(Pi(M, 0, 0) - Pi(M, 1, 0)), Z12=n*(Pi(M, 0, 1) - Pi(M, 1, 1)), Z10=n*Pi(M, 2, 1), Z20=n*Pi(M, 2, 2), Z01=-n*Pi(M, 2, 0), Z21=-n*Pi(M, 2, 2),
                   lam=n2*(Pi(Rs, 0, 2) + Pi(Rs, 2, 0) - Pi(Rs, 1, 2) - Pi(Rs, 2, 1)))
    r['R5'] = dict(Z02=be(M, 0, 0) + be(M, 1, 0), Z12=be(M, 0, 1) + be(M, 1, 1), Z10=-be(M, 2, 1), Z20=-be(M, 2, 2), Z01=-be(M, 2, 0), Z21=-be(M, 2, 2),
                   lam=be(Rs, 0, 2) - be(Rs, 2, 0) + be(Rs, 1, 2) - be(Rs, 2, 1))
    z = PZ if not isinstance(n, int) else 0
    return {k: [lift(v.get(x, z)) if not isinstance(n, int) else v.get(x, 0) for x in COL7] for k, v in r.items()}
DIVN = ('iv', 'vii', 'A-2', 'R4')                                     # rows from which the note removes one more factor N
def rid(nm, i, j): return ROWID.index((nm, min(i, j), max(i, j)) if nm != 'M' else (nm, i, j))
FMINUS = {}                                                           # the 11 functionals, section 2 of the note, with the stated divisors (power of N, integer)
for _al, _dv in ((2, ((1, 16), (1, 8))), (3, ((0, 4), (0, 2))), (4, ((0, 20), (0, 10)))):
    FMINUS['d%d' % _al] = ({rid('S%d' % _al, 0, 0): 1, rid('S%d' % _al, 1, 1): -1}, _dv[0]); FMINUS['r%d' % _al] = ({rid('S%d' % _al, 0, 2): 1, rid('S%d' % _al, 1, 2): 1}, _dv[1])
FMINUS['dm'] = ({rid('M', 0, 0): 1, rid('M', 1, 1): 1}, (0, 32)); FMINUS['m22'] = ({rid('M', 2, 2): 1}, (0, 32)); FMINUS['km'] = ({rid('M', 0, 1): 1, rid('M', 1, 0): 1}, (0, 16))
FMINUS['rm1'] = ({rid('M', 0, 2): 1, rid('M', 1, 2): -1}, (0, 4)); FMINUS['rm2'] = ({rid('M', 2, 0): 1, rid('M', 2, 1): -1}, (0, 4))
def exact_div(e, f):
    if e == 0: return e
    q, r = divmod(e, f); assert r == 0, 'division is not exact'; return q
def rows_plus():
    r = printed_plus(); return {k: [exact_div(e, NN) for e in v] if k in DIVN else v for k, v in r.items()}
def rows_minus(scale=1):
    """scale = 1: the functionals on N^3 L_g(Z), divided by the stated factors.  scale = 2: on 2 N^3 L_g(Z), which is what section 2 of the note as first written said.
    The stated multipliers of the certificates m1, m2, m3, bc_m_* belong to scale = 1 (see a2_certs.py): the factor 2 in the text is a slip."""
    F5 = five(G); W = [Lz(G, unit(p, l), F5) for p, l in OFF]; out = {}          # Lz is 2 N^3 L_g
    for k, (f, (j, dv)) in FMINUS.items():
        v = [sum((W[c][r]*w for r, w in f.items()), PZ) for c in range(6)]; out[k] = [exact_div(e*scale, 2*dv*NN**j) for e in v]
    return out
