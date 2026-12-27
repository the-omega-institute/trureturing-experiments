"""Exact identities behind haar-six-moment-involution-strata.md.

For a non-zero real quaternion g = (a, b, c, d) and two different units v, w among i, j, k let
    h = v g vbar      (kind I, 3 maps)      or      h = v g vbar w      (kind II, 6 maps).
D(g, h) is the 27 x 13 matrix defined in the note.  The note proves: rank D(g, h) < 13 exactly when
    (1) one of the eight forms a +- b +- c +- d vanishes, or
    (2) at least two coordinates of g vanish, or
    (3) exactly one coordinate vanishes and the other three have the same modulus.

This program checks the identities used in that proof.  Section and formula numbers are those of the note.  Everything is
exact: polynomials with integer coefficients (python-flint), or integer determinants and ranks.  A polynomial
identity on a line is checked at more points than its degree.  Rotations are written R = M/N, where M is the
matrix of quadratic forms of g and N = |g|^2, and every identity is multiplied by the power of N that clears
denominators.

    python haar-six-moment-strata-identities.py [--alter NAME]

--alter changes one formula on purpose; the run must then fail (used by haar-six-moment-strata-recheck.py).
Needs python-flint; takes a few seconds."""
import sys
from itertools import product

from flint import fmpz_mat, fmpz_mpoly_ctx

ALTER = sys.argv[sys.argv.index('--alter') + 1] if '--alter' in sys.argv else ''
NAMES = ('matrix', 'split', 'rows', 'plane', 'coupling', 'quartic', 'case-I', 'case-II', 'minus', 'determinant',
         'kernel', 'octahedral')
if ALTER and ALTER not in NAMES:
    raise SystemExit('unknown --alter name; choose from ' + ', '.join(NAMES))
RESULTS = []


def check(section, text, ok):
    RESULTS.append(bool(ok))
    print(('ok    ' if ok else 'FAIL  ') + section + '  ' + text)


# ---------------------------------------------------------------- quaternions, rotations, the matrix
CTX = fmpz_mpoly_ctx.get(('a', 'b', 'c', 'd'), 'degrevlex')
G4 = tuple(CTX.gens())
EPS = (1, -1, -1)                                  # signs of diag(1,-1,-1), the rotation of i
SYM = [(i, j) for i in range(3) for j in range(i, 3)]
OFF = [(p, l) for p in range(3) for l in range(3) if p != l]
ROWS = [(m, i, j) for m in '234' for (i, j) in SYM] + [('G', i, j) for i in range(3) for j in range(3)]


def qmul(p, r):
    return (p[0]*r[0] - p[1]*r[1] - p[2]*r[2] - p[3]*r[3], p[0]*r[1] + p[1]*r[0] + p[2]*r[3] - p[3]*r[2],
            p[0]*r[2] - p[1]*r[3] + p[2]*r[0] + p[3]*r[1], p[0]*r[3] + p[1]*r[2] - p[2]*r[1] + p[3]*r[0])


def conj(p):
    return (p[0], -p[1], -p[2], -p[3])


def rot(q):
    """N*R(q) and N; column p of R(q) is q e_p qbar."""
    w, x, y, z = q
    return ([[w*w + x*x - y*y - z*z, 2*(x*y - w*z), 2*(x*z + w*y)],
             [2*(x*y + w*z), w*w - x*x + y*y - z*z, 2*(y*z - w*x)],
             [2*(x*z - w*y), 2*(y*z + w*x), w*w - x*x - y*y + z*z]], w*w + x*x + y*y + z*z)


def lam(M, N):
    """N^3 * (Lambda_2, Lambda_3, Lambda_4, B, C) in closed form."""
    out = {m: [[None]*3 for _ in range(3)] for m in '234BC'}
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        for p in range(3):
            q, r = (p + 1) % 3, (p + 2) % 3
            u = M[i][p]
            out['2'][i][p] = 4*N*M[j][r]*M[k][q]
            out['3'][i][p] = (u*(M[j][q]**2 - M[k][q]**2 - M[j][r]**2 + M[k][r]**2)
                              + 2*M[i][q]*(M[j][p]*M[j][q] - M[k][p]*M[k][q])
                              - 2*M[i][r]*(M[j][p]*M[j][r] - M[k][p]*M[k][r]) - 2*N*N*u)
            out['4'][i][p] = 5*(u**3 - N*N*u)
            out['B'][i][p] = 2*u*(M[j][p]**2 - M[k][p]**2)
            out['C'][i][p] = 2*u*(M[i][q]**2 - M[i][r]**2)
            if ALTER == 'matrix':
                out['C'][i][p] = -out['C'][i][p]
    return out


def entry(L, row, p, l):
    """coefficient of Z[p][l] in the given row"""
    m, i, j = row
    left, right = (L['B'], L['C']) if m == 'G' else (L[m], L[m])
    s = 0
    if l == j:
        s = s + left[i][p]
    if l == i:
        s = s + right[j][p]
    return s


def phi(L):
    return {row: {z: entry(L, row, *z) for z in OFF} for row in ROWS}


def psi(L):
    return {row: entry(L, row, 0, 0) + entry(L, row, 1, 1) + entry(L, row, 2, 2) for row in ROWS}


def number_rank(rows):
    return fmpz_mat([[int(v) for v in r] for r in rows]).rank()


M, N = rot(G4)
LG = lam(M, N)
PHI = phi(LG)
KIND = {'I': (0, lambda g: qmul(qmul((0, 1, 0, 0), g), (0, -1, 0, 0))),
        'II': (2, lambda g: qmul(qmul(qmul((0, 1, 0, 0), g), (0, -1, 0, 0)), (0, 0, 1, 0)))}
PLUS = [r for r in ROWS if EPS[r[1]]*EPS[r[2]] == 1]
MINUS = [r for r in ROWS if EPS[r[1]]*EPS[r[2]] == -1]

# ---------------------------------------------------------------- 1. where the matrix comes from


def pmul(f, h):
    out = {}
    for m1, c1 in f.items():
        for m2, c2 in h.items():
            m = tuple(x + y for x, y in zip(m1, m2))
            out[m] = out.get(m, 0) + c1*c2
    return out


def lincomb(*terms):
    out = {}
    for c, f in terms:
        for m, v in f.items():
            out[m] = out.get(m, 0) + c*v
    return out


def mon(*idx):
    m = [0, 0, 0]
    for i in idx:
        m[i] += 1
    return tuple(m)


def copies(M):
    """Blocks of the action F -> F(R^T x) between the copies x_i, x_j x_k, f_i = x_i(x_j^2-x_k^2), h_i = 2x_i^3-3x_i(x_j^2+x_k^2)
    of the standard representation, multiplied by N, N^2, N^3, N^3.  Returns rho22, rho33, rho43, rho34, rho44 and the
    remaining cubic coefficients, which must vanish except for x_0 x_1 x_2."""
    lin = [{mon(i): M[i][p] for i in range(3)} for p in range(3)]
    r22 = [[None]*3 for _ in range(3)]
    res = {n: [[None]*3 for _ in range(3)] for n in ('33', '43', '34', '44')}
    clean = True
    for p in range(3):
        q, r = (p + 1) % 3, (p + 2) % 3
        quad = pmul(lin[q], lin[r])
        qq, rr, pp = pmul(lin[q], lin[q]), pmul(lin[r], lin[r]), pmul(lin[p], lin[p])
        f = pmul(lin[p], lincomb((1, qq), (-1, rr)))
        h = pmul(lin[p], lincomb((2, pp), (-3, qq), (-3, rr)))
        for i in range(3):
            j, k = (i + 1) % 3, (i + 2) % 3
            r22[i][p] = quad.get(mon(j, k), 0)
            for name, F in (('3', f), ('4', h)):
                top, cj, ck = F.get(mon(i, i, i), 0), F.get(mon(i, j, j), 0), F.get(mon(i, k, k), 0)
                res['4' + name][i][p] = top                  # 2 * coefficient of h_i
                res['3' + name][i][p] = cj - ck              # 2 * coefficient of f_i
                clean = clean and cj + ck + 3*top == 0       # nothing else than f_i, h_i and x_0 x_1 x_2
    return r22, res, clean


r22, res, clean = copies(M)
L = LG
ok = clean
for i, p in product(range(3), repeat=2):
    ok = ok and L['2'][i][p] == 2*N*r22[i][p] - 2*N*N*M[i][p]
    ok = ok and L['3'][i][p] == res['33'][i][p] - 2*N*N*M[i][p]
    ok = ok and L['4'][i][p] == res['44'][i][p] - 2*N*N*M[i][p]
    ok = ok and 15*L['B'][i][p] == 2*res['34'][i][p]                  # B = (4/15) rho34, C = 4 rho43, i.e. the same
    ok = ok and 15*L['C'][i][p] == 30*res['43'][i][p]                 # factor 4/sqrt(15) in orthonormal bases
check('1', '(1.1) Lambda_2, Lambda_3, Lambda_4, B, C are the blocks between the four copies', ok)
ok = True
for t in ((0, 1, 0, 0), (0, 0, 1, 0), (1, 1, 1, 1)):
    Mt, Nt = rot(t)
    Lt = lam(Mt, Nt)
    ok = ok and all(Lt[m][i][p] == 0 for m in '234BC' for i in range(3) for p in range(3))
check('1', 'all five blocks vanish on the tetrahedral group (generators i, j, 1+i+j+k)', ok)

# ---------------------------------------------------------------- 2. splitting
COLUMN = {}
for kind, (m, sigma) in KIND.items():
    h = sigma(G4)
    Mh, Nh = rot(h)
    right = [1 if p == m else -1 for p in range(3)]                   # signs of the rotation on the right
    ok = Nh == N and all(Mh[i][p] == EPS[i]*right[p]*M[i][p] for i in range(3) for p in range(3))
    PH = phi(lam(Mh, Nh))
    ok = ok and all(PH[r][(p, l)] == EPS[r[1]]*EPS[r[2]]*right[p]*EPS[l]*PHI[r][(p, l)] for r in ROWS for (p, l) in OFF)
    check('2', f'kind {kind}: the six columns of h are those of g up to row and column signs', ok)
    q = qmul(G4, conj(h))
    Mq, Nq = rot(q)
    col = [M[i][m] for i in range(3)]
    ok = Nq == N*N and all(Mq[i][p] == EPS[p]*(2*col[i]*col[p] - (N*N if i == p else 0)) for i in range(3) for p in range(3))
    check('2', f'kind {kind}: (2.1) the rotation of g hbar is (2 n n^T - 1) diag(1,-1,-1), n = column {m} of R', ok)
    COLUMN[kind] = psi(lam(Mq, Nq))
    bad = MINUS if ALTER != 'split' else MINUS + PLUS[:1]
    check('2', f'kind {kind}: the last column vanishes on the ten minus rows', all(COLUMN[kind][r] == 0 for r in bad))

# ---------------------------------------------------------------- 3. the products e_k, o_k and the planes
e = [M[0][k]*M[1][(1 + k) % 3]*M[2][(2 + k) % 3] for k in range(3)]     # N^3 e_k
o = [M[0][k]*M[1][(k - 1) % 3]*M[2][(k - 2) % 3] for k in range(3)]     # N^3 o_k
so = o[0] + o[1] + o[2]
ok = all(N*M[i][p]**2 == e[(p - i) % 3] - o[(i + p) % 3] for i in range(3) for p in range(3))
check('3', '(3.1) R_ip^2 = e_(p-i) - o_(i+p)', ok)
nine5 = 9 if ALTER != 'rows' else 8
ok = ok2 = True
for i, p in product(range(3), repeat=2):
    l = (i + p) % 3
    u = M[i][p]
    ok = ok and N*(L['B'][i][p] + L['C'][i][p]) == 4*u*(o[(l + 2) % 3] - o[(l + 1) % 3])
    five = 10*L['2'][i][p] + 5*L['3'][i][p] - nine5*L['4'][i][p]         # 5 (2 Lambda_2 + Lambda_3 - (9/5) Lambda_4)
    ok = ok and N*five == -30*u*(so - 3*o[l])
    ok = ok and L['4'][i][p] == -5*u*(N*N - u*u)
    ok2 = ok2 and N*(15*(L['B'][i][p] + L['C'][i][p]) - 2*five) == 120*u*(o[(l + 2) % 3] - o[l])
    ok2 = ok2 and N*(-15*(L['B'][i][p] + L['C'][i][p]) - 2*five) == 120*u*(o[(l + 1) % 3] - o[l])
check('3', '(3.2) B+C, 2 Lambda_2 + Lambda_3 - (9/5) Lambda_4 and Lambda_4 in terms of o', ok)
check('3', '(3.3) the two row combinations with coefficients u (o_(l+2) - o_l) and u (o_(l+1) - o_l)', ok2)
a_, b_, c_, d_ = G4
forms1 = (a_ + b_ + c_ + d_)*(a_ + b_ - c_ - d_)*(a_ - b_ + c_ - d_)*(a_ - b_ - c_ + d_)
forms2 = (a_ + b_ + c_ - d_)*(a_ + b_ - c_ + d_)*(a_ - b_ + c_ + d_)*(a_ - b_ - c_ - d_)
if ALTER == 'plane':
    forms1 = (a_ + b_ + c_ + d_)*(a_ + b_ - c_ - d_)*(a_ - b_ + c_ - d_)*(a_ - b_ - c_ - d_)
ok = e[0] - e[1] == N*forms1 and e[0] - e[2] == N*forms2
check('3', '(3.4) e_0 - e_1 and e_0 - e_2 are products of the eight plane forms (four each)', ok)

# ---------------------------------------------------------------- 4. the linear rows of the plus part
s = [[M[i][p]**2 for p in range(3)] for i in range(3)]                  # N^2 s
A3 = range(3)
diag = [s[i][i] for i in A3]


def combo(row, z, col=None):
    """10 E2 + 5 E3 - 9 E4 in row (i, j), at column z of Phi or in the last column"""
    i, j = row
    get = (lambda r: PHI[r][z]) if col is None else (lambda r: col[r])
    return 10*get(('2', i, j)) + 5*get(('3', i, j)) - 9*get(('4', i, j))


for kind, (m, _) in KIND.items():
    col = COLUMN[kind]
    n = [M[i][m] for i in A3]                                           # N n
    Q = [x*x for x in n]                                                # N^2 M_i
    N2 = N*N
    ok = True
    for a in A3:
        b, c = (a + 1) % 3, (a + 2) % 3
        rhs = 480*EPS[a]*(2*Q[a] - N2)
        for sign, cb, cc, last in ((1, s[c][c] - s[a][a], s[b][b] - s[c][c], Q[c]*(Q[b] - Q[a])),
                                   (-1, s[c][c] - s[b][b], s[b][b] - s[a][a], Q[b]*(Q[c] - Q[a]))):
            g = {z: 15*sign*PHI[('G', a, a)][z] - combo((a, a), z) for z in OFF}
            ok = ok and g[(b, a)] == 120*M[a][b]*cb and g[(c, a)] == 120*M[a][c]*cc
            ok = ok and all(g[z] == 0 for z in OFF if z[1] != a)
            ok = ok and 15*sign*col[('G', a, a)] - combo((a, a), None, col) == rhs*last
        g4 = {z: PHI[('4', a, a)][z] for z in OFF}
        ok = ok and g4[(b, a)] == -10*M[a][b]*(N2 - s[a][b]) and g4[(c, a)] == -10*M[a][c]*(N2 - s[a][c])
        ok = ok and all(g4[z] == 0 for z in OFF if z[1] != a)
        ok = ok and col[('4', a, a)] == -40*EPS[a]*(2*Q[a] - N2)*Q[a]*(N2 - Q[a])
    check('4', f'kind {kind}: (4.1)-(4.3) the rows (r, r) of the plus part, r = 0, 1, 2', ok)
    ok = True
    factor = -1920 if ALTER != 'coupling' else -960
    for sign, c1, c2, last in ((1, diag[2] - diag[0], diag[1] - diag[2], Q[2]*(Q[1] - Q[0])),
                               (-1, diag[2] - diag[1], diag[1] - diag[0], Q[1]*(Q[2] - Q[0]))):
        g = {z: 15*sign*(PHI[('G', 1, 2)][z] + PHI[('G', 2, 1)][z]) - 2*combo((1, 2), z) for z in OFF}
        want = {(0, 2): M[1][0]*c1, (2, 1): M[2][2]*c1, (1, 2): M[1][1]*c2, (0, 1): M[2][0]*c2}
        ok = ok and all(g[z] == 120*want.get(z, 0) for z in OFF)
        ok = ok and 15*sign*(col[('G', 1, 2)] + col[('G', 2, 1)]) - 2*combo((1, 2), None, col) == factor*n[1]*n[2]*last
    check('4', f'kind {kind}: (4.4) the coupling rows (1, 2), (2, 1)', ok)


def quantities(s, Q, one):
    """Delta, J_1, J_2 and the three quartics f_r, homogenised: s, Q are multiplied by `one`"""
    al, be, ga = s[0][0], s[1][1], s[2][2]
    D = (ga - al)*(be - al) + (be - ga)**2
    J1 = Q[0]*Q[1]*(be - ga) + Q[1]*Q[2]*(ga - al) + Q[2]*Q[0]*(al - be)
    J2 = Q[0]*Q[1]*(al - ga) + Q[1]*Q[2]*(be - al) + Q[2]*Q[0]*(ga - be)
    f = []
    for a in range(3):
        b, c = (a + 1) % 3, (a + 2) % 3
        if ALTER == 'quartic':
            b, c = c, b
        f.append((one - s[a][b])*J1 + (one - s[a][c])*J2 - D*Q[a]*(one - Q[a]))
    return D, J1, J2, f


ok = okc = True
for m in A3:
    Q = [s[i][m] for i in A3]
    D, J1, J2, f = quantities(s, Q, N*N)
    ok = ok and f[0] == f[1] == f[2]
    for a in A3:
        b, c = (a + 1) % 3, (a + 2) % 3
        r1, r2 = Q[c]*(Q[b] - Q[a]), Q[b]*(Q[c] - Q[a])
        okc = okc and (s[c][c] - s[a][a])*J1 + (s[b][b] - s[c][c])*J2 == D*r1
        okc = okc and (s[c][c] - s[b][b])*J1 + (s[b][b] - s[a][a])*J2 == D*r2
check('4', '(4.5), (4.6) J_1/Delta and J_2/Delta solve the linear rows, the same J_1, J_2 for every r', okc)
check('4', '(4.7) the quartic f_r does not depend on r', ok)

# ---------------------------------------------------------------- 5. kind I when J_1 and J_2 are both non-zero
k48, k49 = {}, {}                                                       # left side minus right side of (4.8) and (4.9)
for kind, (m, _) in KIND.items():
    m1, m2, n12 = s[1][m], s[2][m], M[1][m]*M[2][m]                      # M_1, M_2, multiplied by N^2, and n_1 n_2
    k48[kind] = (2*m2 - N*N)*M[1][0]*M[1][2] + (2*m1 - N*N)*M[2][0]*M[2][2] - 4*n12*M[1][2]*M[2][0]
    k49[kind] = (2*m2 - N*N)*M[1][0]*M[1][1] + (2*m1 - N*N)*M[2][0]*M[2][1] - 4*n12*M[1][0]*M[2][1]
m1, m2 = s[1][0], s[2][0]
ok = k48['I'] == (2*m1 - N*N)*M[2][0]*M[2][2] - (2*m2 + N*N)*M[1][0]*M[1][2]
ok = ok and k49['I'] == (2*m2 - N*N)*M[1][0]*M[1][1] - (2*m1 + N*N)*M[2][0]*M[2][1]
check('5', '(5.1) the form of (4.8) and (4.9) for kind I', ok)
CXY = fmpz_mpoly_ctx.get(('x', 'y'), 'degrevlex')
x, y = CXY.gens()                                                       # x = s_10, y = s_20
S, rel = x + y, 4*x*y + x + y - 1


def on_curve(poly):
    """is poly a multiple of rel = 4xy + x + y - 1 ?"""
    return poly == 0 or divmod(poly, rel)[1] == 0


w = 8*x*y*S*(1 + 4*x*y)
mu = x*(1 - x)*(2*y + 1)**2 - y*(1 - y)*(2*x - 1)**2                    # mu^2 = mu/w, nu^2 = nu/w solve the two norms
nu = y*(1 - y)*(2*x + 1)**2 - x*(1 - x)*(2*y - 1)**2
ok = y*(mu*(2*x + 1)**2 + nu*(2*x - 1)**2) == w*(1 - x) and x*(mu*(2*y - 1)**2 + nu*(2*y + 1)**2) == w*(1 - y)
ok = ok and w + mu*(2*x + 1)*(2*y - 1) + nu*(2*x - 1)*(2*y + 1) == 4*S**2*rel
check('5', '(5.2) the two row norms and orthogonality force 4xy + x + y = 1', ok)
ok = on_curve(2*S*mu - w) and on_curve(2*S*nu - w)
t = 4*x*y
s1 = [y*(2*x + 1)**2, y*(2*x - 1)**2]                                   # 2S (s_11, s_12)
s2 = [x*(2*y - 1)**2, x*(2*y + 1)**2]                                   # 2S (s_21, s_22)
sh = [[2*S*(1 - S), 2*S - s1[0] - s2[0], 2*S - s1[1] - s2[1]], [2*S*x] + s1, [2*S*y] + s2]
_, _, _, f = quantities(sh, [sh[i][0] for i in A3], 2*S)
c29 = 29 if ALTER != 'case-I' else 28
ok = ok and all(on_curve(16*fa + (2*S)**4*t*(8*t**2 - c29*t + 11)) for fa in f)
ok = ok and on_curve((x - y)**2 - (t**2 - 3*t + 1)) and 8*t**2 - 29*t + 11 == 8*(t**2 - 3*t + 1) + (3 - 5*t)
check('5', '(5.3) on that curve 16 f = -t (8t^2 - 29t + 11) with t = 4xy, and (x - y)^2 = t^2 - 3t + 1', ok)

# ---------------------------------------------------------------- 6. kind II when J_1 and J_2 are both non-zero
m1, m2 = s[1][2], s[2][2]
ok = k48['II'] == (2*m2 - N*N)*M[1][0]*M[1][2] - (2*m1 + N*N)*M[2][0]*M[2][2]
check('6', '(6.1) the form of (4.8) for kind II', ok)
C5 = fmpz_mpoly_ctx.get(('p', 'q', 'l'), 'degrevlex')
p_, q_, l_ = C5.gens()                                                  # p = R_12, q = R_22, l = common factor
P, Q_, LL = p_**2, q_**2, l_**2
r10, r20 = l_*(1 + 2*P)*q_, -l_*(1 - 2*Q_)*p_
s21 = 1 - Q_ - r20**2
K = 1 - LL*(1 + 2*P)*(1 - 2*Q_)
W = (P + Q_)*(1 - P - Q_ + 4*P*Q_)
ok = (2*Q_ - 1)*p_*r10 == (1 + 2*P)*q_*r20 and r10*r20 + p_*q_ == p_*q_*K
ok = ok and (1 - P - r10**2)*s21 - P*Q_*K**2 == (1 - P - Q_) - LL*W
check('6', '(6.2) orthogonality of rows 1 and 2 gives l^2 (P+Q)(1-P-Q+4PQ) = 1-P-Q', ok)
E = (1 - 2*Q_)*(1 + 2*P)*Q_*K + (1 - 2*P)*(1 - 2*Q_)*s21 - 4*(1 + 2*P)*Q_*s21
ok = (2*Q_ - 1)*r10*(-p_*q_*K) + ((2*P - 1)*r20 - 4*r10*p_*q_)*s21 == l_*p_*E
last = 1 + P - Q_ if ALTER != 'case-II' else 1 - P + Q_
rest = divmod(W*E + 2*Q_*(P + Q_)*(1 + 4*P*Q_)*last, LL*W - (1 - P - Q_))[1]
check('6', '(6.3) relation (4.9) then becomes Q (P+Q)(1+4PQ)(1+P-Q) = 0', ok and rest == 0)

# ---------------------------------------------------------------- 7. the minus part
w1 = [o[(k + 2) % 3] - o[k] for k in A3]                                # coefficients of U_0, U_1, U_2 in the two linear rows
w2 = [o[(k + 1) % 3] - o[k] for k in A3]
D = quantities(s, [s[i][0] for i in A3], N*N)[0]
one = 1 if ALTER != 'minus' else 2
ok = all(w1[(k + 1) % 3]*w2[(k + 2) % 3] - w1[(k + 2) % 3]*w2[(k + 1) % 3] == one*N*N*D for k in A3)
ok = ok and 2*D == (s[0][0] - s[1][1])**2 + (s[1][1] - s[2][2])**2 + (s[2][2] - s[0][0])**2
check('7', 'the coefficient vectors of the two linear rows (7.1) have cross product Delta (1, 1, 1)', ok)
ok = True
for j in (1, 2):
    for z in OFF:
        pp, ll = z
        if ll == j:
            i, k = 0, pp                                                # term R_0p Z_pj of U_p
        elif ll == 0:
            i, k = j, (pp + j) % 3                                      # term R_jp Z_p0 of U_(p+j)
        else:
            ok = ok and all(PHI[r][z] == 0 for r in ROWS if (r[1], r[2]) in ((0, j), (j, 0)))
            continue
        u = M[i][pp]
        bc = PHI[('G', 0, j)][z] + PHI[('G', j, 0)][z]
        ok = ok and N*(15*bc - 2*combo((0, j), z)) == 120*u*w1[k] and N*(-15*bc - 2*combo((0, j), z)) == 120*u*w2[k]
        ok = ok and PHI[('4', 0, j)][z] == -5*u*(N*N - u*u)
check('7', '(7.1) the rows (0, j) of the minus part, j = 1, 2, in terms of U_k', ok)
ok = M[1][1]*M[2][2] - M[1][2]*M[2][1] == N*M[0][0]
ok = ok and N*(s[0][0] - s[1][2]) == e[0] - e[1] and N*(s[2][2] - s[0][1]) == e[0] - e[1]
ok = ok and N*(s[1][1] - s[0][2]) == e[0] - e[2] and N*(s[0][0] - s[2][1]) == e[0] - e[2]
check('7', '(7.3) the determinant R_11 R_22 - R_12 R_21 = R_00, and the differences of squares used there', ok)
for text, vec, factor in (('e_0 = e_1', {(0, 1): -M[0][1]*M[1][2], (2, 0): M[0][0]*M[0][1], (1, 2): -M[0][0]*M[2][2]}, s[0][0] - s[1][2]),
                          ('e_0 = e_2', {(1, 0): M[0][0]*M[0][2], (2, 1): -M[0][0]*M[1][1], (0, 2): -M[0][2]*M[2][1]}, s[0][0] - s[2][1])):
    if ALTER == 'kernel':
        vec[(1, 2) if (1, 2) in vec else (0, 2)] *= -1
    ok = True
    for r in MINUS:
        v = sum((PHI[r][z]*vec[z] for z in vec), 0*M[0][0])
        ok = ok and (v == 0 or divmod(v, factor)[1] == 0)
    hit = 0
    for signs in product((1, -1), repeat=3):                            # one integer point on each of the eight planes
        point = (-(2*signs[0] + 3*signs[1] + 7*signs[2]), 2, 3, 7)
        if factor(*point) == 0:
            hit += 1
            ok = ok and any(v(*point) != 0 for v in vec.values())
    check('7', f'(7.4) kernel vector of the minus part on the four planes {text}, not identically zero', ok and hit == 4)

# ---------------------------------------------------------------- 8. Delta = 0
ok = s[0][0] - s[1][1] == 4*(b_**2 - c_**2)*(a_**2 - d_**2) and s[1][1] - s[2][2] == 4*(c_**2 - d_**2)*(a_**2 - b_**2)
check('8', '(8.1) s_00 - s_11 and s_11 - s_22 factor into differences of squares', ok)
nine = 9 if ALTER != 'determinant' else 4
okm = okp = okc = True


def same_up_to_sign(pairs):
    """value = c * wanted at every point, with one and the same sign c"""
    c = next((1 if v == u else -1 for v, u in pairs if u != 0), 1)
    return all(v == c*u for v, u in pairs)


for pos in range(4):
    for signs in ((1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1)):
        minus_pairs, plus_pairs = [], [[], [], []]
        for X in range(-18, 19):                                        # 37 points; the determinant has degree <= 36
            g = list(signs)
            g.insert(pos, X)
            Mx, Nx = rot(tuple(g))
            okc = okc and all(Mx[i][p]**2 == Mx[0][(p - i) % 3]**2 for i in A3 for p in A3)
            F = phi(lam(Mx, Nx))
            rows = []
            for j in (1, 2):
                rows += [[F[('4', 0, j)][z] for z in OFF], [F[('G', 0, j)][z] - F[('G', j, 0)][z] for z in OFF],
                         [F[('2', 0, j)][z] for z in OFF]]
            minus_pairs.append((int(fmpz_mat(rows).det()), 104857600*X**2*(X**2 - nine)*(X**2 - 1)**8*(X**2 + 3)**3))
            for a in A3:                                                # 2 x 2 blocks of the plus part, degree <= 12
                za, zb = ((a + 1) % 3, a), ((a + 2) % 3, a)
                d2 = F[('2', a, a)][za]*F[('4', a, a)][zb] - F[('2', a, a)][zb]*F[('4', a, a)][za]
                plus_pairs[a].append((d2, 1280*X*(X**2 - 1)**3*(X**2 + 3)))
        okm = okm and same_up_to_sign(minus_pairs)
        okp = okp and all(same_up_to_sign(v) for v in plus_pairs)
check('8', 'on the 16 lines (x, +-1, +-1, +-1), x in any position, R_ip^2 depends only on p - i', okc)
check('8', '(8.2) plus part on these lines: each 2 x 2 determinant is c x (x^2-1)^3 (x^2+3)', okp)
check('8', '(8.3) minus part on these lines: 6 x 6 determinant c x^2 (x^2-9)(x^2-1)^8 (x^2+3)^3', okm)

# ---------------------------------------------------------------- 9. the listed points are deficient, and all nine maps


def full(g, kind):
    """the 27 x 13 matrix D(g, sigma(g)) at an integer point"""
    h = KIND[kind][1](g)
    F1, F2 = phi(lam(*rot(g))), phi(lam(*rot(h)))
    last = psi(lam(*rot(qmul(g, conj(h)))))
    return [[F1[r][z] for z in OFF] + [F2[r][z] for z in OFF] + [last[r]] for r in ROWS]


def ranks_at(g, kind):
    """ranks of: the plus part, its first six columns, the minus part, D"""
    F1 = phi(lam(*rot(g)))
    last = psi(lam(*rot(qmul(g, conj(KIND[kind][1](g))))))
    plus = [[F1[r][z] for z in OFF] + [last[r]] for r in PLUS]
    return (number_rank(plus), number_rank([r[:6] for r in plus]), number_rank([[F1[r][z] for z in OFF] for r in MINUS]),
            number_rank(full(g, kind)))


for kind in KIND:
    on_lines, at_points, on_planes = [], [], set()
    for i, j in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
        for v in range(85):                                             # 85 rays; the 13 x 13 minors have degree 84
            g = [0, 0, 0, 0]
            g[i], g[j] = 1, v
            on_lines.append(ranks_at(tuple(g), kind))
    for pos in range(4):
        for signs in product((1, -1), repeat=2):
            g = [1, *signs]
            g.insert(pos, 0)
            at_points.append(ranks_at(tuple(g), kind))
    for signs in product((1, -1), repeat=3):                            # one integer point on each of the eight planes
        on_planes.add(ranks_at((-(2*signs[0] + 3*signs[1] + 7*signs[2]), 2, 3, 7), kind))
    top = [max(r[k] for r in on_lines) for k in range(4)]
    ok = top[0] <= 6 and top[1] <= 5 and top[2] <= 5 and top[3] <= 12
    ok = ok and all(r[3] == r[0] + r[2] for r in on_lines + at_points) and set(at_points) == {(5, 4, 4, 9)}
    check('9', f'kind {kind}: ranks (plus, its first six columns, minus, D) at most {tuple(top)} on the coordinate lines, '
          f'{at_points[0]} at the 16 points of (3)', ok)
    check('9', f'kind {kind}: these ranks are (7, 6, 5, 12) at one integer point of each of the eight planes', on_planes == {(7, 6, 5, 12)})
for name, t, perm, sg, parity in (('1 + i', (1, 1, 0, 0), (0, 2, 1), (1, 1, -1), -1), ('1 + i + j + k', (1, 1, 1, 1), (1, 2, 0), (1, 1, 1), 1)):
    qt = qmul(qmul(t, G4), conj(t))
    nt = sum(v*v for v in t)
    Mt, Nt = rot(qt)
    ok = Nt == nt**2*N and all(Mt[perm[i]][perm[k]] == nt**2*sg[i]*sg[k]*M[i][k] for i in A3 for k in A3)
    Lt = lam(Mt, Nt)
    Ft, Pt, P0 = phi(Lt), psi(Lt), psi(LG)
    if ALTER == 'octahedral':
        parity = 1
    for (m, i, j) in ROWS:
        ii, jj = perm[i], perm[j]
        image = (m, ii, jj) if m == 'G' else (m, min(ii, jj), max(ii, jj))
        sign = sg[i]*sg[j]*(parity if m == 'G' else 1)
        ok = ok and Pt[image] == nt**6*sign*P0[(m, i, j)]
        ok = ok and all(Ft[image][(perm[pp], perm[ll])] == nt**6*sign*sg[pp]*sg[ll]*PHI[(m, i, j)][(pp, ll)] for (pp, ll) in OFF)
    check('9', f'conjugation of g and h by {name} changes D only by row and column signs and permutations', ok)

good = all(RESULTS)
print(f'{sum(RESULTS)} of {len(RESULTS)} checks hold')
print('RESULT: as stated' if good else 'RESULT: FAILED')
sys.exit(0 if good else 1)
