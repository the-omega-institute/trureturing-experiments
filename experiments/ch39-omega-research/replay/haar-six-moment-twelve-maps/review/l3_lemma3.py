"""Section 10 of the archived note (proposition 3, lemma 3), checked by the second reader with his own code.
(a) reduction to A_g; (b) the table of four families; (c) equations (10.2)-(10.5); (d) every formula of the two cases; (e) both WLOG steps."""
import random
from q190 import *
R = Report(); M = [[lift(x) for x in r] for r in Mmat(G)]; n = NN
UC = [canon(c) for c in U]; dot = lambda p, q: sum(x*y for x, y in zip(p, q))
def imul(q): return mul(mul(I, q), conj(I))
# ---- (a) addresses
rnd = random.Random(5); ok = True
def Ag(g): return {ONE} | set(UC) | {canon(mul(g, c)) for c in U} | {canon(conj(mul(g, c))) for c in U} | {canon(mul(mul(I, g), c)) for c in U} | {canon(conj(mul(mul(I, g), c))) for c in U}
for _ in range(40):
    g = tuple(rnd.randint(-9, 9) for _ in range(4))
    if not any(g): continue
    A = Ag(g); ok &= {canon(conj(q)) for q in A} == A and {canon(imul(q)) for q in A} == A
    for v1 in (ONE, I):
        for v2 in V:
            if (v1, v2) == (ONE, ONE): continue
            h = mul(mul(v1, g), v2); lab = U + [g, h]
            for x in lab:
                for y in lab:
                    q = mul(x, conj(y))
                    if v1 == I: q = mul(conj(I), q)              # moved measure; weight q_0^2
                    if q[0] != 0: ok &= canon(q) in A
R('(a) after the weight q_0^2 every address lies in A_g (v1 = 1 and v1 = i, all v2; 40 random integer g); A_g is stable under conj and i(.)i^-1', ok)
R('    Re(i^-1 q) = q_1', lift(mul(conj(I), G)[0]) == G[1])
okc = True
for t, frm in (((1, 0, 1, 0), K), ((1, 0, 0, 1), J)):
    okc &= canon(mul(mul(t, frm), conj(t))) == I and {canon(mul(mul(t, c), conj(t))) for c in U} == set(UC) and {canon(mul(mul(t, v), conj(t))) for v in V} == {canon(v) for v in V}
R('    conjugation by 1+j, 1+k carries k, j to the ray i and preserves U and V', okc)
# ---- (b) the table.  Families as functions of the matrix A = |q|^2 R_q and m = |q|^2 (quartic forms)
def fam(name, A, m, i, p):
    i1, i2, p1, p2 = UP1[i], UP2[i], UP1[p], UP2[p]
    if name == 'R': return m*A[i][p]
    if name == 'Y': return A[i1][p1]*A[i2][p2] + A[i2][p1]*A[i1][p2]
    if name == 's': return A[i][p]*A[i][p]
    if name == 'W': return A[i][p1]*A[i][p2]
def table_ok():
    ok1 = ok2 = okz = okr = True; eps = (1, -1, -1); IDM = [[int(i == j) for j in range(3)] for i in range(3)]
    for i in range(3):
        for p in range(3):
            dl = int(i == p); at1 = {'R': dl, 'Y': dl, 's': dl, 'W': 0}
            for nm in 'RYsW': ok1 &= fam(nm, IDM, 1, i, p) == at1[nm]
            for c in U:
                Rc = Rint(c); Ac = [[abs(x) for x in r] for r in Rc]; atc = {'R': Rc[i][p], 'Y': Rc[i][p], 's': Ac[i][p], 'W': 0}
                for nm in 'RYsW': ok2 &= fam(nm, Rc, 1, i, p) == atc[nm]
                q0 = mul(G, c); q = [q0, conj(q0), imul(q0), imul(conj(q0))]; S = {nm: sum((lift(fam(nm, Mmat(x), norm(x), i, p)) for x in q), PZ) for nm in 'RYsW'}
                nR = [[n*M[u][v] for v in range(3)] for u in range(3)]; Y = [[lift(fam('Y', M, n, u, v)) for v in range(3)] for u in range(3)]; s = [[M[u][v]*M[u][v] for v in range(3)] for u in range(3)]; W = [[lift(fam('W', M, n, u, v)) for v in range(3)] for u in range(3)]
                f = 1 + eps[i]*eps[p]; B, D_ = matmul(nR, Rc), matmul(Y, Rc)
                want = {'R': (B[i][p] + B[p][i])*f, 'Y': (D_[i][p] + D_[p][i])*f, 's': sum((s[i][k]*Ac[k][p] + s[p][k]*Ac[k][i] for k in range(3)), PZ)*2,
                        'W': (matmul(W, Rc)[i][p] + sum((M[UP1[p]][k]*M[UP2[p]][k]*Ac[k][i] for k in range(3)), PZ))*(1 + eps[p])}
                for nm in 'RYsW': okz &= S[nm] == want[nm]*16                                       # |c|^4 = 16
            rh = {'R': 8*dl, 'Y': 0, 's': 8, 'W': 0}
            for nm in 'RYsW': okr &= 96*haar(G[0]**2*lift(fam(nm, M, n, i, p))) == rh[nm]
    return ok1, ok2, okz, okr
o1, o2, oz, orr = table_ok(); R('(b) column "at 1"', o1); R('    column "at c"', o2); R('    column "sum over the four points of z_c", identities in g', oz); R('    right sides times 96', orr)
R('    Y = R + 2 Pi (cofactor identity)', all(lift(fam('Y', M, n, i, p)) == n*M[i][p] + 2*M[UP1[i]][UP2[p]]*M[UP2[i]][UP1[p]] for i in range(3) for p in range(3)))
okz0 = all(all(sum(1 for i in range(3) if Rint(c)[(i + k) % 3][i]) in (0, 3) for k in range(3)) and all(Rint(c)[i][i] == 0 for i in range(3)) for c in U) and all(math.prod(sum(r) for r in Rint(c)) == 1 for c in U); R('    R_c: signed cyclic permutation with sign product 1, so alpha, beta do not depend on i and Z has zero diagonal', okz0)
# ---- (c) extraction of (10.2)-(10.5) from the table: formal in nu1, nu_c, z_c.  Work with a random-free symbolic g: compare coefficient of each unknown
def rowcoef(nm, i, p):
    """coefficients (nu1, nu_c (8), z_c (8)) of the equation of family nm at (i,p); entries are quartic forms (times N^2 for nu)."""
    IDM = [[int(x == y) for y in range(3)] for x in range(3)]; out = [n*n*fam(nm, IDM, 1, i, p)] + [n*n*fam(nm, Rint(c), 1, i, p) for c in U]
    for c in U:
        q0 = mul(G, c); q = [q0, conj(q0), imul(q0), imul(conj(q0))]; S = sum((lift(fam(nm, Mmat(x), norm(x), i, p)) for x in q), PZ); S16, r16 = divmod(S, lift(16)); assert r16 == 0; out.append(S16)
    return out
def comb(*l): return [sum((x*k for k, x in zip([t[0] for t in l], xs)), PZ) for xs in zip(*[t[1] for t in l])]
Pi_ = lambda i, p: M[UP1[i]][UP2[p]]*M[UP2[i]][UP1[p]]
def Zc(c): return Rint(c)
def al(c): return abs(Rint(c)[1][0])
def be(c): return abs(Rint(c)[2][0])
ok2 = ok3 = ok4 = ok5 = True
for i in range(3):
    d1 = comb((1, rowcoef('Y', i, i)), (-1, rowcoef('R', i, i)))                                     # right side 0 - 8 = -8
    ok2 &= all(x == 0 for x in d1[:9]) and all(d1[9 + j] == 8*sum((Pi_(i, k)*Zc(c)[k][i] for k in range(3)), PZ) for j, c in enumerate(U))
    r3 = rowcoef('R', i, i); ok3 &= r3[0] == n*n and all(x == 0 for x in r3[1:9]) and all(r3[9 + j] == 4*n*sum((M[i][k]*Zc(c)[k][i] for k in range(3)), PZ) for j, c in enumerate(U))
    r4 = rowcoef('s', i, i); ok4 &= r4[0] == n*n and all(x == 0 for x in r4[1:9]) and all(r4[9 + j] == 4*(al(c)*M[i][UP1[i]]**2 + be(c)*M[i][UP2[i]]**2) for j, c in enumerate(U))
    r5 = rowcoef('W', i, 0); ok5 &= all(x == 0 for x in r5[:9]) and all(r5[9 + j] == 2*(M[i][0]*(M[i][2]*Zc(c)[1][0] + M[i][1]*Zc(c)[2][0]) + al(c)*M[1][UP1[i]]*M[2][UP1[i]] + be(c)*M[1][UP2[i]]*M[2][UP2[i]]) for j, c in enumerate(U))
d1 = comb((1, rowcoef('Y', 1, 2)), (-1, rowcoef('R', 1, 2))); ok2b = all(x == 0 for x in d1[:9]) and all(d1[9 + j] == 4*(sum((Pi_(1, k)*Zc(c)[k][2] + Pi_(2, k)*Zc(c)[k][1] for k in range(3)), PZ)) for j, c in enumerate(U))
R('(c) (10.2): 8 (Pi Z)_ii = -8, and the (1,2) equation without nu_c', ok2 and ok2b); R('    (10.3)', ok3); R('    (10.4)', ok4); R('    (10.5)', ok5)
# ---- (d) the split into cases: column sums
C5 = fmpz_mpoly_ctx.get(('al', 'be', 'k', 't0', 't1', 't2'), 'degrevlex'); A_, B_, k_, *t_ = C5.gens()
ok = True
for p in range(3):
    p1, p2 = UP1[p], UP2[p]; lhs = (A_ - B_)*t_[p]; rhs = (k_ - B_*t_[p2]) + (A_*t_[p1] - k_); om = lambda q: t_[UP1[q]] - t_[q]
    ok &= rhs - lhs == A_*om(p) + B_*om(p2)                                                          # the column relation is al om_p + be om_p'' = 0
R('(d) column sums give alpha omega_p = - beta omega_p\'\'; three steps give (alpha^3 + beta^3) omega_p = 0', ok and A_**3 - (-B_)**3 == A_**3 + B_**3)
# case one, R00 = 0 : parametrised by row 0 = (0, u, v), u^2 + v^2 = 1
C7 = fmpz_mpoly_ctx.get(('u', 'v', 'l', 'r1', 'r2', 'x1', 'x2'), 'degrevlex'); u, v, l, r1, r2, x1, x2 = C7.gens(); Rm = [[0, u, v], [x1, r1*v, -r1*u], [x2, r2*v, -r2*u]]; z10, z20 = l*v, -l*u
R('case one, R00 = 0: the three formulas', Rm[1][0]*Rm[2][2]*z10 + Rm[2][0]*Rm[1][1]*z20 == -l*u*v*(x1*r2 + x2*r1) and all(Rm[i][0]*(Rm[i][2]*z10 + Rm[i][1]*z20) == -2*l*u*v*Rm[i][0]*[0, r1, r2][i] for i in (1, 2)))
pii = lambda A, i, p: A[UP1[i]][UP2[p]]*A[UP2[i]][UP1[p]]
R('    entries used: (Pi Z)_11 = R22 R01 Z01 + R21 R00 Z21, (Pi Z)_22 = R02 R11 Z02 + R00 R12 Z12', Pi_(1, 0) == M[2][2]*M[0][1] and Pi_(1, 2) == M[2][1]*M[0][0] and Pi_(2, 0) == M[0][2]*M[1][1] and Pi_(2, 1) == M[0][0]*M[1][2])
# case one, R00 != 0: a rational parametrisation over Q(r), r = sqrt 2: cos = (1-w^2)/(1+w^2), sin = 2w/(1+w^2); x = -sin/r, y = cos/r (so 2xy = -sin cos), m = +-1/r; checked at many w with exact arithmetic
class Q2:
    __slots__ = ('x', 'y')
    def __init__(s, x, y=0): s.x, s.y = Fraction(x), Fraction(y)
    def c(o): return o if isinstance(o, Q2) else Q2(o)
    def __add__(s, o): o = Q2.c(o); return Q2(s.x + o.x, s.y + o.y)
    __radd__ = __add__
    def __neg__(s): return Q2(-s.x, -s.y)
    def __sub__(s, o): return s + (-Q2.c(o))
    def __rsub__(s, o): return Q2.c(o) - s
    def __mul__(s, o): o = Q2.c(o); return Q2(s.x*o.x + 2*s.y*o.y, s.x*o.y + s.y*o.x)
    __rmul__ = __mul__
    def inv(s): m = s.x*s.x - 2*s.y*s.y; return Q2(s.x/m, -s.y/m)
    def __truediv__(s, o): return s*Q2.c(o).inv()
    def __rtruediv__(s, o): return Q2.c(o)*s.inv()
    def __eq__(s, o): o = Q2.c(o); return s.x == o.x and s.y == o.y
h = Q2(0, Fraction(1, 2)); ok = True; cnt = 0
for w in [Fraction(p, q) for p in range(-9, 10) for q in range(1, 8) if p and abs(p) != q]:
    cs, sn = Q2((1 - w*w)/(1 + w*w)), Q2(2*w/(1 + w*w))
    for sg in (1, -1):
        for sx in (1, -1):
            for m in (h, -h):
                x = -sn*h*sx; y = cs*h*sx; A = [[cs, x, -sg*x], [Q2(0), m, sg*m], [sn, y, -sg*y]]
                ok &= all(sum((A[i][k]*A[j][k] for k in range(3)), Q2(0)) == int(i == j) for i in range(3) for j in range(3))
                Z01, Z21, Z12, Z02 = sg/(x*y), Q2(0), -2*sg/(m*cs), -sg/(m*x); Z = [[Q2(0), Z01, Z02], [None, Q2(0), Z12], [None, Z21, Q2(0)]]
                RZ = lambda i: sum((A[i][k]*Z[k][i] for k in range(3) if k != i), Q2(0)); PZi = lambda i, j: sum((pii(A, i, k)*Z[k][j] for k in range(3) if k != j), Q2(0))
                ok &= RZ(1) == 0 and RZ(2) == 0 and PZi(1, 1) == -1 and PZi(2, 2) == -1 and PZi(1, 2) + PZi(2, 1) == -3*sn*sn/(2*m*y) and not sn*sn == 0; cnt += 1
R('case one, R00 != 0: orthogonality, the forced Z01, Z21, Z12, Z02 and the final value -3 sin^2/(2 m y) at %d exact parameter values' % cnt, ok)
# conjugation by 1+i: indices 1, 2 exchanged, q_0 kept, A_g -> A_g'
t = (1, 1, 0, 0); gp = mul(mul(t, G), conj(t)); Q = Rint(t); Mp = Mmat(gp); W_ = matmul(matmul(Q, M), transpose(Q)); R('    conjugation by 1+i: R_g\' = Q R Q^T, |R_g\'|_10 = |R_g|_20; commutes with i(.)i^-1; swaps the two classes of labels (alpha <-> beta)', all(lift(Mp[i][j]) == W_[i][j]*4 for i in range(3) for j in range(3)) and (W_[1][0] == M[2][0] or W_[1][0] == -M[2][0]) and mul(t, I) == mul(I, t) and all(al(canon(mul(mul(t, c), conj(t)))) == be(c) for c in U))
# case two
s = [[x*x for x in r] for r in M]; a, b, c_, d = G
R('case two: s00 - s11, s11 - s22, s22 - s00 factor as 4(b^2-c^2)(a^2-d^2), 4(c^2-d^2)(a^2-b^2), 4(d^2-b^2)(a^2-c^2)', s[0][0] - s[1][1] == 4*(b*b - c_*c_)*(a*a - d*d) and s[1][1] - s[2][2] == 4*(c_*c_ - d*d)*(a*a - b*b) and s[2][2] - s[0][0] == 4*(d*d - b*b)*(a*a - c_*c_))
gg = (a, b, b, b); Mg = [[lift(x) for x in r] for r in Mmat(gg)]; ng = lift(norm(gg)); r0, r1_, r2_ = Mg[0][0], Mg[0][1], Mg[0][2]; rr = [r0, r1_, r2_]
R('    g = x + y(i+j+k): R_ip = r_{p-i}, r0+r1+r2 = 1, r0r1+r1r2+r2r0 = 0, Pi_ip = r_{p-i+1} r_{p-i-1}', all(Mg[i][p] == rr[(p - i) % 3] for i in range(3) for p in range(3)) and r0 + r1_ + r2_ == ng and r0*r1_ + r1_*r2_ + r2_*r0 == 0 and all(pii(Mg, i, p) == rr[(p - i + 1) % 3]*rr[(p - i - 1) % 3] for i in range(3) for p in range(3)))
ok = True
for gt in itertools.product((-1, 1), repeat=3):
    for pos in range(4):
        v = [3*gt[0], 3*gt[1], 3*gt[2]]; v.insert(pos, 7); hit = False
        for v1 in V:
            for v2 in V:
                w = mul(mul(v1, tuple(v)), v2); hit |= abs(w[0]) == 7 and w[1] == w[2] == w[3]
        ok &= hit
R('    v1 g v2 brings every g with three coordinates of equal modulus to x + y(i+j+k)', ok)
C8 = fmpz_mpoly_ctx.get(('r0', 'r1', 'r2', 'xi', 'eta'), 'degrevlex'); q0, q1, q2, xi, et = C8.gens(); rq = [q0, q1, q2]; Pc = [[rq[(p - i + 1) % 3]*rq[(p - i - 1) % 3] for p in range(3)] for i in range(3)]; Zz = [[0, et, xi], [xi, 0, et], [et, xi, 0]]
pz = lambda i, j: sum(Pc[i][k]*Zz[k][j] for k in range(3) if k != j)
R('    r1 != r2: (Pi Z)_ii = r0 (r2 xi + r1 eta); the (1,2) equation minus (xi+eta) e2(r) is -r0 (r2 xi + r1 eta)', all(pz(i, i) == q0*(q2*xi + q1*et) for i in range(3)) and pz(1, 2) + pz(2, 1) - (xi + et)*(q0*q1 + q1*q2 + q2*q0) == -q0*(q2*xi + q1*et))
F = Fraction; r = [F(-1, 3), F(2, 3), F(2, 3)]; sm = F(9, 2); nu1 = 8 - 4*r[1]*sm; apb = (8 - nu1)/4/r[1]**2
R('    r1 = r2: r0 = -1/3, r = 2/3, xi+eta = 9/2, nu1 = -4, alpha+beta = 27/4, last equation -5/2', sum(r) == 1 and r[0]*r[1] + r[1]*r[2] + r[2]*r[0] == 0 and r[0]*r[1]*sm == -1 and nu1 == -4 and apb == F(27, 4) and r[0]*r[1]*(sm + apb) == F(-5, 2))
R.end()
