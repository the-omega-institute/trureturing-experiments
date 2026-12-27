"""exact check of the hand proof in section 10 of ../haar-six-moment-involution-strata.md (the quartic lemma and its use for the fifteen maps h = s g s').

Notation.  U = the eight old label rays, V = {1, i, j, k}, i' = i+1, i'' = i+2 mod 3, R = R_g, E = diag(1,-1,-1).
Lemma.  For real g != 0 there is no signed measure nu on
      A_g = {1} u U u gU u U gbar u i g U u U gbar i      with   int f dnu = int q0^2 f dHaar   for all quartic forms f.
Proof data checked here:
  L1  reduction: for h = s g s' the weight q0^2 (s = 1) or q1^2 (s = i, after q -> ibar q) kills g hbar and h gbar and puts all other
      addresses into A_g
  L2  the equations (E0)-(E4) of an invariant nu, for symbolic g and every single weight
  L3  the algebra of the two cases
  L4  the lemma itself at many integer rays g, exact ranks (35 quartic monomials), with a positive control
  L5  the equations (10.2)-(10.5) exactly as printed in section10.md (measure times 96): derived for symbolic g and every single weight, and
      shown to be inconsistent on their own at integer rays and at points over Q(sqrt 2) of the last family of case 1, which no
      rational g reaches; without the last equation of (10.2) that family becomes consistent (control)
  L6  the complete quartic system over Q(sqrt 2) at the points where its floating point residual tends to 0: the rotations by 45 degrees,
      the rays with |coordinates| (1, 1, sqrt 2, sqrt 2) in any order, and the last family of case 1 close to its end
Everything is exact.  Exit code 0 iff all is as stated."""
import sys
from itertools import product
from math import gcd
from flint import fmpq, fmpq_mpoly_ctx, fmpz_mat, Ordering
from book_defs import OLD, ONE, QI, QJ, QK, mul, conj, n2, haar, address_rays, primitive, solvable

OK = True


def check(name, cond):
    global OK
    OK &= bool(cond)
    print(('PASS ' if cond else 'FAIL ') + name, flush=True)


I3 = range(3)
V = {'1': ONE, 'i': QI, 'j': QJ, 'k': QK}
CT = fmpq_mpoly_ctx.get(('a', 'b', 'c', 'd'), Ordering.lex)
G = CT.gens()
N = n2(G)
CONST = CT.constant
OLDR = {primitive(c) for c in OLD}


def rot(q):
    cols = [mul(mul(q, u), conj(q))[1:] for u in (QI, QJ, QK)]
    return [[cols[p][i] for p in I3] for i in I3]


def ray_in_gU(q, left):
    """q = lam * left * c for an old ray c ?  (q, left quaternions of polynomials; left invertible)"""
    x = mul(conj(left), q)                                     # = |left|^2 lam c : all four coordinates equal up to sign
    return all(z * z == x[0] * x[0] for z in x[1:]) and x[0] != 0


# ------------------------------------------------------------------------------------------------ L1
print('L1. the reduction')
good0 = good1 = kill = True
for s in V:
    for t in V:
        if s == t == '1':
            continue
        if s in ('j', 'k'):
            continue                                            # conjugate to s = i by an octahedral element, see below
        h = mul(mul(V[s], G), V[t])
        gh, hg = mul(G, conj(h)), mul(h, conj(G))
        gC = [mul(G, conj(c)) for c in OLD]
        hC = [mul(h, conj(c)) for c in OLD]
        if s == '1':
            kill &= gh[0] == 0 and hg[0] == 0
            good0 &= all(ray_in_gU(x, G) for x in gC + hC)
            # c gbar and c hbar are the conjugates of these
        else:
            q1 = lambda q: mul(conj(QI), q)[0]                  # q1(q) = q0(ibar q)
            assert all(q1(tuple(CONST(int(z == k)) for z in range(4))) == int(k == 1) for k in range(4))
            if t == '1':
                kill &= all(z == 0 for z in mul(conj(QI), gh)[1:]) and all(z == 0 for z in mul(conj(QI), hg)[1:])
            else:
                kill &= q1(gh) == 0 and q1(hg) == 0
            iG = mul(QI, G)
            good1 &= all(ray_in_gU(mul(conj(QI), x), iG) for x in gC) and all(ray_in_gU(mul(conj(QI), x), G) for x in hC)
            # c gbar -> ibar c gbar in U gbar :  conjugate of  g (ibar c)bar
            good1 &= all(ray_in_gU(conj(mul(conj(QI), mul(c, conj(G)))), G) for c in OLD)
            # c hbar -> ibar c hbar : conjugate lies in  i g U
            good1 &= all(ray_in_gU(conj(mul(conj(QI), mul(c, conj(h)))), iG) for c in OLD)
check('h = g s\' (s\' = i, j, k): q0 = 0 on g hbar, h gbar; all other new addresses are in gU or its conjugate', good0 and kill)
check('h = i g s\' (s\' in V): q1 = 0 on g hbar, h gbar (for s\' = 1 they are the ray i); after q -> ibar q the other new addresses are in '
      'i g U, gU and their conjugates', good1 and kill)
T = address_rays(OLD)
check('T: q0 != 0 only at 1 and on U; q1 != 0 only at i and on U; ibar U = U',
      all((t[0] != 0) == (t == (1, 0, 0, 0) or t in OLDR) and (t[1] != 0) == (t == (0, 1, 0, 0) or t in OLDR) for t in T)
      and {primitive(mul(conj(QI), c)) for c in OLD} == OLDR)
octa = [(1, 1, 0, 0), (1, 0, 1, 0), (1, 0, 0, 1), (1, 1, 1, 1), (1, 1, 1, -1)]
check('octahedral conjugations fix U and carry j and k to i up to sign',
      all({primitive(mul(mul(t, c), conj(t))) for c in OLD} == OLDR for t in octa)
      and all(any(primitive(mul(mul(t, s), conj(t))) == QI for t in octa) for s in (QJ, QK)))

# ------------------------------------------------------------------------------------------------ L2
print('L2. the equations of an invariant measure')
EPS = (1, -1, -1)
E3 = [(i + 1) % 3 for i in I3]
E33 = [(i + 2) % 3 for i in I3]


def quartics(q):
    """the quartic forms used: total |q|^4;  A1 = |q|^2 r (degree one block);  Y = W-W block;  S = squares;  T = squares in the image of w_p"""
    n = n2(q)
    r = rot(q)
    Y = [[r[E3[i]][E3[p]] * r[E33[i]][E33[p]] + r[E33[i]][E3[p]] * r[E3[i]][E33[p]] for p in I3] for i in I3]
    return n * n, [[n * x for x in row] for row in r], Y, [[x * x for x in row] for row in r], [[r[i][E3[p]] * r[i][E33[p]] for p in I3] for i in I3]


def haar_mean_q02(f):
    """int q0^2 f dHaar for a quartic form f given as a polynomial in the coordinates (a,b,c,d) of q"""
    g = f * G[0]**2
    return sum((haar(tuple(int(z) for z in m)) * c for m, c in zip(g.monoms(), g.coeffs())), fmpq(0))


tot, A1, Y, S, T4 = quartics(G)
d3 = lambda i, p: int(i == p)
check('Haar side: total 1/4, degree one block 1/12 times the identity, W-W block 0, squares: S mod constants 0, W-U block 0',
      haar_mean_q02(tot) == fmpq(1, 4)
      and all(haar_mean_q02(A1[i][p]) == fmpq(d3(i, p), 12) and haar_mean_q02(Y[i][p]) == 0 and haar_mean_q02(T4[i][p]) == 0 for i in I3 for p in I3)
      and all(haar_mean_q02(S[i][p] - S[i][(p + 1) % 3]) == 0 for i in I3 for p in I3))
r = rot(G)
Pi = [[r[E3[i]][E33[p]] * r[E33[i]][E3[p]] for p in I3] for i in I3]                 # |g|^4 Pi
check('Y = R + 2 Pi (cofactor identity)', all(Y[i][p] == N * r[i][p] + 2 * Pi[i][p] for i in I3 for p in I3))
RC = [[[fmpq(int(x), 4) for x in row] for row in rot(c)] for c in OLD]
PC = [[[abs(x) for x in row] for row in m] for m in RC]
check('old labels: zero diagonal, W-W block = R_c, permute the squares cyclically, no W-U block',
      all(m[i][i] == 0 for m in RC for i in I3)
      and all(quartics(c)[2][i][p] == 16 * m[i][p] and quartics(c)[4][i][p] == 0 and quartics(c)[3][i][p] == 16 * k[i][p]
              for c, m, k in zip(OLD, RC, PC) for i in I3 for p in I3)
      and sorted(tuple(next(i for i in I3 if k[i][p]) for p in I3) for k in PC) == [(1, 2, 0)] * 4 + [(2, 0, 1)] * 4)


def mm(X, Y):
    return [[sum((X[i][k] * Y[k][j] for k in I3), 0 * X[0][0]) for j in I3] for i in I3]


R1 = r                                                                               # |g|^2 R
good = {k: True for k in ('E0', 'E1', 'E2', 'E3', 'E4')}
d = [r[1][j] * r[2][j] for j in I3]                                                 # |g|^4 d
for c, Rc, Pc in zip(OLD, RC, PC):
    gc = mul(G, c)                                                                   # |gc|^2 = 4N
    orbit = [gc, conj(gc), mul(mul(QI, gc), conj(QI)), conj(mul(mul(QI, gc), conj(QI)))]
    Q4 = [quartics(q) for q in orbit]
    n2n = 16 * N * N                                                                 # |gc|^4
    good['E0'] &= sum((q[0] for q in Q4), 0 * N) == 4 * n2n
    RZ = mm(R1, [[CONST(x) for x in row] for row in Rc])                             # |g|^2 R Z,  Z = R_c
    YZ = mm(Y, [[CONST(x) for x in row] for row in Rc])                              # |g|^4 Y Z
    SC = mm(S, [[CONST(x) for x in row] for row in Pc])
    for i in I3:
        for p in I3:
            e = EPS[i] * EPS[p]
            good['E1'] &= sum((q[1][i][p] for q in Q4), 0 * N) == 16 * N * ((1 + e) * (RZ[i][p] + RZ[p][i]))
            good['E2'] &= sum((q[2][i][p] for q in Q4), 0 * N) == 16 * ((1 + e) * (YZ[i][p] + YZ[p][i]))
            good['E3'] &= sum((q[3][i][p] for q in Q4), 0 * N) == 16 * 2 * (SC[i][p] + SC[p][i])
            # (T Z)_{ip} + (P_c^T T(R^T))_{ip}, factor 1 + eps_p
            TZ = sum((T4[i][k] * CONST(Rc[k][p]) for k in I3), 0 * N)
            TT = sum((CONST(Pc[k][i]) * (r[E3[p]][k] * r[E33[p]][k]) for k in I3), 0 * N)
            good['E4'] &= sum((q[4][i][p] for q in Q4), 0 * N) == 16 * (1 + EPS[p]) * (TZ + TT)
for k, t in (('E0', 'total weight of an orbit {gc, conj, i-conjugate, both} is 4'),
             ('E1', 'its degree one block is (1 + e_i e_p)(RZ + (RZ)^T)_ip'),
             ('E2', 'its W-W block is (1 + e_i e_p)(YZ + (YZ)^T)_ip'),
             ('E3', 'its square-square block is 2(SC + (SC)^T)'),
             ('E4', 'its W -> squares block is (1 + e_p)(TZ + C^T T(R^T))_ip, T_ip = R_ip\' R_ip\'\'')):
    check(f'{k}: {t}  (all eight c, symbolic g)', good[k])
check('column 0 of T Z is R_i0 (R_i2 Z_10 + R_i1 Z_20) when Z_00 = 0 and column 0 of T(R^T) is d_j = R_1j R_2j',
      all(T4[i][1] == r[i][0] * r[i][2] and T4[i][2] == r[i][0] * r[i][1] for i in I3) and [r[1][j] * r[2][j] for j in I3] == d)

# ------------------------------------------------------------------------------------------------ L3
print('L3. the case analysis')
check('Pi: (01)=R10 R22, (02)=R11 R20, (10)=R22 R01, (12)=R21 R00, (20)=R02 R11, (21)=R00 R12, (11)=R20 R02, (22)=R01 R10, (00)=R12 R21',
      Pi[0][1] == r[1][0] * r[2][2] and Pi[0][2] == r[1][1] * r[2][0] and Pi[1][0] == r[2][2] * r[0][1] and Pi[1][2] == r[2][1] * r[0][0]
      and Pi[2][0] == r[0][2] * r[1][1] and Pi[2][1] == r[0][0] * r[1][2] and Pi[1][1] == r[2][0] * r[0][2] and Pi[2][2] == r[0][1] * r[1][0]
      and Pi[0][0] == r[1][2] * r[2][1])
# case 1 (b2): rows (C, x, -tau x), (0, m, tau m), (D, y, -tau y); relations C^2+D^2 = 1, 2x^2 = D^2, 2y^2 = C^2, 2xy = -CD, 2m^2 = 1
CB = fmpq_mpoly_ctx.get(('C', 'D', 'x', 'y', 'm', 'u'), Ordering.lex)
C, D, x, y, m, u = CB.gens()
rels = [C**2 + D**2 - 1, 2 * x**2 - D**2, 2 * y**2 - C**2, 2 * x * y + C * D, 2 * m**2 - 1]


def zero_mod(f, tries=((1, 1), (1, -1), (-1, 1), (-1, -1))):
    """f vanishes on the curve: parametrise C = (1-t^2)/(1+t^2), D = 2t/(1+t^2), x = rho D m, y = -rho C m, m^2 = 1/2 (rho = +-1, m kept as a symbol)"""
    P1 = fmpq_mpoly_ctx.get(('t', 'm'), Ordering.lex)
    t, mm_ = P1.gens()
    ok = True
    for rho in (1, -1):
        c_, d_, s_ = 1 - t**2, 2 * t, 1 + t**2
        val = P1.constant(0)
        deg = f.total_degree()
        for mon, co in zip(f.monoms(), f.coeffs()):
            e = [int(z) for z in mon]
            k = e[0] + e[1] + e[2] + e[3]
            z = P1.constant(co) * c_**e[0] * d_**e[1] * (rho * d_ * mm_)**e[2] * (-rho * c_ * mm_)**e[3] * mm_**e[4] * s_**(deg - k)
            assert e[5] == 0
            val += z
        q, rr = divmod(val, 2 * mm_**2 - 1)
        ok &= rr == 0
    return ok


check('case 1(b2): the relations hold on the parametrised curve', all(zero_mod(f) for f in rels))
good = True
for tau in (1, -1):
    Rm = [[C, x, -tau * x], [0 * C, m, tau * m], [D, y, -tau * y]]
    # orthogonality of rows and columns
    good &= all(zero_mod(sum((Rm[i][k] * Rm[j][k] for k in I3), 0 * C) - int(i == j)) for i in I3 for j in I3)
    # solution of the equations, multiplied by common denominators: 96 Z_01 = tau/(xy), 96 Z_12 = -2 tau/(m C), 96 Z_02 = -tau/(m x), Z_21 = 0
    # (Pi Z)_11 = Pi_10 Z_01 : R22 R01 = -tau x y
    good &= zero_mod(Rm[2][2] * Rm[0][1] + tau * x * y)
    good &= zero_mod(Rm[2][2] * Rm[0][1] * tau + x * y)                              # times 1/(xy) equals -1
    # (RZ)_22 = D Z_02 + y Z_12 = 0 : multiply by 96 m x C
    good &= zero_mod(D * (-tau) * C + y * (-2 * tau) * x)
    # (Pi Z)_22 = R02 R11 Z_02 + R00 R12 Z_12 = -1/96 : multiply by 96 m x C
    good &= zero_mod(Rm[0][2] * Rm[1][1] * (-tau) * C + Rm[0][0] * Rm[1][2] * (-2 * tau) * x + m * x * C)
    # (Pi Z)_12 + (Pi Z)_21 = R22 R01 Z_02 + R20 R02 Z_12 + R02 R11 Z_01 : times 96 m x y C equals -(3/2) D^2 x C  ( != 0 )
    val = Rm[2][2] * Rm[0][1] * (-tau) * y * C + Rm[2][0] * Rm[0][2] * (-2 * tau) * x * y + Rm[0][2] * Rm[1][1] * tau * m * C
    good &= zero_mod(2 * val + 3 * D**2 * x * C)
check('case 1(b2): the values of Z_01, Z_02, Z_12 solve the diagonal equations, and 96 m x y C [(Pi Z)_12 + (Pi Z)_21] = -(3/2) D^2 x C != 0', good)
# case 2: circulant R, r0 + r1 + r2 = 1, r0 r1 + r1 r2 + r2 r0 = 0
CR = fmpq_mpoly_ctx.get(('X', 'Y'), Ordering.lex)
X, Y1 = CR.gens()
q = (X, Y1, Y1, Y1)
rc = rot(q)
nq = n2(q)
ro = [rc[0][k] for k in I3]
check('case 2: for g = x + y(i+j+k) the matrix R_ip depends only on p - i; r0+r1+r2 = 1, r0r1+r1r2+r2r0 = 0; Pi_ip = r_(k+1) r_(k-1), k = p - i',
      all(rc[i][p] == ro[(p - i) % 3] for i in I3 for p in I3) and ro[0] + ro[1] + ro[2] == nq and ro[0] * ro[1] + ro[1] * ro[2] + ro[2] * ro[0] == 0
      and all(rc[E3[i]][E33[p]] * rc[E33[i]][E3[p]] == ro[(p - i + 1) % 3] * ro[(p - i - 1) % 3] for i in I3 for p in I3))
CZ = fmpq_mpoly_ctx.get(('r0', 'r1', 'r2', 'xi', 'eta'), Ordering.lex)
r0, r1, r2, xi, eta = CZ.gens()
lhs = r0 * (r1 * xi + r2 * eta) + r1 * r2 * (xi + eta)
check('case 2, r1^2 != r2^2: (D) = -r0(r2 xi + r1 eta) + (xi+eta)(r0r1+r1r2+r2r0), i.e. +1/96 instead of 0',
      lhs == -r0 * (r2 * xi + r1 * eta) + (xi + eta) * (r0 * r1 + r1 * r2 + r2 * r0))
q0, q1 = fmpq(-1, 3), fmpq(2, 3)
t = -fmpq(1, 96) / (q0 * q1)
k = fmpq(1, 12) - 4 * q1 * t
bb = (fmpq(1, 4) - 3 * k) / (fmpq(4) + fmpq(4, 3))
check(f'case 2, r1 = r2: r = (-1/3, 2/3, 2/3); column sums t = {t}, k = {k}, b = {bb} from (E0), (E3), but b = -t from (E4)',
      t == fmpq(3, 64) and k == fmpq(-1, 24) and bb == fmpq(9, 128) and bb != -t and q0 + 2 * q1 == 1 and 2 * q0 * q1 + q1 * q1 == 0)
check('case 2: s00 = s11 = s22 gives three coordinates of equal absolute value: |g|^4 (s00-s11) = 4(b^2-c^2)(a^2-d^2), |g|^4 (s11-s22) = 4(c^2-d^2)(a^2-b^2)',
      S[0][0] - S[1][1] == 4 * (G[1]**2 - G[2]**2) * (G[0]**2 - G[3]**2) and S[1][1] - S[2][2] == 4 * (G[2]**2 - G[3]**2) * (G[0]**2 - G[1]**2))

# ------------------------------------------------------------------------------------------------ L4
print('L4. the lemma at integer rays, exact ranks')
M4 = [(a, b, c, 4 - a - b - c) for a in range(5) for b in range(5 - a) for c in range(5 - a - b)]
assert len(M4) == 35
H4 = [haar((m[0] + 2, *m[1:])) for m in M4]
H4I = [int(h * 15360) for h in H4]
assert all(fmpq(a, 15360) == h for a, h in zip(H4I, H4))


def lemma_solvable(new):
    """is there a signed measure on {1} u U u (x U u U xbar for x in new) with the quartic moments of q0^2 dHaar?"""
    pts = [ONE] + list(OLD)
    for x in new:
        for c in OLD:
            pts += [mul(x, c), conj(mul(x, c))]
    rows = [[p[0]**m[0] * p[1]**m[1] * p[2]**m[2] * p[3]**m[3] for m in M4] for p in pts]
    a = fmpz_mat(len(rows), 35, [z for r in rows for z in r]).rank()
    b = fmpz_mat(len(rows) + 1, 35, [z for r in rows for z in r] + H4I).rank()
    return a == b


B = 5
cnt = sol = 0
for g in product(range(-B, B + 1), repeat=4):
    nz = next((z for z in g if z), 0)
    if nz <= 0 or gcd(*g) != 1:
        continue
    cnt += 1
    sol += lemma_solvable([g, mul(QI, g)])
check(f'no measure for all {cnt} primitive integer rays g with coordinates up to {B} (T included)', sol == 0)
check('positive control: with g = 1 + i and 1 + j in place of g and i g a measure exists', lemma_solvable([(1, 1, 0, 0), (1, 0, 1, 0)]))
check('positive control: four labels V g with g = 2 + i + j + k: a measure exists', lemma_solvable([mul(s, (2, 1, 1, 1)) for s in V.values()]))
check('the full 84 equations: old + V g carries a law at g = 2 + i + j + k, old + g V does not',
      solvable(list(OLD) + [mul(s, (2, 1, 1, 1)) for s in V.values()]) and not solvable(list(OLD) + [mul((2, 1, 1, 1), s) for s in V.values()]))
# ------------------------------------------------------------------------------------------------ L5
print('L5. the equations as printed')
CO = [(k, i) for i in I3 for k in I3 if k != i]                                    # positions of the six entries Z_ki
good = {k: True for k in ('10.2a', '10.2b', '10.3', '10.4', '10.5')}
Pi0 = Pi                                                                           # |g|^4 Pi
for c, Rc, Pc in zip(OLD, RC, PC):                                                  # the single weight z_c = 1
    gc = mul(G, c)
    orbit = [gc, conj(gc), mul(mul(QI, gc), conj(QI)), conj(mul(mul(QI, gc), conj(QI)))]
    Q4 = [quartics(q) for q in orbit]                                              # values times |gc|^4 = 16 N^2
    tot = lambda b, i, p: sum((q[b][i][p] for q in Q4), 0 * N)
    Zm = [[CONST(x) for x in row] for row in Rc]
    Cm = [[CONST(x) for x in row] for row in Pc]
    PZ, RZ, SC = mm(Pi0, Zm), mm(r, Zm), mm(S, Cm)                                 # times N^2, N, N^2
    al, be = {Pc[E3[i]][i] for i in I3}, {Pc[E33[i]][i] for i in I3}
    good['10.4'] &= len(al) == 1 and len(be) == 1 and all(Pc[i][i] == 0 for i in I3)    # C_(i'i) = alpha, C_(i''i) = beta
    for i in I3:
        good['10.2a'] &= tot(2, i, i) - tot(1, i, i) == 8 * 16 * PZ[i][i]
        good['10.3'] &= tot(1, i, i) == 4 * 16 * N * RZ[i][i]
        good['10.4'] &= tot(3, i, i) == 4 * 16 * SC[i][i]
        rhs = r[i][0] * (r[i][2] * Rc[1][0] + r[i][1] * Rc[2][0]) + sum((CONST(Pc[j][i]) * r[1][j] * r[2][j] for j in I3), 0 * N)
        good['10.5'] &= tot(4, i, 0) == 2 * 16 * rhs
    good['10.2b'] &= tot(2, 1, 2) - tot(1, 1, 2) == 4 * 16 * (PZ[1][2] + PZ[2][1])
one = quartics(tuple(CONST(z) for z in ONE))
oldq = [quartics(c) for c in OLD]
good['10.2a'] &= all(one[2][i][i] == one[1][i][i] and all(q[2][i][i] == q[1][i][i] for q in oldq) for i in I3)
good['10.2b'] &= one[2][1][2] == one[1][1][2] and all(q[2][1][2] == q[1][1][2] for q in oldq)
good['10.3'] &= all(one[1][i][i] == 1 and all(q[1][i][i] == 0 for q in oldq) for i in I3)
good['10.4'] &= all(one[3][i][i] == 1 and all(q[3][i][i] == 0 for q in oldq) for i in I3)
good['10.5'] &= all(one[4][i][0] == 0 and all(q[4][i][0] == 0 for q in oldq) for i in I3)
hY, hR, hS, hT = (lambda i, p, b=b: 96 * haar_mean_q02(quartics(G)[b][i][p]) for b in (2, 1, 3, 4))
good['10.2a'] &= all((hY(i, i) - hR(i, i)) / 8 == -1 for i in I3)
good['10.2b'] &= hY(1, 2) - hR(1, 2) == 0
good['10.3'] &= all(hR(i, i) == 8 for i in I3)
good['10.4'] &= all(hS(i, i) == 8 for i in I3)
good['10.5'] &= all(hT(i, 0) == 0 for i in I3)
for k, t in (('10.2a', '(Pi Z)_ii = -1'), ('10.2b', '(Pi Z)_12 + (Pi Z)_21 = 0'), ('10.3', 'nu_1 + 4 (RZ)_ii = 8'),
             ('10.4', 'nu_1 + 4 (SC)_ii = 8, C_(i\'i) = alpha, C_(i\'\'i) = beta'),
             ('10.5', 'R_i0 (R_i2 Z_10 + R_i1 Z_20) + sum_j C_ji R_1j R_2j = 0')):
    check(f'({k[:4]}) {t}', good[k])


def printed(R, skip=()):
    """the thirteen equations in the unknowns nu_1, six Z_ki, alpha, beta; last column the right side"""
    P_ = [[R[E3[i]][E33[p]] * R[E33[i]][E3[p]] for p in I3] for i in I3]
    rows = []
    zero = 0 * R[0][0]
    one_ = zero + 1

    def row(z=(), nu=0, a=zero, b=zero, rhs=0):
        v = [zero] * 6
        for k, i, x in z:
            v[CO.index((k, i))] = v[CO.index((k, i))] + x
        return [one_ * nu] + v + [a, b, one_ * rhs]
    for i in I3:
        rows.append(row([(k, i, P_[i][k]) for k in I3 if k != i], rhs=-1))
        rows.append(row([(k, i, 4 * R[i][k]) for k in I3 if k != i], nu=1, rhs=8))
        rows.append(row(nu=1, a=4 * R[i][E3[i]] * R[i][E3[i]], b=4 * R[i][E33[i]] * R[i][E33[i]], rhs=8))
        rows.append(row([(1, 0, R[i][0] * R[i][2]), (2, 0, R[i][0] * R[i][1])], a=R[1][E3[i]] * R[2][E3[i]], b=R[1][E33[i]] * R[2][E33[i]]))
    if 'b' not in skip:
        rows.append(row([(k, 2, P_[1][k]) for k in I3 if k != 2] + [(k, 1, P_[2][k]) for k in I3 if k != 1]))
    return rows


def consistent_int(rows):
    """rational rows; exact ranks with and without the right side"""
    out = []
    for v in rows:
        den = 1
        for x_ in v:
            den = den * int(x_.q) // gcd(den, int(x_.q))
        out.append([int(x_ * den) for x_ in v])
    A_ = fmpz_mat(len(out), 9, [x_ for v in out for x_ in v[:9]])
    return A_.rank() == fmpz_mat(len(out), 10, [x_ for v in out for x_ in v]).rank()


class Q2:
    """a + b sqrt 2"""
    __slots__ = ('a', 'b')

    def __init__(s, a, b=0):
        s.a, s.b = fmpq(a), fmpq(b)

    @staticmethod
    def of(o):
        return o if isinstance(o, Q2) else Q2(o)

    def __add__(s, o):
        o = Q2.of(o)
        return Q2(s.a + o.a, s.b + o.b)
    __radd__ = __add__

    def __mul__(s, o):
        o = Q2.of(o)
        return Q2(s.a * o.a + 2 * s.b * o.b, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__


def consistent_q2(rows):
    """each entry becomes the 2 x 2 matrix of multiplication by it; rank over Q is twice the rank over Q(sqrt 2)"""
    big = []
    for v in rows:
        big.append([y_ for x_ in v for y_ in (x_.a, 2 * x_.b)])
        big.append([y_ for x_ in v for y_ in (x_.b, x_.a)])
    out = []
    for v in big:
        den = 1
        for x_ in v:
            den = den * int(x_.q) // gcd(den, int(x_.q))
        out.append([int(x_ * den) for x_ in v])
    A_ = fmpz_mat(len(out), 18, [x_ for v in out for x_ in v[:18]])
    return A_.rank() == fmpz_mat(len(out), 20, [x_ for v in out for x_ in v]).rank()


cnt = bad_ = 0
for g in product(range(-B, B + 1), repeat=4):
    nz = next((z for z in g if z), 0)
    if nz <= 0 or gcd(*g) != 1:
        continue
    cnt += 1
    nn = n2(g)
    bad_ += consistent_int(printed([[fmpq(z, nn) for z in row] for row in rot(g)]))
check(f'the thirteen printed equations are inconsistent at all {cnt} primitive integer rays with coordinates up to {B}', bad_ == 0)
half = Q2(0, fmpq(1, 2))                                                           # 1/sqrt 2
tot_ = inc = free = 0
for p_, q_ in ((3, 4), (4, 3), (5, 12), (8, 15), (20, 21), (7, 24)):
    h_ = fmpq(int((p_ * p_ + q_ * q_)**0.5 + .5))
    assert h_ * h_ == p_ * p_ + q_ * q_
    for s1, s2, tau, rho, sm in product((1, -1), repeat=5):
        u_, v_ = s1 * fmpq(p_) / h_, s2 * fmpq(q_) / h_
        # x = rho v / sqrt 2, y = -rho u / sqrt 2, m = sm / sqrt 2
        x_, y_, m_ = rho * v_ * half, -rho * u_ * half, sm * half
        Rm = [[Q2(u_), x_, -tau * x_], [Q2(0), m_, tau * m_], [Q2(v_), y_, -tau * y_]]
        det = (Rm[0][0] * (Rm[1][1] * Rm[2][2] + -1 * (Rm[1][2] * Rm[2][1])) + -1 * (Rm[0][1] * (Rm[1][0] * Rm[2][2] + -1 * (Rm[1][2] * Rm[2][0])))
               + Rm[0][2] * (Rm[1][0] * Rm[2][1] + -1 * (Rm[1][1] * Rm[2][0])))
        if (det.a, det.b) != (1, 0):
            continue
        swap = [[Rm[0][0], -1 * Rm[0][2], Rm[0][1]], [-1 * Rm[2][0], Rm[2][2], -1 * Rm[2][1]], [Rm[1][0], -1 * Rm[1][2], Rm[1][1]]]
        for M_ in (Rm, swap):
            tot_ += 1
            inc += not consistent_q2(printed(M_))
            free += consistent_q2(printed(M_, skip=('b',)))
check(f'they are inconsistent at {tot_} points of the last family of case 1 (both rows, over Q(sqrt 2))', tot_ > 0 and inc == tot_)
check('control: without the last equation of (10.2) all these points are consistent', free == tot_)
# ------------------------------------------------------------------------------------------------ L6
print('L6. the points where the residual tends to 0, complete quartic system over Q(sqrt 2)')


def q2(x_):
    return x_ if isinstance(x_, Q2) else Q2(x_)


def neg(x_):
    return -1 * x_


def mul2(p_, q_):
    a_, b_, c_, d_ = p_
    e_, f_, g_, h_ = q_
    return (a_*e_ + neg(b_*f_) + neg(c_*g_) + neg(d_*h_), a_*f_ + b_*e_ + c_*h_ + neg(d_*g_), a_*g_ + neg(b_*h_) + c_*e_ + d_*f_, a_*h_ + b_*g_ + neg(c_*f_) + d_*e_)


def quartic_consistent(x_, y_):
    """{1} u U u xU u U xbar u yU u U ybar, x and y over Q(sqrt 2): exact ranks of the 41 x 35 system with and without the Haar row"""
    pts = [tuple(q2(z) for z in ONE)] + [tuple(q2(z) for z in c) for c in OLD]
    for w_ in (x_, y_):
        for c in OLD:
            t_ = mul2(w_, tuple(q2(z) for z in c))
            pts += [t_, (t_[0], neg(t_[1]), neg(t_[2]), neg(t_[3]))]
    rows = []
    for t_ in pts:
        pw = [[Q2(1)] for _ in range(4)]
        for l_, z in zip(pw, t_):
            for _ in range(4):
                l_.append(l_[-1] * z)
        rows.append([pw[0][m[0]] * pw[1][m[1]] * (pw[2][m[2]] * pw[3][m[3]]) for m in M4])

    def rk(rows):
        out = []
        for v in rows:
            for part in ([w_ for z in v for w_ in (z.a, 2 * z.b)], [w_ for z in v for w_ in (z.b, z.a)]):
                den = 1
                for z in part:
                    den = den * int(z.q) // gcd(den, int(z.q))
                out.append([int(z * den) for z in part])
        return fmpz_mat(len(out), 70, [z for v in out for z in v]).rank()
    return rk(rows) == rk(rows + [[Q2(h) for h in H4]])


I2 = tuple(q2(z) for z in QI)
rt = Q2(0, 1)
p45 = []
for a_ in range(4):
    for b_ in range(4):
        for sg in (1, -1):
            if a_ != b_:
                v = [Q2(0)] * 4
                v[a_], v[b_] = Q2(1), Q2(-sg, sg)                                  # 1 and +-(sqrt 2 - 1) = +-tan(pi/8)
                p45.append(tuple(v))
p46 = [tuple((rt if big else Q2(1)) * z for big, z in zip(pat, (1, *sg))) for pat in sorted({t_ for t_ in product((0, 1), repeat=4) if sum(t_) == 2})
       for sg in product((1, -1), repeat=3)]
fam = []
for n_ in (2, 5, 30, 1000):
    u_, v_ = fmpq(n_ * n_ - 1, n_ * n_ + 1), fmpq(2 * n_, n_ * n_ + 1)
    for tau, rho, sm in product((1, -1), repeat=3):
        x_, y_, m_ = rho * v_ * half, -rho * u_ * half, sm * half
        Rm = [[Q2(u_), x_, -tau * x_], [Q2(0), m_, tau * m_], [Q2(v_), y_, -tau * y_]]
        # determinant 1 and the quaternion (1 + tr, R21 - R12, R02 - R20, R10 - R01)
        det = (Rm[0][0] * (Rm[1][1] * Rm[2][2] + neg(Rm[1][2] * Rm[2][1])) + neg(Rm[0][1] * (Rm[1][0] * Rm[2][2] + neg(Rm[1][2] * Rm[2][0])))
               + Rm[0][2] * (Rm[1][0] * Rm[2][1] + neg(Rm[1][1] * Rm[2][0])))
        gq = (Q2(1) + Rm[0][0] + Rm[1][1] + Rm[2][2], Rm[2][1] + neg(Rm[1][2]), Rm[0][2] + neg(Rm[2][0]), Rm[1][0] + neg(Rm[0][1]))
        if (det.a, det.b) == (1, 0) and any((z.a, z.b) != (0, 0) for z in gq):
            fam.append(gq)
for name, l_ in (('24 rotations by 45 degrees about an axis, times units', p45), ('48 rays with |coordinates| (1, 1, sqrt 2, sqrt 2)', p46),
                 (f'{len(fam)} points of the last family of case 1, v down to 0.002', fam)):
    check(f'{name}: no measure', len(l_) > 0 and not any(quartic_consistent(g_, mul2(I2, g_)) for g_ in l_))
check('control: the same code finds the measure at the octahedral pair 1 + i, 1 + j',
      quartic_consistent(tuple(q2(z) for z in (1, 1, 0, 0)), tuple(q2(z) for z in (1, 0, 1, 0))))
print('RESULT:', 'as stated' if OK else 'FAILED')
sys.exit(0 if OK else 1)
