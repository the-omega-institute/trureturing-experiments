"""Second reading, part A1: Proposition 3 of the earlier note (section 10 there), as it is used for the identity map (h = i g).
Checks of the steps that were rederived by hand in review.md; exact arithmetic (Fractions, integers, Q(sqrt 2)).
 a. reduction: nu = image of q_1^2 mu under q -> conj(i) q is supported on A_g, for every g, also when labels coincide as rays;
 b. the table of four families of quartic functions and the right-hand sides (Haar means of q_0^2 f);
 c. equations (10.2) - (10.5);
 d. the last contradiction of case one (R_00 != 0) in exact coordinates, and the two contradictions of case two;
 e. direct exact decision of lemma 3 (35 quartic equations on A_g) on all integer rays with |coord| <= 3 and on special rays."""
import random, sys, time
from fractions import Fraction as Fr
from itertools import product
from flint import fmpz_mat
from q195 import *

ok = True
t0 = time.time()


def check(label, cond, extra=''):
    global ok
    ok &= bool(cond)
    print('ok  ' if cond else 'FAIL', label, extra, f'[{int(time.time() - t0)}s]', flush=True)


rnd = random.Random(31)
IB = conj(I)


def rot_num(q):
    n = norm(q)
    M = [[None]*3 for _ in range(3)]
    for col, e in enumerate((I, J, K)):
        im = mul(mul(q, e), conj(q))
        for row in range(3):
            M[row][col] = Fr(im[row + 1], n)
    return M


def Ag(g):
    S = {ONE} | set(Uset)
    ig = mul(I, g)
    for u in U:
        for x in (mul(g, u), mul(ig, u)):
            S.add(ray(x))
            S.add(ray(conj(x)))
    return S


# a. support of nu
good = True
tests = [tuple(rnd.randint(-7, 7) for _ in range(4)) for _ in range(300)] + [r for r in Oset] + [(2, 1, 1, 1), (1, 1, 0, 0), (0, 0, 3, 5), (1, 2, 0, 0)]
for g in tests:
    if not any(g):
        continue
    L = U + [g, mul(I, g)]
    A = Ag(g)
    for x in L:
        for y in L:
            q = mul(x, conj(y))
            if q[1]:                                   # weight q_1^2 / |q|^2
                good &= ray(mul(IB, q)) in A
            good &= mul(IB, q)[0] == q[1]              # q_1(q) = q_0(conj(i) q)
check('a. every address of U + {g, i g} with q_1 != 0 is carried into A_g (328 g, among them all 24 octahedral rays)', good)
good = True
for v2 in V:
    for g in tests[:60] + list(Oset):
        if not any(g):
            continue
        for v1 in (ONE, I):
            if v1 == ONE and v2 == ONE:
                continue
            L = U + [g, mul(mul(v1, g), v2)]
            A = Ag(g)
            for x in L:
                for y in L:
                    q = mul(x, conj(y))
                    q = q if v1 == ONE else mul(IB, q)
                    if q[0]:
                        good &= ray(q) in A
check('a. the same for the other maps h = v1 g v2 with v1 = 1 or i', good)

# b. table.  f is a function of R_q of degree at most two; Haar mean of q_0^2 f through 4 q_0^2 = 1 + tr R and through moments
RF = rot_forms()
q0sq = {(2, 0, 0, 0): 1}


def mean_q0(F4):
    """96 * mean of q_0^2 F, F a quartic form"""
    return Fr(sum(c*haar192(m) for m, c in pmul(q0sq, F4).items()), 2)


prime = lambda i: (i + 1) % 3
pp = lambda i: (i + 2) % 3
good = True
for i in range(3):
    for p in range(3):
        f1 = pmul(RF[i][p], NPOLY)
        f2 = padd(pmul(RF[prime(i)][prime(p)], RF[pp(i)][pp(p)]), pmul(RF[pp(i)][prime(p)], RF[prime(i)][pp(p)]))
        f3 = pmul(RF[i][p], RF[i][p])
        f4 = pmul(RF[i][prime(p)], RF[i][pp(p)])
        good &= (mean_q0(f1), mean_q0(f2), mean_q0(f3), mean_q0(f4)) == (8*(i == p), 0, 8, 0)
check('b. right-hand sides 8 delta, 0, 8, 0', good)


def fams(R):
    F1 = R
    F2 = [[R[prime(i)][prime(p)]*R[pp(i)][pp(p)] + R[pp(i)][prime(p)]*R[prime(i)][pp(p)] for p in range(3)] for i in range(3)]
    F3 = [[R[i][p]**2 for p in range(3)] for i in range(3)]
    F4 = [[R[i][prime(p)]*R[i][pp(p)] for p in range(3)] for i in range(3)]
    return F1, F2, F3, F4


def mm(A, B):
    return [[sum(A[i][k]*B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


good = good_eq = good_name = True
eps = (1, -1, -1)
for trial in range(40):
    g = tuple(rnd.randint(-6, 6) for _ in range(4))
    if trial < 24:
        g = sorted(Oset)[trial]
    if not any(g):
        continue
    nu1 = Fr(rnd.randint(-9, 9))
    nuc = {c: Fr(rnd.randint(-9, 9)) for c in U}
    z = {c: Fr(rnd.randint(-9, 9)) for c in U}
    tot = [[[Fr(0)]*3 for _ in range(3)] for _ in range(4)]

    def add(q, w):
        for a, F in enumerate(fams(rot_num(q))):
            for i in range(3):
                for p in range(3):
                    tot[a][i][p] += w*F[i][p]
    add(ONE, nu1)
    for c in U:
        add(c, nuc[c])
        gc = mul(g, c)
        for q in (gc, conj(gc), mul(mul(I, gc), IB), mul(mul(I, conj(gc)), IB)):
            add(q, z[c])
    R = rot_num(g)
    Rc = {c: rot_num(c) for c in U}
    Z = [[sum(z[c]*Rc[c][i][p] for c in U) for p in range(3)] for i in range(3)]
    AZ = [[sum(z[c]*abs(Rc[c][i][p]) for c in U) for p in range(3)] for i in range(3)]
    al, be = AZ[1][0], AZ[2][0]
    good &= all(Z[i][i] == 0 and AZ[prime(i)][i] == al and AZ[pp(i)][i] == be for i in range(3))
    F1, F2, F3, F4 = fams(R)
    X1, X2, X3, X4 = mm(R, Z), mm(F2, Z), mm(F3, AZ), mm(F4, Z)
    Nc = [[sum(nuc[c]*Rc[c][i][p] for c in U) for p in range(3)] for i in range(3)]
    NA = [[sum(nuc[c]*abs(Rc[c][i][p]) for c in U) for p in range(3)] for i in range(3)]
    for i in range(3):
        for p in range(3):
            d = nu1*(i == p)
            good &= tot[0][i][p] == d + Nc[i][p] + (1 + eps[i]*eps[p])*(X1[i][p] + X1[p][i])
            good &= tot[1][i][p] == d + Nc[i][p] + (1 + eps[i]*eps[p])*(X2[i][p] + X2[p][i])
            good &= tot[2][i][p] == d + NA[i][p] + 2*(X3[i][p] + X3[p][i])
            good &= tot[3][i][p] == (1 + eps[p])*(X4[i][p] + sum(AZ[k][i]*R[prime(p)][k]*R[pp(p)][k] for k in range(3)))
    # c. the equations: left sides minus right sides as linear functions of the weights
    Pi = [[R[prime(i)][pp(p)]*R[pp(i)][prime(p)] for p in range(3)] for i in range(3)]
    PZ, RZ = mm(Pi, Z), mm(R, Z)
    for i in range(3):
        good_eq &= tot[1][i][i] - tot[0][i][i] == 8*PZ[i][i]                               # = -8  -> (10.2)
        good_eq &= tot[0][i][i] == nu1 + 4*RZ[i][i]                                        # = 8   -> (10.3)
        good_eq &= tot[2][i][i] == nu1 + 4*(al*F3[i][prime(i)] + be*F3[i][pp(i)])          # = 8   -> (10.4)
        good_eq &= tot[3][i][0] == 2*(R[i][0]*(R[i][2]*Z[1][0] + R[i][1]*Z[2][0]) + al*R[1][prime(i)]*R[2][prime(i)] + be*R[1][pp(i)]*R[2][pp(i)])   # = 0 -> (10.5)
    good_eq &= tot[1][1][2] - tot[0][1][2] == 4*(PZ[1][2] + PZ[2][1])                      # = 0   -> (10.2)
check('b. table of the four families, for arbitrary signed weights attached to names (g over the 24 octahedral rays and random)', good)
check('c. equations (10.2) - (10.5) are the stated combinations', good_eq)


# d. case one, R_00 != 0: coordinates in Q(sqrt 2)
class S2:
    def __init__(s, x, y=0):
        s.x, s.y = Fr(x), Fr(y)

    def __add__(s, o):
        o = o if isinstance(o, S2) else S2(o)
        return S2(s.x + o.x, s.y + o.y)
    __radd__ = __add__

    def __neg__(s):
        return S2(-s.x, -s.y)

    def __sub__(s, o):
        return s + (-(o if isinstance(o, S2) else S2(o)))

    def __rsub__(s, o):
        return S2(o) - s

    def __mul__(s, o):
        o = o if isinstance(o, S2) else S2(o)
        return S2(s.x*o.x + 2*s.y*o.y, s.x*o.y + s.y*o.x)
    __rmul__ = __mul__

    def inv(s):
        n = s.x**2 - 2*s.y**2
        return S2(s.x/n, -s.y/n)

    def __truediv__(s, o):
        return s*(o if isinstance(o, S2) else S2(o)).inv()

    def __eq__(s, o):
        o = o if isinstance(o, S2) else S2(o)
        return s.x == o.x and s.y == o.y


good = True
half = S2(0, Fr(1, 2))                                   # 1/sqrt 2
n = 0
for (c, s) in [(Fr(3, 5), Fr(4, 5)), (Fr(-3, 5), Fr(4, 5)), (Fr(5, 13), Fr(-12, 13)), (Fr(20, 29), Fr(21, 29)), (Fr(-8, 17), Fr(-15, 17))]:
    for sg in (1, -1):
        for em in (1, -1):
            for ex in (1, -1):
                m = half*em
                x = half*(ex*s)
                y = half*(-ex*c)
                R = [[S2(c), x, -sg*x], [S2(0), m, sg*m], [S2(s), y, -sg*y]]
                dt = R[0][0]*(R[1][1]*R[2][2] - R[1][2]*R[2][1]) - R[0][1]*(R[1][0]*R[2][2] - R[1][2]*R[2][0]) + R[0][2]*(R[1][0]*R[2][1] - R[1][1]*R[2][0])
                rows = all(sum((R[i][k]*R[j][k] for k in range(3)), S2(0)) == (1 if i == j else 0) for i in range(3) for j in range(3))
                good &= rows and (dt == 1 or dt == -1)
                Pi = [[R[prime(i)][pp(p)]*R[pp(i)][prime(p)] for p in range(3)] for i in range(3)]
                Z21, Z01 = S2(0), S2(sg)/(x*y)
                Z12, Z02 = S2(-2*sg)/(m*c), S2(-sg)/(m*x)
                good &= R[1][0]*Z01 + R[1][2]*Z21 == 0 and Pi[1][0]*Z01 + Pi[1][2]*Z21 == -1
                good &= R[2][0]*Z02 + R[2][1]*Z12 == 0 and Pi[2][0]*Z02 + Pi[2][1]*Z12 == -1
                v = Pi[1][0]*Z02 + Pi[1][1]*Z12 + Pi[2][0]*Z01 + Pi[2][2]*Z21
                good &= v == S2(Fr(-3)*s*s)/(2*m*y) and not v == 0
                n += 1
check(f'd. case one, R_00 != 0: the four Z values and the final value -3 sin^2/(2 m y) != 0 ({n} exact instances; Pi as R_i\'p\'\' R_i\'\'p\')', good)
# case two
good = True
for _ in range(200):
    x, y = rnd.randint(-9, 9), rnd.randint(-9, 9)
    if not (x or y):
        continue
    R = rot_num((x, y, y, y))
    r = R[0]
    good &= all(R[i][p] == r[(p - i) % 3] for i in range(3) for p in range(3))
    good &= sum(r) == 1 and r[0]*r[1] + r[1]*r[2] + r[2]*r[0] == 0
    if r[1] == r[2] != 0:
        good &= r[0] == Fr(-1, 3) and r[1] == Fr(2, 3)
good &= rot_num((0, 1, 1, 1))[0] == [Fr(-1, 3), Fr(2, 3), Fr(2, 3)]
# end of case two: xi + eta = 9/2, nu_1 = -4, alpha + beta = 27/4, value -2/9 (9/2 + 27/4)
good &= Fr(-1, 3)*Fr(2, 3)*Fr(9, 2) == -1 and (8 - (-4))/4 == Fr(2, 3)*Fr(9, 2) and -4 + 4*Fr(4, 9)*Fr(27, 4) == 8 and Fr(-2, 9)*(Fr(9, 2) + Fr(27, 4)) != 0
check('d. case two: circulant form, the two relations, r_1 = r_2 only at (-1/3, 2/3, 2/3), final numbers', good)

# e. direct decision of lemma 3
M4 = [m for m in product(range(5), repeat=4) if sum(m) == 4]
assert len(M4) == 35
RH = [haar192((m[0] + 2, m[1], m[2], m[3])) for m in M4]


def lemma_solvable(g):
    M = [[q[0]**m[0]*q[1]**m[1]*q[2]**m[2]*q[3]**m[3] for m in M4] for q in sorted(Ag(g))]
    return fmpz_mat(M).rank() == fmpz_mat(M + [RH]).rank()


R3 = sorted({ray(p) for p in product(range(-3, 4), repeat=4) if any(p)})
bad = [g for g in R3 if lemma_solvable(g)]
check(f'e. lemma 3 directly: no solution of the 35 quartic equations on A_g for {len(R3)} integer rays', not bad, bad[:5])
sp = [(x, y, y, y) for x in range(-12, 13) for y in (1, 5)] + [(x, y, 0, 0) for x in range(1, 13) for y in range(1, 13)] + [(12, 5, 5, 12), (5, 12, 12, 5)]
bad = [g for g in sp if lemma_solvable(g)]
check(f'e. the same for {len(sp)} special rays (three equal coordinates, two zero coordinates)', not bad, bad[:5])
# control: with one extra coset the lemma is false (earlier note, remark on g, i g, j g, k g at 2+i+j+k) -- checked on the sextic level
H = [haar192(m) for m in MONO6]


def law(labels):
    M = [[q[0]**m[0]*q[1]**m[1]*q[2]**m[2]*q[3]**m[3] for m in MONO6] for q in sorted({ray(mul(x, conj(y))) for x in labels for y in labels})]
    return fmpz_mat(M).rank() == fmpz_mat(M + [H]).rank()


g = (2, 1, 1, 1)
check('control: U + {g, ig, jg, kg} at g = 2+i+j+k has a law, U + {g, ig} has none', law(U + [g] + [mul(x, g) for x in (I, J, K)]) and not law(U + [g, mul(I, g)]))
print('RESULT:', 'as stated' if ok else 'FAILED')
sys.exit(0 if ok else 1)
