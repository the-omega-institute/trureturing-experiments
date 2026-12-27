"""Second reading, part B: exact checks of the steps of sections 2 to 7 of the note, with an own implementation of D^l.
Angles: a trigonometric polynomial of degree <= 3 in phi that vanishes at 7 different angles is zero, so an identity of
degree <= 3 in phi that holds at the 9 rational rotations used below holds for every rotation about the i axis.
Last line: RESULT: as stated / RESULT: FAILED"""
import sys, random
from itertools import permutations, product
from fractions import Fraction as Fr
from base import *
from harm import *
from closed_form import W, OM, om, qs, cross, coset_weights, ISQRT3
ok = True
def check(name, c, info=''):
    global ok; ok &= bool(c); print(('[ok]     ' if c else '[FAILED] ') + name + ('   ' + str(info) if info != '' else ''), flush=True)
random.seed(20261227)
ANG = [(2, 1), (3, 1), (1, 2), (3, 2), (4, 1), (1, 3), (5, 2), (2, -1), (3, -2)]       # integer (a, b), not only rational unit
phis = {(Fr(a*a - b*b, a*a + b*b), Fr(2*a*b, a*a + b*b)) for a, b in ANG}
check('nine different angles', len(phis) == 9)
cosphi = lambda g: Fr(g[0]**2 - g[1]**2, g[0]**2 + g[1]**2); sinphi = lambda g: Fr(2*g[0]*g[1], g[0]**2 + g[1]**2)
Q4 = lambda g: (g[0], g[1], 0, 0)
# ---------------------------------------------------------------- section 2: lemma 0
check('basis harmonic, orthogonal', all(laplace(b) == {} for l in BASIS for b in BASIS[l]) and all(inner(BASIS[l][i], BASIS[l][j]) == 0 for l in BASIS for i in range(2*l+1) for j in range(i)))
pts = []
while len(pts) < 90:
    q = tuple(random.randint(-6, 6) for _ in range(4))
    if n2(q): pts.append(q)
rows = []
for q in pts:
    r = [Fr(1)]
    for l in (1, 2, 3):
        D = Dmat(l, q); r += [D[i][j] for i in range(2*l+1) for j in range(2*l+1)]
    rows.append(r)
def int_rows(rows):
    from math import lcm
    out = []
    for r in rows:
        d = 1
        for x in r: d = lcm(d, x.denominator)
        out.append([int(x * d) for x in r])
    return out
Pm = (1 << 61) - 1
rk1 = rank_mod(int_rows(rows), Pm)
rk2 = rank_mod(int_rows([rows[t] + moment_vector(pts[t]) for t in range(90)]), Pm)
check('lemma 0: 84 matrix elements (l = 0..3) have rank 84 on 90 points, and adding the 84 monomials keeps rank 84', len(rows[0]) == 84 and rk1 == 84 and rk2 == 84, (rk1, rk2))
# homomorphism and transpose convention
q1, q2 = (1, 2, -1, 3), (2, 0, 1, -1)
def mm(A, B): return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
check('D(q1 q2) = D(q1) D(q2), l = 1,2,3', all(Dmat(l, qmul(q1, q2)) == mm(Dmat(l, q1), Dmat(l, q2)) for l in (1, 2, 3)))
check('D(conj q) = transpose of D(q) for the invariant product', all(Dmat(l, qbar(q1))[i][j] * NORM[l][i] == Dmat(l, q1)[j][i] * NORM[l][j] for l in (1, 2, 3) for i in range(2*l+1) for j in range(2*l+1)))
# ---------------------------------------------------------------- section 3
check('norms: eps_1, eps_2, f equal; v, w equal', inner(E1, E1) / 3 == inner(E2, E2) == inner(F_, F_) == 4 and inner(V_, V_) == inner(WX, WX) == 1)
hq = H
check('rho(h): i -> j -> k -> i', rot(hq) == [[0, 0, 1], [1, 0, 0], [0, 1, 0]])
check('h normalises K; T = K u hK u h^2K; U = hK u h^2K', {ray(qmul(HP[a], k)) for a in range(3) for k in KLEIN} == set(address_rays(OLD)) and {ray(qmul(HP[a], k)) for a in (1, 2) for k in KLEIN} == set(OLD) and all({ray(qmul(HP[a], k)) for k in KLEIN} == {ray(qmul(k, HP[a])) for k in KLEIN} for a in range(3)))
# identification E = C, scaled by sqrt3: p E1 + q E2 -> p + s0 q (1 + 2 omega)/3
def toC(p, q, s0): return W(p) + ISQRT3 * (s0 * q / 3)
def imE(f, s0):
    """E part of a degree 2 harmonic polynomial as an element of Q(omega) (scale sqrt3), and its f coefficient, rest"""
    c = [inner(b, f) / n for b, n in zip(BASIS[2], NORM[2])]
    return toC(c[0], c[1], s0), c[2], c[3:]
s0 = None
for cand in (1, -1):
    if all(imE(act(rot(hq), f), cand)[0] == om(1) * imE(f, cand)[0] for f in (E1, E2)): s0 = cand
check('D^2(h) on E is multiplication by omega for one orientation', s0 is not None, 's0 = %s' % s0)
check('D^3(h) v = v', act(rot(hq), V_) == V_)
good = True; sig = set(); sigp = set()
for g in ANG:
    R = rot(Q4(g)); c, s = cosphi(g), sinphi(g); c2, s2 = c*c - s*s, 2*s*c
    good &= act(R, E1) == E1
    d = padd(act(R, E2), E2, -c2); good &= (d == pscal(F_, s2) or d == pscal(F_, -s2)); sig.add(1 if d == pscal(F_, s2) else -1)
    d = padd(act(R, V_), V_, -c2); good &= (d == pscal(WX, s2) or d == pscal(WX, -s2)); sigp.add(1 if d == pscal(WX, s2) else -1)
check('(3.1) at nine angles, hence for all; the signs are the same for all g', good and len(sig) == 1 and len(sigp) == 1, 'sigma = %s, sigma prime = %s' % (sig, sigp))
sigma, sigmap = sig.pop(), sigp.pop()
# the nine cells of the table.  sqrt3 scale: a zeta in E is stored as sqrt3*zeta... all maps are real linear, so the scale cancels
def avg_action(rays, l, f):
    out = {}
    for r in rays: out = padd(out, act(rot(r), f), Fr(1, len(rays)))
    return out
def cs(q): return [ray(qmul(q, k)) for k in KLEIN]
def im32(z): return z.im_over_half_sqrt3()                       # Im z = this * sqrt3/2
good = {'T': True, 'L': True, 'R': True}; zero1 = True; rest2 = True; rest3 = True
for j in range(3):
    C = cs(HP[j])
    for f in (E1, E2):
        z, cf, r = imE(avg_action(C, 2, f), s0); good['T'] &= (z == om(j) * imE(f, s0)[0] and cf == 0 and r == [0, 0])
    good['T'] &= avg_action(C, 3, V_) == V_ and all(avg_action(C, 3, b) == {} for b in BASIS[3][1:])
for g in ANG:
    q, s = qs(g); c2 = 1 - 2*q
    good['L'] &= (q == sinphi(g)**2 and s == 2*sinphi(g)*cosphi(g))
    for m in range(3):
        C = cs(qmul(Q4(g), HP[m])); Ci = [ray(qbar(r)) for r in C]
        # l = 1
        zero1 &= all(avg_action(S, 1, b) == {} for S in (C, Ci) for b in BASIS[1])
        for f in (E1, E2):
            ze = imE(f, s0)[0]
            z, cf, r = imE(avg_action(C, 2, f), s0)
            u = om(m) * ze
            # f coefficient: sign s Im(omega^m zeta); in the sqrt3 scale zeta_true = zeta*? : E1 = sqrt3 eps1 -> stored 1, true value sqrt3
            # so true = sqrt3 * stored and Im(true) = sqrt3 * (sqrt3/2) * coefficient = (3/2) * coefficient of omega
            good['L'] &= (z == u * (1 - q) + u.conj() * q and cf == sigma * s0 * s * Fr(3, 2) * im32(u) and r == [0, 0])
            z, cf, r = imE(avg_action(Ci, 2, f), s0)
            good['R'] &= (z == om(-m) * (ze * (1 - q) + ze.conj() * q) and cf == 0 and r == [0, 0])
        # f -> E under the inverse coset; f -> 0 under the coset; the other two basis vectors -> 0
        z, cf, r = imE(avg_action(Ci, 2, F_), s0)                  # true = sqrt3 * stored; claim true = sign s i omega^-m
        good['R'] &= (z == om(-m) * ISQRT3 * (sigma * s0 * s * Fr(1, 3)) and cf == 0 and r == [0, 0])
        rest2 &= all(avg_action(C, 2, b) == {} for b in BASIS[2][2:]) and all(avg_action(Ci, 2, b) == {} for b in BASIS[2][3:])
        # l = 3
        good['L'] &= avg_action(C, 3, V_) == padd(pscal(V_, c2), WX, sigmap * s)
        rest3 &= all(avg_action(C, 3, b) == {} for b in BASIS[3][1:])
        good['R'] &= avg_action(Ci, 3, V_) == pscal(V_, c2) and avg_action(Ci, 3, WX) == pscal(V_, sigmap * s)
        rest3 &= all(avg_action(Ci, 3, b) == {} for b in BASIS[3][2:])
check('table of section 3: cosets of T (all m)', good['T'])
check('table of section 3: left cosets g h^m K, nine angles, m = 0,1,2', good['L'])
check('table of section 3: inverse cosets, including f -> sign s i omega^-m', good['R'])
check('l = 1 coefficients of all coset measures vanish', zero1)
check('all other blocks vanish (E-perp to E-perp, directions other than f; l = 3 other than v, w)', rest2 and rest3)
# address description
good = True
for g in ANG:
    for e in range(3):
        y = qmul(Q4(g), HP[e])
        L = {address(y, u) for u in OLD}; Rr = {address(u, y) for u in OLD}
        good &= L == {r for m in range(3) if m != e for r in cs(qmul(Q4(g), HP[m]))} and Rr == {ray(qbar(r)) for r in L}
check('addresses with old labels: y conj(U) = union of g h^m K over m != e, and inverses', good)
# ---------------------------------------------------------------- section 4: the equation system against the 84 equations
def columns(gs, es):
    """moment vectors of the 15 uniform coset measures (order: 3 cosets of T; for x, m != e_x: left, inverse)"""
    out = []; tag = []
    def mv(rays):
        acc = [Fr(0)] * 84
        for r in rays:
            for t, v in enumerate(moment_vector(r)): acc[t] += v / 4
        return acc
    for j in range(3): out.append(mv(cs(HP[j]))); tag.append(('m', j))
    for x in range(3):
        for d in (1, 2):
            m = (es[x] + d) % 3; C = cs(qmul(Q4(gs[x]), HP[m]))
            out.append(mv(C)); tag.append(('b', x, m)); out.append(mv([ray(qbar(r)) for r in C])); tag.append(('c', x, m))
    return out, tag
def system_rows(gs, es, tag):
    """the equations of section 4 written as rational rows (coefficients of the 15 unknowns | right side)"""
    q, s = zip(*(qs(g) for g in gs)); rows = []
    def add(coef, rhs):                                        # coef: tag -> W or Fr; real and omega parts separately
        vals = [coef(t) for t in tag]
        if any(isinstance(v, W) for v in vals):
            vals = [v if isinstance(v, W) else W(v) for v in vals]
            rows.append([v.a for v in vals] + [Fr(rhs)]); rows.append([v.b for v in vals] + [Fr(0)])
        else: rows.append([Fr(v) for v in vals] + [Fr(rhs)])
    Z0 = W(0)
    add(lambda t: om(t[1]) if t[0] == 'm' else (om(t[2]) * (1 - q[t[1]]) if t[0] == 'b' else om(-t[2]) * (1 - q[t[1]])), 0)
    add(lambda t: Z0 if t[0] == 'm' else om(t[2]) * q[t[1]], 0)
    add(lambda t: om(t[2]) * s[t[1]] if t[0] == 'b' else Z0, 0)
    add(lambda t: om(t[2]) * s[t[1]] if t[0] == 'c' else Z0, 0)
    add(lambda t: 1 if t[0] == 'm' else 1 - 2*q[t[1]], 0)
    add(lambda t: s[t[1]] if t[0] == 'b' else 0, 0)
    add(lambda t: s[t[1]] if t[0] == 'c' else 0, 0)
    add(lambda t: 1, 1)
    return rows
def solvable(cols, rhs): return solve_exact(cols, rhs)
cases = []
for _ in range(14):
    while True:
        gs = [random.choice([(a, b) for a in range(-5, 6) for b in range(-5, 6) if a*b != 0 and a*a != b*b]) for _ in range(3)]
        break
    cases.append((gs, tuple(random.randint(0, 2) for _ in range(3))))
cases += [([(12, 5), (4, 3), (4, -3)], (0, 1, 2)), ([(4, 3), (4, 3), (12, 5)], (0, 1, 2)), ([(4, 3), (-3, 4), (12, 5)], (2, 0, 1)), ([(1, 1), (4, 3), (4, -3)], (0, 1, 2)), ([(1, 1), (1, -1), (2, 1)], (0, 1, 2))]
good = True
for gs, es in cases:
    cols, tag = columns(gs, es); sysr = system_rows(gs, es, tag)
    A = [[cols[j][i] for j in range(15)] + [HAAR[i]] for i in range(84)]
    # rows of the 84 equations carry the factor |q|^6 = 1 on the sphere; compare row spaces of the augmented systems
    ra = rank_mod(int_rows(A), Pm); rs = rank_mod(int_rows(sysr), Pm); rb = rank_mod(int_rows(A + sysr), Pm)
    good &= (ra == rs == rb)
check('the 84 equations and the block equations of section 4 have the same row space (15 unknowns and right side)', good, '%d label sets, any integers a, b' % len(cases))
# ---------------------------------------------------------------- section 5
good = True
for _ in range(200):
    gs = [random.choice([(a, b) for a in range(-7, 8) for b in range(-7, 8) if (a, b) != (0, 0)]) for _ in range(3)]
    q, s = zip(*(qs(g) for g in gs)); n = cross(q, s)
    sn = [sinphi(g) for g in gs]; co = [cosphi(g) for g in gs]
    good &= n[2] == 2 * sn[0] * sn[1] * (sn[0]*co[1] - co[0]*sn[1])
    good &= sum(s[x]*n[x] for x in range(3)) == 0 == sum(q[x]*n[x] for x in range(3))
    for es in permutations(range(3)):
        P = W(0); Q = W(0)
        for x in range(3): P = P + om(-es[x])*(s[x]*n[x]); Q = Q + om(-es[x])*(q[x]*n[x])
        sg = 1 if es in ((0, 1, 2), (1, 2, 0), (2, 0, 1)) else -1
        # Im = coefficient * sqrt3/2; claim Im = sg (3 sqrt3/2) n1 n2 n3
        good &= (P.conj() * Q).im_over_half_sqrt3() == sg * 3 * n[0]*n[1]*n[2]
        # section 7: Re(omega^{e_a} P) = (3/2) s_a n_a, and the same with q
        for a in range(3):
            good &= (om(es[a]) * P).re() == Fr(3, 2) * s[a] * n[a] and (om(es[a]) * Q).re() == Fr(3, 2) * q[a] * n[a]
check('(5.1), (5.2) with the sign rule, Re(omega^{e_a} P) = (3/2) s_a n_a: 200 random triples, six permutations', good)
# theorem 1, item 1 and 2: exact solvability of the coset-uniform system against the prediction, small angles including special ones
POOL = [(2, 1), (1, 2), (3, 1), (-1, 3), (4, 3), (3, -4), (12, 5), (5, 2), (2, -1), (-3, 4)]
def modpi(g, h): return g[0]*h[1] - g[1]*h[0] == 0 or g[0]*h[0] + g[1]*h[1] == 0
cnt = [0, 0]; good = True; uniq = True; neg = True; res = True
trip = [(random.sample(POOL, 3) if random.random() < .7 else [random.choice(POOL) for _ in range(3)], tuple(random.randint(0, 2) for _ in range(3)) if random.random() < .5 else random.choice(list(permutations(range(3))))) for _ in range(150)]
for gs, es in trip:
    cols, tag = columns(gs, es); sysr = system_rows(gs, es, tag)
    pred = len(set(es)) == 3 and not (modpi(gs[0], gs[1]) or modpi(gs[0], gs[2]) or modpi(gs[1], gs[2]))
    cons, rk, w, free = solve_exact([[r[j] for r in sysr] for j in range(15)], [r[15] for r in sysr])
    good &= (cons == pred); cnt[pred] += 1
    if pred:
        cf = coset_weights(gs, es)
        val = []
        for t in tag: val.append(cf['m'][t[1]] if t[0] == 'm' else cf['b'][t[1]][t[2]])
        res &= all(sum(r[j]*val[j] for j in range(15)) == r[15] for r in sysr) and all(sum(cols[j][i]*val[j] for j in range(15)) == HAAR[i] for i in range(84))
        # symmetric unknowns: 3 + 6; uniqueness = full column rank 9
        symc = [[r[j] for r in sysr] for j in range(3)] + [[r[j] + r[j+1] for r in sysr] for j in range(3, 15, 2)]
        c9, r9, w9, f9 = solve_exact(symc, [r[15] for r in sysr]); uniq &= (c9 and r9 == 9)
        neg &= any(v < 0 for x in range(3) for v in cf['b'][x].values())
check('theorem 1: coset-uniform law exists iff e pairwise different and angles pairwise different mod pi', good, '%d sets with, %d without the condition' % (cnt[1], cnt[0]))
check('closed form of section 6 solves the block system and the 84 equations exactly', res)
check('symmetric coset-uniform solution unique (rank 9)', uniq)
check('theorem 2 on these sets: some b_{x,m} is negative', neg)
# ---------------------------------------------------------------- section 6: labels
good = True
for g in ANG + [(12, 5), (4, 3), (21, 20)]:
    a, b = g
    good &= ray(qmul(Q4(g), HP[1])) == ray((a-b, a+b, a-b, a+b)) and ray(qmul(Q4(g), HP[2])) == ray((a+b, b-a, b-a, -(a+b)))
    good &= n2((a-b, a+b, a-b, a+b)) == n2((a+b, b-a, b-a, -(a+b))) == 4*(a*a + b*b)
check('section 6: rays of g h and g h^2, norm 4(a^2+b^2)', good)
from math import isqrt, gcd
prim = sorted((isqrt(a*a+b*b), a, b) for a in range(1, 101) for b in range(1, a) if isqrt(a*a+b*b)**2 == a*a+b*b and gcd(a, b) == 1 and a*a+b*b <= 100**2)
check('rational rotations: hypotenuse 5 gives two classes mod pi, the next is 13; 32 classes up to 100', [t[0] for t in prim[:2]] == [5, 13] and 2*len(prim) == 32, prim[:3])
print('RESULT:', 'as stated' if ok else 'FAILED'); sys.exit(0 if ok else 1)
