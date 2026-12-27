"""Second reading, part D: exact checks for theorem 3 of the review (no law at all when the condition of theorem 1 fails; no
nonnegative law at all in the family; both for real labels with s_1 s_2 s_3 != 0).
The proof itself is written out in the review; this program checks every displayed value and both conclusions.
R = rotation matrix of the ray (columns = images of i, j, k), entries R[a][b], a, b = 1, 2, 3 in the text.
Forms (polynomials of degree <= 3 in R, hence spans of D^0..D^3; Haar mean zero):
  F0  = R11 (R22^2 + R33^2 - R23^2 - R32^2) - 2 (R22 R33 + R23 R32)
  F2  = R21 R22 R23,   F3 = R31 R32 R33,   and their transposes F2t, F3t
  G   = R11 (R23 + R32),  GA = R23 R32 (R22 - R33),  GB = R23 R32 (R23 + R32)
Trigonometric degree in each angle is at most 3, so checks at >= 7 angles in each variable separately prove the identities.
Last line: RESULT: as stated / RESULT: FAILED"""
import sys, random
from fractions import Fraction as Fr
from itertools import permutations, product, combinations
from base import *
from harm import rot, Dmat
from closed_form import W, om, qs, cross, coset_weights
from a_existence_core import law_on_rays
ok = True
def check(name, c, info=''):
    global ok; ok &= bool(c); print(('[ok]     ' if c else '[FAILED] ') + name + ('   ' + str(info) if info != '' else ''), flush=True)
random.seed(196)
Q4 = lambda g: (g[0], g[1], 0, 0)
cs = lambda g: (Fr(g[0]**2 - g[1]**2, g[0]**2 + g[1]**2), Fr(2*g[0]*g[1], g[0]**2 + g[1]**2))        # cos phi, sin phi
def forms(q):
    R = rot(q); r = lambda a, b: R[a-1][b-1]
    F0 = r(1,1)*(r(2,2)**2 + r(3,3)**2 - r(2,3)**2 - r(3,2)**2) - 2*(r(2,2)*r(3,3) + r(2,3)*r(3,2))
    F2 = r(2,1)*r(2,2)*r(2,3); F3 = r(3,1)*r(3,2)*r(3,3); F2t = r(1,2)*r(2,2)*r(3,2); F3t = r(1,3)*r(2,3)*r(3,3)
    G = r(1,1)*(r(2,3) + r(3,2)); GA = r(2,3)*r(3,2)*(r(2,2) - r(3,3)); GB = r(2,3)*r(3,2)*(r(2,3) + r(3,2))
    P = r(2,2)*r(3,3) + r(2,3)*r(3,2)
    return dict(F0=F0, F2=F2, F3=F3, F2t=F2t, F3t=F3t, G=G, GA=GA, GB=GB, R11=r(1,1), P=P)
# --- Haar means: integrate with the exact cubature of example 1 (checked against the 84 moments in a_existence.py)
mu = law_on_rays([(12, 5), (4, 3), (4, -3)], (0, 1, 2)); tot = {}
for r_, w in mu.items():
    for k, v in forms(r_).items(): tot[k] = tot.get(k, Fr(0)) + w * v
check('Haar mean of every form is 0 (exact cubature)', all(v == 0 for v in tot.values()))
ANG = [(2, 1), (3, 1), (1, 2), (3, 2), (4, 1), (1, 3), (5, 2), (2, -1), (3, -2)]
# --- values on coset rays
g0 = True; g1 = True; g2 = True
for g in ANG + [(1, 0)]:
    c, s = cs(g)
    for m in range(3):
        for k in KLEIN:
            a = qmul(qmul(Q4(g), HP[m]), k); fa = forms(a); fb = forms(qbar(a))
            for f in (fa, fb): g0 &= all(f[x] == 0 for x in ('F0', 'F2', 'F3', 'F2t', 'F3t'))
            for f in (fa, fb):
                if m != 0: g1 &= f['R11'] == f['P'] == f['G'] == f['GA'] == f['GB'] == 0
    for k, sg in ((ONE, 0), (I, 0), (J, 1), (K_, -1)):
        f = forms(qmul(Q4(g), k))
        g2 &= f['G'] == -2*sg*s and f['GA'] == 2*sg*s*s*c and f['GB'] == 2*sg*s**3
        eta = 1 if k in (ONE, I) else -1
        g2 &= f['R11'] == eta and f['P'] == eta*(c*c - s*s)
check('F0, F2, F3 and transposes vanish on every ray g h^m k and its inverse (nine angles and g = 1)', g0)
check('R11, P, G, GA, GB vanish on g h^m k and inverses for m = 1, 2', g1)
check('values on g k: G = -2 e sin, GA = 2 e sin^2 cos, GB = 2 e sin^3 (e = 0,0,1,-1 on 1,i,j,k); R11 = eta, P = eta cos 2phi', g2)
# --- values on the new-new rays c = g h g'^{-1}
g3 = True
for g in ANG:
    for gg in ANG:
        c, s = cs(g); cc, ss = cs(gg); s2 = 2*s*c; ss2 = 2*ss*cc
        a = qmul(qmul(Q4(g), H), qbar(Q4(gg))); f = forms(a); fi = forms(qbar(a))
        sp = s*cc + c*ss; cp = c*cc - s*ss
        g3 &= f['F0'] == fi['F0'] == s2*ss2 and f['R11'] == 0 == f['G'] and f['P'] == -s2*ss2/2
        g3 &= f['F2'] == s2*ss2*s/4 and f['F3'] == s2*ss2*c/4 and f['F2t'] == s2*ss2*cc/4 and f['F3t'] == -s2*ss2*ss/4
        g3 &= fi['F2'] == f['F2t'] and fi['F3'] == f['F3t']
        g3 &= f['GA'] == fi['GA'] == s2*ss2*sp/4 and f['GB'] == fi['GB'] == -s2*ss2*cp/4
check("values on c = g h g'^-1: F0 = s s', F2 = s s' sin/4, F3 = s s' cos/4, F2t = s s' cos'/4, F3t = -s s' sin'/4, GA = s s' sin(phi+phi')/4, GB = -s s' cos(phi+phi')/4", g3)
g4 = True
for g in ANG:                                                         # rays in the circle of rotations about i
    f = forms(Q4(g)); c, s = cs(g)
    g4 &= all(f[x] == 0 for x in ('F0', 'F2', 'F3', 'F2t', 'F3t', 'G', 'GA', 'GB')) and f['R11'] == 1 and f['P'] == c*c - s*s
check('values on rotations about i: all forms vanish, R11 = 1, P = cos 2phi', g4)
# --- conclusion for the new-new rays: exact kernel of the symmetric homogeneous problem
Pm = (1 << 61) - 1
def int_row(r):
    from math import lcm
    d = 1
    for x in r: d = lcm(d, x.denominator)
    return [int(x * d) for x in r]
def sym_columns(labels):
    """columns v(r) + v(r^-1) for the inverse pairs of address rays; tags"""
    A = address_rays(labels); done = set(); out = []
    for r_ in A:
        if r_ in done: continue
        ri = ray(qbar(r_)); done |= {r_, ri}
        out.append((r_, [x + y for x, y in zip(moment_vector(r_), moment_vector(ri))]))
    return out
def rk(cols): return rank_mod([int_row(c) for c in cols], Pm)
def lab(g, e): return ray(qmul(Q4(g), HP[e]))
def analyse(gs, es):
    """returns (law exists, law exists without the new-new rays with e_x != e_x', these rays independent of all others mod the rest)"""
    labels = list(OLD) + [lab(g, e) for g, e in zip(gs, es)]
    cols = sym_columns(labels); z = set()
    for x, y in permutations(range(3), 2):
        if es[x] != es[y]: z.add(address(labels[8 + x], labels[8 + y]))
    A = [c for r_, c in cols if r_ not in z and ray(qbar(r_)) not in z]; Z = [c for r_, c in cols if r_ in z or ray(qbar(r_)) in z]
    ra = rk(A); raz = rk(A + Z); rb = rk(A + [HAAR]); rall = rk(A + Z + [HAAR])
    return raz == rall, ra == rb, raz == ra + len(Z), rall == raz + 1 - (raz == rall)
POOL = [(2, 1), (1, 2), (3, 1), (-1, 3), (4, 3), (3, -4), (12, 5), (5, 2), (2, -1), (-3, 4), (3, 2), (5, -1)]
def modpi(g, h): return g[0]*h[1] - g[1]*h[0] == 0 or g[0]*h[0] + g[1]*h[1] == 0
rotq = lambda g: (g[0] - g[1], g[0] + g[1])                              # g times (1 + i): angle + 90 degrees
sets = []
for _ in range(120):
    gs = [random.choice(POOL) for _ in range(3)]; sets.append((gs, tuple(random.randint(0, 2) for _ in range(3))))
for g in ((2, 1), (3, 1), (4, 3), (5, 2)):                               # special: angles t, t - 90, t + 90 (two equal mod pi), all e
    trip = [g, tuple(qmul(Q4(g), (1, -1, 0, 0))[:2]), rotq(g)]
    for es in permutations(range(3)): sets.append((trip, es))
for g, gg in (((2, 1), (3, 1)), ((4, 3), (12, 5)), ((5, 2), (2, -1))):    # special: third rotation = g g'^-1, products
    third = qmul(Q4(g), qbar(Q4(gg)))[:2]
    for es in product(range(3), repeat=3): sets.append(([g, gg, third], es))
law_ok = True; zero_ok = True; same_ok = True; nl = 0
for gs, es in sets:
    s = [qs(g)[1] for g in gs]
    if 0 in s: continue
    pred = len(set(es)) == 3 and not (modpi(gs[0], gs[1]) or modpi(gs[0], gs[2]) or modpi(gs[1], gs[2]))
    a, b, c, d = analyse(gs, es); nl += a
    law_ok &= (a == pred); same_ok &= (a == b); zero_ok &= c
check('theorem 3(a): a law (signed, any ray weights) exists iff e and the angles mod pi are pairwise different; %d sets including special angles, %d with a law' % (len(sets), nl), law_ok)
check('in symmetric relations and laws the new-new rays with e_x != e_x\' carry weight 0 (exact ranks mod 2^61-1)', zero_ok and same_ok)
# --- the linear algebra at the end of the lemma, exactly on many triples of Gaussian-rational points of the unit circle
def cz(g): c, s = cs(g); return (c, s)
def rank3(rows):
    rows = [list(r) for r in rows]; k = 0
    for col in range(3):
        p = next((i for i in range(k, len(rows)) if rows[i][col] != 0), None)
        if p is None: continue
        rows[k], rows[p] = rows[p], rows[k]
        rows = [r if i == k else [x - r[col]/rows[k][col]*y for x, y in zip(r, rows[k])] for i, r in enumerate(rows)]; k += 1
    return k
PO = sorted({cz((a, b)) for a in range(-6, 7) for b in range(-6, 7) if (a, b) != (0, 0)})
bad = []; ntri = 0; deg = 0; degenerate = []
BACK = {}
for a in range(-6, 7):
    for b in range(-6, 7):
        if (a, b) != (0, 0): BACK.setdefault(cz((a, b)), (a, b))                             # a rotation with this z
dot = lambda a, b: a[0]*b[0] + a[1]*b[1]
pt = lambda a, b: (a[0] - b[1], a[1] + b[0])                                               # a + i b
for z1, z2, z3 in product(PO, repeat=3):
    if len({z1, z2, z3}) < 3: continue
    ntri += 1
    # unknowns lambda12, lambda23, lambda13 ; z_x + i z_x' for (x,x') = (2,1), (3,2), (1,3)
    p12, p23, p13 = pt(z2, z1), pt(z3, z2), pt(z1, z3)
    if (p23[0] - p12[0]) * (p13[1] - p12[1]) != (p23[1] - p12[1]) * (p13[0] - p12[0]): continue      # (E1), (E2) already have rank 3
    deg += 1; degenerate.append((z1, z2, z3))
    M = [[1, 1, 1], [p12[0], p23[0], p13[0]], [p12[1], p23[1], p13[1]], [dot(z1, z3), 1, dot(z1, z2)]]
    if rank3(M) < 3: bad.append((z1, z2, z3))
check('the four real equations force lambda = 0 except at z2 = -i z1, z3 = i z1 (all %d ordered triples of %d rational points; %d exceptions, all of that form)' % (ntri, len(PO), len(bad)), len(bad) > 0 and all(b == (a[1], -a[0]) and c == (-a[1], a[0]) for a, b, c in bad))
# --- the delicate places: full rank test of the label sets where (E1), (E2) are dependent
dl = dz = True; nd = npos = 0
for t in degenerate:
    gs = [BACK[z] for z in t]
    if 0 in [qs(g)[1] for g in gs]: continue
    pred = not (modpi(gs[0], gs[1]) or modpi(gs[0], gs[2]) or modpi(gs[1], gs[2]))
    a, b, c, d = analyse(gs, (0, 1, 2)); nd += 1; npos += pred; dl &= (a == pred and a == b); dz &= c
check('at the %d of these triples with s_1 s_2 s_3 != 0, e = (0,1,2), where (E1), (E2) are dependent (%d with angles different mod pi): full rank test agrees, new-new rays carry 0' % (nd, npos), dl and dz and npos > 0)
# --- controls that must fail
nz = 0
for g in ANG:
    for k in KLEIN:
        f = forms(qmul(Q4(g), k)); nz += (f['F0'] + 1*f['P'] != 0)                          # -1 instead of -2 in F0
check('control: with coefficient -1 instead of -2 the form F0 does not vanish on the coset rays', nz > 0, '%d of %d values not 0' % (nz, 4 * len(ANG)))
check('control: (E1), (E2) alone do not suffice, there are triples with a nonzero solution; (E3) is needed', deg > 0, '%d of %d ordered triples' % (deg, len(PO) * (len(PO) - 1) * (len(PO) - 2)))
print('RESULT:', 'as stated' if ok else 'FAILED'); sys.exit(0 if ok else 1)
