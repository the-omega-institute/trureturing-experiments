"""The second proof of proposition 3 in the archived note (certificates (10.8) and identity (10.9)), expanded in full with the second reader's own library.
Input: cert_I.json, cert_II.json, cert_gV.json in ../../haar-six-moment-fifteen-maps/.  Every line is an identity in a, b, c, d over Z (no sampling)."""
import json, os
from q190 import *
R = Report(); HERE = os.path.dirname(os.path.abspath(__file__)); M = [[lift(x) for x in r] for r in Mmat(G)]; N = NN
def load(t):
    d = json.load(open(os.path.join(HERE, '..', '..', 'haar-six-moment-fifteen-maps', 'cert_%s.json' % t))); return d['K'], {tuple(e['m']): CTX.from_dict({tuple(int(x) for x in t[1:]): int(t[0]) for t in e['terms']}) for e in d['phi']}
def perm3(X): return sum((X[0][p]*X[1][q]*X[2][r] for p, q, r in itertools.permutations(range(3))), PZ if not isinstance(X[0][0], int) else 0)
def F(phi, q):
    q = [lift(x) for x in q]; pw = [[PO] for _ in q]
    for i, x in enumerate(q):
        for _ in range(6): pw[i].append(pw[i][-1]*x)
    s = PZ
    for m, e in phi.items():
        t = e
        for i in range(4): t = t*pw[i][m[i]]
        s = s + t
    return s
det = perm3([[lift(M[i][j]) for j in range(3)] for i in range(3)])
def haar_of(phi):
    """32-fold common denominator is avoided by Fractions: sum Phi_m * mean(q^m)"""
    ms = {m: haar_mono(m) for m in phi}; L = 1
    for v in ms.values(): L = L*v.denominator//math.gcd(L, v.denominator)
    s = PZ
    for m, e in phi.items(): s = s + e*int(ms[m]*L)
    return s, L
MAPS = {'h = i g i^-1': ('I', lambda g: mul(mul(I, g), conj(I))), 'h = i g': ('I', lambda g: mul(I, g)), 'h = i g k': ('II', lambda g: mul(mul(I, g), K)), 'h = g i': ('gV', lambda g: mul(g, I))}
CE = {t: load(t) for t in ('I', 'II', 'gV')}
for nm, (t, f) in MAPS.items():
    K_, phi = CE[t]; lab = [tuple(PO*x for x in c) for c in U] + [G, tuple(lift(x) for x in f(G))]; bad = 0; seen = {}
    for x in lab:
        for y in lab:
            q = tuple(lift(z) for z in mul(x, conj(y))); key = tuple(str(z) for z in q)
            if key not in seen: seen[key] = F(phi, q) == 0
            bad += not seen[key]
    R('%s, certificate %s: F_g vanishes identically in g at all 100 addresses (%d different)' % (nm, t, len(seen)), bad == 0)
for t, (K_, phi) in CE.items():
    s, L = haar_of(phi); T0 = N**(K_ - 3)*(N**3 - det); m0 = next(iter(pdict(T0))); C = Fraction(pdict(s).get(m0, 0), pdict(T0)[m0]*L)
    R('certificate %s: mean of F_g = C N^%d (N^3 - perm(N R_g)) with C = %s > 0; Phi_m homogeneous of degree %d' % (t, K_ - 3, C, 2*K_), C > 0 and s*C.denominator == T0*(C.numerator*L) and all({sum(m) for m in pdict(e)} == {2*K_} for e in phi.values()))
# (10.9): Theta = prod_k sum_l R_lk x_l ; coefficient of x_i x_j^2 and x_i^3
def coef(i, j):
    """coefficient of x_i x_j^2 in Theta (i != j) or of x_i^3 (i = j), entries of N R"""
    if i == j: return M[i][0]*M[i][1]*M[i][2]
    return sum((M[i][k]*M[j][(k + 1) % 3]*M[j][(k + 2) % 3] for k in range(3)), PZ)
A = [coef(i, UP1[i]) - coef(i, UP2[i]) for i in range(3)]
R('(10.9): N^6 - perm(N R)^2 = 15 sum (M_i0 M_i1 M_i2)^2 + sum A_i^2', N**6 - det*det == 15*sum((coef(i, i)**2 for i in range(3)), PZ) + sum((x*x for x in A), PZ))
R('     Theta is harmonic: 3 [x_i^3] + [x_i x_j^2] + [x_i x_k^2] = 0', all(3*coef(i, i) + coef(i, UP1[i]) + coef(i, UP2[i]) == 0 for i in range(3)))
SP = [(p, s) for p in itertools.permutations(range(3)) for s in itertools.product((1, -1), repeat=3) if math.prod(s) == 1 and sum(1 for i in range(3) for j in range(i) if p[j] > p[i]) % 2 == 0]
H = {canon(x) for x in U + V}; mats = {tuple(map(tuple, Rint(q))) for q in H}; want = {tuple(tuple(s[i]*int(p[i] == j) for j in range(3)) for i in range(3)) for p, s in SP}
R('     signed permutation matrices with sign product 1 and determinant 1: 12, exactly the matrices of the twelve Hurwitz rays', len(want) == 12 and mats == want)
R('     at a Hurwitz ray: perm(N R) = N^3; addresses of Hurwitz labels are Hurwitz rays', all(perm3(Mmat(q)) == norm(q)**3 for q in H) and all(canon(mul(x, conj(y))) in H for x in H for y in H))
s = sum((Fraction(v)*haar_mono(m) for m, v in pdict(det).items()), Fraction(0)); R('     mean of perm(N R_q) over the sphere is 0, so |q|^6 - perm has mean 1', s == 0)
# the fifteen maps
OCT = [canon(x) for x in itertools.product((-1, 0, 1), repeat=4) if any(x) and sum(map(abs, x)) in (1, 2, 4)]; OCT = sorted(set(OCT)); cv = lambda o, v: canon(mul(mul(o, v), conj(o)))
left = {(canon(x), canon(y)) for x in V for y in V} - {(ONE, ONE)}; orb = []
while left:
    x = next(iter(left)); o = {(cv(q, x[0]), cv(q, x[1])) for q in OCT}; orb.append(o); left -= o
reps = [(I, conj(I)), (I, ONE), (I, K), (ONE, I)]
R('the fifteen maps form four orbits (sizes %s) under conjugation by the 24 octahedral rays, one representative above in each' % sorted(map(len, orb)), len(OCT) == 24 and len(orb) == 4 and sorted(sum(((canon(x), canon(y)) in o) for x, y in reps) for o in orb) == [1, 1, 1, 1] and all(any((canon(x), canon(y)) in o for o in orb) for x, y in reps))
# controls
K_, phi = CE['gV']; ph2 = dict(phi); m1 = next(iter(ph2)); ph2[m1] = ph2[m1] + CTX.from_dict({(6, 0, 0, 0): 1}); lab = [tuple(PO*x for x in c) for c in U] + [G, tuple(lift(x) for x in mul(G, I))]
R('control: one coefficient changed is refused', any(F(ph2, tuple(lift(z) for z in mul(x, conj(y)))) != 0 for x in lab for y in lab))
lab = [tuple(PO*x for x in c) for c in U] + [G, tuple(lift(x) for x in sigma(G))]; R('control: none of the three certificates works for h = sigma(g)', all(any(F(ph, tuple(lift(z) for z in mul(x, conj(y)))) != 0 for x in lab for y in lab) for _, ph in CE.values()))
R.end()
