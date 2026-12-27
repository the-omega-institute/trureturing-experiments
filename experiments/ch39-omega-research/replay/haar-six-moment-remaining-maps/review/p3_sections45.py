"""Second reading, parts A3, A4, A5: identity (4.1), its zero set, and section 5 of the note, all multiplied out here.
Pure Python integers (q195.py)."""
import sys
from fractions import Fraction
from itertools import permutations, product
from q195 import *

ok = True


def check(label, cond, extra=''):
    global ok
    ok &= bool(cond)
    print('ok  ' if cond else 'FAIL', label, extra, flush=True)


# ---------------------------------------------------------------- identity (4.1)
RF = rot_forms()                      # |q|^2 R_q, quadratic forms
S1, S2 = S1S2()
N2, N4 = ppow(NPOLY, 2), ppow(NPOLY, 4)
R4 = {}
for i in range(3):
    for j in range(3):
        R4 = padd(R4, ppow(RF[i][j], 4))
check('16 (S1 + 3 S2) = N^4 (3 - sum R_ij^4), as polynomials of degree 8', pscale(padd(S1, S2, 3), 16) == padd(pscale(N4, 3), R4, -1))
check('control: S1 + 2 S2 does not satisfy it', pscale(padd(S1, S2, 2), 16) != padd(pscale(N4, 3), R4, -1))
good = True
for i in range(3):
    r = {}
    for j in range(3):
        r = padd(r, ppow(RF[i][j], 2))
    good &= r == N2
check('every row of R_g has square sum 1 (as N^2)', good)
# R_ij determinant = N^3
det = {}
for p in permutations(range(3)):
    s = 1
    for a in range(3):
        for b in range(a + 1, 3):
            if p[a] > p[b]:
                s = -s
    det = padd(det, pmul(pmul(RF[0][p[0]], RF[1][p[1]]), RF[2][p[2]]), s)
check('det (N R_g) = N^3', det == ppow(NPOLY, 3))

# zero set, all 81 sign/zero patterns are covered by the case analysis; here: small integer rays, exhaustively
def s1s2(g):
    a = b = 0
    for r in range(4):
        for t in range(r + 1, 4):
            u, w = [x for x in range(4) if x not in (r, t)]
            a += (g[r]*g[t]*(g[r]**2 - g[t]**2))**2
            b += (g[r]*g[t]*(g[u]**2 - g[w]**2))**2
    return a, b


zero = {ray(g) for g in product(range(-6, 7), repeat=4) if any(g) and sum(s1s2(g)) == 0}
check('integer rays with |coord| <= 6 and S1 + 3 S2 = 0 are the 24 octahedral rays', zero == Oset, len(zero))
# zeros of S1 alone / S2 alone, to see that both sums are needed for the statement of the note
z1 = {ray(g) for g in product(range(-2, 3), repeat=4) if any(g) and s1s2(g)[0] == 0}
z2 = {ray(g) for g in product(range(-2, 3), repeat=4) if any(g) and s1s2(g)[1] == 0}
print('     information, |coord| <= 2: S1 = 0 on', len(z1), 'rays, S2 = 0 on', len(z2), 'rays, both on', len(z1 & z2))
check('the case of exactly three non-zero coordinates: S2 > 0 there', all(s1s2(g)[1] > 0 for g in product(range(-3, 4), repeat=4) if sum(1 for x in g if x) == 3))

# R_g is a signed permutation matrix exactly on the 24 rays (integer rays up to 4)
def rot_num(q):
    n = norm(q)
    M = [[0]*3 for _ in range(3)]
    for col, e in enumerate((I, J, K)):
        im = mul(mul(q, e), conj(q))
        for row in range(3):
            M[row][col] = Fraction(im[row + 1], n)
    return M


def is_sp(M):
    return all(x in (0, 1, -1) for r in M for x in r)


sp = {ray(g) for g in product(range(-4, 5), repeat=4) if any(g) and is_sp(rot_num(g))}
check('R_g is a signed permutation matrix for the 24 rays and no other ray with |coord| <= 4', sp == Oset, len(sp))

# ---------------------------------------------------------------- section 5
def mean192(F):
    return sum(c*haar192(m) for m, c in F.items())


N3 = ppow(NPOLY, 3)
perm = {}
sgnmean = {}
for p in permutations(range(3)):
    t = pmul(pmul(RF[0][p[0]], RF[1][p[1]]), RF[2][p[2]])
    perm = padd(perm, t)
    s = 1
    for a in range(3):
        for b in range(a + 1, 3):
            if p[a] > p[b]:
                s = -s
    sgnmean[p] = (s, Fraction(mean192(t), 192))
check('mean of R_0p0 R_1p1 R_2p2 = sgn p / 6 for the six p', all(m == Fraction(s, 6) for s, m in sgnmean.values()))
f = padd(N3, perm, -1)
E = []
for i in range(3):
    j, k = (i + 1) % 3, (i + 2) % 3
    E.append(pmul(pmul(RF[i][i], RF[j][k]), RF[k][j]))
FI = []
for i in range(3):
    j, k = (i + 1) % 3, (i + 2) % 3
    FI.append(padd(padd(f, E[j], 2), E[k], 2))
six = lambda F: all(sum(m) == 6 for m in F) and F
check('f and f_0, f_1, f_2 are sextic forms', all(six(F) for F in [f] + FI))
check('means: f 1, e_j -1/6, f_i 1/3', Fraction(mean192(f), 192) == 1 and all(Fraction(mean192(e), 192) == Fraction(-1, 6) for e in E) and all(Fraction(mean192(F), 192) == Fraction(1, 3) for F in FI))


def ev(F, q):
    return sum(c*q[0]**m[0]*q[1]**m[1]*q[2]**m[2]*q[3]**m[3] for m, c in F.items())


def coset(g):
    return frozenset(ray(mul(g, w)) for w in V)


Wc = [coset((1, 1, 0, 0)), coset((1, 0, 1, 0)), coset((1, 0, 0, 1))]
check('f = 0 on T and f > 0 on W', all(ev(f, t) == 0 for t in Tset) and all(ev(f, w) > 0 for w in Wset))
good = True
for i in range(3):
    for q in Oset:
        z = ev(FI[i], q) == 0
        good &= z == (q in Tset or any(q in Wc[j] for j in range(3) if j != i))
check('f_i vanishes on T and on W_j, W_k, and not on W_i', good)
check('e_j on W_j is -1, on the other cosets and on T it is 0', all((Fraction(ev(E[j], q), norm(q)**3) == (-1 if q in Wc[j] else 0)) for j in range(3) for q in Oset))
check('each W_i is stable under conjugation', all({ray(conj(q)) for q in c} == set(c) for c in Wc))
good = True
for i in range(3):
    for g in Wc[i]:
        gU = {ray(mul(g, u)) for u in U}
        good &= gU == set(Wset) - set(Wc[i])
check('g U = W minus gV for g in W', good)
check('U conj(U) = T', {ray(mul(x, conj(y))) for x in U for y in U} == Tset)

# all 96 maps, all 24 rays: address set, the claimed reason, and the exact 84 equations for the equal-weight law
cnt = {'T': 0, 'same coset': 0, 'different cosets': 0}
good = True
pairs = set()
for o, v in ALLMAPS:
    for g in Oset:
        h = ray(mul(mul(mul(o, g), conj(o)), v))
        L = U + [g, h]
        A = {ray(mul(x, conj(y))) for x in L for y in L}
        if g in Tset:
            cnt['T'] += 1
            good &= h in Tset and A <= Tset
        else:
            i = next(i for i in range(3) if g in Wc[i])
            j = next(j for j in range(3) if h in Wc[j])
            if i == j:
                cnt['same coset'] += 1
                good &= A == Tset | (Wset - Wc[i]) and all(ev(FI[i], q) == 0 for q in A)
            else:
                cnt['different cosets'] += 1
                good &= A == Oset
                pairs.add(frozenset((g, h)))
check('address sets of the cases (i), (ii), (iii) for all 96 maps and 24 rays', good, cnt)
check('equal weights 1/24 on the 24 rays satisfy the 84 equations', all(sum(Fraction(q[0]**m[0]*q[1]**m[1]*q[2]**m[2]*q[3]**m[3], norm(q)**3) for q in Oset)/24 == Fraction(haar192(m), 192) for m in MONO6))
check('number of pairs {g, h} in case (iii) over all maps', len(pairs) == 48, len(pairs))
# one explicit law, checked on labels: weight of a ray shared equally among the ordered label pairs on it
g, h = (1, 1, 0, 0), (1, 0, 1, 0)
L = U + [g, h]
cntq = {}
for x in L:
    for y in L:
        q = ray(mul(x, conj(y)))
        cntq[q] = cntq.get(q, 0) + 1
p = {(x, y): Fraction(1, 24*cntq[ray(mul(x, conj(y)))]) for x in L for y in L}
good = sum(p.values()) == 1 and min(p.values()) > 0 and all(p[x, y] == p[y, x] for x in L for y in L)
for m in MONO6:
    s = 0
    for (x, y), w in p.items():
        q = mul(x, conj(y))
        s += w*Fraction(q[0]**m[0]*q[1]**m[1]*q[2]**m[2]*q[3]**m[3], norm(q)**3)
    good &= s == Fraction(haar192(m), 192)
check('the induced law on the ten labels (g, h) = (1+i, 1+j) is positive, symmetric, total 1 and exact', good)
print('RESULT:', 'as stated' if ok else 'FAILED')
sys.exit(0 if ok else 1)
