"""Second reader, p5: the finite-group slice (section 4 of the reviewed note), recomputed from scratch.

Icosahedral group: exact arithmetic in Z[phi], phi^2 = phi + 1; an element a + b phi is the integer pair (a, b) and acts on the
basis (1, phi) by the matrix [[a, b], [b, a + b]].  The rank over Q(sqrt5) of a matrix is half the rational rank of its
2x2 block expansion.  Unit quaternions of the binary icosahedral group are stored doubled, so all coordinates are in Z[phi].
"""
from itertools import product, combinations, combinations_with_replacement
from fractions import Fraction
import random
from flint import nmod_mat
from lawlib import *

R = Report('p5  finite rotation groups')

# ---------------------------------------------------------------- Z[phi]
zadd = lambda x, y: (x[0] + y[0], x[1] + y[1])
zneg = lambda x: (-x[0], -x[1])
zmul = lambda x, y: (x[0] * y[0] + x[1] * y[1], x[0] * y[1] + x[1] * y[0] + x[1] * y[1])
Z0, Z1, PHI = (0, 0), (1, 0), (0, 1)
def zsign(x):
    """sign of a + b phi, phi = (1 + sqrt5)/2 : of 2a + b + b sqrt5"""
    a, b = 2 * x[0] + x[1], x[1]
    if a == 0 and b == 0:
        return 0
    if a >= 0 and b >= 0:
        return 1
    if a <= 0 and b <= 0:
        return -1
    if a > 0:
        return 1 if a * a > 5 * b * b else -1
    return 1 if 5 * b * b > a * a else -1
def qmulz(p, q):
    r = [Z0] * 4
    for a in range(4):
        for b in range(4):
            k, s = TAB[a, b]
            t = zmul(p[a], q[b])
            r[k] = zadd(r[k], t if s > 0 else zneg(t))
    return tuple(r)
def half(q):
    assert all(x[0] % 2 == 0 and x[1] % 2 == 0 for x in q)
    return tuple((x[0] // 2, x[1] // 2) for x in q)
prod2 = lambda p, q: half(qmulz(p, q))                    # doubled representatives: (2x)(2y)/2 = 2xy
barz = lambda q: (q[0], zneg(q[1]), zneg(q[2]), zneg(q[3]))
def rayz(q):
    s = next(zsign(x) for x in q if x != Z0)
    return q if s > 0 else tuple(zneg(x) for x in q)
lift = lambda t: tuple((2 * x // (1 if nrm(t) == 1 else 2), 0) for x in t)      # doubled unit quaternion of a Hurwitz ray

R.head('the groups')
TZ = {rayz(lift(t)) for t in T}
gen = (PHI, (-1, 1), Z1, Z0)                                # doubled (phi + phi^-1 i + j)/2 , phi^-1 = phi - 1
I60 = set(TZ) | {rayz(gen)}
while True:
    new = {rayz(prod2(a, b)) for a in I60 for b in (list(TZ) + [rayz(gen)])} - I60
    if not new:
        break
    I60 |= new
    if len(I60) > 200:
        break
I60 = sorted(I60)
R.ok('T and (phi + phi^-1 i + j)/2 generate a group of 60 rotations', len(I60) == 60)
R.ok('it is closed under products and inverses and consists of unit quaternions',
     all(rayz(prod2(a, b)) in set(I60) for a in I60 for b in I60) and all(rayz(barz(a)) in set(I60) for a in I60)
     and all(half(qmulz(a, barz(a))) == ((2, 0), Z0, Z0, Z0) for a in I60))
O_rays = [ray(t) for t in O24]
R.ok('O: 24 rays closed under products', {ray(mul(a, b)) for a in O_rays for b in O_rays} == set(O_rays) and len(set(O_rays)) == 24)
R.ok('T: 12 rays closed under products, normal in O of index 2',
     {ray(mul(a, b)) for a in T for b in T} == set(map(ray, T)) and all({ray(mul(mul(o, t), bar(o))) for t in T} == set(map(ray, T)) for o in O24))
# conjugates of I by O: exactly two groups, exchanged by O minus T
def conj_by(o, S):
    # o integer of norm 1, 2 or 4; o q obar / |o|^2 with doubled q
    out = set()
    oz = tuple((x, 0) for x in o)
    n = nrm(o)
    for q in S:
        r = qmulz(qmulz(oz, q), barz(oz))
        assert all(x[0] % n == 0 and x[1] % n == 0 for x in r)
        out.add(rayz(tuple((x[0] // n, x[1] // n) for x in r)))
    return frozenset(out)
images = {o: conj_by(o, I60) for o in O24}
Iset = frozenset(I60)
R.ok('conjugation by T fixes I, conjugation by any element of O minus T gives one and the same second group I\'',
     all(images[t] == Iset for t in T) and len({images[o] for o in N2}) == 1 and images[N2[0]] != Iset)
R.ok('I and I\' both contain T, and I meets I\' exactly in T', TZ <= Iset and TZ <= images[N2[0]] and Iset & images[N2[0]] == TZ)

R.head('characters of spins 1, 2, 3')
def cheb(l, x2):
    """U_{2l}(x) from 2x = x2 in Z[phi]: U_{n+1} = 2x U_n - U_{n-1}"""
    a, b = Z1, x2
    if l == 0:
        return a
    for _ in range(2 * l - 1):
        a, b = b, zadd(zmul(x2, b), zneg(a))
    return b
def gram(real2):
    chi = [[cheb(l, x) for x in real2] for l in range(4)]
    g = [[Z0] * 4 for _ in range(4)]
    for a in range(4):
        for b in range(4):
            s = Z0
            for x, y in zip(chi[a], chi[b]):
                s = zadd(s, zmul(x, y))
            assert s[1] == 0 and s[0] % len(real2) == 0
            g[a][b] = s[0] // len(real2)
    return g
gI = gram([q[0] for q in I60])
gT = gram([q[0] for q in TZ])
# O has elements with 2 Re = sqrt2: handle by cos^2, U_{2l}(x) is a polynomial in 4x^2
def chi_even(l, y):                                        # y = 4 cos^2(theta/2), U_2 = y-1, U_4 = y^2-3y+1, U_6 = y^3-5y^2+6y-1
    return [1, y - 1, y * y - 3 * y + 1, y ** 3 - 5 * y * y + 6 * y - 1][l]
yO = [Fraction(4 * q[0] ** 2, nrm(q)) for q in O_rays]
gO = [[sum(chi_even(a, y) * chi_even(b, y) for y in yO) / 24 for b in range(4)] for a in range(4)]
yT = [Fraction(4 * q[0] ** 2, nrm(q)) for q in T]
R.ok('polynomial form of U_{2l} agrees with the recursion on T', gram([q[0] for q in TZ]) == [[sum(chi_even(a, y) * chi_even(b, y) for y in yT) / 12 for b in range(4)] for a in range(4)])
R.ok('T: inner products of spins 0..3', gT[0] == [1, 0, 0, 1], gT)
R.ok('T: the trivial representation occurs once in spin 3 and not in spins 1, 2', gT[0][1:] == [0, 0, 1])
R.ok('O: inner products of spins 0..3 are [[1,0,0,0],[0,1,0,1],[0,0,2,1],[0,1,1,3]]', gO == [[1, 0, 0, 0], [0, 1, 0, 1], [0, 0, 2, 1], [0, 1, 1, 3]])
R.note('O: spin 1 irreducible; spin 2 = two further irreducibles; spin 3 = spin 1 + one of those two + one new one:')
R.note('   four different nontrivial irreducibles in all, and O = S4 has 5 conjugacy classes, so every nontrivial one occurs')
R.ok('I: inner products of spins 0..3 are [[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,2]]', gI == [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 2]])
R.note('I: spins 1 and 2 irreducible, spin 3 = two further irreducibles: four different nontrivial ones, and I = A5 has 5 classes')
def nclasses(els, mulf, invf):
    left, k = set(els), 0
    while left:
        a = next(iter(left))
        left -= {mulf(mulf(g, a), invf(g)) for g in els}
        k += 1
    return k
R.ok('O has 5 conjugacy classes, I has 5, T has 4',
     (nclasses(O_rays, lambda a, b: ray(mul(a, b)), lambda a: ray(bar(a))), nclasses(I60, lambda a, b: rayz(prod2(a, b)), lambda a: rayz(barz(a))),
      nclasses([ray(t) for t in T], lambda a, b: ray(mul(a, b)), lambda a: ray(bar(a)))) == (5, 5, 4))

R.head('evaluation matrices')
colO = [column(a) for a in O_rays]
R.ok('O: the 84 x 24 matrix has rank 24 over Q', rank_int([[c[i] for c in colO] for i in range(84)]) == 24)
R.ok('O: weight 1/24 on every ray satisfies the 84 equations', all(sum(Fraction(c[i], nrm(a) ** 3) for c, a in zip(colO, O_rays)) / 24 == haar(m) for i, m in enumerate(SEXTIC)))
def zpow(x, k):
    r = Z1
    for _ in range(k):
        r = zmul(r, x)
    return r
def colz(q):
    P = [[zpow(x, k) for k in range(7)] for x in q]
    out = []
    for m in SEXTIC:
        r = P[0][m[0]]
        for t in (1, 2, 3):
            r = zmul(r, P[t][m[t]])
        out.append(r)
    return out
colI = {q: colz(q) for q in I60}
blk = []
for i in range(84):
    r1, r2 = [], []
    for q in I60:
        a, b = colI[q][i]
        r1 += [a, b]
        r2 += [b, a + b]
    blk += [r1, r2]
rI = rank_int(blk)
R.ok('I: the 84 x 60 matrix has rank 60 over Q(sqrt5) (rational rank of the block matrix is 120)', rI == 120, rI)
okI = True
for i, m in enumerate(SEXTIC):
    s = Z0
    for q in I60:
        s = zadd(s, colI[q][i])
    okI &= s == (int(64 * 60 * haar(m)), 0) and (64 * 60 * haar(m)).denominator == 1
R.ok('I: weight 1/60 on every rotation satisfies the 84 equations exactly', okI)

R.head('T and O')
R.ok('T: no weights on T satisfy the equations', decide_rays(sorted(map(ray, T)))[0] == 'none')
K = [ray(v) for v in V]
Tset, OmT = set(map(ray, T)), set(O_rays) - set(map(ray, T))
co = lambda g: frozenset(ray(mul(g, v)) for v in V)
R.ok('g in O minus T: gU u U gbar = (O minus T) minus gK, 8 rays; g hbar in T for g, h in O minus T',
     all({ray(mul(g, bar(c))) for c in U} | {ray(mul(c, bar(g))) for c in U} == OmT - co(g) and len(OmT - co(g)) == 8 for g in OmT)
     and all(ray(mul(g, bar(h))) in Tset for g in OmT for h in OmT))
stat = {}
for g, h in combinations_with_replacement(O_rays, 2):
    A = set(address_set(U + (g, h)))
    if not A <= set(O_rays):
        raise ArithmeticError
    kind = decide_rays(sorted(A))[0]
    want = g in OmT and h in OmT and co(g) != co(h)
    typ = '%s-%s' % tuple(sorted('K' if x in K else ('U' if x in Tset else 'N') for x in (g, h)))
    stat.setdefault((typ, kind, 24 - len(A)), 0)
    stat[typ, kind, 24 - len(A)] += 1
    if (kind == 'law') != want or (kind == 'law') != (len(A) == 24):
        stat['WRONG'] = (g, h)
R.ok('all 300 unordered pairs (g = h allowed) inside O: law <=> addresses fill O <=> both outside T in different cosets', 'WRONG' not in stat)
for k in sorted(stat):
    R.note('type %s: %s, rays of O missed: %d   -> %d pairs' % (k[0], k[1], k[2], stat[k]))
R.ok('48 of them have a law', sum(v for k, v in stat.items() if k[1] == 'law') == 48)

R.head('I')
p = 4294967291
while pow(5, (p - 1) // 2, p) != 1 or any(p % q == 0 for q in range(2, 70000) if q < p):
    p -= 2
r5 = None
if p % 4 == 3:
    r5 = pow(5, (p + 1) // 4, p)
else:
    # Tonelli-Shanks
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2; s += 1
    z = next(z for z in range(2, 100) if pow(z, (p - 1) // 2, p) == p - 1)
    m_, c, t, r5 = s, pow(z, q, p), pow(5, q, p), pow(5, (q + 1) // 2, p)
    while t != 1:
        i, tt = 0, t
        while tt != 1:
            tt = tt * tt % p; i += 1
        b = pow(c, 1 << (m_ - i - 1), p)
        m_, c, t, r5 = i, b * b % p, t * b * b % p, r5 * b % p
assert r5 * r5 % p == 5
ph = (1 + r5) * pow(2, -1, p) % p
modc = {q: [(a + b * ph) % p for a, b in colI[q]] for q in I60}
UZ = [rayz(lift(c)) for c in U]
side = {g: {rayz(prod2(g, barz(c))) for c in UZ} | {rayz(prod2(c, barz(g))) for c in UZ} for g in I60}
mx, nolaw, tot, hist = 0, 0, 0, {}
for g, h in combinations_with_replacement(I60, 2):
    A = set(TZ) | side[g] | side[h]
    q = rayz(prod2(g, barz(h)))
    A |= {q, rayz(barz(q))}
    n = len(A)
    hist[n] = hist.get(n, 0) + 1
    tot += 1
    L = sorted(A)
    M = nmod_mat(84, n + 1, [(modc[L[j]][i] if j < n else HAAR192[i] % p) for i in range(84) for j in range(n + 1)], p)
    nolaw += M.rank() == n + 1
R.ok('all %d unordered pairs (g = h allowed) inside I: at most 46 addresses' % tot, max(hist) <= 46, dict(sorted(hist.items())))
R.ok('none of them has a law (rank n+1 of [M|H] modulo a prime above p = %d implies it over Q(sqrt5))' % p, nolaw == tot)
R.done()
