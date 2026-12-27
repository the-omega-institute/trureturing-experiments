"""Sections 7 and 8 of the reviewed note, and a census of rank D against the statement of theorem A.
D(g,h) is assembled here directly from the 27 numbers L_q(Z) of the archived note (my own library), 27 x 13: six columns L_g, six columns L_h, one column psi = L_{g hbar}(1)."""
import random
from q190 import *
from a4_maps_lib import UNITS, Dmat, rD
R = Report()
PLN = [lambda g: g[0] - g[1], lambda g: g[0] + g[1], lambda g: g[0] - g[2], lambda g: g[0] + g[2], lambda g: g[1] - g[3], lambda g: g[1] + g[3], lambda g: g[2] - g[3], lambda g: g[2] + g[3]]
def onpl(g): return any(f(g) == 0 for f in PLN)
def lines6(g): a, b, c, d = g; return [b == c == 0, a == d == 0, b == c and d == 0, a == 0 and b == -c, c == 0 and d == a, b == 0 and d == -a]
def lines1(g): a, b, c, d = g; return lines6(g) + [c == 0 and d == -a, b == 0 and d == a]
def lines2(g): a, b, c, d = g; return lines6(g) + [d == 0 and b == -c, a == 0 and b == c]
P1 = {canon(x) for x in ((0, 1, 1, 2), (0, 1, 1, -2), (2, 1, -1, 0), (2, -1, 1, 0))}; P2 = {canon(x) for x in ((1, 2, 0, -1), (1, -2, 0, -1), (1, 0, 2, 1), (1, 0, -2, 1))}
def thmA(g): return onpl(g) or any(lines1(g)) or canon(g) in P1
def thmA2(g): return onpl(g) or any(lines2(g)) or canon(g) in P2
B = 4; rays = [g for g in itertools.product(range(-B, B + 1), repeat=4) if any(g) and math.gcd(*g) == 1 and canon(g) == g]
bad1 = [g for g in rays if (rD(g, sigma(g)) < 13) != thmA(g)]; R('theorem A at all %d integer rays with |entries| <= %d' % (len(rays), B), not bad1, bad1[:4])
bad2 = [g for g in rays if (rD(g, mul(sigma(g), K)) < 13) != thmA2(g)]; R('second type h = sigma(g) k: the list of section 7 at the same rays', not bad2, bad2[:4])
# the maps g -> g i carries list 1 to list 2 (as exact sets of linear conditions, tested on the rays above)
R('g satisfies list 2 iff g i satisfies list 1', all(thmA2(g) == thmA(mul(g, I)) for g in rays))
# ---- invariance of rank D under M: g -> o g obar v
def signedperm(o):
    """(row map) with L_{o g obar}(R_o Z R_o^T) = signed permutation of L_g(Z), as an identity in g for all Z, times |o|^12."""
    gg = mul(mul(o, G), conj(o)); Ro = Rint(o); F1, F2 = five(gg), five(G); no = norm(o); L1 = []; L2 = []
    for Z in UNITS + [ID3]:
        W = matmul(matmul(Ro, Z), transpose(Ro)); L1.append(Lz(gg, W, F1)); L2.append(Lz(G, Z, F2))
    sc = no**6; perm = []
    for i in range(27):
        hit = None
        for j in range(27):
            for s in (1, -1):
                if all(lift(L1[z][i]) == lift(L2[z][j])*(s*sc) for z in range(len(L1))): hit = (j, s)
        perm.append(hit)
    return perm
for o in ((1, 1, 0, 0), (1, 1, 1, 1)):
    sp = signedperm(o); R('o = %s: L_{o g obar}(R_o Z R_o^T) is a signed permutation of L_g(Z), the same for all Z and g' % (o,), all(x is not None for x in sp) and len({x[0] for x in sp}) == 27, sp[:4])
gen = {ONE}
while True:
    new = gen | {canon(mul(x, y)) for x in gen for y in ((1, 1, 0, 0), (1, 1, 1, 1))}
    if new == gen: break
    gen = new
R('1+i and 1+i+j+k generate all 24 octahedral rays', len(gen) == 24)
Lgi = lambda v: all(any(all(lift(p) == lift(q)*(s*norm(v)**3) for p, q in zip(Lz(mul(G, v), Z), Lz(G, Z))) for s in (1, -1)) for Z in UNITS)
R('right multiplication by i, j, k only changes signs of the columns L_g(1_pl); g hbar is unchanged', all(Lgi(v) for v in (I, J, K)))
# ---- the twelve maps at random rays and on transported strata
rnd = random.Random(77); EE = [(0, 1, 1, 0), (0, 1, -1, 0), (0, 1, 0, 1), (0, 1, 0, -1), (0, 0, 1, 1), (0, 0, 1, -1)]
O24 = sorted(gen); tw = {}
for o in O24:
    for v in V:
        e = canon(mul(mul(o, (0, 1, 1, 0)), conj(o)))
        for u in [ONE] + [x for x in (I, J, K) if sum(p*q for p, q in zip(e, x)) == 0]:
            ok = all(canon(mul(mul(mul(e, mul(mul(mul(o, g), conj(o)), v)), conj(e)), u)) == canon(mul(mul(mul(o, sigma(g)), conj(o)), v)) for g in ((1, 2, 3, 5), (2, -3, 7, 1), (1, 0, 4, -6)))
            if ok: tw.setdefault((e, u), (o, v))
R('every one of the twelve maps is M sigma M^-1 for some M', len(tw) == 12)
smp = [(1, 2, 3, 5), (3, -2, 7, 1), (2, 2, 5, -3), (1, 4, -1, 3), (3, 0, 0, 5), (2, 3, 3, 0), (3, 2, 0, -3), (3, 2, 0, 3), (0, 1, 1, 2), (2, 1, -1, 0), (1, 2, 0, -1), (0, 5, 2, 0)]
ok = True
for (e, u), (o, v) in tw.items():
    for g in smp:
        Mg = mul(mul(mul(o, g), conj(o)), v); h = mul(mul(mul(e, Mg), conj(e)), u); ok = ok and rD(Mg, h) == rD(g, sigma(g))
R('rank D agrees at the images of 12 sample rays (all strata) under each of the twelve transports', ok, [rD(g, sigma(g)) for g in smp])
# ---- section 8
r = {'0': (0, 1), '1': (1, 1), '-1': (1, -1), 'oo': (1, 0)}; sp = [((1, 0, 0, 0), (0, 0, 0, 1)), ((0, 1, 0, 0), (0, 0, 1, 0))]; Pi = lambda g: math.prod(f(g) for f in PLN)
for u in r.values():
    for v in r.values():
        l = ((u[0], 0, 0, u[1]), (0, v[0], v[1], 0)); g = tuple(3*x + 5*y for x, y in zip(*l))
        if Pi(g): sp.append(l)
same = lambda l1, l2: fmpz_mat([list(x) for x in l1 + l2]).rank() == 2
EIGHT = [((1, 0, 0, 0), (0, 0, 0, 1)), ((0, 1, 0, 0), (0, 0, 1, 0)), ((1, 0, 0, 0), (0, 1, 1, 0)), ((0, 0, 0, 1), (0, 1, -1, 0)), ((0, 1, 0, 0), (1, 0, 0, 1)), ((0, 0, 1, 0), (1, 0, 0, -1)), ((0, 1, 0, 0), (1, 0, 0, -1)), ((0, 0, 1, 0), (1, 0, 0, 1))]
R('the lines (a:d), (b:c) in {0, 1, -1, oo} outside the planes, plus {b=c=0}, {a=d=0}: 14; they contain the eight lines of theorem A', len(sp) == 14 and all(any(same(l, m) for m in sp) for l in EIGHT))
ONL = lambda g: [i for i, l in enumerate(sp) if fmpz_mat([list(x) for x in l] + [list(g)]).rank() == 2]
R('the four points (0,1,1,+-2), (2,+-1,-+1,0) of theorem A lie on two of the fourteen special lines, {a=0,b=c} and {d=0,b=-c}; so P4 (which excludes the fourteen lines) is empty at once',
    all(any(same(sp[i], ((0, 0, 0, 1), (0, 1, 1, 0))) for i in ONL(g)) for g in ((0, 1, 1, 2), (0, 1, 1, -2))) and all(any(same(sp[i], ((1, 0, 0, 0), (0, 1, -1, 0))) for i in ONL(g)) for g in ((2, 1, -1, 0), (2, -1, 1, 0))))
F6 = lambda T, m, n: T*m*(m*m - 1)*(n*n + 1) - n*(n*n - 1)*(m*m + 1)
F8 = lambda T, m, n: ((n**2 - 1)*(m**2 - 1)*(3*m**4 + 2*m**2 + 3) - 16*m**3*n)*T**2 + (2*(m**2 - 1)*(n**2 - 1)*(m**2 + 1)*(n**2 + 1) + 8*m*n*(m**2 + 1)*(n**2 + 1))*T + (m**2 - 1)*(n**2 - 1)*(3*n**4 + 2*n**2 + 3) - 16*m*n**3
R('chart point of (2,+-1,-+1,0): T = 4, m = 0, n = -1, where F6\' = F8\' = 0', F6(4, 0, -1) == 0 == F8(4, 0, -1))
R('(0,1,1,+-2) has a = 0, i.e. T = 0; it is the image under kappa of (+-2, 1, -1, 0) up to sign', {canon(mul((0, 1, 1, 2), K)), canon(mul((0, 1, 1, -2), K))} == {canon((2, -1, 1, 0)), canon((2, 1, -1, 0))}, (mul((0, 1, 1, 2), K), mul((0, 1, 1, -2), K)))
R.end()
