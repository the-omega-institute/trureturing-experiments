"""Section 9.6 and the combined statement: existence, transport to the other maps, and my own enumeration of the 96 maps."""
from collections import Counter, defaultdict
from q190 import *
R = Report(); H6 = [haar_mono(m) for m in MONO6]
R('84 sextic monomials, 35 quartic', len(MONO6) == 84 and len(MONO4) == 35)
# ---- the 24 octahedral rays
O24 = {canon(q) for q in itertools.product((-1, 0, 1), repeat=4) if sum(map(abs, q)) in (1, 2, 4)}
R('24 octahedral rays: 4 + 12 + 8', Counter(sum(map(abs, q)) for q in O24) == Counter({1: 4, 2: 12, 4: 8}))
def closed(S): return all(canon(mul(x, y)) in S and canon(conj(x)) in S for x in S for y in S)
R('they form a group (rays), containing T = Hurwitz rays as a subgroup of order 12', closed(O24) and closed({canon(x) for x in U + V}))
m24 = [sum((Fraction(monoval(q, m), norm(q)**3) for q in O24), Fraction(0))/24 for m in MONO6]
R('equal weights 1/24 on them satisfy all 84 equations', m24 == H6)
# ---- the twelve maps, their eight rays, and an explicit law at each
EE = [(0, 1, 1, 0), (0, 1, -1, 0), (0, 1, 0, 1), (0, 1, 0, -1), (0, 0, 1, 1), (0, 0, 1, -1)]; names = {ONE: '1', I: 'i', J: 'j', K: 'k'}
def dot(p, q): return sum(x*y for x, y in zip(p, q))
maps12 = [(e, u) for e in EE for u in [ONE] + [v for v in (I, J, K) if dot(e, v) == 0]]
R('twelve pairs (e,u)', len(maps12) == 12, [(e, names[u]) for e, u in maps12])
def hmap(e, u, g): return mul(mul(mul(e, g), conj(e)), u)
okA = okL = okP = okS = okD = True
for e, u in maps12:
    for c in U:
        g = canon(mul(e, c)); h = canon(hmap(e, u, g)); lab = U + [g, h]; p = defaultdict(Fraction); fib = defaultdict(list)
        for x in range(10):
            for y in range(10): fib[canon(mul(lab[x], conj(lab[y])))].append((x, y))
        okA &= set(fib) == O24 and len(set(map(canon, lab))) == 10
        for q, l in fib.items():
            for xy in l: p[xy] = Fraction(1, 24*len(l))
        okP &= all(v > 0 for v in p.values()) and len(p) == 100; okS &= all(p[x, y] == p[y, x] for x in range(10) for y in range(10))
        okL &= all(sum(p[x, y]*Fraction(monoval(mul(lab[x], conj(lab[y])), m), (norm(lab[x])*norm(lab[y]))**3) for x in range(10) for y in range(10)) == H6[i] for i, m in enumerate(MONO6))
        r = norm(g); okD &= Fraction(r, 2).numerator == math.isqrt(Fraction(r, 2).numerator)**2 and Fraction(r, 2).denominator == 1
R('for the 12 maps x 8 rays g in eU: ten distinct labels, 100 addresses = exactly the 24 octahedral rays', okA)
R('   the law (1/24 per ray, shared equally by its addresses) satisfies all 84 equations', okL)
R('   it is positive and symmetric', okP and okS)
R('   |g|^2 = 2 * square: no rational unit representative', okD)
# ---- the 96 maps g -> o g obar v, as signed permutation matrices up to sign
UN = [tuple(int(i == j) for j in range(4)) for i in range(4)]
def mat(f):                                                                    # matrix of a linear map, scaled to a canonical ray of matrices
    v = [x for u in UN for x in f(u)]; gg = 0
    for x in v: gg = math.gcd(gg, x)
    s = next(x for x in v if x); return tuple(x//gg*(1 if s > 0 else -1) for x in v)
def comp(A, B):                                                                # first B then A (rows = images of the basis vectors)
    M = [[sum(B[4*i + k]*A[4*k + j] for k in range(4)) for j in range(4)] for i in range(4)]; v = [x for r in M for x in r]; s = next(x for x in v if x); gg = 0
    for x in v: gg = math.gcd(gg, x)
    return tuple(x//gg*(1 if s > 0 else -1) for x in v)
MP = {}
for o in sorted(O24):
    for v in V: MP.setdefault(mat(lambda g: mul(mul(mul(o, g), conj(o)), v)), []).append((o, v))
R('the 24 x 4 parameters give 96 different ray maps', len(MP) == 96)
S96 = set(MP); IDm = mat(lambda g: g); R('they form a group', all(comp(A, B) in S96 for A in S96 for B in S96))
inv = {A for A in S96 if A != IDm and comp(A, A) == IDm}
fifteen = {mat(lambda g: mul(mul(v1, g), v2)) for v1 in V for v2 in V if (v1, v2) != (ONE, ONE)}; twelve = {mat(lambda g: hmap(e, u, g)): (e, u) for e, u in maps12}
R('projective involutions among them: %d; the fifteen v1 g v2: %d; the twelve: %d; disjoint, union = all involutions' % (len(inv), len(fifteen), len(twelve)), len(inv) == 27 and len(fifteen) == 15 and len(twelve) == 12 and not fifteen & set(twelve) and fifteen | set(twelve) == inv)
lin = [A for A in S96 if A != IDm and any(comp(A, A)[4*i + i] < 0 for i in range(4))]
R('orders of the 96 elements', True, dict(Counter(next(k for k in range(1, 25) if (lambda X: X == IDm)(__import__('functools').reduce(lambda x, _: comp(A, x), range(k - 1), A))) for A in S96)))
# ---- transport: every M maps {U, g, h} to {U, Mg, Mh}; M sigma M^-1 runs through the twelve; good rays go to eU
SG = mat(sigma); inva = {A: next(B for B in S96 if comp(A, B) == IDm) for A in S96}; conjs = defaultdict(list)
for A in S96: conjs[comp(comp(A, SG), inva[A])].append(A)
R('M sigma M^-1 = the twelve maps, each from 8 elements M', set(conjs) == set(twelve) and all(len(v) == 8 for v in conjs.values()))
E8 = {canon(mul((0, 1, 1, 0), c)) for c in U}
def app(A, q): return canon(tuple(sum(q[i]*A[4*i + j] for i in range(4)) for j in range(4)))
R('M maps the eight rays (i+j)U to e\'U for the map (e\',u\') = M sigma M^-1', all({app(A, q) for q in E8} == {canon(mul(twelve[t][0], c)) for c in U} for t, l in conjs.items() for A in l))
U8 = {canon(c) for c in U}; R('M maps U to U', all({app(A, q) for q in U8} == U8 for A in S96))
# addresses: with M x = o x obar v: (Mx) conj(My) = |v|^2 |o|^2 o (x ybar) obar : 8-variable identity
C8 = fmpz_mpoly_ctx.get(('x0', 'x1', 'x2', 'x3', 'y0', 'y1', 'y2', 'y3'), 'degrevlex'); X = C8.gens()[:4]; Y = C8.gens()[4:]
ok = True
for o in O24:
    for v in V:
        Mx, My = mul(mul(mul(o, X), conj(o)), v), mul(mul(mul(o, Y), conj(o)), v); L = mul(Mx, conj(My)); RR = mul(mul(o, mul(X, conj(Y))), conj(o)); ok = ok and all(p == q*norm(o) for p, q in zip(L, RR))
R('(Mx) conj(My) = |o|^2 o (x ybar) obar for all 96 parameters, as identities in x, y', ok)
# g -> g i : second type
ok = all(canon(hmap((0, 1, 1, 0), ONE, mul(g, I))) == canon(mul(hmap((0, 1, 1, 0), K, g), I)) for g in O24)
gi = mul(G, I); l = sigma(gi); r = mul(mul(sigma(G), K), I); R('sigma(g i) = +- (sigma(g) k) i identically, so (g, sigma(g)k) i = (g i, +- sigma(g i))', ok and (all(lift(x) == lift(y) for x, y in zip(l, r)) or all(lift(x) == -lift(y) for x, y in zip(l, r))))
R.end()
