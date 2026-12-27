"""Recheck: the 69 non-involutive maps gamma: g -> o g conj(o) v.

Labels: the eight rays U = {1+-i+-j+-k} plus g and h = gamma(g).  A law is a real function p on ordered pairs of labels with
    sum_{x,y} p(x,y) m(x conj y)/|x conj y|^6 = mean of m over the unit sphere      for all 84 monomials m of degree 6.
Everything here is exact (Python integers, fractions, python-flint integer polynomials and rational matrices).
Reads only files of this directory (cert_*.txt, pairs48.txt).  No network, no subprocess.

usage:  python3 recheck.py            all stages
        python3 recheck.py STAGE ...  selected stages
stages: maps identity certs target points assemble involutions pure census fp controls
The last line is  RESULT: as stated   or   RESULT: FAILED ; the exit code is 0 or 1."""
import os, random, sys, time
from fractions import Fraction
from itertools import combinations, product
from math import gcd

HERE = os.path.dirname(os.path.abspath(__file__))
T0 = time.time(); OK = True; COUNT = 0


def check(name, good, info=''):
    global OK, COUNT
    COUNT += 1; OK = OK and bool(good)
    print('PASS' if good else 'FAIL', name, info, '[%.0fs]' % (time.time() - T0), flush=True)
    return bool(good)


# ---------------------------------------------------------------- quaternions, rays, maps
def mul(p, q):
    a, b, c, d = p; e, f, g, h = q
    return (a*e - b*f - c*g - d*h, a*f + b*e + c*h - d*g, a*g - b*h + c*e + d*f, a*h + b*g - c*f + d*e)
def conj(p): return (p[0], -p[1], -p[2], -p[3])
def n2(p): return p[0]*p[0] + p[1]*p[1] + p[2]*p[2] + p[3]*p[3]
def ray(p):
    g = 0
    for x in p: g = gcd(g, abs(x))
    p = tuple(x // g for x in p)
    for x in p:
        if x: return p if x > 0 else tuple(-y for y in p)
ONE, QI, QJ, QK = (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)
V4 = [ONE, QI, QJ, QK]
U8 = [(1, s, t, u) for s in (1, -1) for t in (1, -1) for u in (1, -1)]
HUR = sorted(ray(x) for x in V4 + U8)                                                       # the twelve Hurwitz rays
O24 = sorted({ray(p) for p in product((-1, 0, 1), repeat=4) if n2(p) in (1, 2, 4)})          # the 24 octahedral rays
TW = [r for r in O24 if n2(r) == 2]                                                         # the twelve rays of squared norm 2
def matrix(f):
    """integer matrix of a linear map of quaternions, divided by the gcd, sign fixed (so equal matrices = equal maps on rays)"""
    cols = [f(e) for e in V4]; M = [[cols[j][i] for j in range(4)] for i in range(4)]
    g = 0
    for r in M:
        for x in r: g = gcd(g, abs(x))
    M = [[x // g for x in r] for r in M]
    s = next(x for r in M for x in r if x)
    return tuple(tuple(x if s > 0 else -x for x in r) for r in M)
def mm(A, B): return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(4)) for j in range(4)) for i in range(4))
def nm(M):
    s = next(x for r in M for x in r if x); return M if s > 0 else tuple(tuple(-x for x in r) for r in M)
def ap(M, g): return tuple(sum(M[i][j]*g[j] for j in range(4)) for i in range(4))
def tr(M): return tuple(tuple(M[j][i] for j in range(4)) for i in range(4))
def rot4(o):
    """q -> o q conj(o) / |o|^2 as a 4x4 signed permutation matrix, +1 on the real axis"""
    M = matrix(lambda q: mul(mul(o, q), conj(o))); return M if M[0][0] > 0 else tuple(tuple(-x for x in r) for r in M)
ID4 = matrix(lambda g: g)
MAPS = {}
for _o in O24:
    for _v in V4: MAPS.setdefault(matrix(lambda g: mul(mul(mul(_o, g), conj(_o)), _v)), (_o, _v))
def order(M):
    P, n = M, 1
    while P != ID4: P = nm(mm(P, M)); n += 1
    return n
REPS = {'C3': ((1, 1, 1, 1), ONE), 'A1': ((1, 1, 0, 0), ONE), 'A2': ((1, 1, 0, 0), QJ), 'B': ((0, 1, 1, 0), QI)}
# the five classes of involutions (27 maps, already settled elsewhere); used only as a comparison
INV = {'I1': (QK, ONE), 'I2': (QI, QK), 'I3': (QK, QK), 'I4': ((0, 1, 1, 0), ONE), 'I5': (ONE, QK)}
SYMORDER = {'C3': 6, 'A1': 16, 'A2': 16, 'B': 16, 'I1': 64, 'I2': 32, 'I3': 64, 'I4': 16, 'I5': 32}
def gammamat(name):
    o, v = (REPS.get(name) or INV.get(name)); return matrix(lambda g: mul(mul(mul(o, g), conj(o)), v))
def symmetry(G):
    """Gamma: pairs (M', O).  M' acts on g, O (conjugation by o_M) on q.  M commutes with gamma: M' = M.
    M inverts gamma: M' = gamma^-1 M.  The addresses for M'g are the O-images of the addresses for g."""
    out = []
    for M, (o, v) in MAPS.items():
        C = nm(mm(mm(M, G), tr(M)))
        if C == G: out.append((M, rot4(o)))
        if C == nm(tr(G)): out.append((nm(mm(tr(G), M)), rot4(o)))
    return sorted(set(out))


# ---------------------------------------------------------------- moments
MONO = [m for m in product(range(7), repeat=4) if sum(m) == 6]
def dfact(n):
    r = 1
    while n > 1: r *= n; n -= 2
    return r
def haar192(m):
    """192 times the mean of q^m over the unit sphere, |m| = 6"""
    if any(x % 2 for x in m): return 0
    r = 1
    for x in m: r *= dfact(x - 1)
    return r


# ---------------------------------------------------------------- polynomials
from flint import fmpz_mpoly_ctx, fmpq, fmpq_mat, Ordering                                   # noqa: E402
CTX = fmpz_mpoly_ctx.get(('a', 'b', 'c', 'd'), Ordering.lex)
GV = CTX.gens(); ZERO = CTX.from_dict({})
def pconst(c): return CTX.constant(c)
def perm3(R):
    return (R[0][0]*(R[1][1]*R[2][2] + R[1][2]*R[2][1]) + R[0][1]*(R[1][0]*R[2][2] + R[1][2]*R[2][0]) + R[0][2]*(R[1][0]*R[2][1] + R[1][1]*R[2][0]))
def rot(q):
    """|q|^2 R_q: column p is the imaginary part of q e_p conj(q)"""
    cols = [mul(mul(q, e), conj(q)) for e in V4[1:]]
    return [[cols[p][i + 1] for p in range(3)] for i in range(3)]
def S1S2(x):
    """S1 = sum_{r<s} (x_r x_s (x_r^2 - x_s^2))^2,  S2 = sum_{r<s} (x_r x_s (x_t^2 - x_u^2))^2, {t,u} the other two indices"""
    s1 = s2 = 0
    for r, s in combinations(range(4), 2):
        t, u = [w for w in range(4) if w not in (r, s)]
        w = x[r]*x[s]; e1 = w*(x[r]*x[r] - x[s]*x[s]); e2 = w*(x[t]*x[t] - x[u]*x[u])
        s1 = s1 + e1*e1; s2 = s2 + e2*e2
    return s1, s2


# ---------------------------------------------------------------- certificates
def act(M, e):
    """the monomial x^e composed with x -> M x, M a signed permutation matrix: (sign, new exponent)"""
    s = 1; f = [0]*4
    for i in range(4):
        for j in range(4):
            if M[i][j]:
                f[j] += e[i]
                if M[i][j] < 0 and e[i] % 2: s = -s
    return s, tuple(f)
def load(name):
    """returns (header dict, list of (g-exponent, q-exponent, coefficient)) of cert_<name>.txt"""
    head, lines = {}, []
    for l in open(os.path.join(HERE, 'cert_%s.txt' % name), encoding='utf-8'):
        if l.startswith('#') or not l.strip(): continue
        t = l.split()
        if len(t) == 2: head[t[0]] = int(t[1])
        else: lines.append((tuple(map(int, t[:4])), tuple(map(int, t[4:8])), int(t[8])))
    return head, lines
def expand(lines, sym):
    """sum over the lines of coefficient * (signed orbit sum under sym) as {q-exponent: {g-exponent: coefficient}}"""
    F = {}
    for e, m, c in lines:
        orb = {}
        for M, O in sym:
            s1, e1 = act(M, e); s2, m1 = act(O, m); k = (e1, m1); s = s1*s2
            if orb.setdefault(k, s) != s: raise ValueError('sign clash in an orbit')
        for (e1, m1), s in orb.items():
            d = F.setdefault(m1, {}); d[e1] = d.get(e1, 0) + s*c
    return F
def topoly(F): return {m: CTX.from_dict({e: c for e, c in d.items() if c}) for m, d in F.items()}
def substitute(P, q):
    """F_g(q(g)) for a quaternion q of polynomials in g"""
    q = [x if hasattr(x, 'monoms') else pconst(x) for x in q]; pw = []
    for x in q:
        L = [pconst(1)]
        for _ in range(6): L.append(L[-1]*x)
        pw.append(L)
    t = ZERO
    for m, f in P.items(): t += f*(pw[0][m[0]]*pw[1][m[1]])*(pw[2][m[2]]*pw[3][m[3]])
    return t
def address_types(h):
    """all address types x conj(y), as quaternions of polynomials in g; h = None: one added label"""
    g = tuple(GV); A = [('T', t) for t in HUR]
    for nme, x in (('g', g),) + ((('h', h),) if h else ()):
        for c in U8:
            q = mul(x, conj(c)); A += [(nme + ' conj(c)', q), ('c conj(%s)' % nme, conj(q))]
    if h: q = mul(g, conj(h)); A += [('g conj(h)', q), ('h conj(g)', conj(q))]
    return A
def hpoly(G): return tuple(sum((GV[j]*G[i][j] for j in range(4) if G[i][j]), ZERO) for i in range(4))
def mean192(P): return sum((f*haar192(m) for m, f in P.items() if haar192(m)), ZERO)


# ---------------------------------------------------------------- the exact decision procedure
def feasible(labels):
    """does a real law exist on these labels?  exact ranks over Q"""
    rays = sorted({ray(mul(x, conj(y))) for x in labels for y in labels}); cols = []
    for q in rays:
        n3 = n2(q)**3; cols.append([fmpq(q[0]**m[0]*q[1]**m[1]*q[2]**m[2]*q[3]**m[3], n3) for m in MONO])
    k = len(rays)
    A = fmpq_mat(84, k, [cols[j][i] for i in range(84) for j in range(k)])
    B = fmpq_mat(84, k + 1, [cols[j][i] if j < k else fmpq(haar192(MONO[i]), 192) for i in range(84) for j in range(k + 1)])
    return A.rank() == B.rank()


# ================================================================ stages
def st_maps():
    check('24 octahedral rays, 12 Hurwitz rays, 12 rays of squared norm 2, disjoint union', len(O24) == 24 and len(HUR) == 12 and len(TW) == 12 and sorted(HUR + TW) == O24)
    check('the 96 maps are pairwise different on rays and are signed coordinate permutations', len(MAPS) == 96 and all(sorted(abs(x) for x in r) == [0, 0, 0, 1] for M in MAPS for r in M))
    check('they form a group', all(nm(mm(A, B)) in MAPS for A in MAPS for B in MAPS))
    o = {}
    for M in MAPS: o.setdefault(order(M), []).append(M)
    check('orders: 1 (once), 2 (27), 3 (32), 4 (36)', {k: len(x) for k, x in o.items()} == {1: 1, 2: 27, 3: 32, 4: 36})
    # classes
    cls = {n: {nm(mm(mm(M, gammamat(n)), tr(M))) for M in MAPS} for n in REPS}
    check('conjugacy classes of the four representatives: C3 32, A1 12, A2 12, B 12', {n: len(c) for n, c in cls.items()} == {'C3': 32, 'A1': 12, 'A2': 12, 'B': 12})
    check('C3 is the set of all maps of order 3; A1, A2, B are disjoint and exhaust order 4', cls['C3'] == set(o[3]) and set().union(cls['A1'], cls['A2'], cls['B']) == set(o[4]))
    check('each class is closed under inverses', all(nm(tr(M)) in c for c in cls.values() for M in c))
    want = {'C3': '(a, d, b, c)', 'A1': '(a, b, -d, c)', 'A2': '(d, -c, a, b)', 'B': '(c, -a, d, b)'}
    txt = lambda M: '(' + ', '.join(next(('-' if M[i][j] < 0 else '') + 'abcd'[j] for j in range(4) if M[i][j]) for i in range(4)) + ')'
    check('coordinates of the representatives', {n: txt(gammamat(n)) for n in REPS} == want, str({n: txt(gammamat(n)) for n in REPS}))
    # transport
    x = [CTX.from_dict({tuple(int(i == j) for j in range(4)): 1}) for i in range(4)]
    ctx8 = fmpz_mpoly_ctx.get(('x0', 'x1', 'x2', 'x3', 'y0', 'y1', 'y2', 'y3'), Ordering.lex); z = ctx8.gens(); X, Y = z[:4], z[4:]
    good = True
    for o_ in O24:
        for v in V4:
            L = mul(mul(mul(mul(o_, X), conj(o_)), v), conj(mul(mul(mul(o_, Y), conj(o_)), v)))
            R = mul(mul(o_, mul(X, conj(Y))), conj(o_)); good &= all(L[i] == R[i]*n2(o_) for i in range(4))
            good &= {ray(mul(mul(mul(o_, c), conj(o_)), v)) for c in U8} == {ray(c) for c in U8}
    check('transport: (Mx) conj(My) = |o|^2 o (x conj y) conj(o) as an identity, and M permutes the eight labels, for all 96 maps M', good)


def st_identity():
    head, lines = load('id'); SY = [(M, rot4(o)) for M, (o, v) in MAPS.items()]
    F = expand(lines, SY); P = topoly(F); N = n2(GV)
    A = address_types(None); check('one added label: 28 address types', len(A) == 28)
    check('F_g (degree 4 in g, %d orbit coefficients) vanishes identically at all of them' % len(lines), all(substitute(P, q) == 0 for _, q in A))
    check('192 * mean F_g = C * N^2 with C > 0', head['C'] > 0 and mean192(P) == N*N*head['C'], 'C = %d' % head['C'])
    # the example of the note: at the four rays of V the form is q0^2 (q1^4+q2^4+q3^4 - q1^2 q2^2 - q2^2 q3^2 - q3^2 q1^2)
    ex = {(2, 4, 0, 0): 1, (2, 0, 4, 0): 1, (2, 0, 0, 4): 1, (2, 2, 2, 0): -1, (2, 0, 2, 2): -1, (2, 2, 0, 2): -1}
    check('for g in V the form is q0^2 (q1^4 + q2^4 + q3^4 - q1^2 q2^2 - q2^2 q3^2 - q3^2 q1^2)',
          all({m: int(f(*g)) for m, f in P.items() if int(f(*g))} == ex for g in V4))
    # the same statement from Proposition 3: the addresses of U + {g} are among those of U + {g, v1 g v2}
    rnd = random.Random(1); good = True
    for _ in range(50):
        g = tuple(rnd.randint(-9, 9) for _ in range(4))
        if not any(g): continue
        small = {ray(mul(x, conj(y))) for x in U8 + [g] for y in U8 + [g]}
        for v1 in V4:
            for v2 in V4:
                L = U8 + [g, mul(mul(v1, g), v2)]; good &= small <= {ray(mul(x, conj(y))) for x in L for y in L}
    check('the addresses of U + {g} are among those of U + {g, v1 g v2} (illustration of the zero-extension argument)', good)


def st_certs(names=('A1', 'A2', 'B', 'C3')):
    N = n2(GV); s1, s2 = S1S2(GV); S0 = s1 + s2*3
    for n in names:
        head, lines = load(n); G = gammamat(n); SY = symmetry(G)
        check('%s: symmetry group of order %d' % (n, len(SY)), len(SY) == SYMORDER[n])
        F = expand(lines, SY); P = topoly(F); A = address_types(hpoly(G))
        degs = {sum(e) for d in F.values() for e in d}
        check('%s: F_g is sextic in q, homogeneous of degree %d in g; %d orbit coefficients, at most %d digits' % (n, 8 + 2*head['k'], len(lines), max(len(str(abs(c))) for _, _, c in lines)),
              degs == {8 + 2*head['k']} and all(sum(m) == 6 for m in F) and len(A) == 46)
        bad = [t for t, q in A if substitute(P, q) != 0]
        check('%s: F_g vanishes identically in g at all 46 address types (12 Hurwitz, 32 with one new label, g conj(h), h conj(g))' % n, not bad, str(bad[:3]) if bad else '')
        T = S0*head['C']
        for _ in range(head['k']): T = T*N
        check('%s: 192 * mean F_g = C * N^%d * (S1 + 3 S2), C = %d > 0' % (n, head['k'], head['C']), head['C'] > 0 and mean192(P) == T)


def st_involutions():
    """comparison: the same target for the 27 involutions, so all 96 maps are covered by one statement"""
    cls = {n: {nm(mm(mm(M, gammamat(n)), tr(M))) for M in MAPS} for n in INV}
    check('five classes of involutions of sizes 3, 6, 3, 12, 3, disjoint, together the 27 involutions', {n: len(c) for n, c in cls.items()} == {'I1': 3, 'I2': 6, 'I3': 3, 'I4': 12, 'I5': 3}
          and set().union(*cls.values()) == {M for M in MAPS if order(M) == 2})
    st_certs(tuple(INV))


def st_target():
    N = n2(GV); s1, s2 = S1S2(GV); R = rot(GV)
    s = ZERO
    for r in R:
        for x in r: s += x*x*x*x
    check('3 N^4 - sum (N R_ij)^4 = 16 (S1 + 3 S2)', N*N*N*N*3 - s == (s1 + s2*3)*16)
    # real zero set of S1 + 3 S2: all products x_r x_s (x_r^2 - x_s^2) and x_r x_s (x_t^2 - x_u^2) vanish
    # => nonzero coordinates have equal squares, and with two nonzero coordinates the other two have equal squares => 1, 2 or 4 nonzero
    zeros = set()
    for p in product((-1, 0, 1), repeat=4):
        if any(p):
            t1, t2 = S1S2(p)
            if t1 + 3*t2 == 0: zeros.add(ray(p))
    check('among the sign patterns with entries 0, 1, -1 the zeros of S1 + 3 S2 are exactly the 24 octahedral rays', zeros == set(O24))
    check('three nonzero coordinates of equal square: S2 is not zero', all(S1S2(p)[1] > 0 for p in product((-1, 0, 1), repeat=4) if sum(map(abs, p)) == 3))
    got = {ray(p) for p in product(range(-6, 7), repeat=4) if any(p) and sum(S1S2(p)) == 0}
    check('consistency: integer points with coordinates up to 6', got == set(O24))


def st_points():
    """all 96 maps at the 24 octahedral rays: an explicit law or an explicit sextic form"""
    X = [CTX.from_dict({tuple(int(i == j) for j in range(4)): 1}) for i in range(4)]; N = n2(X); R = rot(X)
    def mean(P): return Fraction(sum(int(c)*haar192(tuple(int(z) for z in m)) for m, c in zip(P.monoms(), P.coeffs())), 192)
    def val(P, q): return sum(int(c)*q[0]**int(m[0])*q[1]**int(m[1])*q[2]**int(m[2])*q[3]**int(m[3]) for m, c in zip(P.monoms(), P.coeffs()))
    k = N*N*N - perm3(R)
    e = [R[0][0]*R[1][2]*R[2][1], R[1][1]*R[0][2]*R[2][0], R[2][2]*R[0][1]*R[1][0]]
    f = [k + (e[(i + 1) % 3] + e[(i + 2) % 3])*2 for i in range(3)]
    check('means: |q|^6 - perm has mean 1, the three forms f_i have mean 1/3', mean(k) == 1 and all(mean(x) == Fraction(1, 3) for x in f))
    cos = [sorted({ray(mul(o, v)) for v in V4}) for o in ((1, 1, 0, 0), (1, 0, 1, 0), (1, 0, 0, 1))]
    check('the twelve rays of squared norm 2 are the three cosets (1+i)V, (1+j)V, (1+k)V', sorted(sum(cos, [])) == sorted(TW) and all(len(c) == 4 for c in cos))
    check('|q|^6 - perm vanishes on the twelve Hurwitz rays; f_i vanishes there and on the two cosets other than the i-th',
          all(val(k, q) == 0 for q in HUR) and all(val(f[i], q) == 0 for i in range(3) for q in HUR + cos[(i + 1) % 3] + cos[(i + 2) % 3]))
    check('the 24 octahedral rays with equal weights satisfy all 84 equations',
          all(sum((Fraction(q[0]**m[0]*q[1]**m[1]*q[2]**m[2]*q[3]**m[3], n2(q)**3) for q in O24), Fraction(0)) == Fraction(24*haar192(m), 192) for m in MONO))
    where = {r: i for i, c in enumerate(cos) for r in c}; table = {}; laws = {}; good = True; none = True
    for M, (o, v) in MAPS.items():
        S = set()
        for g in O24:
            h = ray(ap(M, g)); L = U8 + [g, h]; A = {ray(mul(x, conj(y))) for x in L for y in L}
            if A == set(O24): S.add(g)
            elif g in where: i = where[g]; none &= where[h] == i and A <= set(HUR + cos[(i + 1) % 3] + cos[(i + 2) % 3])
            else: none &= A == set(HUR)
        laws[M] = S
        rule = {g for g in TW if where[ray(ap(M, g))] != where[g]}; good &= S == rule
    check('at each of the 96 x 24 cases: the addresses are all 24 octahedral rays (law), or one of the forms above vanishes on them (no law)', none)
    check('a law exists exactly when g has squared norm 2 and gamma(g) lies in another coset gV', good)
    for M in MAPS: table.setdefault(order(M), set()).add(len(laws[M]))
    n12 = [M for M in MAPS if order(M) == 2 and laws[M]]
    check('number of rays g with a law: order 1: 0; order 3: 12 for each map; order 4: 8 for each map; order 2: 8 for twelve maps, 0 for fifteen',
          table[1] == {0} and table[3] == {12} and table[4] == {8} and table[2] == {0, 8} and len(n12) == 12)
    pairs = {frozenset(tuple(map(int, t.split())) for t in l.split('|')) for l in open(os.path.join(HERE, 'pairs48.txt')) if l.strip() and l[0] != '#'}
    byall = lambda ms: {frozenset((g, ray(ap(M, g)))) for M in ms for g in laws[M]}
    check('the 48 pairs of the census = pairs {g, h} in different cosets = pairs from the twelve involutions = pairs from order 3 = pairs from order 4',
          len(pairs) == 48 and pairs == {frozenset((g, h)) for g in TW for h in TW if where[g] != where[h]} and pairs == byall(n12)
          and pairs == byall([M for M in MAPS if order(M) == 3]) and pairs == byall([M for M in MAPS if order(M) == 4]))
    for n in REPS: print('      ', n, 'laws at', sorted(laws[gammamat(n)]))
    G = lambda n: laws[gammamat(n)]
    check('representatives: C3 all twelve rays; A1 and A2 the eight rays outside (1+i)V; B the eight rays outside (1+k)V',
          G('C3') == set(TW) and G('A1') == G('A2') == set(cos[1] + cos[2]) and G('B') == set(cos[0] + cos[1]))


def st_assemble():
    """the 69 maps: transport of the representatives, law rays and exact decision at the 24 rays"""
    good = True; cnt = 0; good2 = True
    for M in MAPS:
        if order(M) == 2: continue
        cnt += 1
        if M == ID4: continue
        n = next(n for n in REPS if any(nm(mm(mm(X, gammamat(n)), tr(X))) == M for X in MAPS))
        X = next(X for X in MAPS if nm(mm(mm(X, gammamat(n)), tr(X))) == M)
        good &= all(ray(ap(X, r)) in O24 for r in O24)
        for g in O24:
            L = U8 + [ray(ap(X, g)), ray(ap(X, ap(gammamat(n), g)))]
            good2 &= ray(ap(M, ap(X, g))) == L[-1]
    check('69 maps are not involutions; each non-identity one is X gamma X^-1 with gamma a representative; X preserves the 24 octahedral rays and carries {g, gamma g} to {Xg, (X gamma X^-1) Xg}', cnt == 69 and good and good2)
    # exact ranks at the 24 rays for all 69 maps (independent of the forms used in stage points)
    res = {}
    for M in MAPS:
        if order(M) == 2: continue
        res[M] = {g for g in O24 if feasible(U8 + [g, ray(ap(M, g))])}
    check('exact rank decision at the 24 rays agrees: 0 rays for the identity, 12 for each of the 32, 8 for each of the 36',
          all(len(s) == {1: 0, 3: 12, 4: 8}[order(M)] and s <= set(TW) for M, s in res.items()))


# ---------------------------------------------------------------- a second route without flint
def st_pure(names=('A1', 'A2', 'B', 'C3') + tuple(INV)):
    """the same expansions with plain dictionaries and Python integers; exponents packed into one integer"""
    pk = lambda e: e[0] | e[1] << 8 | e[2] << 16 | e[3] << 24
    def pm(p, q):
        r = {}
        for k, x in p.items():
            for l, y in q.items():
                r[k + l] = r.get(k + l, 0) + x*y
        return r
    var = [{pk(tuple(int(i == j) for j in range(4))): 1} for i in range(4)]
    def lin(cs):
        r = {}
        for i, c in enumerate(cs):
            if c: r[pk(tuple(int(i == j) for j in range(4)))] = c
        return r
    def padd(p, q, s=1):
        r = dict(p)
        for k, x in q.items(): r[k] = r.get(k, 0) + s*x
        return r
    for n in names:
        head, lines = load(n); G = gammamat(n); F = expand(lines, symmetry(G))
        P = {m: {pk(e): c for e, c in d.items() if c} for m, d in F.items()}
        # linear addresses x conj(c), conj: coefficients as integer matrices
        adr = []
        for c in U8:
            for B in (ID4, G):
                C = [[0]*4 for _ in range(4)]
                for j in range(4):
                    x = tuple(B[i][j] for i in range(4)); y = mul(x, conj(c))
                    for i in range(4): C[i][j] = y[i]
                adr.append([lin(r) for r in C]); adr.append([lin(r) if i == 0 else lin([-x for x in r]) for i, r in enumerate(C)])
        g = var; h = [lin(r) for r in G]
        # g conj(h) from the product rule
        neg = lambda p: {k: -x for k, x in p.items()}
        hb = [h[0], neg(h[1]), neg(h[2]), neg(h[3])]
        tab = [[(0, 0, 1), (1, 1, -1), (2, 2, -1), (3, 3, -1)], [(0, 1, 1), (1, 0, 1), (2, 3, 1), (3, 2, -1)], [(0, 2, 1), (1, 3, -1), (2, 0, 1), (3, 1, 1)], [(0, 3, 1), (1, 2, 1), (2, 1, -1), (3, 0, 1)]]
        q = []
        for row in tab:
            t = {}
            for i, j, s in row: t = padd(t, pm(g[i], hb[j]), s)
            q.append(t)
        adr.append(q); adr.append([q[0], neg(q[1]), neg(q[2]), neg(q[3])])
        adr += [[{0: x} if x else {} for x in t] for t in HUR]
        bad = 0
        for A in adr:
            pw = []
            for x in A:
                L = [{0: 1}]
                for _ in range(6): L.append(pm(L[-1], x))
                pw.append(L)
            tot = {}
            for m, f in P.items():
                u = pm(pm(pw[0][m[0]], pw[1][m[1]]), pm(pw[2][m[2]], pw[3][m[3]]))
                if not u: continue
                for k, x in f.items():
                    for l, y in u.items():
                        s = k + l; tot[s] = tot.get(s, 0) + x*y
            bad += any(tot.values())
        check('%s (dictionaries, no flint): F_g vanishes identically at all %d address types' % (n, len(adr)), bad == 0 and len(adr) == 46)


# ---------------------------------------------------------------- consistency with direct censuses (not part of the proof)
def st_census(bound=2):
    rays = sorted({ray(p) for p in product(range(-bound, bound + 1), repeat=4) if any(p)})
    check('control: the eight labels alone have no law, U + {1+i, 1+j} has one', not feasible(U8) and feasible(U8 + [(1, 1, 0, 0), (1, 0, 1, 0)]))
    tot = 0; good = True; where = {ray(mul(o, v)): i for i, o in enumerate(((1, 1, 0, 0), (1, 0, 1, 0), (1, 0, 0, 1))) for v in V4}
    for n in REPS:
        G = gammamat(n); got = {g for g in rays if feasible(U8 + [g, ap(G, g)])}; tot += len(rays)
        want = {g for g in TW if where[ray(ap(G, g))] != where[g]}; good &= got == want
    good &= not any(feasible(U8 + [g]) for g in rays); tot += len(rays)
    check('exact rank census, integer rays with coordinates up to %d (%d rays), four representatives and the identity: laws exactly at the stated rays' % (bound, len(rays)), good, '%d decisions' % tot)
    # all 69 maps on the smaller box
    rays1 = sorted({ray(p) for p in product(range(-1, 2), repeat=4) if any(p)}); good = True; tot = 0
    for M in MAPS:
        if order(M) == 2 or M == ID4: continue
        got = {g for g in rays1 if feasible(U8 + [g, ap(M, g)])}; tot += len(rays1)
        good &= got == {g for g in TW if where[ray(ap(M, g))] != where[g]}
    check('all 68 non-identity maps, the %d rays with coordinates 0, 1, -1' % len(rays1), good, '%d decisions' % tot)


def st_fp(primes=(7, 11, 13)):
    """over F_p, every ray with N != 0: is the Haar vector in the span of the address vectors?"""
    import numpy as np
    MONC = [m for m in MONO if m[0] % 2 == 0]                 # q -> conj(q) symmetry: forms even in q0 suffice
    for p in primes:
        inv = np.array([0] + [pow(x, -1, p) for x in range(1, p)], dtype=np.int64)
        pts = [(1, b, c, d) for b in range(p) for c in range(p) for d in range(p)] + [(0, 1, c, d) for c in range(p) for d in range(p)] + [(0, 0, 1, d) for d in range(p)] + [(0, 0, 0, 1)]
        pts = np.array([x for x in pts if n2(x) % p], dtype=np.int64).T
        def ev(q):
            q = [np.asarray(x) % p for x in q]; pw = []
            for x in q:
                L = [np.ones_like(x)]
                for _ in range(6): L.append(L[-1]*x % p)
                pw.append(L)
            return np.stack([pw[0][m[0]]*pw[1][m[1]] % p*(pw[2][m[2]]*pw[3][m[3]] % p) % p for m in MONC], axis=-1)
        b = np.array([haar192(m) % p for m in MONC], dtype=np.int64)
        for n in REPS:
            G = gammamat(n); law = set()
            for s in range(0, pts.shape[1], 3000):
                g = tuple(pts[:, s:s + 3000]); h = tuple(sum(G[i][j]*g[j] for j in range(4)) for i in range(4)); k = g[0].shape[0]
                rows = [ev(tuple(np.full(k, x) for x in t)) for t in HUR] + [ev(mul(x, conj(c))) for x in (g, h) for c in U8] + [ev(mul(g, conj(h)))]
                M = np.stack(rows, axis=1); E = np.broadcast_to(b, (k, len(MONC))).copy(); r = np.zeros(k, dtype=np.int64); R = M.shape[1]
                for j in range(len(MONC)):
                    mask = (M[:, :, j] != 0) & (np.arange(R)[None, :] >= r[:, None]); has = mask.any(axis=1); w = np.nonzero(has)[0]
                    if len(w) == 0: continue
                    piv = mask[w].argmax(axis=1); rr = r[w]; t = M[w, piv].copy(); M[w, piv] = M[w, rr]; t = t*inv[t[:, j]][:, None] % p; M[w, rr] = t
                    f = M[w, :, j].copy(); f[np.arange(R)[None, :] <= rr[:, None]] = 0
                    M[w] = (M[w] - f[:, :, None]*t[:, None, :]) % p; E[w] = (E[w] - E[w, j][:, None]*t) % p; r[w] += 1
                for i in np.nonzero(~(E != 0).any(axis=1))[0]: law.add(tuple(int(x[i]) for x in g))
            canon = lambda q: tuple(x*pow(next(y % p for y in q if y % p), -1, p) % p for x in q)
            where = {ray(mul(o, v)): i for i, o in enumerate(((1, 1, 0, 0), (1, 0, 1, 0), (1, 0, 0, 1))) for v in V4}
            want = {canon(g) for g in TW if where[ray(ap(G, g))] != where[g]}
            check('F_%d, %s: over all %d rays the solvable ones are exactly the %d expected ones' % (p, n, pts.shape[1], len(want)), law == want)


def st_controls():
    """each altered statement must be rejected"""
    N = n2(GV); s1, s2 = S1S2(GV)
    for n in tuple(REPS) + tuple(INV):
        head, lines = load(n); G = gammamat(n); SY = symmetry(G); L2 = list(lines); i = len(L2)//2; L2[i] = (L2[i][0], L2[i][1], L2[i][2] + 1)
        P = topoly(expand(L2, SY)); A = address_types(hpoly(G))
        check('control %s: with one coefficient changed by 1 some address value is not zero' % n, any(substitute(P, q) != 0 for _, q in A))
    head, lines = load('A1'); P = topoly(expand(lines, symmetry(gammamat('A1'))))
    check('control: the form of A1 does not vanish at the addresses of the map B', any(substitute(P, q) != 0 for _, q in address_types(hpoly(gammamat('B')))))
    check('control: its mean is not C N (S1 + 2 S2)', mean192(P) != N*(s1 + s2*2)*head['C'])
    ev = lambda P, g, q: sum(int(f(*g))*q[0]**m[0]*q[1]**m[1]*q[2]**m[2]*q[3]**m[3] for m, f in P.items())
    g = (1, 0, 1, 0); m = sum(int(f(*g))*haar192(mm_) for mm_, f in P.items())
    check('control: at g = 1+j, where a law exists, the mean of the form of A1 is zero', m == 0)
    head, lines = load('id'); L2 = list(lines); L2[3] = (L2[3][0], L2[3][1], L2[3][2] + 1); P = topoly(expand(L2, [(M, rot4(o)) for M, (o, v) in MAPS.items()]))
    check('control identity: with one coefficient changed some address value is not zero', any(substitute(P, q) != 0 for _, q in address_types(None)))
    check('control: a wrong Haar moment is rejected by the equal-weight law', sum((Fraction(q[1]**2*q[2]**2*q[3]**2, n2(q)**3) for q in O24), Fraction(0)) != Fraction(24*2, 192))


STAGES = {'maps': st_maps, 'identity': st_identity, 'certs': st_certs, 'target': st_target, 'points': st_points, 'assemble': st_assemble, 'involutions': st_involutions,
          'pure': st_pure, 'census': st_census, 'fp': st_fp, 'controls': st_controls}
if __name__ == '__main__':
    todo = sys.argv[1:] or list(STAGES)
    for s in todo:
        print('== stage', s, flush=True)
        try: STAGES[s]()
        except Exception as ex: check('stage %s raised %s: %s' % (s, type(ex).__name__, ex), False)
    print('%d checks, %.0f s' % (COUNT, time.time() - T0))
    print('RESULT:', 'as stated' if OK else 'FAILED'); sys.exit(0 if OK else 1)
