"""Second reader, p3: both added labels on the sixteen lines (R + R s) w, s = +-i+-j+-k, w in V (Proposition 3 of the reviewed note).

Hand derivation checked here.  For signs e = (e1,e2,e3) with e1 e2 e3 = 1 let s = e1 i + e2 j + e3 k.  The odd cubics
vanishing identically on the four lines (R + R s) w are
     A(e,p) = x0^2 sum_m p_m e_m x_m + sum_m p_m x_m^2 sum_{n != m} e_n x_n ,     p1 + p2 + p3 = 0,
a space of dimension 2; in product form A(e,p) = (sum_m p_m e_m x_m) (x0^2 + sum_{m<n} e_m e_n x_m x_n): the linear factor
vanishes on L_s, the quadric on the other three lines L_s i, L_s j, L_s k.  The Haar pairing is
     192 <A(e,p), A(e',p')> = 2 (e.e') (p.p') ,     e.e' = 3 if e = e' and -1 otherwise.
Reason: the part odd in x_m is e_m x_m (p_m x0^2 + p_n x_n^2 + p_l x_l^2); equal products of monomials have 192 x moment 3,
different ones 1, so this part contributes e_m e'_m (3 p.p' + (sum p)(sum p') - p.p') = 2 e_m e'_m p.p'.
Hence rank 2 for every pair (s, s').
"""
from itertools import product, combinations_with_replacement
from math import gcd, isqrt
import random
import sys
import time
from lawlib import *

R = Report('p3  both labels on the sixteen lines')
C = CUBIC_ODD
ev = lambda q: [value(m, q) for m in C]
add = lambda a, b: tuple(x + y for x, y in zip(a, b))
G13 = [[int(192 * haar(add(a, b))) for b in C] for a in C]
pair = lambda A, B: sum(A[i] * G13[i][j] * B[j] for i in range(13) for j in range(13))
at = lambda A, q: sum(a * v for a, v in zip(A, ev(q)))
SIGNS = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
Sdir = [(0,) + e for e in SIGNS]
pt = lambda s, w, x, y: mul((x, y * s[1], y * s[2], y * s[3]), w)     # (x + y s) w

R.head('lines')
R.ok('the four directions are the eight s = +-i+-j+-k up to sign', {ray(s) for s in Sdir} == {ray((0, a, b, c)) for a in (1, -1) for b in (1, -1) for c in (1, -1)})
R.ok('s^2 = -3', all(mul(s, s) == (-3, 0, 0, 0) for s in Sdir))
plucker = lambda a, b: tuple(a[i] * b[j] - a[j] * b[i] for i in range(4) for j in range(i + 1, 4))
def canon(v):
    g = 0
    for x in v:
        g = gcd(g, abs(x))
    f = next(x for x in v if x)
    return tuple((x // g) * (1 if f > 0 else -1) for x in v)
LINES = {(e, w): canon(plucker(pt(s, w, 1, 0), pt(s, w, 0, 1))) for e, s in enumerate(Sdir) for w in V}
R.ok('the sixteen lines are pairwise different', len(set(LINES.values())) == 16)
on = lambda q, e, w: (lambda z: all(z[1 + i] * SIGNS[e][j] == z[1 + j] * SIGNS[e][i] for i in range(3) for j in range(3)))(mul(q, bar(w)))
R.ok('T lies on the four lines L_s V, for each s (each line carries exactly three of the twelve rays)',
     all(any(on(t, e, w) for w in V) for e in range(4) for t in T) and all(sum(on(t, e, w) for t in T) == 3 for e in range(4) for w in V))
R.ok('w cbar is a Hurwitz ray for w in V, c in U, so it lies on some L_s w\'\'', all(ray(mul(w, bar(c))) in set(map(ray, T)) for w in V for c in U))
R.ok('no norm-2 ray lies on one of the sixteen lines', not any(on(r, e, w) for r in N2 for e in range(4) for w in V))
rnd = random.Random(31)
okk = True
for _ in range(400):
    e, w = rnd.randrange(4), rnd.choice(V)
    x, y = rnd.randint(-20, 20), rnd.randint(-20, 20)
    if x == y == 0:
        continue
    g = pt(Sdir[e], w, x, y)
    okk &= all(any(on(mul(g, bar(c)), e, w2) for w2 in V) for c in U)
R.ok('g = (x + y s) w: every g cbar lies on the four lines L_s V (400 random points)', okk)
# as an identity: g cbar = (x + y s)(w cbar) and w cbar = (a + b s) w'' ; check the 4*4*8 products are of this shape
R.ok('identity form: for all s, w, c there are w\'\' and integers a,b, m with m w cbar = (a + b s) w\'\' ',
     all(any(on(mul(w, bar(c)), e, w2) for w2 in V) for e in range(4) for w in V for c in U))

R.head('the space Y_s')
def restrict(A, s, w):
    """coefficients of the binary cubic A((x + y s) w) in x^3, x^2 y, x y^2, y^3"""
    a, b = pt(s, w, 1, 0), pt(s, w, 0, 1)
    out = [0] * 4
    for coeff, m in zip(A, C):
        if not coeff:
            continue
        poly = [1]
        for k in range(4):
            for _ in range(m[k]):
                new = [0] * (len(poly) + 1)
                for d, c in enumerate(poly):
                    new[d] += c * a[k]
                    new[d + 1] += c * b[k]
                poly = new
        for d, c in enumerate(poly):
            out[d] += coeff * c
    return out
unit13 = [[int(i == j) for j in range(13)] for i in range(13)]
Y = []
for e, s in enumerate(Sdir):
    rows = []
    for w in V:
        cols = [restrict(A, s, w) for A in unit13]
        rows += [[cols[j][d] for j in range(13)] for d in range(4)]
    Y.append(null_int(rows, 13))
R.ok('dim Y_s = 2 for the four s (vanishing of the restricted binary cubics as polynomials)', [len(y) for y in Y] == [2] * 4)
def Aform(e, p):
    d = {}
    for m in range(3):
        k = [2, 0, 0, 0]; k[1 + m] += 1
        d[tuple(k)] = d.get(tuple(k), 0) + p[m] * SIGNS[e][m]
        for n in range(3):
            if n != m:
                k = [0, 0, 0, 0]; k[1 + m] += 2; k[1 + n] += 1
                d[tuple(k)] = d.get(tuple(k), 0) + p[m] * SIGNS[e][n]
    return [d.get(m, 0) for m in C]
P2 = [(0, 1, -1), (-2, 1, 1)]
R.ok('Y_s equals the explicit space {A(e,p) : p1+p2+p3 = 0}', all(rank_int(Y[e] + [Aform(e, p) for p in P2]) == 2 and rank_int([Aform(e, p) for p in P2]) == 2 for e in range(4)))
def poly_mul(P, Q):
    out = {}
    for a, x in P.items():
        for b, y in Q.items():
            out[add(a, b)] = out.get(add(a, b), 0) + x * y
    return {k: v for k, v in out.items() if v}
def linear(e, p):
    return {V[1 + m]: p[m] * SIGNS[e][m] for m in range(3) if p[m]}
def quadric(e):
    d = {(2, 0, 0, 0): 1}
    for m in range(3):
        for n in range(m + 1, 3):
            d[add(V[1 + m], V[1 + n])] = SIGNS[e][m] * SIGNS[e][n]
    return d
val = lambda P, q: sum(x * value(m, q) for m, x in P.items())
R.ok('product form: A(e,p) = (sum p_m e_m x_m)(x0^2 + sum e_m e_n x_m x_n) as polynomials',
     all(poly_mul(linear(e, p), quadric(e)) == {m: x for m, x in zip(C, Aform(e, p)) if x} for e in range(4) for p in P2))
R.ok('the linear factor vanishes on L_s, the quadric on L_s i, L_s j, L_s k (three points per line decide a binary quadratic)',
     all(val(linear(e, p), pt(s, V[0], x, y)) == 0 for e, s in enumerate(Sdir) for p in P2 for x, y in ((1, 0), (0, 1)))
     and all(val(quadric(e), pt(s, w, x, y)) == 0 for e, s in enumerate(Sdir) for w in V[1:] for x, y in ((1, 0), (0, 1), (1, 1))))
R.ok('Y_s vanishes on T', all(at(A, t) == 0 for y in Y for A in y for t in T))
six = [(1, 0), (0, 1), (1, 1), (1, -1), (1, 2), (2, 1)]
R.ok('six points per line suffice: they are pairwise non-proportional and a nonzero binary cubic has at most 3 zeros',
     all(a[0] * b[1] != a[1] * b[0] for i, a in enumerate(six) for b in six[:i]))
R.ok('same space from the six points', all(rank_int(null_int([ev(pt(s, w, x, y)) for w in V for x, y in six], 13) + Y[e]) == 2 for e, s in enumerate(Sdir)))
R.ok('control: for s = j+k the same construction gives a space that does not vanish on T or has another dimension',
     (lambda y: not (len(y) == 2 and all(at(A, t) == 0 for A in y for t in T)))(null_int([ev(pt((0, 0, 1, 1), w, x, z)) for w in V for x, z in six], 13)))

R.head('Haar pairing Y_s x Y_s\'')
rk = {}
okf = True
for e in range(4):
    for f in range(4):
        ee = sum(SIGNS[e][m] * SIGNS[f][m] for m in range(3))
        okf &= ee == (3 if e == f else -1)
        for p in P2:
            for q in P2:
                okf &= pair(Aform(e, p), Aform(f, q)) == 2 * ee * sum(a * b for a, b in zip(p, q))
        rk[e, f] = rank_int([[pair(A, B) for B in Y[f]] for A in Y[e]])
R.ok('192 <A(e,p), A(e\',p\')> = 2 (e.e\') (p.p\') for all 16 pairs (s,s\'), with e.e\' = 3 or -1', okf)
R.ok('rank 2 for all 16 pairs', set(rk.values()) == {2} and len(rk) == 16)
R.ok('Gram matrix 6 p.p\' for s = s\'', all(pair(Aform(e, p), Aform(e, q)) == 6 * sum(a * b for a, b in zip(p, q)) for e in range(4) for p in P2 for q in P2))
R.ok('Gram matrix diag(-4,-12) for eta = (1,-1,-1) in the basis (0,1,-1), (-2,1,1)',
     [[pair(Aform(0, p), Aform(1, q)) for q in P2] for p in P2] == [[-4, 0], [0, -12]])

R.head('law side of the identity on random label pairs of the lines')
okv = True
for _ in range(300):
    e, f = rnd.randrange(4), rnd.randrange(4)
    w, w2 = rnd.choice(V), rnd.choice(V)
    g = pt(Sdir[e], w, rnd.randint(-9, 9), rnd.randint(1, 9))
    h = pt(Sdir[f], w2, rnd.randint(-9, 9), rnd.randint(1, 9))
    for A in Y[e]:
        for B in Y[f]:
            for x, y in [(g, c) for c in U] + [(c, g) for c in U] + [(h, c) for c in U] + [(c, h) for c in U] + [(g, g), (h, h)] + [(c, d) for c in U for d in U]:
                q = mul(x, bar(y))
                okv &= at(A, q) * at(B, q) == 0
R.ok('A B vanishes at every address except g hbar and h gbar (300 random pairs, all A in Y_s, B in Y_s\')', okv)

R.head('direct search for a counterexample on the lines')
# points (x + y s) w up to sign: small integers x, y and points of square norm x^2 + 3 y^2 = n^2
B = int(sys.argv[1]) if len(sys.argv) > 1 else 3
param = {(x, y) for x in range(-B, B + 1) for y in range(0, B + 1) if gcd(x, y) == 1 and (y > 0 or x > 0)}
squares = {(x, y) for x in range(-60, 61) for y in range(1, 36) if gcd(x, y) == 1 and isqrt(x * x + 3 * y * y) ** 2 == x * x + 3 * y * y}
small_sq = sorted(squares, key=lambda t: (t[0] ** 2 + 3 * t[1] ** 2, t))[:14]
R.note('square-norm points used (x, y, sqrt(x^2+3y^2)): ' + str([(x, y, isqrt(x * x + 3 * y * y)) for x, y in small_sq]))
param |= set(small_sq)
pts = sorted({ray(pt(s, w, x, y)) for s in Sdir for w in V for x, y in param})
# symmetry: x -> o x obar v keeps U and the Haar functional; use it on the first label
act = [(o, v) for o in O24 for v in V]
image = lambda a, q: ray(mul(mul(mul(a[0], q), bar(a[0])), a[1]))
pos = set(pts)
seen, reps = set(), []
for q in pts:
    if q in seen:
        continue
    orb = {image(a, q) for a in act}
    seen |= orb
    reps.append(q)
R.note('%d rays on the lines, %d classes under the 96 maps' % (len(pts), len(reps)))
t0 = time.time()
fast = slow = 0
laws = []
for g in reps:
    base = set(address_set(U + (g,)))
    for h in pts:
        A = set(base)
        for c in U:
            q = mul(h, bar(c))
            A.add(ray(q)); A.add(ray(bar(q)))
        q = mul(g, bar(h))
        A.add(ray(q)); A.add(ray(bar(q)))
        A = sorted(A)
        if no_law_fast(A):
            fast += 1
        else:
            slow += 1
            if decide_rays(A)[0] == 'law':
                laws.append((g, h))
R.ok('no pair with the first label in a class representative and the second any of the rays has a law', not laws,
     '%d pairs: %d by the modular rank criterion, %d by exact certificates, %.0f s' % (fast + slow, fast, slow, time.time() - t0))
g = pt(Sdir[0], V[0], 1, 4)
R.ok('the example 1+4(i+j+k) (norm 49) against itself and its three right translates: no law',
     nrm(g) == 49 and all(decide(U + (g, mul(g, v)))[0] == 'none' for v in V))
R.done()
