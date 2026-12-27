"""Second reader, p7: a stronger slice than the reviewed note (its Propositions 1, 2 and 3 are special cases).

Claim.  Let g lie on one of the sixteen lines (R + R s) w  (s = +-i +-j +-k, w in V = {1, i, j, k}) and let h be ANY
nonzero real quaternion.  Then there is no law (real, signed, possibly asymmetric) on U u {g, h}.

Exact proof steps carried out here (everything over Z or Q, certificates multiplied out in plain Python integers):
 A  conjugation by V and right translation reduce to s = i + j + k and w = 1, so g = x + y s;
 B  Y = {x0^2 (p.x) + sum_m p_m x_m^2 (x1+x2+x3 - x_m) : p1+p2+p3 = 0} is two-dimensional and vanishes on the four lines
    L_s V; hence Y is contained in A_g and Y vanishes on T.  With a law, <A,B> = lambda A(P) B(P) for A in Y, B in A_h,
    P = g hbar.  Choose A0 != 0 in Y with A0(P) = 0:  (*)  A0 is orthogonal to A_h.  (*) only involves h.
 C  six explicit families B_i(h; q), polynomial in h, lie in A_h for every h (identity checked);  (*) forces the 6 x 2
    matrix <Y_a, B_i(h)> to have rank <= 1, so its fifteen 2 x 2 minors vanish at h;
 D  N(h)^5 h0 h1 h2 h3 is a combination of these minors (explicit cofactors, identity checked): some coordinate of h is 0;
 E  A_{hv} = A_h for v in V, so one may take h0 = 0; there the minors have finitely many real common zeros, all rational;
 F  among these rays and their translates (*) holds for exactly twelve rays H;
 G  for h in H the remaining conditions leave finitely many g on the line; each such pair is decided exactly.
"""
import time
from fractions import Fraction
from itertools import product
from math import gcd
from flint import fmpz_mat, nmod_mat, fmpz_poly, fmpz_mpoly_ctx, Ordering
from lawlib import (mul, bar, nrm, ray, V, U, T, N2, CUBIC_ODD, haar, value, decide, no_law_fast, address_set,
                  rank_int, null_int, Report, SEXTIC, HAAR192)

R_ = Report('p7: one added label on a line, the other arbitrary')
t0 = time.time()
S = (0, 1, 1, 1)
C = CUBIC_ODD


# ---------- plain integer polynomial arithmetic (dict exponent tuple -> int) ----------
def padd(P, Q, s=1):
    R = dict(P)
    for k, v in Q.items():
        R[k] = R.get(k, 0) + s * v
    return {k: v for k, v in R.items() if v}


def pmul(P, Q):
    R = {}
    for a, x in P.items():
        for b, y in Q.items():
            k = tuple(i + j for i, j in zip(a, b))
            R[k] = R.get(k, 0) + x * y
    return {k: v for k, v in R.items() if v}


def ppow(P, n, nv):
    R = {(0,) * nv: 1}
    for _ in range(n):
        R = pmul(R, P)
    return R


def pval(P, h):
    s = 0
    for a, x in P.items():
        for t, k in zip(h, a):
            x *= t ** k
        s += x
    return s


def monos(n):
    return [(a, b, c, n - a - b - c) for a in range(n + 1) for b in range(n + 1 - a) for c in range(n + 1 - a - b)]


def substitute(cubic, L, nv):
    """cubic given on the 13 monomials, L = four linear forms (dicts in nv variables)"""
    R = {}
    for x, m in zip(cubic, C):
        if x:
            P = {(0,) * nv: x}
            for k in range(4):
                for _ in range(m[k]):
                    P = pmul(P, L[k])
            R = padd(R, P)
    return R


# ---------- A ----------
R_.head('A. reductions')
Uset = set(U)
R_.ok('U v = U as rays for v in V', all({ray(mul(u, v)) for u in U} == Uset for v in V))
R_.ok('v U vbar = U as rays for v in V', all({ray(mul(mul(v, u), bar(v))) for u in U} == Uset for v in V))
signs = [(0, a, b, c) for a in (1, -1) for b in (1, -1) for c in (1, -1)]
img = {mul(mul(v, S), bar(v)) for v in V}
R_.ok('every s = +-i+-j+-k is +- v (i+j+k) vbar', all(t in img or tuple(-x for x in t) in img for t in signs), len(img))
lines = {}
for v in V:
    s2 = ray(mul(mul(v, S), bar(v)))
    for w in V:
        lines[s2, w] = 1
R_.ok('16 pairs (s up to sign, w)', len(lines) == 16)
R_.ok('T lies on the four lines L_s V', all(any(ray(mul(t, bar(w)))[1] == ray(mul(t, bar(w)))[2] == ray(mul(t, bar(w)))[3] for w in V)
                                           for t in T))


# ---------- B ----------
R_.head('B. the plane Y')


def yform(p):
    d = {}
    for m in range(3):
        k = [2, 0, 0, 0]
        k[1 + m] += 1
        d[tuple(k)] = d.get(tuple(k), 0) + p[m]
        for n in range(3):
            if n != m:
                k = [0, 0, 0, 0]
                k[1 + m] += 2
                k[1 + n] += 1
                d[tuple(k)] = d.get(tuple(k), 0) + p[m]
    return [d.get(m, 0) for m in C]


Y = [yform((1, -1, 0)), yform((0, 1, -1))]
R_.ok('dim Y = 2', rank_int(Y) == 2)


def line_forms(v0, v1):
    """coordinates of x v0 + y v1 as linear forms in (x, y)"""
    return [{k: c for k, c in (((1, 0), v0[i]), ((0, 1), v1[i])) if c} for i in range(4)]


R_.ok('Y vanishes identically on (x + y s) w, w in V', all(substitute(A, line_forms(w, mul(S, w)), 2) == {} for A in Y for w in V))
R_.ok('w cbar lies on L_s V, so g cbar does for g on L_s',
      all(any(ray(mul(mul(w, bar(c)), bar(w2)))[1:] in ((1, 1, 1), (-1, -1, -1)) for w2 in V) for w in V for c in U))
H13 = [[192 * haar(tuple(a + b for a, b in zip(m, n))) for n in C] for m in C]
if any(x.denominator != 1 for r in H13 for x in r):
    raise ArithmeticError('192 H is not integral')
H13 = [[int(x) for x in r] for r in H13]
YH = [[sum(A[i] * H13[i][j] for i in range(13)) for j in range(13)] for A in Y]      # the functionals 192 <A, .>

# ---------- C ----------
R_.head('C. families B(h; q) in A_h')


def lin(c):
    """coordinates of h cbar as linear forms in h"""
    out = []
    for k in range(4):
        d = {}
        for i in range(4):
            x = mul(V[i], bar(c))[k]
            if x:
                d[V[i]] = x
        out.append(d)
    return out


LC = {c: lin(c) for c in U}
SUB = {}
for c in U:
    for n, m in enumerate(C):
        SUB[c, n] = substitute([int(k == n) for k in range(13)], LC[c], 4)


def families(e):
    """all B(h; q) = sum b[a, n] h^a C_n(q), |a| = e, with B(h; h cbar) = 0 identically for c in U"""
    keys = [(a, n) for a in monos(e) for n in range(13)]
    pos = {k: i for i, k in enumerate(keys)}
    rows = {}
    for ci, c in enumerate(U):
        for (a, n), j in pos.items():
            for b, x in SUB[c, n].items():
                k = (ci,) + tuple(i + l for i, l in zip(a, b))
                r = rows.setdefault(k, {})
                r[j] = r.get(j, 0) + x
    M = [[r.get(j, 0) for j in range(len(keys))] for r in rows.values()]
    return keys, pos, null_int(M, len(keys))


def as_polys(keys, v):
    """thirteen polynomials in h, the coefficients of the cubic monomials"""
    P = [{} for _ in range(13)]
    for (a, n), x in zip(keys, v):
        if x:
            P[n][a] = x
    return P


k4, p4, s4 = families(4)
k6, p6, s6 = families(6)
rows = []
for v in s4:
    for mon in monos(2):
        r = [0] * len(k6)
        for (a, n), x in zip(k4, v):
            if x:
                r[p6[tuple(i + l for i, l in zip(a, mon)), n]] += x
        rows.append(r)
rk = rank_int(rows)
new = []
for v in s6:
    if rank_int(rows + new + [v]) > rk + len(new):
        new.append(v)
R_.note('dimension of the families: degree 4: %d, degree 6: %d, of which %d are not multiples of degree 4'
        % (len(s4), len(s6), len(new)))
B = [as_polys(k4, v) for v in s4] + [as_polys(k6, v) for v in new]
good = True
for P in B:
    for c in U:
        tot = {}
        for n in range(13):
            if P[n]:
                tot = padd(tot, pmul(P[n], SUB[c, n]))
        good &= (tot == {})
R_.ok('B_i(h; h cbar) = 0 as a polynomial in h, 6 families x 8 labels', good and len(B) == 6)
PAIR = []
for P in B:
    f = []
    for a in range(2):
        tot = {}
        for n in range(13):
            if YH[a][n] and P[n]:
                tot = padd(tot, {k: x * YH[a][n] for k, x in P[n].items()})
        f.append(tot)
    PAIR.append(f)
MIN = []
for i in range(6):
    for j in range(i):
        MIN.append(padd(pmul(PAIR[i][0], PAIR[j][1]), pmul(PAIR[i][1], PAIR[j][0]), -1))
for q in range(len(MIN)):
    g = 0
    for x in MIN[q].values():
        g = gcd(g, x)
    MIN[q] = {k: x // g for k, x in MIN[q].items()}
DEG = [sum(next(iter(m))) for m in MIN]
R_.note('fifteen minors, degrees %s' % sorted(DEG))

# ---------- D ----------
R_.head('D. N^5 h0 h1 h2 h3 in the ideal of the minors')
NORM = {(2, 0, 0, 0): 1, (0, 2, 0, 0): 1, (0, 0, 2, 0): 1, (0, 0, 0, 2): 1}
TARGET = pmul(ppow(NORM, 5, 4), {(1, 1, 1, 1): 1})
D = 14
mon14 = monos(D)
where = {m: i for i, m in enumerate(mon14)}
gen, rowsD = [], []
for q in range(15):
    for mon in monos(D - DEG[q]):
        r = [0] * len(mon14)
        for a, x in MIN[q].items():
            r[where[tuple(i + l for i, l in zip(a, mon))]] = x
        gen.append((q, mon))
        rowsD.append(r)
PR = 2147483647
tr = nmod_mat(len(mon14), len(rowsD), [rowsD[j][i] % PR for i in range(len(mon14)) for j in range(len(rowsD))], PR)
E1, rkD = tr.rref()
piv_rows = [next(j for j in range(len(rowsD)) if int(E1[r, j])) for r in range(rkD)]
sub = nmod_mat(rkD, len(mon14), [rowsD[j][i] % PR for j in piv_rows for i in range(len(mon14))], PR)
E2, rk2 = sub.rref()
piv_cols = [next(i for i in range(len(mon14)) if int(E2[r, i])) for r in range(rk2)]
R_.note('degree 14: %d products, %d monomials, rank %d mod 2^31-1  (%.0f s)' % (len(rowsD), len(mon14), rkD, time.time() - t0))
A = fmpz_mat(rkD, rkD, [rowsD[j][i] for i in piv_cols for j in piv_rows])
b = fmpz_mat(rkD, 1, [TARGET.get(mon14[i], 0) for i in piv_cols])
X = A.solve(b)
cof = [X[i, 0] for i in range(rkD)]
den = 1
for x in cof:
    q = int(x.q)
    den = den * q // gcd(den, q)
num = [int(x.p) * (den // int(x.q)) for x in cof]
tot = {}
for y, j in zip(num, piv_rows):
    if y:
        q, mon = gen[j]
        for a, x in MIN[q].items():
            k = tuple(i + l for i, l in zip(a, mon))
            tot[k] = tot.get(k, 0) + x * y
tot = {k: x for k, x in tot.items() if x}
R_.ok('den * N^5 h0h1h2h3 = sum cofactor * minor (multiplied out in integers)', tot == {k: den * x for k, x in TARGET.items()},
      'den has %d digits, %d nonzero cofactor terms' % (len(str(den)), sum(1 for y in num if y)))
bad = dict(tot)
bad[(5, 3, 3, 3)] = bad.get((5, 3, 3, 3), 0) + 1
R_.ok('control: one coefficient changed, the identity fails', bad != {k: den * x for k, x in TARGET.items()})

# ---------- E ----------
R_.head('E. real common zeros of the minors with h0 = 0')


def sturm_real_roots(cs):
    """number of distinct real roots of a rational polynomial (coefficients low to high)"""
    def trim(p):
        while p and p[-1] == 0:
            p = p[:-1]
        return p
    f = trim([Fraction(x) for x in cs])
    g = trim([i * x for i, x in enumerate(f)][1:])
    seq = [f, g]
    while seq[-1]:
        a, b_ = list(seq[-2]), seq[-1]
        while len(a) >= len(b_):
            q = a[-1] / b_[-1]
            for i in range(len(b_)):
                a[len(a) - len(b_) + i] -= q * b_[i]
            a = a[:-1]
            a = trim(a) if a and a[-1] == 0 else a
        a = trim(a)
        if not a:
            break
        seq.append([-x for x in a])
    seq = [p for p in seq if p]

    def var(sgns):
        s_ = [x for x in sgns if x]
        return sum(1 for x, y in zip(s_, s_[1:]) if x * y < 0)
    at_inf = [1 if p[-1] > 0 else -1 for p in seq]
    at_minf = [(1 if p[-1] > 0 else -1) * (-1) ** (len(p) - 1) for p in seq]
    return var(at_minf) - var(at_inf)


R_.ok('control: Sturm count on x^2+x+1, x^2-2, x^3-x, x^4+1, (x-1)^2(x+3)',
      [sturm_real_roots(p) for p in ([1, 1, 1], [-2, 0, 1], [0, -1, 0, 1], [1, 0, 0, 0, 1], [3, -5, 1, 1])] == [0, 2, 3, 0, 2])


def rational_real_roots(poly):
    """all real roots of a nonzero fmpz_poly; raises if a real root is irrational"""
    out = []
    c, fs = poly.factor()
    for f, k in fs:
        cs = [int(x) for x in f.coeffs()]
        if len(cs) == 2:
            out.append(Fraction(-cs[0], cs[1]))
        elif len(cs) > 2 and sturm_real_roots(cs):
            raise ArithmeticError('irrational real root of %s' % f)
    return sorted(out)


ctx = fmpz_mpoly_ctx.get(('u', 'v'), Ordering.lex)
SEC = [{a[1:]: x for a, x in m.items() if a[0] == 0} for m in MIN]
SEC = [m for m in SEC if m]
F2 = [ctx.from_dict({(a[0], a[1]): x for a, x in m.items()}) for m in SEC]                    # chart h3 = 1
G = None
for i in range(len(F2)):
    for j in range(i):
        r = F2[i].resultant(F2[j], 'v')
        if r != 0:
            G = r if G is None else G.gcd(r)
gu = {}
for k, x in G.to_dict().items():
    if k[1]:
        raise ArithmeticError('v not eliminated')
    gu[k[0]] = int(x)
gu = fmpz_poly([gu.get(i, 0) for i in range(max(gu) + 1)])
us = rational_real_roots(gu)
R_.note('chart h3 = 1: gcd of the resultants has real roots u = %s' % ', '.join(map(str, us)))
pts = set()


def common_roots(polys):
    g = fmpz_poly([])
    for p in polys:
        g = g.gcd(p)
    if g == 0:
        raise ArithmeticError('a whole line of common zeros')
    return rational_real_roots(g)


def specialise(m, vals):
    """substitute rational values for all but one of the three section variables; vals has one None; returns fmpz_poly"""
    pos_ = vals.index(None)
    d = {}
    for a, x in m.items():
        z = Fraction(x)
        for i, t in enumerate(vals):
            if i != pos_:
                z *= Fraction(t) ** a[i]
        d[a[pos_]] = d.get(a[pos_], 0) + z
    top = max(d)
    l = 1
    for z in d.values():
        l = l * z.denominator // gcd(l, z.denominator)
    return fmpz_poly([int(d.get(i, Fraction(0)) * l) for i in range(top + 1)])


def add_point(h):
    l = 1
    for z in h:
        l = l * Fraction(z).denominator // gcd(l, Fraction(z).denominator)
    pts.add(ray(tuple(int(Fraction(z) * l) for z in h)))


for u in us:
    for v in common_roots([specialise(m, [u, None, 1]) for m in SEC]):
        add_point((0, u, v, 1))
for u in common_roots([specialise(m, [None, 1, 0]) for m in SEC]):                             # chart h3 = 0, h2 = 1
    add_point((0, u, 1, 0))
if all(pval(m, (1, 0, 0)) == 0 for m in SEC):                                                  # the last point
    add_point((0, 1, 0, 0))
R_.ok('every listed ray is a common zero of the fifteen minors', all(pval(m, h) == 0 for m in MIN for h in pts))
R_.ok('number of rays with h0 = 0', len(pts) == 12, sorted(pts))

# ---------- F ----------
R_.head('F. the rays where (*) really holds')
ZERO = {ray(mul(h, v)) for h in pts for v in V}
R_.ok('for each coordinate m some v in V moves it to position 0',
      all(any(abs(mul(tuple(int(k == m) for k in range(4)), v)[0]) == 1 for v in V) for m in range(4)))


def eh_rows(h):
    return [[value(m, mul(h, bar(c))) for m in C] for c in U]


Hs = {}
for h in sorted(ZERO):
    E = eh_rows(h)
    r, r2 = rank_int(E), rank_int(E + YH)
    if r2 < r + 2:
        # A0 = a Y1 + b Y2 with 192 <A0, .> in the span of the evaluation rows
        ker = null_int([[E[i][n] for i in range(8)] + [YH[0][n], YH[1][n]] for n in range(13)], 10)
        ab = [(v[8], v[9]) for v in ker if (v[8], v[9]) != (0, 0)]
        if r2 != r + 1 or rank_int([list(x) for x in ab]) != 1:
            raise ArithmeticError('two-dimensional intersection at %s' % (h,))
        g = gcd(ab[0][0], ab[0][1])
        Hs[h] = (ab[0][0] // g, ab[0][1] // g)
R_.ok('28 candidate rays: V, N2 and twelve rays of norm 9', len(ZERO) == 28 and set(V) <= ZERO and set(N2) <= ZERO
      and {nrm(h) for h in ZERO if h not in V and h not in N2} == {9})
R_.ok('(*) holds for exactly the twelve rays of norm 9', set(Hs) == {h for h in ZERO if h not in V and h not in N2}, sorted(Hs))
R_.ok('these are the rays (s v sbar) v2, v in {i,j,k}, v2 in V',
      set(Hs) == {ray(mul(mul(mul(S, v), bar(S)), v2)) for v in V[1:] for v2 in V})

# ---------- G ----------
R_.head('G. the twelve remaining h')


def binary_roots(polys):
    """common real zeros (x : y) of binary forms given as dicts; None if all forms are identically zero"""
    polys = [p for p in polys if p]
    if not polys:
        return None
    out = []
    if all(sum(x for a, x in p.items() if a[1] == 0) == 0 for p in polys):
        out.append((1, 0))
    one = []
    for p in polys:
        d = {}
        for a, x in p.items():
            d[a[0]] = d.get(a[0], 0) + x
        one.append(fmpz_poly([d.get(i, 0) for i in range(max(d) + 1)]))
    for z in common_roots(one):                                                                # y = 1
        out.append((z.numerator, z.denominator))
    return out


todo, kinds = [], {'isolated': 0, 'whole line': 0}
for h, (a, b_) in sorted(Hs.items()):
    A0 = [a * p + b_ * q for p, q in zip(Y[0], Y[1])]
    L = line_forms(bar(h), mul(S, bar(h)))
    f0 = substitute(A0, L, 2)
    roots = binary_roots([f0])
    if roots is not None:
        kinds['isolated'] += 1
    else:
        kinds['whole line'] += 1
        # A1 outside R A0: B(P) = 0 for every B in A_h orthogonal to A1
        A1 = Y[0] if b_ else Y[1]
        A1H = YH[0] if b_ else YH[1]
        ah = null_int(eh_rows(h), 13)
        kb = null_int(eh_rows(h) + [A1H], 13)
        if len(kb) != len(ah) - 1:
            raise ArithmeticError('A1 is orthogonal to A_h')
        roots = binary_roots([substitute(k, L, 2) for k in kb])
        if roots is None:
            raise ArithmeticError('no condition left at %s' % (h,))
    for x, y in roots:
        todo.append((ray(tuple(x * p + y * q for p, q in zip((1, 0, 0, 0), S))), h, roots is not None))
R_.note('twelve h: %d with isolated zeros of A0 on the line, %d where A0 vanishes on the whole line' % (kinds['isolated'], kinds['whole line']))
R_.note('pairs left: ' + ', '.join('%s & %s' % (g, h) for g, h, _ in todo))
R_.ok('each remaining pair: exact decision "no law"', all(decide(U + (g, h))[0] == 'none' for g, h, _ in todo), '%d pairs' % len(todo))

# ---------- direct search ----------
R_.head('H. direct search for a counterexample, g on L_s and h arbitrary (does not use A to G)')
gs = sorted({ray((x, y, y, y)) for x in range(-7, 8) for y in range(-7, 8) if (x, y) != (0, 0)})
hs = sorted({ray((a, b_, c, d)) for a in range(-2, 3) for b_ in range(-2, 3) for c in range(-2, 3) for d in range(-2, 3)
             if (a, b_, c, d) != (0, 0, 0, 0)})
cnt = {'mod p': 0, 'exact': 0, 'law': 0}
for g in gs:
    if abs(g[0]) > 3 or abs(g[1]) > 3:
        continue
    for h in hs:
        rays = address_set(U + (g, h))
        if no_law_fast(rays):
            cnt['mod p'] += 1
        elif decide(U + (g, h))[0] == 'none':
            cnt['exact'] += 1
        else:
            cnt['law'] += 1
for g in gs:
    for h in Hs:
        cnt['law' if decide(U + (g, h))[0] == 'law' else 'exact'] += 1
R_.ok('no law found', cnt['law'] == 0, cnt)
R_.ok('control: the same decision finds a law for (1+i, 1+j)', decide(U + ((1, 1, 0, 0), (1, 0, 1, 0)))[0] == 'law')

# ---------- census over small prime fields ----------
R_.head('I. census over F_7, F_11, F_13: g on L_s, h any non-isotropic point (consistency only, not used in the proof)')


def law_mod(labels, p):
    A_ = set()
    for x in labels:
        for y in labels:
            q = [z % p for z in mul(x, bar(y))]
            i = pow(next(z for z in q if z), -1, p)
            A_.add(tuple(z * i % p for z in q))
    rows_ = [value(m, a) % p for a in A_ for m in SEXTIC]
    n = len(A_)
    return nmod_mat(n, 84, rows_, p).rank() == nmod_mat(n + 1, 84, rows_ + [x % p for x in HAAR192], p).rank()


R_.ok('control: the modular test finds the law for (1+i, 1+j) mod 13', law_mod(U + ((1, 1, 0, 0), (1, 0, 1, 0)), 13))
for p in (7, 11, 13):
    glist = [g for g in [(1, 0, 0, 0)] + [(x, 1, 1, 1) for x in range(p)] if nrm(g) % p]
    n = laws = 0
    for a in range(4):
        for rest in product(range(p), repeat=3 - a):
            h = (0,) * a + (1,) + rest
            if nrm(h) % p:
                for g in glist:
                    n += 1
                    laws += law_mod(U + (g, h), p)
    R_.ok('F_%d: no law on the slice' % p, laws == 0, '%d pairs' % n)

# ---------- condition (*) scanned directly over prime fields ----------
R_.head('J. condition (*) scanned directly on P^3(F_p) by ranks (independent of C to F)')
for p in (7, 11, 13, 17, 19, 23):
    red = set()
    for h in Hs:
        i = pow(next(z for z in h if z % p), -1, p)
        red.add(tuple(z * i % p for z in h))
    YHp = [x % p for r in YH for x in r]
    found, n = set(), 0
    for a in range(4):
        for rest in product(range(p), repeat=3 - a):
            h = (0,) * a + (1,) + rest
            if nrm(h) % p == 0:
                continue
            n += 1
            E = [x % p for r in eh_rows(h) for x in r]
            if nmod_mat(10, 13, E + YHp, p).rank() < nmod_mat(8, 13, E, p).rank() + 2:
                found.add(h)
    R_.ok('F_%d: (*) holds exactly at the twelve reductions' % p, found == red and len(red) == 12, '%d non-isotropic points' % n)
R_.note('elapsed %.0f s' % (time.time() - t0))
R_.done()
