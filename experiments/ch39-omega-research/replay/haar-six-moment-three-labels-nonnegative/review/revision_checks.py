"""Checks made while the note was revised: every sentence that was added or changed after the review, recomputed with own code.
No code shared with the other programs of this directory.  Everything is exact (integers, fractions, Z[sqrt 2], prime fields, integer polynomials).
Parts (the numbers are the sections of haar-six-moment-three-labels-nonnegative.md):
  notation   3: eps_x in 4b and 4d, the numbering e_x = x in 4f
  oneform    3: class 4e, one single form settles each of the 864 cases
  places     4: the 82015 placements, 72 of them pass lemmas 4 and 5, none passes with the group condition
  limit      6: three labels with per = 0 at all label addresses
  records    7.1: classes, orbits, number of records; three labels with coinciding addresses
  smallp     7.2: p = 3 and p = 5, the row p = 7 with the laws of repeated classes
  axes       8: three labels turning about the three axes, 8000 triples
  blocks     9: dimensions of the spaces of forms used there
usage: python3 -B revision_checks.py [part ...]      (all parts: about three minutes)      Reads no file, writes no file."""
import sys, time
from fractions import Fraction as F
from math import gcd, isqrt
from itertools import product, permutations, combinations, combinations_with_replacement
from collections import Counter
import flint
from flint import fmpz_mpoly_ctx, Ordering, fmpq_mat, fmpq

OK = True
def say(name, cond, extra=''):
    global OK
    OK &= bool(cond); print(('ok   ' if cond else 'FAIL ')+name, extra, flush=True)

# ------------------------------------------------------------------ quaternions, monomials, ranks
def mul(p, q):
    a, b, c, d = p; e, f, g, h = q
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g, a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)
def bar(p): return (p[0], -p[1], -p[2], -p[3])
def norm(p): return sum(x*x for x in p)
def ray(p):
    """primitive integer vector, first non-zero entry positive"""
    l = 1
    for x in p: d = F(x).denominator; l = l*d//gcd(l, d)
    v = [int(F(x)*l) for x in p]; g = 0
    for x in v: g = gcd(g, x)
    g = g if next(x for x in v if x) > 0 else -g
    return tuple(x//g for x in v)
def sym(p): return min(ray(p), ray(bar(p)))                       # ray modulo inversion
ONE = (1, 0, 0, 0); AX = ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)); K = (ONE,)+AX
H = (1, 1, 1, 1); H2 = ray(mul(H, H)); HP = (ONE, H, H2)
U = [(1, a, b, c) for a in (1, -1) for b in (1, -1) for c in (1, -1)]
T = [ray(x) for x in K]+[ray(u) for u in U]
O = sorted(set(T) | {ray(mul(t, (1, 1, 0, 0))) for t in T}); assert len(T) == 12 and len(O) == 24
MON = [(a, b, c, 6-a-b-c) for a in (0, 2, 4, 6) for b in range(7-a) for c in range(7-a-b)]; assert len(MON) == 50
def row(q, p=None, mon=MON):
    pw = []
    for x in q:
        l = [1]
        for _ in range(6): l.append(l[-1]*x if p is None else l[-1]*x % p)
        pw.append(l)
    r = [pw[0][m[0]]*pw[1][m[1]]*pw[2][m[2]]*pw[3][m[3]] for m in mon]
    return r if p is None else [x % p for x in r]
def df(n):
    r = 1
    while n > 1: r *= n; n -= 2
    return r
HAAR = [0 if any(x % 2 for x in m) else df(m[0]-1)*df(m[1]-1)*df(m[2]-1)*df(m[3]-1) for m in MON]      # 192 times the integral
assert [sum(F(row(o)[k], norm(o)**3) for o in O)*8 for k in range(50)] == HAAR                        # formula (1.1)
def rkQ(rows): return flint.fmpz_mat(rows).rank() if rows else 0
def rkp(rows, p): return flint.nmod_mat(len(rows), 50, [x % p for r in rows for x in r], p).rank() if rows else 0
def addresses(ys):
    """address rays modulo inversion, T included, equal rays once"""
    s = {sym(t) for t in T}
    for y in ys:
        for u in U: s.add(sym(mul(y, bar(u))))
    for a, b in combinations(ys, 2): s.add(sym(mul(a, bar(b))))
    return sorted(s)
def verdict(ys):
    """(number of different addresses, rank, rank with Haar) over Q; a signed law exists if and only if the two ranks agree"""
    r = [row(q) for q in addresses(ys)]; return len(r), rkQ(r), rkQ(r+[HAAR])
def cls(q): return min(ray(mul(q, k)) for k in K)

# ------------------------------------------------------------------ 3: eps_x in 4b and 4d, numbering of 4f
def cs(t): t = F(t); return (1-t*t)/(1+t*t), 2*t/(1+t*t)
def lab(n, e, k, t): g = [F(1), F(0), F(0), F(0)]; g[n % 3+1] = F(t); return mul(mul(tuple(g), HP[e % 3]), k)     # t = tan(phi/2)
def eps(k, j): return 1 if mul(mul(k, AX[j % 3]), bar(k)) == AX[j % 3] else -1
def Phi(q):
    w, xs = q[0], q[1:]; N = norm(q)**3; out = []
    for p in range(3):
        a, b = [t for t in range(3) if t != p]
        out.append(xs[a]*xs[b]*(w*w-xs[p]**2)*(w*w+xs[p]**2-xs[a]**2-xs[b]**2)/N)
    return out
def rplus(n, t): c, s = cs(t); v = [F(0)]*3; v[(n-1) % 3] += c; v[(n+1) % 3] += s; return v
def rminus(n, t): c, s = cs(t); v = [F(0)]*3; v[(n+1) % 3] += c; v[(n-1) % 3] -= s; return v
def SS(t): c, s = cs(t); return c*s
def notation():
    print('notation of section 3')
    ts = (F(1, 3), F(-3, 7), F(9, 5)); X = (F(2), F(-3), F(5)); bad = cnt = 0; split = set()
    for a in range(3):
        for k1, k2 in product(K, K):
            kap = (ONE, k1, k2); lhs = [F(0)]*3; rhs = [F(0)]*3; e = [lambda j, x=x: eps(mul(kap[x], kap[(x+1) % 3]), j) for x in range(3)]
            for x in range(3):
                y = (x+1) % 3; v = Phi(mul(lab(x+a, a, kap[x], ts[x]), bar(lab(y+a, a, kap[y], ts[y]))))
                lhs = [l-8*X[x]/(SS(ts[x])*SS(ts[y]))*w for l, w in zip(lhs, v)]                       # sum of X_x W_{x,x+1}
                rhs = [r+e[x](x+1)*X[x]*p+e[x-1](x-1)*X[x-1]*q for r, p, q in zip(rhs, rplus(x+a, ts[x]), rminus(x+a, ts[x]))]
            cnt += 1; bad += lhs != rhs; split.add(len({e[x](x+1)*e[x-1](x-1) for x in range(3)}))
    say('4b: with eps_x = eps_{kappa_x kappa_{x+1}} the coefficients of r_x^+, r_x^- are those of the text; the product of the two signs does not depend on x', bad == 0 and split == {1}, f'{cnt} cases')
    bad = cnt = 0; wrong = 0
    for n, a in product(range(3), repeat=2):
        for k1, k2 in product(K, K):
            kap = (ONE, k1, k2); W = []
            for x in (0, 1):
                v = Phi(mul(lab(n, n-a, kap[x], ts[x]), bar(lab(n, n-a-1, k2, ts[2])))); W.append([-8*w/(SS(ts[x])*SS(ts[2])) for w in v])
            d = [p-q for p, q in zip(*W)]
            def shown(e): return [e[0](a+1)*p-e[1](a+1)*q+(e[0](a)-e[1](a))*r for p, q, r in zip(rplus(n, ts[0]), rplus(n, ts[1]), rminus(n, ts[2]))]
            cnt += 1; bad += d != shown([lambda j, x=x: eps(mul(kap[x], k2), j) for x in (0, 1)])
            wrong += d != shown([lambda j, x=x: eps(mul(kap[x], kap[(x+1) % 3]), j) for x in (0, 1)])
    say('4d: with eps_x = eps_{kappa_x kappa_2} the displayed equation is W_02 = W_12; with the eps_x of 4b it is not', bad == 0 and wrong > 0, f'{cnt} cases, control fails in {wrong}')
    def re4(a, b): return a**4-6*a*a*b*b+b**4
    E1 = lambda w, x, y, z: 4*((w*w+x*x)*re4(y, z)-(y*y+z*z)*re4(w, x)); EX = lambda w, x, y, z: 8*x*z*(re4(w, x)-re4(y, z)); EY = lambda w, x, y, z: 8*x*y*(re4(y, z)-re4(w, x))
    ang = [F(1, 3), F(2, 5), F(-3, 7), F(5, 2), F(-7, 4), F(9, 5), F(1, 8)]                               # seven angles: trigonometric polynomials of degree 3
    def holds(e):
        good = 0
        for k1, k2 in product(K, K):
            kap = (ONE, k1, k2); every = True
            for x in range(3):
                y = (x+1) % 3; cand = set(product((1, -1), (1, -1)))
                for tx, ty in product(ang, ang):
                    q = mul(lab(0, e[y], kap[y], ty), bar(lab(0, e[x], kap[x], tx))); N = norm(q)**3; cx, sx = cs(tx); cy, sy = cs(ty); s = 4*sx*cx*sy*cy
                    v = (E1(*q)/N, EX(*q)/N, EY(*q)/N); cand = {(a, b) for a, b in cand if v == (s, s*(-a*sy-b*cx), s*(a*cy-b*sx))}
                every &= bool(cand)
            good += every
        return good
    a, b = holds((0, 1, 2)), holds((0, 2, 1))
    say('4f: the values s_x s_{x+1} (1, X_x, Y_x) hold for the numbering e_x = x, not for m_x = x', (a, b) == (16, 0), f'{a} and {b} of 16 choices of kappa')

# ------------------------------------------------------------------ 3: class 4e
def oneform():
    print('class 4e'); CTX = fmpz_mpoly_ctx.get(('s', 't'), Ordering.lex); s, t = CTX.gens(); ZERO, UN = CTX.constant(0), CTX.constant(1); pq = lambda q: tuple(CTX.constant(int(x)) for x in q)
    pts = lambda n, p0, A, B: tuple(A*x+B*y for x, y in zip(p0, mul(AX[n], p0)))
    sample = [(1, 0), (0, 1), (1, 1), (1, -1), (1, 2), (2, 1), (1, -2), (2, -1)]; circ = []; seen = set()
    for n in range(3):                                              # the circles A_n t modulo inversion
        for p0 in T:
            key = frozenset(sym(pts(n, p0, A, B)) for A, B in sample)
            if key not in seen: seen.add(key); circ.append((n, p0))
    flip = [sym(pts(n, p0, 1, 2)) == sym(pts(n, p0, 1, -2)) for n, p0 in circ]; assert len(circ) == 12 and sum(flip) == 3      # u_j: reflected by the inversion
    rows = []; tag = []                                             # forms with prescribed (a, b, c) of (2.1) on one circle, zero on O and on the other circles
    for i, (n, p0) in enumerate(circ):
        for A, B in sample: q = pts(n, p0, A, B); N = A*A+B*B; rows.append([F(x, norm(q)**3) for x in row(q)]); tag.append((i, F(A*A-B*B, N), F(2*A*B, N)))
    keys = [(i, k) for i in range(12) for k in ((2,) if flip[i] else (0, 1, 2))]
    rhs = [[(2*sa*ca*(1, ca, sa)[k] if j == i else F(0)) for i, k in keys] for j, ca, sa in tag]
    R, rk = fmpq_mat([[fmpq(x.numerator, x.denominator) for x in r+h] for r, h in zip(rows, rhs)]).rref(); piv = [next(j for j in range(80) if R[i, j] != 0) for i in range(rk)]; assert rk == 47 and max(piv) < 50
    dual = {}
    for j, key in enumerate(keys):
        co = [F(0)]*50
        for i, c in enumerate(piv): x = R[i, 50+j]; co[c] = F(int(x.p), int(x.q))
        l = 1
        for x in co: l = l*x.denominator//gcd(l, x.denominator)
        dual[key] = ({m: int(x*l) for m, x in zip(MON, co) if x}, l)
    PHI = []
    for p in range(3):
        a, b = [x for x in range(3) if x != p]; d = Counter()
        for (g, u), (g2, v) in product(((1, None), (-1, p)), ((1, None), (1, p), (-1, a), (-1, b))):
            m = [0]*4; m[a+1] += 1; m[b+1] += 1
            for z in (u, v): m[0 if z is None else z+1] += 2
            d[tuple(m)] += g*g2
        PHI.append({m: c for m, c in d.items() if c})
    ix = {m: i for i, m in enumerate(MON)}; val = lambda f, r: sum(c*r[ix[m]] for m, c in f.items()); ro = [row(o) for o in O]
    assert all(val(f, r) == 0 for f in [d for d, _ in dual.values()]+PHI for r in ro+[HAAR])               # zero on O, mean zero
    def ev(f, q):
        pw = [[UN] for _ in range(4)]
        for i in range(4):
            for _ in range(6): pw[i].append(pw[i][-1]*q[i])
        r = ZERO
        for m, c in f.items(): r += c*pw[0][m[0]]*pw[1][m[1]]*pw[2][m[2]]*pw[3][m[3]]
        return r
    def where(q):
        out = []
        for i, (n, p0) in enumerate(circ):
            for qq in (q, bar(q)):
                v = mul(qq, bar(pq(p0)))
                if all(v[1+j] == 0 for j in range(3) if j != n): out.append((i, v[0], v[n+1])); break
        return out
    safe = {str(f) for z in (s, t) for f in (z, z-1, z+1, z*z+1)}                                          # zero at degenerate angles only, or nowhere
    for f1, f2, g in product((lambda z: 1-z*z, lambda z: 2*z), (lambda z: 1-z*z, lambda z: 2*z), (1, -1)):
        for h, _ in ((1+s*s)*(1+t*t)+g*f1(s)*f2(t)).factor()[1]: safe |= {str(h), str(-h)}               # 1 +- (cos or sin of one angle)(cos or sin of the other)
    def never_zero(f): return f != 0 and all(str(h) in safe or str(-h) in safe for h, _ in f.factor()[1])
    cases = good = 0; left = []
    for (n, n2), (a, b), k1, k2 in product(permutations(range(3), 2), permutations(range(3), 2), K[1:], K):
        g0 = [UN, ZERO, ZERO, ZERO]; g0[n+1] = s; g2 = [UN, ZERO, ZERO, ZERO]; g2[n2+1] = t
        y0 = mul(tuple(g0), pq(HP[(n-a) % 3])); y1 = mul(y0, pq(k1)); y2 = mul(mul(tuple(g2), pq(HP[(n2-b) % 3])), pq(k2)); occ = {}
        for q in [mul(y, bar(pq(u))) for y in (y0, y1, y2) for u in U]+[mul(y0, bar(y1))]:               # every address except the two crosses with y2
            w = where(q); assert w
            for i, A, B in w: occ.setdefault(i, []).append((A*A-B*B, 2*A*B))
        forms = [[(UN, f, 1)] for f in PHI]
        for i in range(12):
            if i not in occ: forms += [[(UN,)+dual[i, k]] for k in ((2,) if flip[i] else (0, 1, 2))]
            elif not flip[i]:
                C, S = occ[i][0]
                if all(C*S2-S*C2 == 0 for C2, S2 in occ[i]): forms.append([(C,)+dual[i, 2], (-S,)+dual[i, 1]])           # sin 2 alpha sin(alpha - alpha_0)
        q0, q1 = mul(y0, bar(y2)), mul(y1, bar(y2)); assert sum((x*x for x in q0), ZERO) == sum((x*x for x in q1), ZERO); vals = []
        for f in forms:
            l = 1
            for _, _, d in f: l = l*d//gcd(l, d)
            vals.append([sum((co*ev(g, q)*(l//d) for co, g, d in f), ZERO) for q in (q0, q1)])
        for sg in (1, -1):
            cases += 1
            if any(never_zero(u+sg*v) for u, v in vals): good += 1
            else: left.append((n, n2, a, b, k1, k2, sg))
    say('4e: one form that vanishes at all other addresses is non-zero on (1,1) or (1,-1) for all non degenerate angles', cases == good == 864, f'{good} of {cases} cases')

# ------------------------------------------------------------------ 4: the placements
def places():
    print('placements of section 4'); classes = [('r', j) for j in range(3)]+[('i', j, s) for j in range(3) for s in (1, -1)]
    through = lambda w: [('u', w[1]), ('c', w[1], 1), ('c', w[1], -1)] if w[0] == 'r' else [('w', w[1]), ('c', w[1], w[2])]
    def coset(n, r, s):                                             # the coset g_n(phi) h^r K, table of section 2
        if r == 0: return [(('u', n), 0), (('w', n), s)]
        j = (n+r) % 3; return [(('c', j, 1), s if r == 1 else -s), (('c', j, -1), s)]
    def cross(a, b):
        j = a[0] if a[0] == b[0] else 3-a[0]-b[0]; o = [('T',), ('O', ('r', j)), ('O', ('i', j, 1)), ('O', ('i', j, -1))]
        return o+([('P', ('u', j), 0), ('P', ('w', j), 1), ('P', ('w', j), -1)] if a[0] == b[0] else [('P', ('c', j, s), t) for s in (1, -1) for t in (1, -1)])
    def passes(pts, hit, need):
        load = lambda c: pts[c, 0] >= 1 if c[0] == 'u' else pts[c, 1] >= need and pts[c, -1] >= need
        return all(w in hit or any(load(c) for c in through(w)) for w in classes)
    types = [(n, m, s) for n in range(3) for m in range(3) for s in (1, -1)]+['K', 'U']; pat = total = 0; n2 = Counter(); kinds = set(); one = 0
    for labs in combinations_with_replacement(types, 3):
        pat += 1; out = [t for t in labs if t not in ('K', 'U')]; base = Counter(); opts = []
        for n, m, s in out:
            for r in range(3):
                if r != (n-m) % 3:
                    for c, g in coset(n, r, s): base[c, g] += 2
            opts += [[('P', c, g) for c, g in coset(n, (n-m) % 3, s)]]*sum(t == 'K' for t in labs)
        same = [p for p in combinations(range(len(out)), 2) if out[p[0]][1] == out[p[1]][1]]; opts += [cross(out[a], out[b]) for a, b in same]
        for ch in product(*opts):
            total += 1; pts = Counter(base); hit = set()
            for c in ch:
                if c[0] == 'O': hit.add(c[1])
                elif c[0] == 'P': pts[c[1], c[2]] += 1
            tail = ch[len(ch)-len(same):]; inO = sum(c[0] == 'O' for c in tail)
            group = not (len(same) == 3 and inO >= 2 and not (inO == 2 and any(c[0] == 'T' for c in tail)))
            if passes(pts, hit, 2): n2[group] += 1; kinds.add((len({t[:2] for t in out}), out[0][0] == out[0][1], len({t[2] for t in out})))
            if group and passes(pts, hit, 1): one += 1
    say('1540 patterns, 82015 placements', (pat, total) == (1540, 82015), f'{pat} {total}')
    say('72 placements pass lemmas 4 and 5, all of them violate the group condition', dict(n2) == {False: 72}, dict(n2))
    say('they belong to labels with one common left axis equal to the common right axis and not all signs equal', kinds == {(1, True, 2)})
    say('control: with one point instead of two in lemma 4 some placements pass', one > 0, one)

# ------------------------------------------------------------------ 6: per = 0 at all label addresses
class R2:
    """a + b sqrt 2"""
    def __init__(s, a, b=0): s.a = F(a); s.b = F(b)
    def __add__(s, o): o = o if isinstance(o, R2) else R2(o); return R2(s.a+o.a, s.b+o.b)
    __radd__ = __add__
    def __neg__(s): return R2(-s.a, -s.b)
    def __sub__(s, o): return s+(-(o if isinstance(o, R2) else R2(o)))
    def __rsub__(s, o): return R2(o)-s
    def __mul__(s, o): o = o if isinstance(o, R2) else R2(o); return R2(s.a*o.a+2*s.b*o.b, s.a*o.b+s.b*o.a)
    __rmul__ = __mul__
    def inv(s): n = s.a*s.a-2*s.b*s.b; return R2(s.a/n, -s.b/n)
    def pair(s): return s.a, s.b
def perm(q):
    """permanent of the matrix of x -> q x bar q (integers, or a + b sqrt 2)"""
    M = [mul(mul(q, e), bar(q))[1:] for e in AX]; r = 0
    for a, b, c in permutations(range(3)): r = r+M[0][a]*M[1][b]*M[2][c]
    return r
def limit():
    print('limit of the method of section 6'); ys = []
    for x in range(3): v = [R2(1), R2(0), R2(0), R2(0)]; v[x+1] = R2(-1, 1); ys.append(tuple(v))
    A = [mul(y, bar(tuple(R2(c) for c in u))) for y in ys for u in U]; A += [bar(q) for q in A]
    def key(q): i = next(x for x in q if x.pair() != (0, 0)).inv(); return tuple((x*i).pair() for x in q)
    n = len({key(q) for q in A})
    say('labels 1+(sqrt2-1)e_x: per = 0 at the labels, at all 24 label addresses and at their inverses; these are 36 different rays, 1/36 < 1/20',
        all(perm(q).pair() == (0, 0) for q in ys+A) and n == 36, f'{n} rays')
    say('control: per is 1 at 1, -1 at 1+i, and not 0 at 3+i', perm(ONE) == 1 and perm((1, 1, 0, 0)) == -8 and perm((3, 1, 0, 0)) != 0)

# ------------------------------------------------------------------ 7.1: classes, orbits, records
def records():
    print('records of section 7.1'); by = {}; nr = 0
    for n in range(3, 14, 2):
        s = set()
        for N in (n*n, 4*n*n):
            r = isqrt(N)
            for a, b in product(range(r+1), range(-r, r+1)):
                m = N-a*a-b*b
                if m < 0: continue
                for c in range(-isqrt(m), isqrt(m)+1):
                    d = isqrt(m-c*c)
                    if d*d == m-c*c:
                        for e in {d, -d}:
                            if ray((a, b, c, e)) == (a, b, c, e): s.add((a, b, c, e))
        nr += len(s); by[n] = {cls(q) for q in s}; assert 4*len(by[n]) == len(s)
    say('6240 rays, classes 36, 90, 168, 324, 396, 546', nr == 6240 and [len(by[n]) for n in by] == [36, 90, 168, 324, 396, 546])
    order = [q for n in by for q in sorted(by[n])]; idx = {q: i for i, q in enumerate(order)}; orb = [None]*len(order); reps = 0
    for i, q in enumerate(order):
        if orb[i] is None:
            for o in O: orb[idx[cls(mul(mul(o, q), bar(o)))]] = reps
            reps += 1
    tot = 0
    for a in range(reps): N = sum(x >= a for x in orb)-1; tot += N*(N-1)//2*16
    say('73 orbits; first label an orbit representative, two later classes, 16 choices in K: 501668832 records', reps == 73 and tot == 501668832, f'minus 1061521 and 160: {tot-1061521-160}')
    ys = [(0, 1, -2, -2), (0, 1, -2, 2), (0, 2, -2, -1)]; f = [sym(mul(y, bar(u))) for y in ys for u in U]+[sym(mul(a, bar(b))) for a, b in combinations(ys, 2)]; n, r1, r2 = verdict(ys)
    say('(i-2j-2k)/3, (i-2j+2k)/3, (2i-2j-k)/3: three classes, the 27 formal addresses are 25 different rays, independent together with T and Haar', len({cls(y) for y in ys}) == 3 and len(f) == 27 and len(set(f)-{sym(t) for t in T}) == 25 and (n, r1, r2) == (33, 33, 34))

# ------------------------------------------------------------------ 7.2: small primes
def residues(p):
    sq = {x*x % p for x in range(1, p)}; inv = [0]+[pow(x, -1, p) for x in range(1, p)]
    def pr(q): q = [x % p for x in q]; f = inv[next(x for x in q if x)]; return tuple(x*f % p for x in q)
    R = [q for q in product(range(p), repeat=4) if any(q) and next(x for x in q if x) == 1 and norm(q) % p in sq]; tr = {pr(t) for t in T}; cl = {q: min(pr(mul(q, k)) for k in K) for q in R}
    C = sorted(set(cl.values())); orb = {}; reps = []
    for q in C:
        if q not in orb:
            m = {cl[pr(mul(mul(o, q), bar(o)))] for o in O}; reps.append((q, len(m)))
            for z in m: orb[z] = len(reps)-1
    sy = lambda q: min(pr(q), pr(bar(q))); tk = {sy(t) for t in T}; TR = [row(q, p) for q in sorted(tk)]
    def columns(ys, crosses=True):
        s = {sy(mul(y, bar(u))) for y in ys for u in U}
        if crosses: s |= {sy(mul(a, bar(b))) for a, b in combinations(ys, 2)}
        return TR+[row(q, p) for q in s-tk]
    return R, C, reps, cl, pr, tr, columns
def smallp():
    print('small primes of section 7.2'); R, C, reps, cl, pr, tr, columns = residues(3)
    say('p = 3: the rays with square norm are the 12 residues of T, so there is no label outside T', len(R) == 12 and set(R) == tr)
    p = 5; R, C, reps, cl, pr, tr, columns = residues(p); out = [q for q in C if q not in tr]
    single = sum(len(columns([a])) == 16 and rkp(columns([a])+[HAAR], p) == 17 for a in out); pair = sum(rkp(columns([a, b], False)+[HAAR], p) == 25 for a in out for b in out)
    say('p = 5: 12 classes outside T; for no two of them the columns of T, the 16 label addresses and Haar are independent, so no triple is', len(out) == 12 and pair == 0, f'classes whose own 17 columns are independent: {single}')
    p = 7; R, C, reps, cl, pr, tr, columns = residues(p); n = len(C); octa = {cl[pr(o)] for o in O if o not in T and pr(o) in cl}; c = Counter()
    for (r, sz), a, b in product(reps, range(n), range(n)):
        if a > b: continue
        w = sz*(1 if a == b else 2); dist = len({r, C[a], C[b]}) == 3
        for ka, kb in product(K, K):
            M = columns([r, mul(C[a], ka), mul(C[b], kb)]); r1 = rkp(M, p); r2 = rkp(M+[HAAR], p); c['all'] += w; c['distinct'] += w*dist
            if len(M) == 35 and r2 == 36: c['independent'] += w
            if r1 == r2: c['law', dist, dist or (len({r, C[a], C[b]}) == 2 and {r, C[a], C[b]} <= octa)] += w
    say('p = 7: 42 classes, 5 orbits, 1185408 ordered triples, 1102080 with distinct classes, 29568 independent', (n, len(reps), c['all'], c['distinct'], c['independent']) == (42, 5, 1185408, 1102080, 29568))
    say('p = 7: laws: 11472 with distinct classes, 288 more with two labels in one octahedral class and the third in another', {k: v for k, v in c.items() if k[0] == 'law'} == {('law', True, True): 11472, ('law', False, True): 288})

# ------------------------------------------------------------------ 8: three axes
def axes():
    print('three axes of section 8'); base = [(4, 3), (12, 5), (15, 8), (24, 7), (21, 20)]; c = Counter()                     # (cos, sin) of phi/2 up to scale
    var = lambda a, b: [(a, b), (a, -b), (-b, a), (b, a)]                                                 # phi, -phi, phi+180, 180-phi
    assert len({F((2*a*b)**2, (a*a-b*b)**2) for a, b in base}) == 5                                      # tan(phi)^2: five different angles up to sign and 180
    for i, w in product(product(range(5), repeat=3), product(range(4), repeat=3)):
        ys = []
        for x in range(3): a, b = var(*base[i[x]])[w[x]]; v = [a, 0, 0, 0]; v[x+1] = b; ys.append(tuple(v))
        n, r1, r2 = verdict(ys); c[len(set(i)) == 3, r1 == r2] += 1
    say('five angles, each with phi, -phi, phi+180, 180-phi, on every axis: a signed law exists exactly when no two angles agree up to sign modulo 180',
        dict(c) == {(False, False): 4160, (True, True): 3840}, dict(c))

# ------------------------------------------------------------------ 9: dimensions
def blocks():
    print('dimensions of section 9'); TR = [row(t) for t in T]
    def jet(t, v):                                                 # coefficients of 1, e, e^2 of the 50 monomials at t+e v
        pw = []; out = []
        for a, b in zip(t, v):
            l = [(1, 0, 0)]
            for _ in range(6): x, y, z = l[-1]; l.append((a*x, a*y+b*x, a*z+b*y))
            pw.append(l)
        for m in MON:
            r = (1, 0, 0)
            for i in range(4): x, y, z = r; f, g, h = pw[i][m[i]]; r = (x*f, x*g+y*f, x*h+y*g+z*f)
            out.append(r)
        return out
    add = lambda a, b: tuple(x+y for x, y in zip(a, b)); one = [jet(t, mul(e, t)) for t in T for e in AX]; two = one+[jet(t, mul(add(e, f), t)) for t in T for e, f in combinations(AX, 2)]
    assert all([c[0] for c in jet(t, mul(AX[0], t))] == row(t) for t in T)
    D1 = [[c[1] for c in j] for j in one]; D2 = [[c[2] for c in j] for j in two]
    dims = tuple(50-rkQ(r) for r in (TR, TR+[HAAR], TR+D1, TR+D1+[HAAR], TR+D1+D2))
    say('forms that vanish on T: 42, with mean zero 41; with zero first derivatives on T as well: 24, with mean zero 23; with zero second derivatives as well: 0', dims == (42, 41, 24, 23, 0), dims)
    mon84 = [m for m in product(range(7), repeat=4) if sum(m) == 6]; ix = {m: i for i, m in enumerate(mon84)}
    def act(k1, k2):                                               # F -> F(k1 q k2): signed permutation of the monomials
        im = [mul(mul(k1, z), k2) for z in K]; src = [next(i for i in range(4) if im[i][j]) for j in range(4)]; sg = [im[src[j]][j] for j in range(4)]; out = []
        for m in mon84:
            v = [0]*4; s = 1
            for j in range(4): v[src[j]] += m[j]; s *= sg[j]**m[j]
            out.append((ix[tuple(v)], s))
        return out
    chi = lambda i, k: 1 if i == 0 or k in (0, i) else -1; acts = {(x, y): act(K[x], K[y]) for x, y in product(range(4), repeat=2)}; rows = []; t84 = [row(t, None, mon84) for t in T]
    for i, j in product(range(1, 4), repeat=2):
        for m in range(84):
            v = [0]*84
            for (x, y), p in acts.items(): z, s = p[m]; v[z] += s*chi(i, x)*chi(j, y)
            if any(v): rows.append([p+(-1)**mon84[z][0]*p for z, p in enumerate(v)])                       # symmetrised: F(q) + F(bar q)
    r = flint.fmpz_mat(rows).rank(); on = flint.fmpz_mat([[sum(x*y for x, y in zip(f, t)) for t in t84] for f in rows]).rank()
    say('symmetrised forms of type (chi_i, chi_j), i, j = 1, 2, 3: 33, not all zero on T; those that vanish on T: 27', (r, r-on) == (33, 27), (r, r-on))

PARTS = {f.__name__: f for f in (notation, oneform, places, limit, records, smallp, axes, blocks)}
if __name__ == '__main__':
    t0 = time.time()
    for name in sys.argv[1:] or PARTS: PARTS[name](); print(f'     [{time.time()-t0:.0f} s]', flush=True)
    print('RESULT:', 'as stated' if OK else 'FAILED'); sys.exit(0 if OK else 1)
