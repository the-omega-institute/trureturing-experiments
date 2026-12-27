"""Exact checks behind the statement
  'three labels, each on one of the 18 circles A_n t (A_n = {cos(p/2) + e_n sin(p/2)}, t a Hurwitz ray) and none in O minus T, admit no nonnegative symmetric law'.
Numbering of the parts follows haar-six-moment-three-labels-nonnegative.md.  Everything is rational arithmetic; identities in the angles are identities of trigonometric polynomials of degree <= 3 in each
angle and are checked on at least 7 distinct rational points per angle, which proves them.  Reads no file, writes no file."""
import itertools, sys, time
from fractions import Fraction as Fr
from quat import *
from flint import fmpq, fmpq_poly, fmpq_mpoly_ctx, Ordering

OK = True
def report(name, cond, extra=''):
    global OK
    OK = OK and bool(cond); print(('ok   ' if cond else 'FAIL ') + name, extra, flush=True)
TS = [Fr(1, 3), Fr(2, 5), Fr(3, 7), Fr(-1, 4), Fr(5, 3), Fr(-7, 2), Fr(9, 4), Fr(-3, 5), Fr(11, 6)]        # tan(phi/2), nine distinct values, none degenerate
def cs(t): return (1-t*t)/(1+t*t), 2*t/(1+t*t)
def g(n, t): return tuple([Fr(1)] + [t*(m == n) for m in range(3)])
def lab(n, m, k, t): return mul(mul(g(n, t), PW[(n-m) % 3]), E[k])                 # y = g_n(phi) h^(n-m) k  (up to a positive factor)
def label_rays(y): return [mul(y, conj(u)) for u in OLD]

# ---------------------------------------------------------------- 1. the circles
def circles():
    """name -> (axis n, base point p0): the circle C p0 + S e_n p0; u_j, w_j, c_j+, c_j-  (12 circles modulo inversion)"""
    out = {}
    for j in range(3):
        out['u', j] = (j, E[0]); out['w', j] = (j, E[1+(j+1) % 3]); n = (j-1) % 3
        for kap in (E[0], E[1+n]):
            p0 = mul(H, kap); pts = [tuple(a+s*b for a, b in zip(p0, mul(E[1+n], p0))) for s in (1, -1)]
            iota = [q for p in pts for q in [prim(p)] if q[0] == 0]; assert len(iota) == 1
            sg = 1 if iota[0][1+(j+1) % 3]*iota[0][1+(j+2) % 3] > 0 else -1; out['c+' if sg > 0 else 'c-', j] = (n, p0)
    return out
CIRC = circles()
def on_circle(q, name):
    """tan(alpha/2) if the ray q lies on the circle (None if not); alpha = infinity is returned as 'inf'"""
    n, p0 = CIRC[name]; r = mul(q, conj(p0))
    if any(r[1+m] != 0 for m in range(3) if m != n): return None
    return 'inf' if r[0] == 0 else Fr(r[1+n])/Fr(r[0])
def locate(q):
    """all (circle, tan(alpha/2)) with the ray q or its inverse on the circle"""
    out = []
    for nm in CIRC:
        for p in ([q] if nm[0] in 'uw' else [q, conj(q)]):
            a = on_circle(p, nm)
            if a is not None: out.append((nm, a))
    return out
def sin2(a): c, s = cs(a); return 2*s*c

def part1():
    print('1. circles and independence')
    report('24 rays of O, 12 of T; mean over O equals the Haar moment for all 84 monomials', len(O) == 24 and len(T) == 12 and all(sum(nev(o, [m])[0] for o in O)/24 == moment(m) for m in MON84))
    cl = sorted({key(o) for o in O}); report('17 classes of O modulo inversion', len(cl) == 17); report('12 circles modulo inversion', len(CIRC) == 12)
    good = True
    for (kd, j), (n, p0) in CIRC.items():
        p1 = mul(E[1+n], p0); q = [prim(p0), prim(p1), prim(tuple(a+b for a, b in zip(p0, p1))), prim(tuple(a-b for a, b in zip(p0, p1)))]
        good &= q[0] in T and q[1] in T and q[2] in OT and q[3] in OT; kk = {key(q[2]), key(q[3])}
        rho = key(tuple([1]+[int(m == j) for m in range(3)])); io = {s: key(tuple([0]+[(m == (j+1) % 3)+s*(m == (j+2) % 3) for m in range(3)])) for s in (1, -1)}
        good &= kk == {'u': {rho}, 'w': {io[1], io[-1]}, 'c+': {rho, io[1]}, 'c-': {rho, io[-1]}}[kd]
    report('points 0, 180 of every circle in T, points +-90 in O minus T: u_j (rho_j), w_j (iota_j+, iota_j-), c_j+- (rho_j, iota_j+-)', good)
    rows = [ev(o) for o in cl]
    for nm, (n, p0) in CIRC.items():
        for t in TS[:1 if nm[0] == 'u' else 3]: rows.append(ev(tuple(a+t*b for a, b in zip(p0, mul(E[1+n], p0)))))
    report('evaluations at the 17 classes and at 3 (u_j: 1) further points of each circle are independent on the 50-dimensional space', len(rows) == 47 and rank(rows) == 47)
    allc = [ev(tuple(a+t*b for a, b in zip(p0, mul(E[1+n], p0)))) for (n, p0) in CIRC.values() for t in TS[:7]]+[ev(o) for o in O]
    report('V3: the three forms Phi_p vanish on O and on all circles and span the common kernel', all(dot(F, r) == 0 for F in PHI for r in allc) and rank(PHI) == 3 and rank(allc) == 47)

def poly(d): return [Fr(d.get(m, 0)) for m in MON]
def pmul(p, q):
    r = {}
    for a, x in p.items():
        for b, y in q.items(): m = tuple(i+j for i, j in zip(a, b)); r[m] = r.get(m, 0)+x*y
    return r
def padd(*ps):
    r = {}
    for c, p in ps:
        for a, x in p.items(): r[a] = r.get(a, 0)+c*x
    return r
V = [{tuple(int(i == j) for i in range(4)): 1} for j in range(4)]; SQ = [pmul(v, v) for v in V]
def phi_form(p):
    """Phi_p = x_a x_b (w^2 - x_p^2)(w^2 + x_p^2 - x_a^2 - x_b^2), {a,b,p} = {1,2,3}"""
    a, b = [1+(p+1) % 3, 1+(p+2) % 3]; c = 1+p
    return poly(pmul(pmul(V[a], V[b]), pmul(padd((1, SQ[0]), (-1, SQ[c])), padd((1, SQ[0]), (1, SQ[c]), (-1, SQ[a]), (-1, SQ[b])))))
PHI = [phi_form(p) for p in range(3)]

# ---------------------------------------------------------------- 2. positions of the label addresses
def part2():
    print('2. label addresses on the circles')
    good = True; tab = {}
    for n, m in itertools.product(range(3), repeat=2):
        e = (n-m) % 3; exp = {}
        if e != 0: exp['u', n] = exp['w', n] = 1
        if e != 1: exp['c+', (n+1) % 3] = exp['c-', (n+1) % 3] = 1
        if e != 2: exp['c+', (n-1) % 3] = -1; exp['c-', (n-1) % 3] = 1
        for t in TS[:7]:
            for k in range(4):
                y = lab(n, m, k, t); s = sin2(t); got = {}
                for r in label_rays(y):
                    loc = locate(r); good &= len({x[0] for x in loc}) == 1
                    nm = loc[0][0]; a = [x[1] for x in loc]; got.setdefault(nm, []).append(a[0] if nm[0] != 'u' else min(a, key=lambda v: (v*t < 0, v)))
                good &= set(got) == set(exp)
                for nm, al in got.items():
                    good &= len(al) == 2 and (nm[0] == 'u' or al[0]*al[1] == -1)                       # two points, angles phi, phi + 180
                    if nm[0] != 'u': good &= all(sin2(a) == exp[nm]*s for a in al)
                for kap in range(4):                                                                 # the missing class: y kappa, kappa in K
                    loc = locate(mul(y, E[kap])); nm = loc[0][0]; r = e; want = {0: {('u', n): 1, ('w', n): 1}, 1: {('c+', (n+1) % 3): 1, ('c-', (n+1) % 3): 1}, 2: {('c+', (n-1) % 3): -1, ('c-', (n-1) % 3): 1}}[r]
                    good &= len({x[0] for x in loc}) == 1 and nm in want
                    if nm[0] != 'u': good &= sin2(loc[0][1]) == want[nm]*s
    report('for all 9 types: the 8 addresses are 2 points phi, phi+180 on each of the expected circles, sin 2 alpha = + s (c_{n-1},+: - s)', good)

def part2b():
    good = True; seen = set()
    for m, n, n2, k, k2 in itertools.product(range(3), range(3), range(3), range(4), range(4)):
        names = [('u', n), ('w', n)] if n == n2 else [('c+', -(n+n2) % 3), ('c-', -(n+n2) % 3)]
        hit = [nm for nm in names if all(any(on_circle(p, nm) is not None for p in ([q] if n == n2 else [q, conj(q)])) for t in TS[:3] for t2 in TS[3:6] for q in [mul(lab(n, m, k, t), conj(lab(n2, m, k2, t2)))])]
        good &= len(hit) == 1; seen.add((n, n2, hit[0][0] if hit else None))
    report('crosses of two labels with equal right axes lie on u_n or w_n (equal left axes n) or on c_j+ or c_j- (left axes different, j the third axis); all these occur', good and len(seen) == 18)

# ---------------------------------------------------------------- 3. the three forms of V3 at the crosses with different right axes
def eps(k, j): return 1 if k == 0 or k == j+1 else -1                                                # sign of conjugation by the unit k on e_j
def kk(a, b): return a if b == 0 else b if a == 0 else 0 if a == b else 6-a-b
def rp(n, c, s): return [c*(p == (n-1) % 3)+s*(p == (n+1) % 3) for p in range(3)]
def rm(n, c, s): return [c*(p == (n+1) % 3)-s*(p == (n-1) % 3) for p in range(3)]
def part3(wrong=False):
    good = True
    for m, n, n2, k, k2 in itertools.product(range(3), range(3), range(3), range(4), range(4)):
        m2 = (m+1) % 3; kap = kk(k, k2)
        for t in TS[:7]:
            c, s = cs(t); y = lab(n, m, k, t)
            for t2 in TS[:7]:
                c2, s2 = cs(t2); q = mul(y, conj(lab(n2, m2, k2, t2))); N = norm(q)**3; r = ev(q); a, b = rp(n, c, s), rm(n2, c2, s2); x = eps(kap, (m+1) % 3); z = eps(kap, m)*(-1 if wrong else 1)
                if any(-8*dot(PHI[p], r)/N != c*s*c2*s2*(x*a[p]+z*b[p]) for p in range(3)): good = False; break
            if not good: break
        if not good: break
    return good


# ---------------------------------------------------------------- 4. weights of the crosses that do not lie on the circles
CTX = fmpq_mpoly_ctx.get(('c0', 's0', 'c1', 's1', 'c2', 's2'), Ordering.lex); GEN = CTX.gens(); CC = GEN[0::2]; SS = GEN[1::2]; ONE = CTX.constant(1); ZERO = CTX.constant(0)
def reduce(p, keep):
    """normal form: for label x eliminate s_x^2 (keep[x] = 'c') or c_x^2 (keep[x] = 's')"""
    out = ZERO
    for mon, co in p.to_dict().items():
        q = CTX.constant(co)
        for x in range(3):
            a, b = int(mon[2*x]), int(mon[2*x+1])
            if keep[x] == 'c': q *= CC[x]**a*SS[x]**(b % 2)*(ONE-CC[x]**2)**(b//2)
            else: q *= SS[x]**b*CC[x]**(a % 2)*(ONE-SS[x]**2)**(a//2)
        out += q
    return out
def admissible(f):
    """an irreducible factor that cannot vanish for non-degenerate real angles: c, s, 1 +- c, 1 +- s, 1 +- (product of variables of different labels)"""
    d = {tuple(int(v) for v in m): c for m, c in f.to_dict().items()}
    if len(d) == 1: return True
    if len(d) != 2 or (0,)*6 not in d: return False
    m = next(k for k in d if any(k)); return max(m) == 1 and all(m[2*x]+m[2*x+1] <= 1 for x in range(3)) and abs(d[m]) == abs(d[(0,)*6])
def nonvanishing(p):
    """try the eight normal forms; True if in one of them all irreducible factors are admissible"""
    for keep in itertools.product('cs', repeat=3):
        r = reduce(p, keep)
        if r == 0: return False
        if all(admissible(f) for f, e in r.factor()[1]): return True
    return False
def cross_products(ns, ms, ks, a, b):
    """q_i q_j (i <= j) of the unit cross y_a y_b^-1 as polynomials in c, s of the labels a and b"""
    A = [mul(mul(p, PW[(ns[a]-ms[a]) % 3]), E[ks[a]]) for p in (E[0], E[1+ns[a]])]; B = [conj(mul(mul(p, PW[(ns[b]-ms[b]) % 3]), E[ks[b]])) for p in (E[0], E[1+ns[b]])]
    h = lambda x: {(0, 0): (ONE+CC[x])*fmpq(1, 2), (1, 1): (ONE-CC[x])*fmpq(1, 2), (0, 1): SS[x]*fmpq(1, 2), (1, 0): SS[x]*fmpq(1, 2)}
    ha, hb = h(a), h(b); co = [[mul(A[i], B[j]) for j in range(2)] for i in range(2)]; N = norm(A[0])*norm(B[0]); Q = {}
    for u in range(4):
        for v in range(u, 4):
            r = ZERO
            for i, j, i2, j2 in itertools.product(range(2), repeat=4):
                x = co[i][j][u]*co[i2][j2][v]
                if x: r += ha[i, i2]*hb[j, j2]*fmpq(x, N)
            Q[u, v] = reduce(r, 'ccc')
    return Q
def value(F, Q):
    r = ZERO
    for co, m in zip(F, MON):
        if co:
            w = [i for i in range(4) for _ in range(m[i])]; r += Q[w[0], w[1]]*Q[w[2], w[3]]*Q[w[4], w[5]]*fq(co)
    return reduce(r, 'ccc')
EVEN = [i for i, m in enumerate(MON) if all(x % 2 == 0 for x in m)]
def used_points(ns, ms, ks):
    """points whose forms vanish on O, on all circles met by the label addresses, and on the circles met by crosses with equal right axes"""
    P = [q for q in O]
    for x in range(3):
        for t in TS[:4]: P += label_rays(lab(ns[x], ms[x], ks[x], t))
    for a, b in itertools.combinations(range(3), 2):
        if ms[a] == ms[b]: P += [mul(lab(ns[a], ms[a], ks[a], t), conj(lab(ns[b], ms[b], ks[b], t2))) for t in TS[:3] for t2 in TS[:3]]
    return P
def forms(ns, ms, ks, even):
    idx = EVEN if even else list(range(50)); V0 = nullspace([[r[i] for i in idx] for r in map(ev, used_points(ns, ms, ks))], len(idx)); out = []
    for v in V0:
        F = [Fr(0)]*50
        for i, x in zip(idx, v): F[i] = x
        out.append(F)
    return out
def coeff_null(vals):
    """rational combinations of a list of tuples of polynomials that vanish identically"""
    mons = sorted({(j, tuple(map(int, m))) for v in vals for j, p in enumerate(v) for m in p.to_dict()}); pos = {m: i for i, m in enumerate(mons)}; rows = [[Fr(0)]*len(vals) for _ in mons]
    for i, v in enumerate(vals):
        for j, p in enumerate(v):
            for m, c in p.to_dict().items(): rows[pos[j, tuple(map(int, m))]][i] = Fr(int(c.p), int(c.q))
    return nullspace(rows, len(vals)) if rows else [[Fr(int(i == j)) for j in range(len(vals))] for i in range(len(vals))]
def kill(ns, ms, ks, pairs):
    """even forms only: the set of crosses whose weight is forced to be 0 for every (signed) law at every triple of non-degenerate angles"""
    F = forms(ns, ms, ks, True); vals = [[value(f, cross_products(ns, ms, ks, a, b)) for a, b in pairs] for f in F]; dead = set(); lin = lambda co, j: sum((v[j]*fq(x) for x, v in zip(co, vals) if x), ZERO)
    changed = bool(F)
    while changed:
        changed = False; live = [j for j in range(len(pairs)) if j not in dead]
        for j in live:                                                     # a form that is non-zero at one live cross only
            for co in coeff_null([[v[l] for l in live if l != j] for v in vals]):
                p = lin(co, j)
                if p != 0 and nonvanishing(p): dead.add(j); changed = True; break
            if changed: break
        if changed: continue
        for a, b in itertools.combinations(live, 2):                       # two forms supported on two live crosses with non-vanishing determinant
            K = coeff_null([[v[l] for l in live if l not in (a, b)] for v in vals])
            for x, y in itertools.combinations(K, 2):
                d = lin(x, a)*lin(y, b)-lin(x, b)*lin(y, a)
                if d != 0 and nonvanishing(d): dead |= {a, b}; changed = True; break
            if changed: break
    return {pairs[j] for j in dead}, F, vals

# one-variable polynomials for the curves |cos phi_0| = |cos phi_1| = |cos phi_2|
ANG = {'phi': (fmpq_poly([1]), fmpq_poly([0, 1])), '-phi': (fmpq_poly([1]), fmpq_poly([0, -1])), 'phi+180': (fmpq_poly([0, 1]), fmpq_poly([-1])), '-phi+180': (fmpq_poly([0, 1]), fmpq_poly([1]))}
def plab(n, m, k, CSh): z = CSh[0]*0; return mul(mul(tuple([CSh[0]]+[CSh[1] if p == n else z for p in range(3)]), PW[(n-m) % 3]), E[k])
def pev(q):
    pw = [[q[i]*0+1] for i in range(4)]
    for i in range(4):
        for _ in range(6): pw[i].append(pw[i][-1]*q[i])
    return [pw[0][m[0]]*pw[1][m[1]]*pw[2][m[2]]*pw[3][m[3]] for m in MON]
def pdot(F, r): return sum((b*fq(a) for a, b in zip(F, r) if a), r[0]*0)
def strip1(p):
    for f in (fmpq_poly([0, 1]), fmpq_poly([-1, 1]), fmpq_poly([1, 1]), fmpq_poly([1, 0, 1])):
        while p.degree() > 0 and p % f == 0: p = p//f
    return p
def curve_ok(ns, ks, r, p, q, F):
    """rank 2 of the values of F at the crosses {p,r}, {q,r} for phi_p, phi_q in {+-phi_r, +-phi_r+180} and every non-degenerate phi_r"""
    for ap, aq in itertools.product(ANG, repeat=2):
        y = {r: plab(ns[r], r, ks[r], ANG['phi']), p: plab(ns[p], p, ks[p], ANG[ap]), q: plab(ns[q], q, ks[q], ANG[aq])}; e1, e2 = pev(mul(y[p], conj(y[r]))), pev(mul(y[q], conj(y[r])))
        R = [(pdot(f, e1), pdot(f, e2)) for f in F]; gg = fmpq_poly([0])
        for a, b in itertools.combinations(R, 2):
            d = a[0]*b[1]-a[1]*b[0]
            if d != 0: gg = gg.gcd(d)
            if gg != 0 and strip1(gg).degree() == 0: break
        if gg == 0 or strip1(gg).degree() > 0: return False
    return True

# two-variable polynomials for the repeated class y_1 = y_0 kappa
C2 = fmpq_mpoly_ctx.get(('t', 'u'), Ordering.lex); tt, uu = C2.gens(); one2 = C2.constant(1)
def strip2(f):
    for h in (tt, tt-1, tt+1, tt**2+1, uu, uu-1, uu+1, uu**2+1):
        while f != 0:
            q, r = divmod(f, h)
            if r != 0: break
            f = q
    return f
def no_common_zero(ps):
    ps = [strip2(p) for p in ps if p != 0]
    if any(p.is_constant() for p in ps): return True
    ps.sort(key=lambda p: (p.degrees()[1], p.degrees()[0], len(p))); gg = C2.constant(0)
    for i in range(len(ps)):
        for j in range(i):
            gg = gg.gcd(ps[i].resultant(ps[j], 'u'))
            if gg != 0 and strip2(gg).is_constant(): return True
    return False

def parallel_lemma(d=1):
    """W = (x, u, y+v) and W' = (-y, a, x+b) in the coordinates (n, n', third axis) of label r: r_r^+ = (x, y), r_r^- = +-(-y, x) (a rotation by 90 degrees, d = 1), and two unit vectors
    (u,v), (a,b) of the plane perpendicular to n.  1 lies in the ideal of the 2x2 minors of (W, W'), the three unit conditions and z x y u a (v^2 - y^2) = 1 (or a^2 - y^2)"""
    import sympy as sp
    x, y, u, v, a, b, z = sp.symbols('x y u v a b z'); A, B = (x, u, y+v), (-y, a, b+d*x); M = [A[i]*B[j]-A[j]*B[i] for i, j in ((0, 1), (0, 2), (1, 2))]; U = [x**2+y**2-1, u**2+v**2-1, a**2+b**2-1]
    return all(sp.groebner(M+U+[z*x*y*u*a*f-1], z, x, y, u, v, a, b, order='grevlex').exprs == [1] for f in (v**2-y**2, a**2-y**2))
def part4():
    print('4. crosses off the circles (labels x with left axis n_x, right axis m_x; all choices of K-representatives)')
    P3 = [(0, 1), (1, 2), (0, 2)]; KS = [(0, a, b) for a in range(4) for b in range(4)]; cyc = {(0, 1, 2), (1, 2, 0), (2, 0, 1)}; odd = {(1, 0, 2), (0, 2, 1), (2, 1, 0)}
    # (a) n an odd permutation: all three weights vanish by even forms
    good = all(kill(ns, (0, 1, 2), ks, P3)[0] == set(P3) for ns in odd for ks in KS); report('4a. m = (0,1,2), n an odd permutation: even forms force all three weights to be 0', good)
    # (b) n a cyclic shift of m: normal form of V3
    good = True
    for ns in cyc:
        for ks in KS:
            e = [kk(ks[0], ks[1]), kk(ks[1], ks[2]), kk(ks[2], ks[0])]; good &= len({eps(e[x], (x+1) % 3)*eps(e[(x-1) % 3], (x-1) % 3) for x in range(3)}) == 1
        # sum_x (sigma X_x r_x^+ + X_{x-1} r_x^-) = 0  <=>  X_i (sigma c_i + c_{i+1}) - X_{i-1} s_i + sigma X_{i+1} s_{i+1} = 0  (i = 0,1,2, up to the order of the equations)
        for sg in (1, -1):
            M = [[(CC[x]*sg if p == (ns[x]-1) % 3 else ZERO)+(SS[x]*sg if p == (ns[x]+1) % 3 else ZERO)+(CC[(x+1) % 3] if p == (ns[(x+1) % 3]+1) % 3 else ZERO)-(SS[(x+1) % 3] if p == (ns[(x+1) % 3]-1) % 3 else ZERO) for x in range(3)] for p in range(3)]
            N = [[(CC[i]*sg+CC[(i+1) % 3] if x == i else ZERO)-(SS[i] if x == (i-1) % 3 else ZERO)+(SS[(i+1) % 3]*sg if x == (i+1) % 3 else ZERO) for x in range(3)] for i in range(3)]
            good &= all(any(all(r[x] == t[x] for x in range(3)) for t in N) for r in M)
            det = reduce(sum((N[0][i]*(N[1][(i+1) % 3]*N[2][(i+2) % 3]-N[1][(i+2) % 3]*N[2][(i+1) % 3]) for i in range(3)), ZERO), 'ccc')
            good &= det == (2*(CC[0]+CC[1]+CC[2]+CC[0]*CC[1]*CC[2]) if sg == 1 else -2*SS[0]*SS[1]*SS[2])
    report('4b. n a cyclic shift of m: one sign sigma after shifts by 180; the three linear equations are those of the text; determinants 2(c0+c1+c2+c0c1c2) and -2 s0 s1 s2', good)
    # (c) n takes exactly two values
    good = True; cnt = 0
    for ns in itertools.product(range(3), repeat=3):
        if len(set(ns)) != 2: continue
        r = next(x for x in range(3) if ns.count(ns[x]) == 1); p, q = [x for x in range(3) if x != r]; same = (min(p, q), max(p, q))
        for ks in KS: dead, _, _ = kill(ns, (0, 1, 2), ks, P3); good &= same in dead; good &= curve_ok(ns, ks, r, p, q, forms(ns, (0, 1, 2), ks, False)); cnt += 1
    report('4c. n takes two values: the cross of the two labels with equal n has weight 0 (even forms); on the curves |c0|=|c1|=|c2| the other two weights are 0', good, f'({cnt} cases)')
    report('     algebra: if the vectors (x,u,y+v), (-y,a,x+b) of the two remaining crosses are parallel, no coordinate being zero, then v^2 = y^2 and a^2 = y^2', parallel_lemma())
    report('     control: with (y,a,b-x)-type orientation the implication fails', not parallel_lemma(-1))
    # (d) two labels with equal m
    good = True; g2 = True; cnt = 0; rep = 0
    for m, m2 in itertools.permutations(range(3), 2):
        for ns in itertools.product(range(3), repeat=3):
            if ns[0] > ns[1]: continue
            for ks in KS:
                if ns[0] == ns[1] and ks[1] == 0 and False: continue
                dead, F, vals = kill(ns, (m, m, m2), ks, [(0, 2), (1, 2)]); cnt += 1
                if ns[0] != ns[1]: good &= all((x, 2) in dead for x in (0, 1) if ns[x] == ns[2])
                elif ns[0] == ns[2]: good &= any(reduce(v[0]*8-CC[0]*SS[0]*CC[2]*SS[2], 'ccc') == 0 and reduce(v[1]*8-CC[1]*SS[1]*CC[2]*SS[2], 'ccc') == 0 or reduce(v[0]*8+CC[0]*SS[0]*CC[2]*SS[2], 'ccc') == 0 and reduce(v[1]*8+CC[1]*SS[1]*CC[2]*SS[2], 'ccc') == 0 for v in vals)
                elif ks[1] != 0:
                    y0, y1, y2 = plab(ns[0], m, 0, (one2, tt)), plab(ns[0], m, ks[1], (one2, tt)), plab(ns[2], m2, ks[2], (one2, uu)); FF = forms(ns, (m, m, m2), ks, False); e0, e1 = pev(mul(y0, conj(y2))), pev(mul(y1, conj(y2))); rep += 1
                    g2 &= all(no_common_zero([pdot(f, e0)+sg*pdot(f, e1) for f in FF]) for sg in (1, -1))
    report('4d. m = (m,m,m\'): n_x = n_2 and n_0 != n_1: weight of the cross x2 is 0; n_0 = n_1 = n_2: a form with values S_0 S_2/8, S_1 S_2/8', good, f'({cnt} cases)')
    report('4e. repeated class y_1 = y_0 kappa, n != n_2: the forms have no common zero on (1,1) or (1,-1)', g2, f'({rep} cases)')

def part4g():
    good = True; cnt = 0
    for n, m, m2, k in itertools.product(range(3), range(3), range(3), range(4)):
        if m == m2: continue
        ns, ms, ks = (n, n), (m, m2), (0, k); P = [q for q in O]
        for x in range(2):
            for t in TS[:4]: y = lab(n, ms[x], ks[x], t); P += label_rays(y)+[mul(y, u) for u in E]
        V0 = nullspace([[r[i] for i in EVEN] for r in map(ev, P)], len(EVEN)); ok = False; Q = cross_products(ns, ms, ks, 0, 1); cnt += 1
        for v in V0:
            F = [Fr(0)]*50
            for i, x in zip(EVEN, v): F[i] = x
            p = value(F, Q); ok |= p != 0 and nonvanishing(p)
        good &= ok
    report('4g. two labels with equal left and different right axes, third label in T: a form vanishing at all other addresses is non-zero at their cross', good, f'({cnt} cases)')

# ---------------------------------------------------------------- family with a common left axis
A4 = padd((1, pmul(SQ[0], SQ[0])), (-6, pmul(SQ[0], SQ[1])), (1, pmul(SQ[1], SQ[1]))); B4 = padd((1, pmul(SQ[2], SQ[2])), (-6, pmul(SQ[2], SQ[3])), (1, pmul(SQ[3], SQ[3])))
ALP = padd((1, SQ[0]), (1, SQ[1])); BET = padd((1, SQ[2]), (1, SQ[3])); REB = padd((1, SQ[2]), (-1, SQ[3])); IMB = padd((2, pmul(V[2], V[3]))); REA = padd((1, SQ[0]), (-1, SQ[1]))
B6R = padd((1, pmul(REB, pmul(REB, REB))), (-3, pmul(REB, pmul(IMB, IMB)))); B6I = padd((3, pmul(IMB, pmul(REB, REB))), (-1, pmul(IMB, pmul(IMB, IMB))))
E1 = poly(padd((4, pmul(ALP, B4)), (-4, pmul(BET, A4)))); EX = poly(pmul(pmul(V[1], V[3]), padd((8, A4), (-8, B4)))); EY = poly(pmul(pmul(V[1], V[2]), padd((8, B4), (-8, A4))))
def FW(cS, sS, cD):
    """cS, sS = cos, sin (phi_1 + phi_2), cD = cos(phi_1 - phi_2)"""
    im = padd((cS, IMB), (-sS, REB)); ip = padd((cS, IMB), (sS, REB)); AB = pmul(ALP, padd((1, ALP), (1, BET)))
    return poly(padd((-4, pmul(A4, im)), (2*cS, B6I), (-2*sS, B6R), (-2, pmul(pmul(BET, BET), im)), (-4*cD, pmul(pmul(BET, BET), IMB)), (-1, pmul(AB, ip)), (1, pmul(AB, im)), (2*cD, pmul(AB, IMB))))
FWB = [FW(1, 0, 0), FW(0, 1, 0), FW(0, 0, 1)]
def part4f():
    allc0 = [ev(tuple(a+t*b for a, b in zip(p0, mul(E[1+n], p0)))) for nm, (n, p0) in CIRC.items() if nm in [('u', 0), ('w', 0), ('c+', 1), ('c-', 1), ('c+', 2), ('c-', 2)] for t in TS[:7]]+[ev(o) for o in O]
    good = all(dot(F, r) == 0 for F in (E1, EX, EY) for r in allc0); good2 = True; classes = set()
    for ks in [(0, a, b) for a in range(4) for b in range(4)]:
        sig = [None]*3; tau = [None]*3
        for x in range(3):
            z = (x+1) % 3
            for t in TS[:7]:
                for t2 in TS[:7]:
                    q = mul(lab(0, -z % 3, ks[z], t2), conj(lab(0, -x % 3, ks[x], t))); N = norm(q)**3; r = ev(q); c, s = cs(t); c2, s2 = cs(t2); w = 4*c*s*c2*s2; good &= dot(E1, r)/N == w; X, Y = dot(EX, r)/N/w, dot(EY, r)/N/w
                    if sig[x] is None: cand = [(a, b) for a in (1, -1) for b in (1, -1) if X == -a*s2-b*c and Y == a*c2-b*s]; assert len(cand) == 1; sig[x], tau[x] = cand[0]
                    good &= X == -sig[x]*s2-tau[x]*c and Y == sig[x]*c2-tau[x]*s
        a, b = sig[:], tau[:]
        for x in range(3):
            if b[x] < 0: b[x] = 1; a[(x-1) % 3] *= -1
        classes.add(tuple(a)); eta = [sig[x]*tau[x] for x in range(3)]
        for x in range(3):                                                  # basis of the coefficients of Fw: cos S, sin S, cos D
            z = (x+1) % 3
            for t in TS[:7]:
                for t2 in TS[:7]:
                    r = nev(mul(lab(0, -z % 3, ks[z], t2), conj(lab(0, -x % 3, ks[x], t)))); c, s = cs(t); c2, s2 = cs(t2); w = 4*c*s*c2*s2*eta[x]
                    good2 &= dot(FWB[0], r) == w*(c*c2-s*s2) and dot(FWB[1], r) == w*(s*c2+c*s2) and dot(FWB[2], r) == 0
    report('4f. common left axis, e = 0,1,2: forms E1, EX, EY vanish on O and the six circles of the axis; values s_x s_{x+1} (1, X_x, Y_x), X+iY = i sigma e^{i phi_{x+1}} - tau e^{i phi_x}', good)
    report('     after shifts by 180 all tau = 1 and all sigma are equal', classes == {(1, 1, 1), (-1, -1, -1)})
    report('     Fw = cos S F1 + sin S F2 + cos D F3, S = phi_1+phi_2, D = phi_1-phi_2: values s_x s_{x+1} eta_x cos(phi_x+phi_{x+1}-S) at the crosses', good2)
    good3 = True
    for t in TS:
        c, s = cs(t); r = nev((0, 0, 1, t)); c2, s2 = c*c-s*s, 2*s*c; good3 &= [dot(F, r) for F in FWB] == [4*s*c2, 4*s*s2, -4*s] and all(dot(F, ev((1, t, 0, 0))) == 0 for F in FWB)
    for nm in [('c+', 1), ('c-', 1), ('c+', 2), ('c-', 2)]:
        n, p0 = CIRC[nm]; good3 &= all(dot(F, ev(tuple(a+t*b for a, b in zip(p0, mul(E[1+n], p0))))) == 0 for F in FWB for t in TS)
    good3 &= all(dot(F, ev(o)) == 0 for F in FWB for o in T) and all(sum(dot(F, nev(o)) for o in O) == 0 for F in FWB)
    report('     Fw on w_0 = -8 sin(p) sin(p-phi_1) sin(p-phi_2); zero on u_0, on the r = 1, 2 circles and on T; mean 0', good3)
    # algebra of the exceptional surface
    R = fmpq_mpoly_ctx.get(('a', 'b'), Ordering.lex); a, b = R.gens(); k = [a, b, -a-b]; e2 = a*b+b*k[2]+k[2]*a; q = -e2; alg = 2*q == k[0]**2+k[1]**2+k[2]**2
    for x in range(3):
        y, z = (x+1) % 3, (x-1) % 3; alg &= k[x]*(k[z]+k[y]) == -k[x]**2 and k[x]**2-k[z]*k[y] == -e2                         # mu_x conj(mu_{x+1}) = -k_x^2 - i sigma e2
        alg &= (k[x]**2+k[z]**2)*(k[y]**2+k[x]**2)-k[x]**4 == e2**2 and (k[z]**2+k[y]**2)-(k[x]**2+k[z]**2)-(k[y]**2+k[x]**2) == -2*k[x]**2
    D0, D2 = k[0]**4+q**2, k[2]**4+q**2; alg &= k[0]*(k[2]**4-q**2)*D0+k[1]*D0*D2+k[2]*(k[0]**4-q**2)*D2 == -2*q**2*(k[0]*D0+k[2]*D2)
    report('     algebra: q = (k0^2+k1^2+k2^2)/2 = -e2, the products mu conj(mu), and p0 = -2q^2 [k0/(k2^4+q^2) + k2/(k0^4+q^2)]', alg)


# ---------------------------------------------------------------- 5. weights on the circles: finite case analysis
def label_points(n, e, s):
    """circle -> sign of sin 2 alpha of the two label points on it (u circles: 0)"""
    out = {}
    if e != 0: out['u', n] = 0; out['w', n] = s
    if e != 1: out['c+', (n+1) % 3] = out['c-', (n+1) % 3] = s
    if e != 2: out['c+', (n-1) % 3] = -s; out['c-', (n-1) % 3] = s
    return out
def cross_options(a, b):
    """possible positions of the cross of two labels: list of (kind, circle or O class, sign)"""
    if 'U' in (a, b) or (a == 'K' and b == 'K'): return [None]
    if 'K' in (a, b):
        n, m, s = b if a == 'K' else a; e = (n-m) % 3
        return {0: [('pt', ('u', n), 0), ('pt', ('w', n), s)], 1: [('pt', ('c+', (n+1) % 3), s), ('pt', ('c-', (n+1) % 3), s)], 2: [('pt', ('c+', (n-1) % 3), -s), ('pt', ('c-', (n-1) % 3), s)]}[e]
    (n, m, s), (n2, m2, s2) = a, b
    if m != m2: return [None]                                        # off the circles: weight 0 by part 4
    if n == n2: return [None, ('pt', ('u', n), 0), ('O', ('rho', n), 0), ('pt', ('w', n), 1), ('pt', ('w', n), -1), ('O', ('i+', n), 0), ('O', ('i-', n), 0)]
    j = -(n+n2) % 3; return [None, ('O', ('rho', j), 0)]+[('pt', (c, j), x) for c in ('c+', 'c-') for x in (1, -1)]+[('O', ('i+', j), 0), ('O', ('i-', j), 0)]
def feasible(labels, need=2):
    """is there a placement of the crosses for which every class of O minus T can receive mass?  a circle w, c can carry mass only if it has >= 2 points with
    sin 2 alpha > 0 and >= 2 points with sin 2 alpha < 0 (equal mass and barycentre of two disjoint point sets of the unit circle)"""
    real = [x for x in labels if x not in ('K', 'U')]; base = {}
    for n, m, s in real:
        for c, x in label_points(n, (n-m) % 3, s).items(): d = base.setdefault(c, [0, 0, 0]); d[x] += 2                     # index 0: u circle, 1: plus, -1: minus
    pairs = list(itertools.combinations(range(len(labels)), 2)); cnt = 0
    for pos in itertools.product(*[cross_options(labels[a], labels[b]) for a, b in pairs]):
        at = {p: x for p, x in zip(pairs, pos)}; cnt += 1
        if any(sum(at[p] is not None and at[p][0] == 'O' for p in itertools.combinations(tr, 2)) >= 2 and all(at[p] is not None for p in itertools.combinations(tr, 2)) for tr in itertools.combinations(range(len(labels)), 3)): continue     # a b^-1, b c^-1 in O minus T => a c^-1 in T (position None)
        pt = {c: list(v) for c, v in base.items()}; hit = {x[1] for x in pos if x and x[0] == 'O'}
        for x in pos:
            if x and x[0] == 'pt': pt.setdefault(x[1], [0, 0, 0])[x[2]] += 1
        carry = lambda c: c in pt and (sum(pt[c]) > 0 if c[0] == 'u' else pt[c][1] >= need and pt[c][-1] >= need)
        if all((carry(('w', j)) or carry(('c+', j)) or ('i+', j) in hit) and (carry(('w', j)) or carry(('c-', j)) or ('i-', j) in hit) and (carry(('u', j)) or carry(('c+', j)) or carry(('c-', j)) or ('rho', j) in hit) for j in range(3)): return True, cnt
    return False, cnt
def part5():
    print('5. weights on the circles'); L = [(n, m, s) for n in range(3) for m in range(3) for s in (1, -1)]+['K', 'U']; bad = []; tot = 0; num = 0
    for tr in itertools.combinations_with_replacement(L, 3):
        f, c = feasible(tr); tot += c; num += 1
        if f: bad.append(tr)
    report('no pattern of three labels lets every class of O minus T receive mass', not bad, f'({num} patterns of (n, m, sign of sin 2 phi) or T-labels, {tot} placements of the crosses)')
    g4 = [(0, 0, 1), (0, 0, -1), (0, 2, 1), (0, 2, -1)]; report('control: the four labels g, g^-1, gh, g^-1 h pass the same test', feasible(g4)[0])
    report('control: with the (wrong) requirement of one point per sign some triples would pass', any(feasible(tr, 1)[0] for tr in itertools.combinations_with_replacement(L, 3)))

if __name__ == '__main__':
    t0 = time.time(); part1(); part2(); part2b(); print('3. V3 at the crosses'); report('-8 Phi(y y\'^-1) = S S\' (eps(m+1) r+ + eps(m) r\'-) for m\' = m+1, all n, n\', k, k\'', part3()); report('control: with one sign changed the identity fails', not part3(True))
    part4(); part4f(); part4g(); part5()
    print(f'{time.time()-t0:.1f}s'); print('RESULT:', 'as stated' if OK else 'FAILED')
