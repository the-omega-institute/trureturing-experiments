"""Looking for counterexamples to theorem B at irrational points.
Exact decision over K = Q(sqrt D): the 84 sextic equations for ten labels U + {g, h}, h = sigma(g) or sigma(g) k, coordinates of g in Z[sqrt D].
One column per distinct address ray, scaled by |q|^6 (a nonzero element of K).  A w = b (b rational) is solvable over R iff over K iff the rational system
[[A0, D A1], [A1, A0]] (w0, w1) = (b, 0) is solvable (A = A0 + sqrt(D) A1); decided by two integer ranks (flint).
Nothing of the reviewed derivation is used (no averaging, no quartic equations, no D(g,h)).
usage: python3 r1_irrational.py part [part ...]      parts: small2 small3 small5 planes kappa0 near ico lines random"""
import sys, time, random, itertools, math
from fractions import Fraction
from flint import fmpz_mat
from q190 import U, K, E, MONO6, haar_mono, sigma, mul as qmul
class Z2:
    """x + y sqrt(D)"""
    __slots__ = ('x', 'y'); D = 2
    def __init__(s, x, y=0): s.x = x; s.y = y
    def __add__(s, o): return Z2(s.x + o.x, s.y + o.y) if isinstance(o, Z2) else Z2(s.x + o, s.y)
    __radd__ = __add__
    def __neg__(s): return Z2(-s.x, -s.y)
    def __sub__(s, o): return s + (-o)
    def __rsub__(s, o): return (-s) + o
    def __mul__(s, o): return Z2(s.x*o.x + Z2.D*s.y*o.y, s.x*o.y + s.y*o.x) if isinstance(o, Z2) else Z2(s.x*o, s.y*o)
    __rmul__ = __mul__
    def __eq__(s, o): return (s.x, s.y) == ((o.x, o.y) if isinstance(o, Z2) else (o, 0))
    def __hash__(s): return hash((s.x, s.y))
    def __bool__(s): return s.x != 0 or s.y != 0
    def conj(s): return Z2(s.x, -s.y)
    def nrm(s): return s.x*s.x - Z2.D*s.y*s.y
    def __repr__(s): return '%d%+d r' % (s.x, s.y) if s.y else str(s.x)
def lift(q): return tuple(x if isinstance(x, Z2) else Z2(x) for x in q)
def rkey(q):
    """canonical key of the ray over K: divide by the first nonzero coordinate."""
    i = next(k for k in range(4) if q[k]); c = q[i].conj(); n = q[i].nrm(); out = []
    for t in q: z = t*c; out.append((Fraction(z.x, n), Fraction(z.y, n)))
    return tuple(out)
H6 = [haar_mono(m) for m in MONO6]; DEN = math.lcm(*[x.denominator for x in H6]); B6 = [int(x*DEN) for x in H6]
EXPO = MONO6
def column(q):
    pw = []
    for t in q:
        l = [Z2(1)]
        for _ in range(6): l.append(l[-1]*t)
        pw.append(l)
    ab = {(i, j): pw[0][i]*pw[1][j] for i in range(7) for j in range(7 - i)}; cd = {(i, j): pw[2][i]*pw[3][j] for i in range(7) for j in range(7 - i)}
    return [ab[m[0], m[1]]*cd[m[2], m[3]] for m in EXPO]
def conjq(q): return (q[0], -q[1], -q[2], -q[3])
UL = [lift(c) for c in U]
_old = {}
def oldcols():
    if Z2.D not in _old:
        s = {}
        for x in UL:
            for y in UL: q = qmul(x, conjq(y)); s.setdefault(rkey(q), q)
        _old[Z2.D] = {k: column(q) for k, q in s.items()}
    return _old[Z2.D]
def has_law(g, second):
    g = lift(g); h = sigma(g)
    if second: h = qmul(h, lift(K))
    cols = dict(oldcols())
    for x in [g, h]:
        for y in UL:
            for q in (qmul(x, conjq(y)), qmul(y, conjq(x))):
                k = rkey(q)
                if k not in cols: cols[k] = column(q)
    for q in (qmul(g, conjq(h)), qmul(h, conjq(g))):
        k = rkey(q)
        if k not in cols: cols[k] = column(q)
    L = list(cols.values()); n = len(L); rational = all(t.y == 0 for c in L for t in c)
    if rational: A = [[c[i].x for c in L] for i in range(84)]; rhs = [[b] for b in B6]
    else:
        A = [[c[i].x for c in L] + [Z2.D*c[i].y for c in L] for i in range(84)] + [[c[i].y for c in L] + [c[i].x for c in L] for i in range(84)]; rhs = [[b] for b in B6] + [[0]]*84
    r = fmpz_mat(A).rank(); r2 = fmpz_mat([a + b for a, b in zip(A, rhs)]).rank(); return r == r2, n
EXC = [qmul(E, c) for c in U]
def is_exc(g): return rkey(lift(g)) in EXK
def run(name, D, pts):
    global EXK
    Z2.D = D; EXK = {rkey(lift(q)) for q in EXC}; seen = set(); t0 = time.time(); n = law = 0; bad = []; irr = 0
    for g in pts:
        g = lift(g)
        if not any(g): continue
        k = rkey(g)
        if k in seen: continue
        seen.add(k); irr += any(t[1] for t in k); want = k in EXK
        for second in (False, True):
            got, _ = has_law(g, second); n += 1; law += got
            if got != want: bad.append((g, second, got))
    print('%s, D = %d: %d rays (%d not rational), %d decisions, solvable %d (expected: the rays of e U only), mismatches %d %s   [%.0fs]' % (name, D, len(seen), irr, n, law, len(bad), bad[:3], time.time() - t0)); sys.stdout.flush(); return not bad
def coef(B): return [Z2(x, y) for x in range(-B, B + 1) for y in range(-B, B + 1)]
def half(it):
    """rays up to sign: first nonzero coordinate with first nonzero component positive"""
    for g in it:
        f = next((t for t in g if t), None)
        if f is not None and (f.x > 0 or (f.x == 0 and f.y > 0)): yield g
def part(p):
    rnd = random.Random(1900); ok = True
    if p.startswith('small'):
        D = int(p[5:]); Z2.D = D; ok &= run('all rays with coordinates x + y sqrt D, x, y in {-1,0,1}', D, half(itertools.product(coef(1), repeat=4)))
    if p == 'planes':
        for D in (2, 3, 5):
            Z2.D = D; cs = coef(1); pl = []
            for x, y, z in itertools.product(cs, repeat=3): pl += [(x, x, y, z)]
            ok &= run('plane a = b, all x, y in {-1,0,1}', D, half(pl)); more = []
            for f in (lambda x, y, z: (x, -x, y, z), lambda x, y, z: (x, y, x, z), lambda x, y, z: (x, y, -x, z), lambda x, y, z: (x, y, z, y), lambda x, y, z: (x, y, z, -y), lambda x, y, z: (x, y, z, z), lambda x, y, z: (x, y, z, -z)):
                for _ in range(60): more.append(f(*(Z2(rnd.randint(-4, 4), rnd.randint(-4, 4)) for _ in range(3))))
            ok &= run('the other seven planes, random coefficients up to 4', D, more)
    if p == 'kappa0':
        # kappa = 0 (perm R_g = 0 by a column +-(1,1,0)/sqrt 2): k -> +-(i+j)/sqrt2 etc., times the stabiliser of the axis
        Z2.D = 2; r = Z2(0, 1); pts = []; ax = []
        for eps in (1, -1): ax += [((0, eps, eps, r), 3), ((0, r + eps, eps, 0), 1), ((0, eps, r + eps, 0), 2)]
        for base, axis in ax:
            for x, y in itertools.product(coef(2), repeat=2):
                if not (x or y): continue
                s = [Z2(0)]*4; s[0] = x; s[axis] = y; pts.append(qmul(lift(base), tuple(s)))
        ok &= run('kappa = 0 with a column +-(1,1,0)/sqrt 2', 2, pts)
    if p == 'near':
        for D, eps in ((2, Z2(-1, 1)), (3, Z2(2, -1)), (5, Z2(-2, 1))):                         # small units sqrt2-1, 2-sqrt3, sqrt5-2
            Z2.D = D; pts = []; pw = [Z2(1)]
            for _ in range(6): pw.append(pw[-1]*eps)
            for q in EXC:
                for k in (1, 2, 3, 4, 6):
                    for dd in ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (1, 1, 0, 0), (1, 0, 1, 0), (0, 1, 1, 0), (0, 0, 1, 1), (1, 1, 1, 1), (1, -1, 1, 1), (1, 2, -1, 3)):
                        pts.append(tuple(Z2(int(a)) + pw[k]*b for a, b in zip(q, dd)))
            ok &= run('rays at distance about eps^k (k = 1,2,3,4,6) from the eight rays, eps = %r' % eps, D, pts)
    if p == 'ico':
        Z2.D = 5; phi2, one2, inv2 = Z2(1, 1), Z2(2), Z2(-1, 1); pts = []                       # 2 phi, 2, 2/phi
        for pm in itertools.permutations(range(4)):
            sgn = 1
            for i in range(4):
                for j in range(i): sgn *= 1 if pm[j] < pm[i] else -1
            for s in itertools.product((1, -1), repeat=3):
                b = [phi2*s[0], one2*s[1], inv2*s[2], Z2(0)]; pts.append(tuple(b[pm[i]] for i in range(4)))   # both parities: the two icosahedral groups containing U
        ok &= run('the rays of the two icosahedral groups that contain U', 5, pts); tw = []
        for q in pts[::3]:
            for o in ((1, 1, 0, 0), (0, 1, 1, 0)): tw.append(qmul(q, lift(o)))
        ok &= run('... and their products with 1+i, i+j', 5, tw)
    if p == 'lines':
        for D, pts in ((6, [(2, Z2(0, 1), Z2(0, 1), 0), (Z2(0, 1), 3, 3, 0), (2, Z2(0, 1), 0, -2), (Z2(0, 1), 2, 0, Z2(0, -1)), (3, Z2(0, 1), Z2(0, 1), 0), (3, Z2(0, 1), 0, -3)]),
                       (2, [(1, Z2(0, 1), Z2(0, 1), 0), (Z2(0, 1), 1, 1, 0), (1, Z2(0, 1), 0, -1), (Z2(0, 1), 1, 0, Z2(0, -1))])):
            Z2.D = D; ok &= run('parameters where one of the hand formulas of 9.4 degenerates', D, pts)
        for D in (2, 3, 5):
            Z2.D = D; cs = coef(3); pts = []
            for x in cs:
                pts += [(1, 0, 0, x), (1, x, x, 0), (1, x, 0, -1), (0, 1, 1, x), (x, 1, -1, 0), (1, x, 0, 1), (x, 0, 1, -x), (0, x, 1, 0)]
            ok &= run('the special lines, parameter x + y sqrt D, |x|, |y| <= 3', D, pts)
    if p == 'random':
        for D in (2, 3, 5, 7):
            Z2.D = D; pts = [tuple(Z2(rnd.randint(-5, 5), rnd.randint(-5, 5)) for _ in range(4)) for _ in range(400)]; ok &= run('random rays, coefficients up to 5', D, pts)
            pts = []                                                                              # Phi = 0: the parametrisation of section 3
            for _ in range(200):
                u1, u2, v1, v2 = (Z2(rnd.randint(-2, 2), rnd.randint(-2, 2)) for _ in range(4)); pts.append((2*u1*v1, u2*(v2 - v1), -(u2*(v1 + v2)), 2*u1*v2))
            ok &= run('random rays with Phi = 0', D, pts)
    if p == 'control':
        # the test can say yes: the eight rays times irrational scalars, and one wrong right side must be refused
        for D, s in ((2, Z2(1, 1)), (3, Z2(2, 1)), (5, Z2(1, 1))):
            Z2.D = D; ok &= run('the eight rays multiplied by an irrational number', D, [tuple(s*int(x) for x in q) for q in EXC])
            _old.clear(); i0 = MONO6.index((2, 2, 2, 0)); B6[i0] += 1; got = [has_law(q, False)[0] for q in EXC]; B6[i0] -= 1; print('   with the moment of a^2 b^2 c^2 changed: solvable at', sum(got), 'of 8 rays'); ok &= not any(got)
            # (the moment of d^6 alone would be no control: the ray k can absorb it)
    return ok
if __name__ == '__main__':
    ok = True
    for p in sys.argv[1:] or ['control', 'lines', 'kappa0']: ok = part(p) and ok
    print('RESULT: as stated' if ok else 'RESULT: FAILED')
