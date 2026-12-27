"""Spot check of the sextic certificate of the second proof (../review/cert190.txt), written separately from the review programs.

Taken from ../review/t1_lib.py: only expand(), which turns the stored coefficients into the polynomials y_k(a,b,c,d).
Redone here with plain Python integers and a small polynomial class: quaternion products, the twelve quartic functions of
section 9.3 of ../../haar-six-moment-twelve-maps.md, the sextic form

    F_g(q) = (q1+q2)^2 * sum_k c_k(g) * [f_k(q) + f_k(conj q) + f_k(sigma q) + f_k(sigma conj q)],

its values at the 100 addresses x conj(y) of the ten labels U + {g, h} (h = sigma(g) and h = sigma(g) k), and its Haar mean.
Expected at every random integer point g:  F_g vanishes at all addresses, and
    mean F_g = C0 * mult * N^4 * (p1^2 + p2^2 + p3^2 + p4^2)^2,   C0 * mult > 0.
A real law would give mean F_g = 0, so p1 = ... = p4 = 0 wherever a law exists.
Exit code 0 iff everything is as stated; the last line is RESULT: as stated or RESULT: FAILED."""
import os, random, sys
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__)); sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(HERE, '..', 'review'))
import t1_lib                                                         # only expand() is used

def mul(p, q):
    a, b, c, d = p; e, f, g, h = q
    return (a*e - b*f - c*g - d*h, a*f + b*e + c*h - d*g, a*g - b*h + c*e + d*f, a*h + b*g - c*f + d*e)
def conj(p): return (p[0], -p[1], -p[2], -p[3])
def sigma(p): return (p[0], p[2], p[1], -p[3])
UNITS = ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))
def rot(q):
    """|q|^2 R_q: column p is the imaginary part of q e_p conj(q)."""
    cols = [mul(mul(q, e), conj(q)) for e in UNITS]
    return [[cols[p][i + 1] for p in range(3)] for i in range(3)]
KEYS = ['a1', 'a4', 'c1', 'c2', 'c3', 'c4', 'f1', 'f2', 'f3', 'e1', 'e2', 'e3']
def funcs(q):
    """the twelve functions of the table in section 9.3, each multiplied by |q|^4"""
    A = rot(q); m = q[0]*q[0] + q[1]*q[1] + q[2]*q[2] + q[3]*q[3]
    Pi = lambda i, j: A[(i + 1) % 3][(j + 2) % 3]*A[(i + 2) % 3][(j + 1) % 3]
    s = lambda i, j: A[i][j]*A[i][j]
    return {'a1': m*(A[0][0] + A[1][1]), 'a4': m*(A[0][2] + A[2][0] - A[1][2] - A[2][1]), 'c1': Pi(0, 0) + Pi(1, 1), 'c2': Pi(2, 2),
            'c3': Pi(0, 1) + Pi(1, 0), 'c4': Pi(0, 2) + Pi(2, 0) - Pi(1, 2) - Pi(2, 1), 'f1': s(2, 2) + m*A[2][2],
            'f2': s(0, 0) + s(1, 1) - s(2, 2)*2, 'f3': m*(A[0][1] + A[1][0]) + s(2, 2) - m*m, 'e1': A[2][0]*A[2][1],
            'e2': A[0][1]*A[0][2] - A[1][2]*A[1][0], 'e3': A[1][1]*A[1][2] - A[0][2]*A[0][0]}
def orbit(q):
    """(q1+q2)^2 times the sum of the twelve functions over q, conj q, sigma q, sigma conj q"""
    w = (q[1] + q[2])*(q[1] + q[2]); T = [funcs(x) for x in (q, conj(q), sigma(q), sigma(conj(q)))]
    return {k: w*(T[0][k] + T[1][k] + T[2][k] + T[3][k]) for k in KEYS}

class P:
    """integer polynomials in four variables, as dictionaries exponent tuple -> coefficient"""
    def __init__(self, d): self.d = {m: v for m, v in d.items() if v}
    @staticmethod
    def lift(x): return x if isinstance(x, P) else P({(0, 0, 0, 0): x})
    def __add__(self, o):
        o = P.lift(o); d = dict(self.d)
        for m, v in o.d.items(): d[m] = d.get(m, 0) + v
        return P(d)
    __radd__ = __add__
    def __neg__(self): return P({m: -v for m, v in self.d.items()})
    def __sub__(self, o): return self + (-P.lift(o))
    def __rsub__(self, o): return P.lift(o) - self
    def __mul__(self, o):
        o = P.lift(o); d = {}
        for m, v in self.d.items():
            for n, w in o.d.items():
                k = (m[0] + n[0], m[1] + n[1], m[2] + n[2], m[3] + n[3]); d[k] = d.get(k, 0) + v*w
        return P(d)
    __rmul__ = __mul__
    def at(self, q): return sum(v*q[0]**m[0]*q[1]**m[1]*q[2]**m[2]*q[3]**m[3] for m, v in self.d.items())
def dfact(n):
    r = 1
    while n > 1: r *= n; n -= 2
    return r
def haar(m):
    """mean of the monomial q^m of degree 6 over the unit sphere"""
    if any(x % 2 for x in m): return Fraction(0)
    r = 1
    for x in m: r *= dfact(x - 1)
    return Fraction(r, 192)

ok = True
def check(name, good, info=''):
    global ok
    ok = ok and bool(good); print('PASS' if good else 'FAIL', name, info)

X = tuple(P({tuple(int(i == j) for j in range(4)): 1}) for i in range(4))
SYM = orbit(X)
check('the twelve forms are homogeneous of degree 6', all(all(sum(m) == 6 for m in SYM[k].d) for k in KEYS))
MEAN = {k: sum((v*haar(m) for m, v in SYM[k].d.items()), Fraction(0)) for k in KEYS}
C0 = MEAN['c2']
check('Haar means of the twelve forms: c2 gives C0 = %s, c3 gives -2 C0, the others 0' % C0, C0 != 0 and MEAN['c3'] == -2*C0 and all(MEAN[k] == 0 for k in KEYS if k not in ('c2', 'c3')))
rnd = random.Random(20261227)
pt = tuple(rnd.randint(-9, 9) for _ in range(4)); direct = orbit(pt)
check('the polynomial class agrees with direct integer evaluation at a random point', all(SYM[k].at(pt) == direct[k] for k in KEYS))

lines = [l.split() for l in open(os.path.join(HERE, '..', 'review', 'cert190.txt')) if l.strip() and l[0] != '#']
assert lines[0][0] == 'mult'; mult = int(lines[0][1])
Y = t1_lib.expand([(l[0], tuple(int(x) for x in l[1:5]), int(l[5])) for l in lines[1:]])
unpack = lambda q: (q & 255, q >> 8 & 255, q >> 16 & 255, q >> 24)
def coefs(g):
    n = sum(x*x for x in g); out = {}
    for k in KEYS:
        y = sum(v*g[0]**e[0]*g[1]**e[1]*g[2]**e[2]*g[3]**e[3] for e, v in ((unpack(q), v) for q, v in Y[k].items()))
        out[k] = y*(1 if k in ('a1', 'a4') else n)*(2 if k[0] == 'e' else 1)
    return out
OLD = [(1, s, t, u) for s in (1, -1) for t in (1, -1) for u in (1, -1)]
def addresses(g, h):
    lab = OLD + [g, h]; return {mul(x, conj(y)) for x in lab for y in lab}
def value(c, q):
    o = orbit(q); return sum(c[k]*o[k] for k in KEYS)
def pvals(g):
    a, b, c, d = g
    return (a*d*(a*a - d*d) + b*c*(b*b - c*c), b*c*(b*b - c*c) - a*d*(a*a - d*d),
            a**3*(b - c) - a*(b**3 - c**3) + d*(b**3 + c**3) - d**3*(b + c), a*(b*c + d*d)*(b - c) + d*(b*c - a*a)*(b + c))
check('C0 * mult > 0', C0*mult > 0)
K = (0, 0, 0, 1); I = (0, 1, 0, 0)
pts = []
while len(pts) < 12:
    g = tuple(rnd.randint(-9, 9) for _ in range(4))
    if any(g): pts.append(g)
van1 = van2 = mean_ok = True; nonzero = 0
for g in pts:
    c = coefs(g); n = sum(x*x for x in g)
    van1 = van1 and all(value(c, q) == 0 for q in addresses(g, sigma(g)))
    van2 = van2 and all(value(c, q) == 0 for q in addresses(g, mul(sigma(g), K)))
    m = sum((c[k]*MEAN[k] for k in KEYS), Fraction(0)); s = sum(p*p for p in pvals(g))
    mean_ok = mean_ok and m == C0*mult*n**4*s*s; nonzero += (m != 0)
check('12 random integer points: F_g vanishes at all addresses of U + {g, sigma(g)}', van1)
check('12 random integer points: F_g vanishes at all addresses of U + {g, sigma(g) k}', van2)
check('12 random integer points: mean F_g = C0 * mult * N^4 * (p1^2+p2^2+p3^2+p4^2)^2', mean_ok, '(nonzero at %d of them)' % nonzero)
E8 = [mul((0, 1, 1, 0), c) for c in OLD]
check('at the eight rays (i+j) U, where a law exists: p1 = p2 = p3 = p4 = 0', all(all(p == 0 for p in pvals(g)) for g in E8))
# controls
g = pts[0]; c = coefs(g)
check('control: F_g does not vanish at the addresses of U + {g, i g conj(i)}', any(value(c, q) != 0 for q in addresses(g, mul(mul(I, g), conj(I)))))
c2 = dict(c); c2['e1'] = c2['e1'] + 1
check('control: with one coefficient changed F_g does not vanish at the addresses of U + {g, sigma(g)}', any(value(c2, q) != 0 for q in addresses(g, sigma(g))))
print('RESULT:', 'as stated' if ok else 'FAILED'); sys.exit(0 if ok else 1)
