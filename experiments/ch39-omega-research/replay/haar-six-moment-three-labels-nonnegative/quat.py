"""Common exact tools: quaternions with integer or rational entries, the 50 symmetric sextic monomials, exact linear algebra (python-flint)."""
import itertools
from fractions import Fraction as Fr
from flint import fmpq, fmpq_mat

MON84 = [(a, b, c, 6-a-b-c) for a in range(7) for b in range(7-a) for c in range(7-a-b)]
MON = [m for m in MON84 if m[0] % 2 == 0]                       # even in the real part: invariant under q -> q^-1
E = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]     # 1, i, j, k
H = (1, 1, 1, 1); H2 = (-1, 1, 1, 1); PW = [E[0], H, H2]         # 1, 2h, 2h^2
OLD = [(1, a, b, c) for a in (1, -1) for b in (1, -1) for c in (1, -1)]

def mul(p, q):
    a, b, c, d = p; e, f, g, h = q
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g, a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)
def conj(p): return (p[0], -p[1], -p[2], -p[3])
def norm(p): return sum(x*x for x in p)
def prim(q):
    """primitive integer representative of the ray, first nonzero entry positive"""
    from math import gcd
    d = 1
    for x in q: d = d*Fr(x).denominator//gcd(d, Fr(x).denominator)
    v = [int(Fr(x)*d) for x in q]; g = 0
    for x in v: g = gcd(g, abs(x))
    s = next(x for x in v if x); g = g if s > 0 else -g
    return tuple(x//g for x in v)
def key(q): return min(prim(q), prim(conj(q)))                   # ray modulo inversion
O = [q for q in itertools.product((-1, 0, 1), repeat=4) if norm(q) in (1, 2, 4) and next(x for x in q if x) > 0]
T = [q for q in O if norm(q) != 2]; OT = [q for q in O if norm(q) == 2]
def ev(q, mon=MON): return [q[0]**m[0]*q[1]**m[1]*q[2]**m[2]*q[3]**m[3] for m in mon]
def nev(q, mon=MON): n = norm(q)**3; return [Fr(x)/n for x in ev(q, mon)]
def _df(n): return 1 if n <= 0 else n*_df(n-2)
def moment(m): return Fr(0) if any(x % 2 for x in m) else Fr(_df(m[0]-1)*_df(m[1]-1)*_df(m[2]-1)*_df(m[3]-1), 192)
def fq(x): x = Fr(x); return fmpq(x.numerator, x.denominator)
def rank(rows): return fmpq_mat(len(rows), len(rows[0]), [fq(x) for r in rows for x in r]).rank() if rows else 0
def nullspace(rows, nc):
    """basis of {v : row . v = 0 for all rows}"""
    R, rk = fmpq_mat(len(rows), nc, [fq(x) for r in rows for x in r]).rref(); piv = []; c = 0
    for i in range(rk):
        while R[i, c] == 0: c += 1
        piv.append(c); c += 1
    out = []
    for f in [j for j in range(nc) if j not in piv]:
        v = [Fr(0)]*nc; v[f] = Fr(1)
        for i, p in enumerate(piv): v[p] = -Fr(int(R[i, f].p), int(R[i, f].q))
        out.append(v)
    return out
def dot(F, r): return sum((a*b for a, b in zip(F, r) if a), Fr(0))
