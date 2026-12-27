# Main-line check: three triples modulo 17 that the first author's congruence program does not count as
# "columns independent".  Own code: exact rank over F_17 of the 36 columns (8 from T, 24 label addresses,
# 3 crossings, Haar) restricted to the 50 sextic monomials with even exponent of w.
import itertools
from fractions import Fraction as F
from flint import nmod_mat
p = 17
def qmul(a, b):
    return (a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
            a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0])
def conj(a): return (a[0], -a[1], -a[2], -a[3])
MON = [e for e in itertools.product(range(7), repeat=4) if sum(e) == 6 and e[0] % 2 == 0]
assert len(MON) == 50
def col(q):
    """the 50 monomials on q/|q| modulo p; only |q|^6 = (|q|^2)^3 is needed"""
    n = sum(x * x for x in q) % p
    assert n != 0
    inv = pow(n, -3, p)
    return [q[0]**e[0] * q[1]**e[1] * q[2]**e[2] * q[3]**e[3] * inv % p for e in MON]
def dfact(n):
    r = 1
    for k in range(1, 2 * n, 2): r *= k
    return r
def haar(e):
    if any(x % 2 for x in e): return 0
    num = 1
    for x in e: num *= dfact(x // 2)
    return num * pow(192, -1, p) % p          # E = prod (2a-1)!! / (4*6*8)
U8 = [(1, s, t, u) for s in (1, -1) for t in (1, -1) for u in (1, -1)]
T8 = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)] + [(1, 1, t, u) for t in (1, -1) for u in (1, -1)]
# the symmetrised column of q is the sum over q and its conjugate; on monomials with even w-exponent the two agree
for q in U8 + T8:
    assert col(q) == col(conj(q))
def rank(cols):
    return nmod_mat([list(r) for r in zip(*cols)], p).rank()
squares = {x * x % p for x in range(1, p)}
ok = True
TRIPLES = [[(0, 1, 2, 5), (1, 3, 2, 11), (1, 10, 2, 13)], [(1, 1, 2, 3), (1, 7, 9, 14), (1, 5, 3, 12)], [(1, 1, 2, 6), (1, 14, 15, 15), (1, 12, 12, 13)]]
for labs in TRIPLES:
    assert all(sum(x * x for x in y) % p in squares for y in labs)       # residues of rational unit quaternions
    cols = [col(t) for t in T8]
    cols += [col(qmul(y, conj(u))) for y in labs for u in U8]
    cols += [col(qmul(x, conj(y))) for x, y in itertools.combinations(labs, 2)]
    r35 = rank(cols)
    r36 = rank(cols + [[haar(e) for e in MON]])
    print(labs, "address columns", len(cols), "rank", r35, "with Haar", r36)
    ok &= (len(cols) == 35 and r35 == 35 and r36 == 36)
# control: an octahedral direction among the labels makes the columns dependent or gives a law
labs = [(1, 1, 0, 0), (1, 3, 2, 11), (1, 10, 2, 13)]
cols = [col(t) for t in T8] + [col(qmul(y, conj(u))) for y in labs for u in U8] + [col(qmul(x, conj(y))) for x, y in itertools.combinations(labs, 2)]
print("control with the label 1+i:", rank(cols), rank(cols + [[haar(e) for e in MON]]))
print("RESULT:", "as stated" if ok else "FAILED")
