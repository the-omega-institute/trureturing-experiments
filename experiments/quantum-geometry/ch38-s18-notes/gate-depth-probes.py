"""Checks for gate-depth-probes.md.  Standard library only.  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/gate-depth-probes.py
Finite statements use fractions and exact arithmetic in Q(sqrt 2) and Q(sqrt 5).
"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations
from math import sqrt
from random import Random

from notes_common import Q8, SIGNS, T24, UNITS, check, conj, dot, finish, mm, neg, qmul, rotation


class Root:
    """a + b sqrt(n) with rational a, b."""

    def __init__(self, a, b=0, n=2):
        self.a, self.b, self.n = F(a), F(b), n

    def of(self, o):
        return o if isinstance(o, Root) else Root(o, 0, self.n)

    def __add__(self, o):
        o = self.of(o)
        return Root(self.a + o.a, self.b + o.b, self.n)

    __radd__ = __add__

    def __neg__(self):
        return Root(-self.a, -self.b, self.n)

    def __sub__(self, o):
        return self + -self.of(o)

    def __rsub__(self, o):
        return -self + o

    def __mul__(self, o):
        o = self.of(o)
        return Root(self.a*o.a + self.n*self.b*o.b, self.a*o.b + self.b*o.a, self.n)

    __rmul__ = __mul__

    def sign(self):
        a, b = self.a, self.b
        if a >= 0 and b >= 0:
            return int(a > 0 or b > 0)
        if a <= 0 and b <= 0:
            return -1
        s = a*a - self.n*b*b
        return (1 if s > 0 else -1 if s < 0 else 0)*(1 if a > 0 else -1)

    def __lt__(self, o):
        return (self - o).sign() < 0

    def __eq__(self, o):
        return (self - o).sign() == 0


ONE = T24[0]
S1 = [UNITS[s] for s in SIGNS]
VQ = set(Q8)


def canon(a, b):
    return min((a, b), (neg(a), neg(b)))


ACT = sorted({canon(a, b) for a in T24 for b in T24})
STEP = {canon(a, b) for a in S1 for b in S1}
check("288 signed actions, 64 from one step", len(ACT) == 288 and len(STEP) == 64)

# Section 1.
law = {a: F(1, 8) for a in S1}
for d in range(1, 7):
    h = F(-1, 2)**d
    al = F(4, 3)*(F(1, 2)**d - F(-1, 4)**d)
    s = F(2, 9)*(1 - h)**2 + al**2/2
    sb = F(4, 9)*(1 - h)**2
    signed, proj = defaultdict(F), defaultdict(F)
    for a, x in law.items():
        for b, y in law.items():
            signed[canon(a, b)] += x*y
            proj[max(a, neg(a)), max(b, neg(b))] += x*y
    one = {(max(a, neg(a)), max(b, neg(b))) for a in S1 for b in S1}
    ok = (all(signed[g] == s/64 for g in STEP) if d > 1 else s == 1) and all(proj[g] == sb/64 for g in one)
    check("depth %d: success %s signed, %s projective, supports %d and %d" % (d, 1 - s/2, 1 - sb/2, len(signed), len(proj)), ok)
    if d == 2:
        check("59/64 and 7/8 at depth 2", (1 - s/2, 1 - sb/2) == (F(59, 64), F(7, 8)))
        two = set(signed)
        check("depth 2 misses only q -> -q", set(ACT) - two == {canon(ONE, neg(ONE))} and len(proj) == 144)
    nxt = defaultdict(F)
    for a, x in law.items():
        for b in S1:
            nxt[qmul(a, b)] += x/8
    law = dict(nxt)
check("bounds 9/8 and 5/12", F(4, 3)*(F(1, 4) - F(1, 16)) <= F(5, 12) and F(2, 9)*F(81, 64) + F(25, 288) < 1)

# Section 2.
MUL = {(a, b): qmul(a, b) for a in T24 for b in T24}
outside = two - STEP
least = 99
for a, b in ACT:
    if (a, b) != canon(ONE, ONE):
        least = min(least, sum(canon(MUL[x, a], MUL[y, b]) in outside for x, y in STEP))
check("each of the 287 relative actions joins at least %d pairs with opposite decisions" % least, least == 32)

q = (103, 216, 288, 396)
n = dot(q, q)
vals = [dot(q, qmul(qmul(a, q), conj(b))) for a, b in ACT if (a, b) != canon(ONE, ONE)]
check("rational probe: unit, least squared distance 399/2725", n == 545**2 and 2 - 2*F(max(vals), n) == F(399, 2725))

# Section 3.
phi = Root(F(1, 2), F(1, 2), 5)
qs = (phi + 3, phi, Root(1, 0, 5), Root(0, 0, 5))
N = dot(qs, qs)
check("N = 16 + 4 sqrt 5", N == Root(16, 4, 5))
gap = [N - dot(qs, qmul(qmul(a, qs), conj(b))) for a, b in ACT if (a, b) != canon(ONE, ONE)]
check("D_A >= 2 for all 287 actions, equality for seven", all(not g < 2 for g in gap) and sum(g == 2 for g in gap) == 7)
check("4/N = 1/(4 + sqrt 5)", N == 4*Root(4, 1, 5))
r = 1/sqrt(2)
OCT = [tuple(float(x) for x in t) for t in T24]
OCT += [qmul(t, (r, r, 0.0, 0.0)) for t in OCT]
fq = (sqrt(5)/2 + 3.5, (1 + sqrt(5))/2, 1.0, 0.0)
images = set()
for base in (fq, conj(fq)):
    left = [qmul(a, base) for a in OCT]
    for v in left:
        for b in OCT:
            images.add(tuple(round(c, 6) + 0.0 for c in qmul(v, conj(b))))
check("the orbit of q_* has 1152 elements", len(OCT) == 48 and len(images) == 1152)
rng = Random(5)
A3 = [((0, 1, 0, 0), (0, 1, 0, 0)), (UNITS[1, 1, 1], UNITS[1, 1, 1]), (UNITS[1, -1, -1], UNITS[1, -1, 1])]
ok = True
for _ in range(50):
    w, x, y, z = p = tuple(F(rng.randint(-9, 9)) for _ in range(4))
    got = [dot(p, p) - dot(p, qmul(qmul(a, p), conj(b))) for a, b in A3]
    ok = ok and got[0] == 2*(y*y + z*z) and got[1] == x*x + y*y + z*z - x*y - y*z - z*x
    ok = ok and 2*got[2] == w*w - 2*w*(x + y) + x*x + 2*x*y + y*y + 3*z*z
check("values of the three actions in the global proof", ok)


def signed_gap(p, acts):
    m = dot(p, p)
    return min(2 - 2*dot(p, qmul(qmul(a, p), conj(b)))/m for a, b in acts)


FACT = [(tuple(map(float, a)), tuple(map(float, b))) for a, b in ACT if (a, b) != canon(ONE, ONE)]
top = 0
for _ in range(400):
    p = tuple(rng.gauss(0, 1) for _ in range(4)) if rng.random() < .5 else tuple(c + rng.gauss(0, .1) for c in fq)
    top = max(top, signed_gap(p, FACT))
check("400 random probes stay below 1/(4 + sqrt 5): %.5f < %.5f" % (top, 1/(4 + sqrt(5))), top < 1/(4 + sqrt(5)))

# Section 4: q proportional to (1, sqrt 2 - 1, 0, 0).
rt = Root(0, 1)
qp = (Root(1), rt - 1, Root(0), Root(0))
m = dot(qp, qp)
big = Root(0)
for a, b in ACT:
    if a in VQ and b in VQ:
        continue
    v = dot(qp, qmul(qmul(a, qp), conj(b)))
    v = -v if v < 0 else v
    big = v if big < v else big
check("largest relevant |<q, gq>| is (2 + sqrt 2)/4", 4*big == (2 + rt)*m)

# Section 5.
Tm = sorted({rotation(t) for t in T24})
Vm = {rotation(t) for t in Q8}
half = Root(0, F(1, 2))
for ax in range(3):
    e = [[Root(int(i == j)) for j in range(3)] for i in range(3)]
    i, j = (ax + 1) % 3, (ax + 2) % 3
    e[i][i], e[i][j], e[j][i], e[j][j] = half, -half, half, half
    reads = defaultdict(list)
    for A in Tm:
        AR = mm(A, e)
        for B in Tm:
            # first two columns of A R B^T are A R applied to the first two rows of B
            c = [dot(AR[k], B[l]) for l in (0, 1) for k in range(3)]
            reads[A not in Vm and B not in Vm].append(c)
    best = None
    for u in reads[True]:
        for v in reads[False]:
            a = sum(x.a*y.a + 2*x.b*y.b for x, y in zip(u, v))
            b = sum(x.a*y.b + x.b*y.a for x, y in zip(u, v))
            t = Root(a, b)
            if best is None or best < t:
                best = t
    check("rotation by pi/4 about axis %d: largest sum of inner products sqrt 2 over %d pairs" %
          (ax + 1, len(reads[True])*len(reads[False])), best == rt)

hh = sqrt(2) - 1


def two_axis(p):
    R = rotation(tuple(float(c) for c in p))
    out = {True: [], False: []}
    for A in Tf:
        AR = mm(A[0], R)
        for B in Tf:
            out[A[1] and B[1]].append([dot(AR[k], B[0][l]) for l in (0, 1) for k in range(3)])
    return min(4 - 2*dot(u, v) for u in out[True] for v in out[False])


Tf = [(tuple(tuple(float(x) for x in row) for row in A), A not in Vm) for A in Tm]
ok, ok2, cases = True, True, 0
for k in range(60):
    x = hh*rng.random()**.3
    y = x*rng.random()
    z = y*rng.random()**2
    P = rng.choice(list(permutations((x, y, z))))
    p = (1.0,) + tuple(c*rng.choice((1, -1)) for c in P)
    if k < 40:
        ok = ok and two_axis(p) <= 4 - 2*sqrt(2) + 1e-12
ok2 = True
G = 60
for i in range(1, G + 1):
    for j in range(G + 1):
        for l in range(0, j + 1, 5):
            x = hh*i/G
            y = x*j/G
            z = x*l/G
            D = 1 + x*x + y*y + z*z
            b = 1 + x*y + y*z + z*x
            rho = j/G
            w = {-1: (x - y - x*y + z*z, x*x + y - z*(1 + y)), 1: (x - y + x*y - z*z, y - z + y*z - x*x)}
            for sg in (-1, 1):
                use3 = rho <= 1/3 if sg == -1 else rho <= 1/(3 - 2*x)
                o = w[sg][1] if use3 else w[sg][0]
                ok2 = ok2 and (1 + x*x)*(b*b - o*o) - (1 - x*x)*D*D >= -1e-13
                cases += 1
check("40 random probes: least squared distance at most 4 - 2 sqrt 2", ok)
check("the chosen component satisfies the inequality at %d grid points" % cases, ok2)
finish()
