"""Checks for fixed-anchor-table-count.md. Standard library only."""
from fractions import Fraction as F
from itertools import combinations
from math import gcd, isqrt, prod

from seven_slot import Checker, det, factor

check = Checker()


# ---------------------------------------------------------------- elliptic curves over Q
def invariants(a):
    a1, a2, a3, a4, a6 = map(F, a)
    b2, b4, b6 = a1 * a1 + 4 * a2, 2 * a4 + a1 * a3, a3 * a3 + 4 * a6
    b8 = a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4
    c4, c6 = b2 * b2 - 24 * b4, -b2 ** 3 + 36 * b2 * b4 - 216 * b6
    disc = -b2 * b2 * b8 - 8 * b4 ** 3 - 27 * b6 * b6 + 9 * b2 * b4 * b6
    return c4, c6, disc


def isomorphic(a, b):
    """Rational u with c4(b) = c4(a)/u^4, c6(b) = c6(a)/u^6 (c4, c6 nonzero)."""
    (c4, c6, _), (d4, d6, _) = invariants(a), invariants(b)
    u2 = (c6 * d4) / (c4 * d6)          # u^2
    return c4 / d4 == u2 * u2 and c6 / d6 == u2 ** 3 and is_square(u2)


def is_square(x):
    x = F(x)
    return x >= 0 and isqrt(x.numerator) ** 2 == x.numerator and isqrt(x.denominator) ** 2 == x.denominator


def on_curve(a, P):
    if P is None:
        return True
    a1, a2, a3, a4, a6 = a
    x, y = P
    return y * y + a1 * x * y + a3 * y == x ** 3 + a2 * x * x + a4 * x + a6


def add(a, P, Q):
    a1, a2, a3, a4, a6 = map(F, a)
    if P is None:
        return Q
    if Q is None:
        return P
    (x1, y1), (x2, y2) = P, Q
    if x1 == x2 and y1 + y2 + a1 * x2 + a3 == 0:
        return None
    if x1 == x2:
        lam = (3 * x1 * x1 + 2 * a2 * x1 + a4 - a1 * y1) / (2 * y1 + a1 * x1 + a3)
    else:
        lam = (y2 - y1) / (x2 - x1)
    x3 = lam * lam + a1 * lam - a2 - x1 - x2
    y3 = -(lam + a1) * x3 - (y1 - lam * x1) - a3
    return (x3, y3)


def order(a, P, bound=12):
    Q = P
    for m in range(1, bound + 1):
        if Q is None:
            return m
        Q = add(a, Q, P)
    return None


def count_mod(a, p):
    a1, a2, a3, a4, a6 = [F(t).numerator * pow(F(t).denominator, -1, p) % p for t in a]
    n = 1
    for x in range(p):
        for y in range(p):
            if (y * y + a1 * x * y + a3 * y - x ** 3 - a2 * x * x - a4 * x - a6) % p == 0:
                n += 1
    return n


def good(a, p):
    c4, c6, d = invariants(a)
    return all(F(t).denominator % p for t in a) and d.numerator % p != 0


# ---------------------------------------------------------------- matrices
def mm(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def inv3(M):
    (a, b, c), (d, e, f), (g, h, i) = M
    dt = det(M)
    adj = [[e * i - f * h, c * h - b * i, b * f - c * e], [f * g - d * i, a * i - c * g, c * d - a * f],
           [d * h - e * g, b * g - a * h, a * e - b * d]]
    return [[F(x) / dt for x in r] for r in adj]


def charpoly3(L):
    a = L[0][0] + L[1][1] + L[2][2]
    b = sum(L[i][i] * L[j][j] - L[i][j] * L[j][i] for i in range(3) for j in range(i + 1, 3))
    return [F(1), -a, b, -det(L)]


def table_data(Q, V, remaining):
    """Projections, residual T = sum over the three remaining lines, S, C, the curve J."""
    dot = lambda x, y: sum(F(h) * a * b for h, a, b in zip(Q, x, y))
    norms = [dot(x, x) for x in V]
    proj = [[[F(x[i] * x[j] * Q[j]) / n for j in range(3)] for i in range(3)] for x, n in zip(V, norms)]
    tight = all(sum(p[i][j] for p in proj) == F(7, 3) * (i == j) for i in range(3) for j in range(3))
    T = [[sum(proj[k][i][j] for k in remaining) for j in range(3)] for i in range(3)]
    L = [[T[i][j] - (i == j) for j in range(3)] for i in range(3)]
    cp = charpoly3(L)
    S, C = -cp[2], -cp[3] / 2
    G = [[dot(x, y) for y in V] for x in V]
    return dict(norms=norms, tight=tight, T=T, S=S, C=C, cp=cp, G=G, dot=dot,
                J=[0, S * S, 0, 8 * S * C * C, 16 * C ** 4])


def anchor_conditions(G, anchors):
    M = [[G[i][j] for j in anchors] for i in anchors]
    triples = all(det([[M[a][b] for b in ix] for a in ix]) != 0
                  for ix in combinations(range(4), 3))
    cross = all(M[0][k] * M[j][l] - M[0][l] * M[j][k] != 0
                for j in (1, 2, 3) for k, l in [tuple(i for i in (1, 2, 3) if i != j)])
    return triples and cross


# ---------------------------------------------------------------- 1. the six- and twelve-table examples
I3 = [[F(int(i == j)) for j in range(3)] for i in range(3)]
Ax = [[0, -1, 1], [1, 0, -1], [-1, 1, 0]]      # cross product with (1,1,1)
rot = lambda a: [a[2], a[0], a[1]]
s0, v0 = [1, 1, 1], [2, 1, -1]
EXPECT = {F(1, 2): ([1, 2, 3], [1, 0, 0, -1196, 15760], 6, F(-1, 27)),
          F(2, 3): ([1, 2, 6], [1, 0, 0, -4393456, -140558080], 12, F(-7, 81))}
for t, (rem, minimal, ntors, Cexp) in EXPECT.items():
    M1 = [[I3[i][j] + t * Ax[i][j] for j in range(3)] for i in range(3)]
    M2 = [[I3[i][j] - t * Ax[i][j] for j in range(3)] for i in range(3)]
    w = [sum(x * y for x, y in zip(r, v0)) for r in mm(M1, inv3(M2))]
    V = [s0, v0, rot(v0), rot(rot(v0)), w, rot(w), rot(rot(w))]
    d = table_data((1, 1, 1), V, [k - 1 for k in rem])
    anchors = [k for k in range(7) if k + 1 not in rem]
    check("t=%s: tight frame, no zero edge, anchor triples and cross minors nonzero" % t,
          d["tight"] and all(d["G"][i][j] for i, j in combinations(range(7), 2))
          and anchor_conditions(d["G"], anchors))
    check("t=%s: residual positive definite with simple spectrum and C != 0" % t,
          d["T"][0][0] > 0 and d["T"][0][0] * d["T"][1][1] - d["T"][0][1] ** 2 > 0 and det(d["T"]) > 0
          and d["C"] != 0 and 4 * d["S"] ** 3 - 108 * d["C"] ** 2 != 0)
    check.eq("t=%s: C" % t, d["C"], Cexp)
    J = d["J"]
    check("t=%s: J is isomorphic to %s" % (t, minimal), isomorphic(J, minimal))
    a = [F(x) for x in minimal]
    pts = []
    for x4 in range(-8000, 8001):
        x = F(x4, 4)
        # y^2 + x y = x^3 + a4 x + a6: solve the quadratic in y
        rhs = x * x + 4 * (x ** 3 + a[3] * x + a[4])
        if rhs >= 0 and is_square(rhs):
            r = F(isqrt(rhs.numerator), isqrt(rhs.denominator))
            for y in {(-x + r) / 2, (-x - r) / 2}:
                if order(a, (x, y)) is not None:
                    pts.append((x, y))
    # points of order two: rational roots of 4x^3 + b2 x^2 + 2 b4 x + b6 (here a1 = 1, a3 = 0)
    cub = [4, 1, 4 * a[3], 4 * a[4]]
    n0 = abs(int(cub[3]))
    divs = [1]
    for q, e in factor(n0).items():
        divs = [dv * q ** k for dv in divs for k in range(e + 1)]
    for dv in divs:
        for den4 in (1, 2, 4):
            for sg in (1, -1):
                x = F(sg * dv, den4)
                if 4 * x ** 3 + x * x + cub[2] * x + cub[3] == 0:
                    pts.append((x, -x / 2))
    tors = set(pts)
    grow = True
    while grow:            # close the set under addition
        new = {add(a, P, Q) for P in tors for Q in tors} - {None} - tors
        grow = bool(new)
        tors |= new
    check.eq("t=%s: nonzero torsion points found" % t, len(tors), ntors - 1)
    bound = 0
    for p in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43):
        if good(a, p):
            bound = gcd(bound, count_mod(a, p))
    check.eq("t=%s: gcd of #E(F_p) over good primes 5..43" % t, bound, ntors)
    if ntors == 12:
        twos = [P for P in tors if order(a, P) == 2]
        check.eq("t=%s: three points of order two, so the torsion is Z/6 x Z/2" % t, len(twos), 3)
    else:
        check("t=%s: a point of order six, so the torsion is Z/6" % t, any(order(a, P) == 6 for P in tors))

# ---------------------------------------------------------------- 1b. reflections in rational eigenlines of T
def unordered_readings(V, remaining, anchors):
    dot = lambda x, y: sum(a * b for a, b in zip(x, y))
    return frozenset(tuple(sorted(dot(V[i], V[k]) ** 2 / (dot(V[i], V[i]) * dot(V[k], V[k])) for i in anchors))
                     for k in remaining)


def rational_roots(cp):
    """Rational roots of a monic cubic with rational coefficients (rational root test)."""
    den = 1
    for c in cp:
        den = den * F(c).denominator // gcd(den, F(c).denominator)
    ints = [int(c * den) for c in cp]
    lead, const = ints[0], ints[-1]
    out = set()
    if const == 0:
        out.add(F(0))
    divs = lambda n: [d for d in range(1, abs(n) + 1) if n % d == 0]
    for a in divs(const) if const else []:
        for b in divs(lead):
            for z in (F(a, b), F(-a, b)):
                if sum(c * z ** (3 - i) for i, c in enumerate(cp)) == 0:
                    out.add(z)
    return out


PATTERNS = {F(1, 2): 1, F(2, 3): 2}
for t, (rem, minimal, ntors, Cexp) in EXPECT.items():
    M1 = [[I3[i][j] + t * Ax[i][j] for j in range(3)] for i in range(3)]
    M2 = [[I3[i][j] - t * Ax[i][j] for j in range(3)] for i in range(3)]
    w = [sum(x * y for x, y in zip(r, v0)) for r in mm(M1, inv3(M2))]
    V = [[F(c) for c in a] for a in [s0, v0, rot(v0), rot(rot(v0)), w, rot(w), rot(rot(w))]]
    r0 = [k - 1 for k in rem]
    anchors = [k for k in range(7) if k not in r0]
    T = [[sum(V[k][i] * V[k][j] / sum(c * c for c in V[k]) for k in r0) for j in range(3)] for i in range(3)]
    found = {unordered_readings(V, r0, anchors)}
    allgood = True
    for z in rational_roots(charpoly3(T)):
        L = [[T[i][j] - z * (i == j) for j in range(3)] for i in range(3)]
        ray = next(c for c in ([L[i][1] * L[j][2] - L[i][2] * L[j][1], L[i][2] * L[j][0] - L[i][0] * L[j][2],
                                L[i][0] * L[j][1] - L[i][1] * L[j][0]] for i, j in combinations(range(3), 2)) if any(c))
        nr = sum(c * c for c in ray)
        Jr = [[(i == j) - 2 * ray[i] * ray[j] / nr for j in range(3)] for i in range(3)]
        V2 = [list(x) for x in V]
        for k in r0:
            V2[k] = [sum(Jr[i][j] * V[k][j] for j in range(3)) for i in range(3)]
        dd = table_data((1, 1, 1), V2, r0)
        allgood &= dd["tight"] and all(dd["G"][i][j] for i, j in combinations(range(7), 2))
        found.add(unordered_readings(V2, r0, anchors))
    check("t=%s: reflected completions are tight with no zero edge" % t, allgood)
    check.eq("t=%s: distinct unordered completions from the table and its reflections" % t, len(found), PATTERNS[t])
    check.eq("t=%s: six orderings of each completion account for all #J(Q) points" % t, 6 * len(found), ntors)


# ---------------------------------------------------------------- 2. the degree-64 example
Q5 = (1, 5, 15)
V64 = [(1, 0, 0), (4, -2, 3), (16, 13, 1), (32, -1, -11), (-8265340, 6454997, 4945371),
       (-9607940, -21208265, 303447), (17648565230, -4629920743, 3637098734)]
d = table_data(Q5, V64, [4, 5, 6])
check("degree 64: tight frame, 21 nonzero edges, unit first anchor", d["tight"] and d["norms"][0] == 1
      and all(d["G"][i][j] for i, j in combinations(range(7), 2)))
check("degree 64: anchor triples and cross minors nonzero", anchor_conditions(d["G"], [0, 1, 2, 3]))
ns = [int(n) for n in d["norms"]]
vals = [prod(ns[i + 1] for i in range(6) if m >> i & 1) for m in range(1, 64)]
check("degree 64: the 63 products of norm classes are not squares", all(isqrt(v) ** 2 != v for v in vals))


def sqfree(n):
    out = 1
    for p, e in factor(n).items():
        if e % 2:
            out *= p
    return out


check.eq("degree 64: square classes of the three moving anchor norms", [sqfree(n) for n in ns[1:4]], [19, 31, 79])
dD = det([[sum(d["T"][i][k] * F(int(k == j), Q5[j]) for k in range(3)) for j in range(3)] for i in range(3)])
dcls = sqfree(dD.numerator * dD.denominator)
check("degree 64: [det D] is 15 times a product of 19, 31, 79, so F has degree 16",
      any(sqfree(15 * prod(p for p, b in zip((19, 31, 79), bits) if b) * dcls) == 1
          for bits in [(i & 1, i >> 1 & 1, i >> 2 & 1) for i in range(8)]))
S, C = d["S"], d["C"]
J = d["J"]
check("degree 64: residual positive definite, simple spectrum, C != 0",
      det(d["T"]) > 0 and C != 0 and 4 * S ** 3 - 108 * C ** 2 != 0)
x0 = -4 * C * C * d["norms"][4] * d["norms"][5] / d["G"][4][5] ** 2
y2 = x0 ** 3 + J[1] * x0 * x0 + J[3] * x0 + J[4]
check("degree 64: the table gives the rational point with X = -4C^2 n5 n6 / G56^2", is_square(y2))
P = (x0, F(isqrt(y2.numerator), isqrt(y2.denominator)))
# integral model: scale X = x/u^2, Y = y/u^3
u = 1
den = prod(set(p for c in J for p in factor(F(c).denominator) if F(c).denominator > 1))
while not all(F(c * u ** k).denominator == 1 for c, k in zip(J, (0, 2, 0, 4, 6))):
    u *= den
Jint = [0, J[1] * u * u, 0, J[3] * u ** 4, J[4] * u ** 6]
Pint = (P[0] * u * u, P[1] * u ** 3)
check("degree 64: integral model and point", all(F(c).denominator == 1 for c in Jint) and on_curve(Jint, Pint))
P2 = add(Jint, Pint, Pint)
check("degree 64: 2P has a non-integral coordinate, so P has infinite order (Nagell-Lutz)",
      P2 is not None and (P2[0].denominator != 1 or P2[1].denominator != 1))
check("degree 64: J is isomorphic to the stated minimal model",
      isomorphic(J, [1, -1, 0, -213232896286113765, 37899109654482806011419525]))

# ---------------------------------------------------------------- 3. the six spectral degrees
def cyclic(s, v, w):
    return [s, v, rot(v), rot(rot(v)), w, rot(w), rot(rot(w))]


DATA = {
    2: ((1, 1, 1), cyclic((1, 1, 1), (2, 1, -1), (-2, 17, -1))),
    4: ((1, 1, 1), cyclic((1, 1, 1), (-10, 1, 2), (-11, -7, 5))),
    8: ((1, 5, 15), [(1, 0, 0), (2, -1, 3), (-1, 2, -1), (14, -1, -5), (7930, 589, 417), (10, 310, 111), (205, 2062, 129)]),
    16: ((1, 5, 15), [(1, 0, 0), (2, -1, 3), (2, 5, -1), (8, -7, -5), (430, 55, -43), (40, -23, 9), (430, 493, 249)]),
    32: ((1, 5, 15), [(1, 0, 0), (2, -1, 3), (8, 11, -1), (16, -5, -7), (37010, 1835, 2079), (2290, -4421, 1773),
                      (-25190, 143617, 61911)]),
    64: (Q5, V64),
}
for degree, (Q, V) in DATA.items():
    dd = table_data(Q, [list(x) for x in V], [4, 5, 6])
    nn = [int(n) for n in dd["norms"]]
    ratio = [n * nn[0] for n in nn[1:]]
    kernel = sum(isqrt(v) ** 2 == v for v in (prod(ratio[i] for i in range(6) if m >> i & 1) for m in range(64)))
    check("degree %d: tight, 21 nonzero edges, kernel of size %d" % (degree, kernel),
          dd["tight"] and all(dd["G"][i][j] for i, j in combinations(range(7), 2)) and degree == 64 // kernel)

# ---------------------------------------------------------------- 4. the direction curve W on the examples
def adj3(M):
    return [[x * det(M) for x in r] for r in inv3(M)]


def cubic_disc(c3, c2, c1, c0):
    return 18 * c3 * c2 * c1 * c0 - 4 * c2 ** 3 * c0 + c2 * c2 * c1 * c1 - 4 * c3 * c1 ** 3 - 27 * c3 * c3 * c0 * c0


def direction_curve(Q, V, remaining):
    q = [[F(Q[i]) * (i == j) for j in range(3)] for i in range(3)]
    d = table_data(Q, V, remaining)
    D = [[sum(F(V[k][i] * V[k][j]) / d["norms"][k] for k in remaining) for j in range(3)] for i in range(3)]
    H = inv3(D)
    K = [[q[i][j] - H[i][j] for j in range(3)] for i in range(3)]
    form = lambda M, x, y: sum(M[i][j] * x[i] * y[j] for i in range(3) for j in range(3))
    HAH = mm(mm(H, adj3(K)), H)
    ok = True
    for k in remaining:
        o = [j for j in remaining if j != k]
        x2 = d["G"][o[0]][o[1]] ** 2 / (d["norms"][o[0]] * d["norms"][o[1]])
        z = V[k]
        ok &= form(K, z, z) == 0 and form(H, z, z) == d["norms"][k]
        ok &= -form(HAH, z, z) == det(H) * x2 * form(H, z, z)
    # pencil lambda*diag(K,0) + diag(HAH,1): det = det(lambda K + HAH); four distinct roots
    cpts = []
    for lam in range(4):
        cpts.append(det([[lam * K[i][j] + HAH[i][j] for j in range(3)] for i in range(3)]))
    # interpolate the cubic c3 l^3 + c2 l^2 + c1 l + c0 from values at 0,1,2,3
    c0 = cpts[0]
    d1, d2, d3 = cpts[1] - c0, cpts[2] - c0, cpts[3] - c0
    c3 = (d3 - 3 * d2 + 3 * d1) / 6
    c2 = (d2 - 2 * d1) / 2 - 3 * c3
    c1 = d1 - c2 - c3
    smooth = c3 == det(K) and c3 != 0 and c0 != 0 and cubic_disc(c3, c2, c1, c0) != 0
    return ok, smooth, d


for t in EXPECT:
    rem = EXPECT[t][0]
    M1 = [[I3[i][j] + t * Ax[i][j] for j in range(3)] for i in range(3)]
    M2 = [[I3[i][j] - t * Ax[i][j] for j in range(3)] for i in range(3)]
    w = [sum(x * y for x, y in zip(r, v0)) for r in mm(M1, inv3(M2))]
    V = [[F(c) for c in a] for a in [s0, v0, rot(v0), rot(rot(v0)), w, rot(w), rot(rot(w))]]
    ok, smooth, d = direction_curve((1, 1, 1), V, [k - 1 for k in rem])
    check("t=%s: remaining lines are K-null, H-unit, and h^2 = det(H) x^2 H(l) on them" % t, ok)
    check("t=%s: the pencil of W has four distinct singular members, so W is smooth" % t, smooth)
ok, smooth, d = direction_curve(Q5, [list(x) for x in V64], [4, 5, 6])
check("degree 64: remaining lines are K-null, H-unit, and h^2 = det(H) x^2 H(l) on them", ok)
check("degree 64: the pencil of W has four distinct singular members, so W is smooth", smooth)

# the anchors of the degree-64 example are the centre and the first line of three orthogonal pairs
Rq = [[F(1), F(0), F(0)], [F(0), F(-1, 2), F(3, 2)], [F(0), F(-1, 2), F(-1, 2)]]
qd = [[F(Q5[i]) * (i == j) for j in range(3)] for i in range(3)]
RT = [list(r) for r in zip(*Rq)]
check("R is a rotation of order three for diag(1,5,15)", mm(mm(RT, qd), Rq) == qd and mm(Rq, mm(Rq, Rq)) == I3)
pw = I3
same = True
for i, (uu, vv) in enumerate(((1, 2), (1, 4), (1, 8))):
    vec = [sum(pw[a][b] * c for b, c in enumerate((2 * vv, -vv, 3 * uu))) for a in range(3)]
    anc = V64[i + 1]
    same &= all(vec[a] * anc[b] == vec[b] * anc[a] for a in range(3) for b in range(3))
    pw = mm(Rq, pw)
check("degree 64: the moving anchors are R^(i-1)(2v,-v,3u) for (u:v) = (1:2),(1:4),(1:8)", same)
check.finish()
