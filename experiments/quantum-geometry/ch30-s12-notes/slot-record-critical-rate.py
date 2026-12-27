"""Checks for slot-record-critical-rate.md (python-flint 0.9.0). Prints PASS <n> checks.

All cell masses are Arb balls at 100 bits. The two ends of the interval for r are certified enclosures.
"""
import random
from collections import defaultdict
from fractions import Fraction as F
from math import gcd, log, pi

from flint import arb, ctx

ctx.prec = 100
checks = 0


def check(condition, message):
    global checks
    if not condition:
        raise SystemExit("FAIL: " + message)
    checks += 1
    print("ok", message)


E = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]


def mat(cols):
    return [[cols[j][i] for j in range(3)] for i in range(3)]


def mul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


K = [mat([E[i] if j == i else tuple(E[i][x] + E[j][x] for x in range(3)) for j in range(3)]) for i in range(3)]
N = mat([(1, 1, 0), (0, 1, 1), (1, 0, 1)])
C = K + [N]
G = [mul(mul(C[g // 16], C[(g // 4) % 4]), C[g % 4]) for g in range(64)]


def slot(g):
    return min(g // 8, g % 8), max(g // 8, g % 8)


# 1. The log map: X = ln((1-x1)/(1-x3)), Y = ln((1-x2)/(1-x3)) has Jacobian 2/prod(1-x_j) in (x1, x2),
#    so dX dY = d(lambda)/prod(1-x_j) with lambda = 2 dx1 dx2. Exact check of the partial derivatives.
rng = random.Random(668)
ok = True
for _ in range(200):
    a, b = F(rng.randrange(1, 997), 1000), F(rng.randrange(1, 997), 1000)
    if a + b >= 1:
        continue
    s = a + b
    xa, xb = -1 / (1 - a) - 1 / s, -1 / s
    ya, yb = -1 / s, -1 / (1 - b) - 1 / s
    ok &= xa * yb - xb * ya == 2 / ((1 - a) * (1 - b) * s)
check(ok, "the log map has Jacobian 2/prod(1-x_j), so mu = (2/pi^2) x area in log coordinates")

# 2. Closed form of each boundary integral int X dY along a side of the image, with real dilogarithms.
LOG = {}


def ln(n):
    v = LOG.get(n)
    if v is None:
        v = LOG[n] = arb(n).log()
    return v


def li2(num, den):
    return (arb(num) / den).polylog(2)


def J(P, Q, a, b):
    """int_0^1 ln(w_a) D_b / w_b ds along w = P + s (Q - P), all coordinates positive."""
    Db = Q[b] - P[b]
    if Db == 0:
        return arb(0)
    Da = Q[a] - P[a]
    if Da == 0:
        return ln(P[a]) * (ln(Q[b]) - ln(P[b]))
    cn, cd = P[a] * Db - Da * P[b], Db  # w_a = c + d w_b with c = cn/cd, d = dn/dd
    if cd < 0:
        cn, cd = -cn, -cd
    dn, dd = Da, Db
    if dd < 0:
        dn, dd = -dn, -dd
    if cn > 0:
        return (ln(cn) - ln(cd)) * (ln(Q[b]) - ln(P[b])) - li2(-dn * Q[b] * cd, dd * cn) + li2(-dn * P[b] * cd, dd * cn)

    def antiderivative(u):
        lu = ln(u)
        r = (ln(dn) - ln(dd)) * lu + lu * lu / 2
        if cn < 0:
            r += li2(-cn * dd, cd * dn * u)
        return r

    return antiderivative(Q[b]) - antiderivative(P[b])


def side(P, Q):
    return J(P, Q, 0, 1) - J(P, Q, 0, 2) - J(P, Q, 2, 1) + (ln(Q[2]) ** 2 - ln(P[2]) ** 2) / 2


def side_float(P, Q, nodes):
    t = 0.0
    for x, w in nodes:
        w1, w2, w3 = (P[i] + x * (Q[i] - P[i]) for i in range(3))
        t += w * log(w1 / w3) * ((Q[1] - P[1]) / w2 - (Q[2] - P[2]) / w3)
    return t


def gauss_legendre(n):
    from math import cos
    out = []
    for i in range(1, n + 1):
        x = cos(pi * (i - 0.25) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-16:
                break
        out.append(((x + 1) / 2, 1 / ((1 - x * x) * dp * dp)))
    return out


GL = gauss_legendre(40)
ok = True
for _ in range(300):
    P = tuple(rng.randrange(4, 40) for _ in range(3))
    Q = tuple(rng.randrange(4, 40) for _ in range(3))
    ok &= abs(float(side(P, Q).mid()) - side_float(P, Q, GL)) < 1e-10
check(ok, "the dilogarithm closed form of a side integral agrees with 40-point Gauss-Legendre on 300 random sides")


def norm(v):
    g = gcd(gcd(v[0], v[1]), v[2])
    return v[0] // g, v[1] // g, v[2] // g


SIDE = {}


def side_memo(P, Q):
    v = SIDE.get((P, Q))
    if v is None:
        w = SIDE.get((Q, P))
        v = -w if w is not None else side(P, Q)
        SIDE[(P, Q)] = v
    return v


TWO_OVER_PI2 = 2 / arb.pi() ** 2


def image_vertices(V):
    """Columns of L V with L = 11^T - I, i.e. (1-x_j) up to scale at the cell's vertices."""
    return [norm((V[1][j] + V[2][j], V[0][j] + V[2][j], V[0][j] + V[1][j])) for j in range(3)]


def mass(V, memo=True):
    cols = image_vertices(V)
    if min(min(c) for c in cols) == 0:
        return None  # the cell has a root vertex
    f = side_memo if memo else side
    return abs(f(cols[0], cols[1]) + f(cols[1], cols[2]) + f(cols[2], cols[0])) * TWO_OVER_PI2


ROOT_CHILDREN = []


def child_masses(V, parent):
    row = [mass(mul(V, G[g])) for g in range(64)]
    missing = [g for g in range(64) if row[g] is None]
    if missing:
        if len(missing) != 1:
            raise SystemExit("FAIL: more than one child with a root vertex")
        ROOT_CHILDREN.append(missing[0])
        rest = sum((x for x in row if x is not None), arb(0))
        for g in missing:
            row[g] = (parent - rest) / len(missing)
    return row


# 3. Independent values: the centre child of the root has mass 1 - 3 mu_1, and the corner child mu_1,
#    where mu_1 = (8/pi^2) int_{1/2}^1 -ln x/(1-x^2) dx = (8/pi^2)(pi^2/8 - S_2 - ln2 S_1).
LN2 = arb(2).log()
half = arb(1) / 2
S = {k: (half.polylog(k) - (-half).polylog(k)) / 2 for k in (1, 2, 3)}
pi2 = arb.pi() ** 2
mu1 = 8 / pi2 * (pi2 / 8 - S[2] - LN2 * S[1])
m1 = [mass(G[g]) for g in range(64)]
missing = [g for g in range(64) if m1[g] is None]
rest = sum((x for x in m1 if x is not None), arb(0))
for g in missing:
    m1[g] = (1 - rest) / 3  # the three root-vertex cells are equal by the cyclic symmetry
centre = mass(N)
corner = sum(m1[:16], arb(0))
check(missing == [0, 21, 42] and abs(centre - (1 - 3 * mu1)) < arb(10) ** -25 and abs(corner - mu1) < arb(10) ** -25
      and abs(sum(m1[48:], arb(0)) - centre) < arb(10) ** -25,
      "mass of the centre child = 1 - 3 mu_1 and of the corner child = mu_1 (mu_1 = %s)" % mu1.str(12))


# 4. Direct quadrature of the density 2/(pi^2 prod(1-x_j)) over random two-frame cells, without the log map.
def cell_quadrature(V, n=24):
    pts = [tuple(V[i][j] / sum(V[k][j] for k in range(3)) for i in range(3)) for j in range(3)]
    nodes = gauss_legendre(n)
    total = 0.0
    for s, ws in nodes:
        for t, wt in nodes:
            u = (1 - s, s * (1 - t), s * t)  # Duffy map of the square onto the simplex, Jacobian s
            x = [sum(u[k] * pts[k][i] for k in range(3)) for i in range(3)]
            total += ws * wt * s / ((1 - x[0]) * (1 - x[1]) * (1 - x[2]))
    # lambda is twice Lebesgue area in the (x1, x2) plane; area is the Jacobian of u -> x there
    area = abs((pts[1][0] - pts[0][0]) * (pts[2][1] - pts[0][1]) - (pts[2][0] - pts[0][0]) * (pts[1][1] - pts[0][1]))
    return 2 / pi ** 2 * 2 * area * total


ok = True
for _ in range(40):
    g1, g2 = rng.randrange(64), rng.randrange(64)
    V = mul(G[g1], G[g2])
    m = mass(V, memo=False)
    if m is None:
        continue
    q = cell_quadrature(V)
    ok &= abs(q / float(m.mid()) - 1) < 1e-6
check(ok, "direct quadrature of the invariant density agrees with the closed form on random two-frame cells")

# 5. Polynomial comparison: after n substeps the column ratio is at most n+1, and a cell without a root
#    vertex has all coordinates at most n/(n+1). Checked on all one- and two-frame cells.
ok = True
for depth, words in ((1, [(g,) for g in range(64)]), (2, [(a, b) for a in range(64) for b in range(64)])):
    n = 3 * depth
    for w in words:
        V = G[w[0]] if depth == 1 else mul(G[w[0]], G[w[1]])
        sums = [sum(V[i][j] for i in range(3)) for j in range(3)]
        ok &= max(sums) <= (n + 1) * min(sums)
        if len(set(w)) == 1 and w[0] in (0, 21, 42):
            continue
        ok &= all(F(V[i][j], sums[j]) <= F(n, n + 1) for i in range(3) for j in range(3))
check(ok, "column ratio <= n+1 and coordinates <= n/(n+1) off the root-vertex cells, at depths 3 and 6")

# 6. All two- and three-frame masses.
m2, m3 = {}, {}
for g1 in range(64):
    row2 = child_masses(G[g1], m1[g1])
    for g2 in range(64):
        m2[(g1, g2)] = row2[g2]
        row3 = child_masses(mul(G[g1], G[g2]), row2[g2])
        for g3 in range(64):
            m3[(g1, g2, g3)] = row3[g3]
worst = max(abs(sum((m3[(g1, g2, g3)] for g3 in range(64)), arb(0)) - m2[(g1, g2)]).upper()
            for g1 in range(64) for g2 in range(64) if (g1, g2) not in ((0, 0), (21, 21), (42, 42)))
regular1 = [g for g in range(64) if g not in (0, 21, 42)]
worst1 = max(abs(sum((m2[(g, h)] for h in range(64)), arb(0)) - m1[g]).upper() for g in regular1)
check(worst < arb(10) ** -20 and worst1 < arb(10) ** -20 and all(m > 0 for m in m3.values()) and len(ROOT_CHILDREN) == 6,
      "exactly six cells of two or three frames have a root vertex, and the 64 children of every other cell of one or two frames add up to its directly computed mass")


def H(values):
    return -sum((p * p.log() for p in values), arb(0)) / LN2


S2c, S3c, A, B = (defaultdict(lambda: arb(0)) for _ in range(4))
for (a, b), p in m2.items():
    S2c[(slot(a), slot(b))] += p
for (a, b, c), p in m3.items():
    S3c[(slot(a), slot(b), slot(c))] += p
    A[(a, b, slot(c))] += p
    B[(a, slot(b), slot(c))] += p
H2, H3 = H(S2c.values()), H(S3c.values())
upper = H(A.values()) - H(B.values())  # H(O_2 | O_1, S_2, S_3)

# 7. h(O) = h_geom in closed form (online-reader-memory.md, Proposition H).
I2 = arb(7) / 4 * arb(3).zeta() - (LN2 ** 2 * S[1] + 2 * LN2 * S[2] + 2 * S[3])
hgeom = 3 / LN2 * ((1 - 3 * mu1) * 2 * LN2 + 72 / pi2 * I2)
check(abs(S[1] - arb(3).log() / 2) < arb(10) ** -28 and abs(hgeom - arb("4.72006550035621490843")) < arb(10) ** -19,
      "h_geom = %s bits per frame" % hgeom.str(22))
lower = hgeom - (H3 - H2)
check(H2.rad() < arb(10) ** -20 and H3.rad() < arb(10) ** -20 and abs(H2 - arb("8.67668787701645")) < arb(10) ** -14,
      "H_2(S) = %s, H_3(S) = %s" % (H2.str(20), H3.str(20)))
check(lower > arb("0.54830424822") and lower.rad() < arb(10) ** -20,
      "certified lower end h(O) - (H_3(S) - H_2(S)) = %s, radius %s" % (lower.str(21), arb(lower.rad()).str(3)))
check(upper < arb("0.57783782261") and upper.rad() < arb(10) ** -20,
      "certified upper end H(O_2 | O_1, S_2, S_3) = %s, radius %s" % (upper.str(21), arb(upper.rad()).str(3)))
print(f"PASS {checks} checks")
