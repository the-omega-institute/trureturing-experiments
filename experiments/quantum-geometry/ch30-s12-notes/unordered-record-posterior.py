"""Checks for unordered-record-posterior.md (Python standard library). Prints PASS <n> checks."""
import random
from fractions import Fraction as F
from math import log

checks = 0


def check(condition, message):
    global checks
    if not condition:
        raise SystemExit("FAIL: " + message)
    checks += 1


E = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]


def mat(cols):
    return [[cols[j][i] for j in range(3)] for i in range(3)]


def mul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def det(M):
    return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))


# Labelled children: digit k < 3 is the corner keeping vertex k, digit 3 the centre.
K = [mat([E[i] if j == i else tuple(E[i][x] + E[j][x] for x in range(3)) for j in range(3)]) for i in range(3)]
N = mat([(1, 1, 0), (0, 1, 1), (1, 0, 1)])
C = K + [N]
G = {}
for g in range(64):
    d = (g // 16, (g // 4) % 4, g % 4)
    G[g] = mul(mul(C[d[0]], C[d[1]]), C[d[2]])


def add(u, v):
    return tuple(x + y for x, y in zip(u, v))


def blueprint_children(v):
    """The book's blueprint children: centre, then the corners at vertices 1, 2, 3."""
    a, b, c = v
    ab, bc, ca = add(a, b), add(b, c), add(c, a)
    return (ab, bc, ca), (a, ab, ca), (b, bc, ab), (c, ca, bc)


rng = random.Random(670)
ok = True
for _ in range(3000):
    v, offset, digits = E, 0, []
    for _ in range(3 * rng.randrange(1, 6)):
        b = rng.randrange(4)
        v = blueprint_children(v)[b]
        if b == 0:
            digits.append(3)
        else:
            offset = (offset + b - 1) % 3
            digits.append(offset)
    M = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    for k in range(0, len(digits), 3):
        M = mul(M, G[16 * digits[k] + 4 * digits[k + 1] + digits[k + 2]])
    ok &= set(v) == {tuple(M[i][j] for i in range(3)) for j in range(3)}
check(ok, "blueprint words read with the offset rule give the cell of the product of the G_g of their arithmetic gates")
cell0 = [tuple(F(G[0][i][j], sum(G[0][k][j] for k in range(3))) for i in range(3)) for j in range(3)]
cell63 = [tuple(F(G[63][i][j], sum(G[63][k][j] for k in range(3))) for i in range(3)) for j in range(3)]
check(det(G[30]) == 2 and det(G[51]) == 4 and det(G[27]) == 2 and G[0] == mul(mul(K[0], K[0]), K[0])
      and G[63] == mul(mul(N, N), N) and min(p[0] for p in cell0) == F(3, 4) and max(max(p) for p in cell63) == F(3, 8),
      "gate matrices: det G_30 = 2, det G_51 = 4, det G_27 = 2, G_0 = K_1^3 with cell x_1 >= 3/4, G_63 = N^3 with coordinates <= 3/8")

CONE = [(1, 1, 0), (1, 0, 1), (0, 1, 1)]


def form(c, M, y):
    return sum(c[i] * M[i][j] * y[j] for i in range(3) for j in range(3))


def one_way(Gm, Hm):
    """(det H/det G) min over the cone and the simplex of (cGy/cHy)^3; 0 if cHy can vanish alone."""
    vals = []
    for c in CONE:
        for y in E:
            a, b = form(c, Gm, y), form(c, Hm, y)
            if a == 0 and b == 0:
                continue
            if a == 0 or b == 0:
                return F(0)
            vals.append(F(a, b))
    return F(det(Hm), det(Gm)) * min(vals) ** 3


kappa = {}
for a in range(8):
    for b in range(a + 1, 8):
        kappa[(a, b)] = min(one_way(G[8 * a + b], G[8 * b + a]), one_way(G[8 * b + a], G[8 * a + b]))
zero = [s for s, v in kappa.items() if v == 0]
ratios36 = [F(form(c, G[51], y), form(c, G[30], y)) for c in CONE for y in E]
check(len(kappa) == 28 and zero == [(2, 5)] and kappa[(3, 6)] == F(1, 4) and min(ratios36) == F(4, 5) and max(ratios36) == 2,
      "27 of the 28 off-diagonal slots have kappa > 0, the exception is {2,5}; kappa_{3,6} = 1/4 with cG51y/cG30y in [4/5, 2]")
check(max(kappa.values()) == F(1, 4) and min(v for v in kappa.values() if v > 0) == F(1, 250),
      "the positive kappa_s lie between 1/250 and 1/4")


def kap_of_gate(g):
    a, b = divmod(g, 8)
    return F(0) if a == b else kappa[(min(a, b), max(a, b))]


def p(g, c):
    M = G[g]
    cg = [sum(c[i] * M[i][j] for i in range(3)) for j in range(3)]
    return F(det(M)) * c[0] * c[1] * c[2] / (cg[0] * cg[1] * cg[2])


weight = {g: kap_of_gate(g) - kap_of_gate(g) ** 2 / 2 for g in range(64)}
best_cal = None
best_p0 = None
for pos in range(3):
    others = [k for k in range(3) if k != pos]
    for i in range(4, 20):
        for j in range(4, 20):
            if F(i + 1, 20) + F(j + 1, 20) < 1:
                continue
            corners = []
            for x in (F(i, 20), F(i + 1, 20)):
                for y in (F(j, 20), F(j + 1, 20)):
                    c = [F(0)] * 3
                    c[pos], c[others[0]], c[others[1]] = F(1), x, y
                    corners.append(c)
            low = {g: min(p(g, c) for c in corners) for g in range(64)}
            cal = sum(low[g] * weight[g] for g in range(64))
            p0 = low[30] + low[51]
            best_cal = cal if best_cal is None else min(best_cal, cal)
            best_p0 = p0 if best_p0 is None else min(best_p0, p0)
check(F(1589973, 10 ** 8) < best_cal < F(1589974, 10 ** 8) and best_cal > F(127, 8000),
      "on balanced cells sum_g p_g(c) (kappa - kappa^2/2) >= %.10f > 127/8000" % float(best_cal))
check(best_p0 > F(1, 125), "on balanced cells the next frame is gate 30 or 51 with probability >= %.5f" % float(best_p0))

# Segment lengths: mean at most 3 + 27 sum_{n>=6} n^-2 < 3 + 54/11 < 7.91.
tail = sum(F(1, n * n) for n in range(6, 2000)) + F(1, 1999)
check(3 + 27 * tail < F(791, 100) and F(2, 11) > tail, "mean segment length <= 3 + 27 sum_{n>=6} n^-2 < 7.91")
check(F(127, 8000) / 8 / F(log(2)) > F(1, 350), "127/(64000 ln 2) = %.7f > 1/350 = %.7f" % (127 / 64000 / log(2), 1 / 350))


# Corner tails and the zero records.
def area(M):
    s = [M[0][j] + M[1][j] + M[2][j] for j in range(3)]
    return F(det(M), s[0] * s[1] * s[2])


ok = True
P = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
for n in range(1, 40):
    P = mul(P, K[0])
    ok &= area(P) == F(1, (n + 1) ** 2)
check(ok, "the cell of n corner-1 substeps from the root has area 1/(n+1)^2")
ok = True
for m in range(1, 30):
    M = G[27]
    for _ in range(m):
        M = mul(M, G[0])
    ok &= F(1, 200) <= area(M) * (3 * m + 1) ** 2 <= F(1, 100)
check(ok, "the cell of gate 27 followed by m zero gates has area between 1/(200(3m+1)^2) and 1/(100(3m+1)^2)")

# E r^{(N-b)+} = (1-r) sum_j r^j Pr(N <= b + j) on random integer laws.

ok = True
r = F(4, 5)
for _ in range(50):
    law = [F(rng.randrange(1, 20)) for _ in range(12)]
    tot = sum(law)
    law = [x / tot for x in law]
    b = rng.randrange(0, 6)
    lhs = sum(law[n] * r ** max(n - b, 0) for n in range(12))
    rhs = (1 - r) * sum(r ** j * sum(law[: min(b + j + 1, 12)]) for j in range(200))
    ok &= abs(lhs - rhs) < F(1, 10 ** 15)
check(ok, "E r^{(N-b)+} = (1-r) sum_j r^j Pr(N <= b+j)")
print(f"PASS {checks} checks")
