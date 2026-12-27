"""Checks for online-reader-memory.md (Python standard library). Prints PASS <n> checks."""
import cmath
import random
from fractions import Fraction as F
from math import gcd, log, pi

checks = 0


def check(condition, message):
    global checks
    if not condition:
        raise SystemExit("FAIL: " + message)
    checks += 1


def pairs(delta):
    return [(a, (a + delta) % 3) for a in range(3)] + [(3, 3)]


# Lemma C: the digit pairs generate Z^2 (gcd of the 2x2 minors of the differences is 1).
ok = True
for delta in (1, 2):
    P = pairs(delta)
    diffs = [(a - P[0][0], b - P[0][1]) for a, b in P[1:]]
    g = 0
    for i in range(len(diffs)):
        for k in range(i + 1, len(diffs)):
            g = gcd(g, diffs[i][0] * diffs[k][1] - diffs[i][1] * diffs[k][0])
    ok &= g == 1
check(ok, "for both offset differences the differences of the digit pairs generate Z^2")


def f(x1, x2, P):
    return abs(sum(cmath.exp(2j * pi * (a * x1 + b * x2)) for a, b in P)) / 4


grid_max = 0.0
n = 400
h = 1 / n
for delta in (1, 2):
    P = pairs(delta)
    lip = 2 * pi * sum(abs(a) + abs(b) for a, b in P) / 4  # |f(x)-f(y)| <= lip * max-norm distance
    for i in range(-n // 2, n // 2 + 1):
        for k in range(-n // 2, n // 2 + 1):
            x1, x2 = i * h, k * h
            if max(abs(x1), abs(x2)) >= 1 / 8 - h / 2:
                grid_max = max(grid_max, f(x1, x2, P))
r_bound = grid_max + lip * h / 2
check(grid_max < 0.9423 and r_bound < 0.97, "r <= grid maximum %.5f + Lipschitz margin = %.4f < 0.97" % (grid_max, r_bound))

# Lemma C directly: least number of digits whose sums cover all residue pairs modulo M.
least = {}
for M in (15, 21, 45, 105):
    for delta in (1, 2):
        P = pairs(delta)
        R = {(0, 0)}
        k = 0
        while len(R) < M * M:
            R = {((4 * x + a) % M, (4 * y + b) % M) for x, y in R for a, b in P}
            k += 1
        least[(M, delta)] = k
check(all(v <= 40 for v in least.values()), "every residue pair is a digit sum for M = 15, 21, 45, 105; least lengths %s" % sorted(least.items()))

# Child maps with exact rationals.
rng = random.Random(599)


def rand_simplex():
    a, b = sorted(F(rng.randrange(1, 10 ** 6), 10 ** 6) for _ in range(2))
    return [a, b - a, 1 - b]


E = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]


def matvec(cols, u):
    return [sum(cols[c][r] * u[c] for c in range(3)) for r in range(3)]


Kcols = [[E[i] if j == i else tuple(E[i][x] + E[j][x] for x in range(3)) for j in range(3)] for i in range(3)]
Ncols = [(1, 1, 0), (0, 1, 1), (1, 0, 1)]
ok_c = ok_n = True
for _ in range(200):
    u = rand_simplex()
    for i in range(3):
        v = matvec(Kcols[i], u)
        s = sum(v)
        x = [c / s for c in v]
        jac = F(1) / s ** 3  # det K_i = 1
        ok_c &= s == 2 - u[i] and x[i] == 1 / (2 - u[i]) and x[i] >= F(1, 2) and 1 / jac == x[i] ** -3
    v = matvec(Ncols, u)
    s = sum(v)
    x = [c / s for c in v]
    ok_n &= s == 2 and all(c <= F(1, 2) for c in x) and F(2) / s ** 3 == F(1, 4)
check(ok_c, "corner child: 1^T K_i u = 2 - u_i, x_i = 1/(2-u_i) >= 1/2, Jacobian of T equal to x_i^-3")
check(ok_n, "centre child: coordinates at most 1/2, Jacobian of T equal to 4")


# Distortion at random depth-12 cells and points.
def mul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def mat(cols):
    return [[cols[j][i] for j in range(3)] for i in range(3)]


def det(M):
    return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))


CH = [mat(c) for c in Kcols] + [mat(Ncols)]
ok = True
for _ in range(300):
    V = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    for _ in range(12):
        V = mul(V, CH[rng.randrange(4)])
    s = [V[0][j] + V[1][j] + V[2][j] for j in range(3)]
    u = [float(c) for c in rand_simplex()]
    lam = log(det(V)) - sum(log(c) for c in s)
    logJ = 3 * log(sum(s[k] * u[k] for k in range(3))) - log(det(V))
    ok &= abs(lam + logJ) <= 3 * log(max(s) / min(s)) + 1e-12
check(ok, "|ln lambda(cell) + ln J_{T^n}(x)| <= 3 ln kappa at 300 random depth-12 cells")

# Marginal: inner integral equals -2 ln x1/(1+x1).
ok = True
for x1 in (0.1, 0.3, 0.5, 0.7, 0.9):
    a, m = 1 - x1, 2000
    g = lambda t: 1 / ((1 - t) * (x1 + t))
    simpson = sum((1 if k in (0, m) else 4 if k % 2 else 2) * g(a * k / m) for k in range(m + 1)) * a / (3 * m)
    ok &= abs(simpson + 2 * log(x1) / (1 + x1)) < 1e-9
check(ok, "int_0^{1-x1} dx2/((1-x2)(x1+x2)) = -2 ln x1/(1+x1) at five values of x1")

# h_geom from the series.
S1 = sum(2.0 ** -k / k for k in range(1, 200, 2))
S2 = sum(2.0 ** -k / k ** 2 for k in range(1, 200, 2))
S3 = sum(2.0 ** -k / k ** 3 for k in range(1, 200, 2))
N = 1000
zeta3 = sum(1 / j ** 3 for j in range(1, N)) + 1 / (2 * N ** 2) + 1 / (2 * N ** 3) + 1 / (4 * N ** 4)
l2 = log(2)
I1 = pi ** 2 / 8 - S2 - l2 * S1
I2 = 7 * zeta3 / 4 - (l2 ** 2 * S1 + 2 * l2 * S2 + 2 * S3)
mu1 = 8 / pi ** 2 * I1
hgeom = 3 / l2 * ((1 - 3 * mu1) * log(4) + 72 / pi ** 2 * I2)
check(abs(S1 - log(3) / 2) < 1e-15 and abs(hgeom - 4.720065500356215) < 1e-11, "h_geom = %.12f bits per frame" % hgeom)

# A lambda-random path: area rate close to h_geom.
s = [1.0, 1.0, 1.0]
logdet = 0.0
logscale = 0.0
steps = 300000
for _ in range(steps):
    a, b, c = s
    pc = [b * c / ((b + a) * (c + a)), a * c / ((a + b) * (c + b)), a * b / ((a + c) * (b + c))]
    pn = 1 - sum(pc)
    z = rng.random()
    if z < pn:
        s = [a + b, b + c, c + a]
        logdet += l2
    else:
        z -= pn
        i = 0 if z < pc[0] else 1 if z < pc[0] + pc[1] else 2
        s = [s[j] + (s[i] if j != i else 0) for j in range(3)]
    m = max(s)
    s = [x / m for x in s]
    logscale += log(m)
rate = -(logdet - 3 * logscale - sum(log(x) for x in s)) / l2 / (steps / 3)
check(abs(rate - hgeom) < 0.1, "a lambda-random path of %d substeps has area rate %.4f bits per frame" % (steps, rate))

# Theorem 2: the greedy reader attains inf_j min(1, d_j/64^j).
ok = True
for _ in range(200):
    d = [rng.choice([1, 2, 7, 64, 100, 4096, 10 ** 5, 64 ** 3, 10 ** 7]) * rng.randrange(1, 5) for _ in range(6)]
    nprev, best = 1, F(1)
    for j, dj in enumerate(d, start=1):
        nj = min(dj, 64 * nprev)
        best = min(best, min(F(1), F(dj, 64 ** j)))
        ok &= F(nj, 64 ** j) == best
        nprev = nj
check(ok, "n_j/64^j equals min(1, min_{i<=j} d_i/64^i) for 200 random dimension sequences")
print(f"PASS {checks} checks")
