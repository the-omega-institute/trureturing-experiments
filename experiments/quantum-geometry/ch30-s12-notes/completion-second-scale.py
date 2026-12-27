"""Checks for completion-second-scale.md (Python standard library). Prints PASS <n> checks."""
from fractions import Fraction as F
from math import ceil, log, sqrt
import random

checks = 0


def check(condition, message):
    global checks
    if not condition:
        raise SystemExit("FAIL: " + message)
    checks += 1


def sigma(n):
    s, d = 0, 1
    while d * d <= n:
        if n % d == 0:
            s += d + (n // d if d * d != n else 0)
        d += 1
    return s


def D(n):
    return F(sigma(n), n)


ok = all(D(64 ** k * 2 ** b * u) == (2 - F(1, 2 ** (6 * k + b))) * D(u)
         for k in range(3) for b in range(6) for u in range(1, 60, 2))
check(ok, "D(64^k 2^b u) = (2 - 2^{-6k-b}) D(u) for k < 3, b < 6, odd u < 60")

ok = all(64.0 ** (-ceil(log(t * log(t)) / log(64))) <= 1 / (t * log(t)) * (1 + 1e-12) for t in range(3, 100000, 97))
check(ok, "2^{-6k} <= 1/(t ln t) at k = ceil(log_64(t ln t))")

check(2 * (1 - F(1, 2 ** (2 + 1))) / 2 == F(7, 8) and 2 * (1 - F(1, 2 ** (3 + 1))) / 2 == F(15, 16), "raw-address factors 7/8 (e = 4) and 15/16 (e = 8)")

ok = True
for k0 in [10, 20, 40, 80, 160]:
    tail = sum((k * log(2)) ** -1.5 for k in range(k0, 200000))
    ok &= tail <= 2 / (log(2) ** 1.5 * sqrt(k0 - 1))
check(ok, "sum_{k>=k0} (k ln 2)^{-3/2} <= 2/((ln 2)^{3/2} sqrt(k0-1))")

check(9 * log(2) / 16 < 0.4 and 1.04 / 100 < log(64) / 16, "9 ln 2/16 < 0.4 and 1.04/100 < ln 64/16")


def mat(cols):
    return [[cols[j][i] for j in range(3)] for i in range(3)]


def mul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def det(M):
    return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))


E = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
K = [mat([E[i] if j == i else tuple(E[i][x] + E[j][x] for x in range(3)) for j in range(3)]) for i in range(3)]
N = mat([(1, 1, 0), (0, 1, 1), (1, 0, 1)])
CHILD = K + [N]
rng = random.Random(535)
ok = True
for _ in range(300):
    V = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    run, ends = None, 0
    for _ in range(60):
        c = rng.choice([0, 0, 0, 1, 2, 3]) if rng.random() < 0.5 else rng.randrange(4)
        V = mul(V, CHILD[c])
        if c == 3:
            ends, run = ends + 1, None
        elif run is None:
            run = c
        elif c != run:
            ends, run = ends + 1, None
        s = [V[0][j] + V[1][j] + V[2][j] for j in range(3)]
        ok &= F(det(V), s[0] * s[1] * s[2]) <= F(9, 16) ** ends
check(ok, "along 300 random paths of 60 substeps the cell area is at most (9/16)^(segment ends)")
print(f"PASS {checks} checks")
