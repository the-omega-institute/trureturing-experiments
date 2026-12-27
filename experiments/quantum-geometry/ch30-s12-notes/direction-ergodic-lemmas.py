"""Checks for direction-ergodic-lemmas.md (Python standard library). Prints PASS <n> checks.

The plane cells of the ordered octant subdivision, their invariant density,
balance after each segment, distortion, the offset-and-residue cocycle and
the swap of the blueprint gates 0 and 1.
"""
from fractions import Fraction as F
from itertools import product
from math import pi
import random

checks = 0


def check(condition, message):
    global checks
    if not condition:
        raise SystemExit("FAIL: " + message)
    checks += 1


def mat(cols):
    return [[cols[j][i] for j in range(3)] for i in range(3)]


def mul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def det(M):
    return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))


def colsums(M):
    return [M[0][j] + M[1][j] + M[2][j] for j in range(3)]


E = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]


def corner(i):
    cols = []
    for j in range(3):
        cols.append(E[i] if j == i else tuple(E[i][k] + E[j][k] for k in range(3)))
    return mat(cols)


K = [corner(0), corner(1), corner(2)]
N = mat([(1, 1, 0), (0, 1, 1), (1, 0, 1)])
CHILD = K + [N]  # 0,1,2 corners keeping vertex i; 3 centre


def area(M):
    s = colsums(M)
    return F(det(M), s[0] * s[1] * s[2])


# Lemma 1: the transfer operator fixes 1/prod(1-u_j), for every ordering of child vertices.
def apply(M, u):
    return [sum(M[i][j] * u[j] for j in range(3)) for i in range(3)]


def rho(u):
    return 1 / ((1 - u[0]) * (1 - u[1]) * (1 - u[2]))


PERMS = [mat([E[p[0]], E[p[1]], E[p[2]]]) for p in [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]]
rng = random.Random(30)
ok = True
for _ in range(300):
    a, b = F(rng.randrange(1, 997), 997), F(rng.randrange(1, 997), 997)
    if a + b >= 1:
        continue
    u = [a, b, 1 - a - b]
    for P in rng.sample(PERMS, 2):
        tot = F(0)
        for M in CHILD:
            MP = mul(M, P)
            v = apply(MP, u)
            s = sum(v)
            tot += rho([x / s for x in v]) * F(abs(det(MP))) / s ** 3
        ok &= tot == rho(u)
check(ok, "sum over the four inverse branches of rho(psi(u)) |J psi(u)| equals rho(u), any vertex order")
# Normalisation: the integral of 1/prod(1-u_j) against normalised area is 4 sum 1/(2k+1)^2 = pi^2/2.
part = 4 * sum(1.0 / (2 * k + 1) ** 2 for k in range(200000))
check(abs(part - pi ** 2 / 2) < 1e-5, "4 sum 1/(2k+1)^2 = pi^2/2")

# Area: children partition the parent; corner and centre ratios.
ok_part = ok_ratio = True
for w in product(range(4), repeat=4):
    V = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    for c in w:
        V = mul(V, CHILD[c])
    ok_part &= sum(area(mul(V, C)) for C in CHILD) == area(V)
    a_, b_, c_ = colsums(V)
    ok_ratio &= area(mul(V, K[0])) / area(V) == F(b_ * c_, (a_ + b_) * (a_ + c_))
    ok_ratio &= area(mul(V, N)) / area(V) == F(2 * a_ * b_ * c_, (a_ + b_) * (b_ + c_) * (c_ + a_))
check(ok_part, "the four children partition the parent cell (normalised areas add up), all words of length 4")
check(ok_ratio, "corner ratio bc/((a+b)(a+c)) and centre ratio 2abc/((a+b)(b+c)(c+a))")

# Lemma 2: triangle inequality, balance at segment ends, frame alignment, tail bound.
def kappa(V):
    s = colsums(V)
    return F(max(s), min(s))


def tri(V):
    a_, b_, c_ = colsums(V)
    return a_ <= b_ + c_ and b_ <= a_ + c_ and c_ <= a_ + b_


ok_tri = ok_end = ok_align = True
worst_end = F(0)
worst_align = F(0)
for w in product(range(4), repeat=8):
    V = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    run = None
    for pos, c in enumerate(w):
        V = mul(V, CHILD[c])
        ok_tri &= tri(V)
        if c == 3:
            end, run = True, None
        elif run is None:
            end, run = False, c
        elif c == run:
            end = False
        else:
            end, run = True, None
        if end:
            worst_end = max(worst_end, kappa(V))
            W = V
            for c2 in w[pos + 1:pos + 3]:
                W = mul(W, CHILD[c2])
                worst_align = max(worst_align, kappa(W))
    if not ok_tri:
        break
check(ok_tri, "column sums keep the triangle inequality, all words of length 8")
check(worst_end <= 3, "kappa <= 3 after every centre and after every change of kept corner (length 8: max %s)" % worst_end)
check(worst_align <= 5, "at most two further substeps raise kappa to at most 5 (max %s)" % worst_align)

ok = True
for a_ in range(1, 25):
    for b_ in range(a_, 3 * a_ + 1):
        for c_ in range(a_, 3 * a_ + 1):
            for k in range(1, 60):
                s = [a_, b_, c_]
                tail = sum(F(s[(i + 1) % 3] * s[(i + 2) % 3], (k * s[i] + s[(i + 1) % 3]) * (k * s[i] + s[(i + 2) % 3])) for i in range(3))
                ok &= tail <= F(27, (k + 3) ** 2)
            ok &= F(b_ * c_, (a_ + b_) * (a_ + c_)) <= F(9, 16)
check(ok, "from kappa <= 3: Pr(first k steps keep one corner) <= 27/(k+3)^2, first corner step <= 9/16")
ok = True
for a_ in range(1, 12):
    for b_ in range(a_, 5 * a_ + 1):
        for c_ in range(a_, 5 * a_ + 1):
            s3 = [a_, b_, c_]
            for k in range(1, 40):
                tail = sum(F(s3[(i + 1) % 3] * s3[(i + 2) % 3], (k * s3[i] + s3[(i + 1) % 3]) * (k * s3[i] + s3[(i + 2) % 3])) for i in range(3))
                ok &= tail <= F(75, (k + 5) ** 2)
check(ok, "from kappa <= 5: Pr(first k steps keep one corner) <= 75/(k+5)^2")
mean_bound = 1 + 27 * (pi ** 2 / 6 - 1 - 1 / 4 - 1 / 9)
check(mean_bound < 8.67, "conditional mean segment length <= 1 + 27 sum_{k>=1} (k+3)^-2 < 8.67")

# Lemma 3: distortion of an inverse branch is within kappa^{+-3}.
ok = True
for w in [tuple(rng.randrange(4) for _ in range(7)) for _ in range(200)]:
    V = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    for c in w:
        V = mul(V, CHILD[c])
    s = colsums(V)
    k3 = kappa(V) ** 3
    for _ in range(5):
        x, y = F(rng.randrange(0, 101), 100), F(rng.randrange(0, 101), 100)
        if x + y > 1:
            continue
        u = [x, y, 1 - x - y]
        dens = F(s[0] * s[1] * s[2]) / sum(s[j] * u[j] for j in range(3)) ** 3
        ok &= 1 / k3 <= dens <= k3
check(ok, "conditional density of T^n on a cell lies in [kappa^-3, kappa^3]")

# Lemma 4 input: the offset-and-residue cocycle is a permutation and acts transitively.
def step(sym, state, M):
    ph, o, x = state
    if sym == 0:  # blueprint centre: digit 3, offset kept
        return ((ph + 1) % 3, o, (4 * x + 3) % M)
    o2 = (o + sym - 1) % 3  # blueprint corner b = sym: new offset o+b-1, digit = new offset
    return ((ph + 1) % 3, o2, (4 * x + o2) % M)


ok_perm = ok_orbit = True
for M in [3, 5, 7, 9, 15, 21, 25, 27, 45, 63, 105, 315]:
    states = [(ph, o, x) for ph in range(3) for o in range(3) for x in range(M)]
    for sym in range(4):
        ok_perm &= len({step(sym, s, M) for s in states}) == len(states)
    seen = {(0, 0, 1 % M)}
    frontier = list(seen)
    while frontier:
        new = []
        for s in frontier:
            for sym in range(4):
                t = step(sym, s, M)
                if t not in seen:
                    seen.add(t)
                    new.append(t)
        frontier = new
    ok_orbit &= len(seen) == 9 * M
check(ok_perm, "each blueprint substep permutes (phase, offset, address mod M) for odd M")
check(ok_orbit, "forward orbit of (0, 0, 1) is all 9M states for the listed odd M")

# Lemma 6 input: gates 0 and 1 keep the offset; matrices and the swap ratio.
M0 = mul(mul(N, N), N)
M1 = mul(mul(N, N), K[0])
check(M0 == [[2, 3, 3], [3, 2, 3], [3, 3, 2]] and M1 == [[1, 2, 3], [2, 3, 3], [1, 3, 2]] and det(M0) == 8 and det(M1) == 4,
      "blueprint gate 0 = three centres, gate 1 = two centres and corner 1: the matrices M0, M1, det 8 and 4")
ratios = [F(M0[i][j], M1[i][j]) for i in range(3) for j in range(3)]
check(min(ratios) == F(2, 3) and max(ratios) == 3, "entrywise M0/M1 lies in [2/3, 3]")
ok = True
lo_seen, hi_seen = F(10 ** 9), F(0)
for _ in range(400):
    P = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    S = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    for c in [rng.randrange(4) for _ in range(rng.randrange(0, 9))]:
        P = mul(P, CHILD[c])
    for c in [rng.randrange(4) for _ in range(rng.randrange(0, 9))]:
        S = mul(S, CHILD[c])
    r = area(mul(mul(P, M0), S)) / area(mul(mul(P, M1), S))
    lo_seen, hi_seen = min(lo_seen, r), max(hi_seen, r)
    ok &= F(2, 27) <= r <= F(27, 4)
check(ok, "swapping gate 0 and gate 1 in any context changes the cell area by a factor in [2/27, 27/4] (seen %.4f..%.4f)" % (lo_seen, hi_seen))
ok = True
for w in product(range(4), repeat=5):
    V = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    for c in w:
        V = mul(V, CHILD[c])
    k = kappa(V)
    if k <= 5:
        ok &= area(mul(V, M0)) / area(V) >= 1 / (64 * k ** 3)
check(ok, "from a cell with kappa <= 5 the gate-0 child has conditional area >= 1/(64 kappa^3) >= 1/8000")
print(f"PASS {checks} checks")
