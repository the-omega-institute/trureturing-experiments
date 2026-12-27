"""Check program for chair44-central-count-transfer.md (standard library only)."""
from collections import Counter
from decimal import Decimal, getcontext
from fractions import Fraction as F
from itertools import permutations, product

from exact_tools import check, finish

# Table 1 of Tsiokos: child pose (H, u), with H given as (permutation, signs), (H x)_i = s_i x_{p_i}.
CHILD = (
    (((0, 1, 2), (1, 1, 1)), (0, 0, 0)),
    (((1, 0, 2), (1, 1, -1)), (0, 0, 4)),
    (((0, 2, 1), (1, -1, 1)), (0, 4, 0)),
    (((2, 0, 1), (1, -1, -1)), (0, 4, 4)),
    (((2, 1, 0), (-1, 1, 1)), (4, 0, 0)),
    (((1, 2, 0), (-1, 1, -1)), (4, 0, 4)),
    (((0, 1, 2), (-1, -1, 1)), (4, 4, 0)),
    (((0, 1, 2), (1, 1, 1)), (1, 1, 1)),
)


def det(g):
    p, s = g
    inversions = sum(p[i] > p[j] for i in range(3) for j in range(i + 1, 3))
    return (-1) ** inversions * s[0] * s[1] * s[2]


GROUP = [g for g in product(permutations(range(3)), product((1, -1), repeat=3)) if det(g) == 1]
B = list(product((0, 1), repeat=3))
U = [c for c in B if c != (1, 1, 1)]


def act(g, x):
    return tuple(s * x[i] for i, s in zip(*g))


def compose(g, h):
    return tuple(h[0][i] for i in g[0]), tuple(s * h[1][i] for i, s in zip(*g))


def plus(x, y):
    return tuple(a + b for a, b in zip(x, y))


def corner(g, c):
    return plus(act(g, c), tuple(min(0, s) for s in g[1]))


LABELS = list(product(GROUP, U))
check("number of labels (G, c)", len(LABELS), 168)
f = {d: {} for d in B}
fits = True
for g in GROUP:
    cells = {}
    for h, u in CHILD:
        k = compose(g, h)
        for c in U:
            pos = plus(act(g, u), corner(k, c))
            fits &= pos not in cells
            cells[pos] = (k, c)
    for c in U:
        for d in B:
            pos = plus(tuple(2 * t for t in corner(g, c)), d)
            fits &= pos in cells
            f[d][g, c] = cells[pos]
    fits &= len(cells) == 56
check("the eight children tile the refined chair, for all 24 frames", fits)

# --- reachable undecided sets, two layers per frame ---
start = frozenset(LABELS)
states, index, rows = [start], {start: 0}, []
for D in states:
    row = Counter()
    for u in B:
        E = frozenset(f[u][x] for x in D)
        for v in B:
            T = frozenset(f[v][x] for x in E)
            if len(T) == 1:
                continue
            if T not in index:
                index[T] = len(states)
                states.append(T)
            row[index[T], sum(a * b for a, b in zip(u, v))] += 1
    rows.append(row)
check("reachable sets with at least two labels", len(states), 37)
first = Counter()
for (j, k), n in rows[0].items():
    for (_, k2), n2 in rows[j].items():
        first[k + k2] += n * n2
check("undecided words after one frame and after two frames", (sum(rows[0].values()), sum(first.values())), (64, 400))

# --- partition into classes with equal weighted transitions ---
block = [0] * len(states)
while True:
    sig = []
    for row in rows:
        c = Counter()
        for (j, k), n in row.items():
            c[block[j], k] += n
        sig.append(tuple(sorted(c.items())))
    names = {s: i for i, s in enumerate(dict.fromkeys(sig))}
    new = [names[s] for s in sig]
    if new == block:
        break
    block = new
check("classes", len(names), 7)
M = [dict(s) for s in names]                       # M[i][(j, k)] = number of words


# --- polynomials in z ---
def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def padd(p, q):
    n = max(len(p), len(q))
    return trim((p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n))


def pmul(p, q):
    out = [F(0)] * (len(p) + len(q))
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return trim(out)


def pdivmod(a, b):
    a, q = trim(a), [F(0)] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b):
        c, d = F(a[-1]) / b[-1], len(a) - len(b)
        q[d] = c
        a = trim(a[i] - (c * b[i - d] if i >= d else 0) for i in range(len(a) - 1))
    return trim(q), a


def pgcd(a, b):
    while b:
        a, b = b, pdivmod(a, b)[1]
    return [x / a[-1] for x in a]


def entry(i, j):
    return trim(M[i].get((j, k), 0) for k in range(4))


print("      transition polynomials (coefficients of 1, z, z^2, z^3):")
for i in range(7):
    print("     ", i, {j: entry(i, j) for j in range(7) if entry(i, j)})
diagonal = sorted(tuple(entry(i, i)) for i in range(7))
check("diagonal polynomials", diagonal,
      sorted([(), (3, 0, 0, 1), (0, 0, 1), (0, 1), (0, 0, 0, 1), (2, 1, 1), (1,)]))


solved = {}


def solve(i):
    """Generating function of class i as (numerator, denominator), F_i = 1 + sum M_ij F_j / 64."""
    if i not in solved:
        num, den = [F(64)], [F(1)]
        for j in range(7):
            if j != i and entry(i, j):
                a, b = solve(j)
                num, den = padd(pmul(num, b), pmul(pmul(entry(i, j), a), den)), pmul(den, b)
        den = pmul(den, padd([F(64)], [-c for c in entry(i, i)]))
        g = pgcd(num, den)
        solved[i] = pdivmod(num, g)[0], pdivmod(den, g)[0]
    return solved[i]


N, Q = solve(block[0])
factors = ([61, 0, 0, -1], [64, 0, 0, -1], [62, -1, -1], [64, -1], [64, 0, -1])
want = [F(1)]
for p in factors:
    want = pmul(want, p)
scale = want[-1] / Q[-1]
N, Q = [scale * c for c in N], [scale * c for c in Q]
check("reduced denominator (61-z^3)(64-z^3)(62-z-z^2)(64-z)(64-z^2)", Q == want)


def at(p, z):
    return sum(c * z ** i for i, c in enumerate(p))


check("total weight", F(at(N, F(1))) / at(Q, F(1)), F(221, 105))


def numerator_for(r):
    """h with C = h/(1 - z^3/r) + (no pole at z^3 = r): h = N / (Q/(1 - z^3/r)) modulo z^3 - r."""
    mod = [F(-r), 0, 0, F(1)]
    rest, rem = pdivmod(Q, [F(1), 0, 0, F(-1, r)])
    assert not rem
    # invert rest modulo mod: solve a 3x3 system
    cols = [pdivmod(pmul([0] * i + [F(1)], rest), mod)[1] + [F(0)] * 3 for i in range(3)]
    rhs = pdivmod(N, mod)[1] + [F(0)] * 3
    A = [[cols[j][i] for j in range(3)] + [rhs[i]] for i in range(3)]
    for i in range(3):
        p = next(r_ for r_ in range(i, 3) if A[r_][i])
        A[i], A[p] = A[p], A[i]
        A[i] = [x / A[i][i] for x in A[i]]
        for m in range(3):
            if m != i:
                A[m] = [x - A[m][i] * y for x, y in zip(A[m], A[i])]
    return [row[3] for row in A]


A61, B64 = numerator_for(61), numerator_for(64)
check("A_0, A_1, A_2", A61, [F(n, 459047197961) for n in (615938821952, 24625238208, 23649091008)])
check("B_0, B_1, B_2", B64, [F(333, 3136), F(1, 196), F(1, 392)])

# --- power series against the asymptotic formula, and the frame-count statistics ---
K = 330
series = []
for k in range(K):
    c = (N[k] if k < len(N) else F(0)) - sum(Q[i] * series[k - i] for i in range(1, min(k, len(Q) - 1) + 1))
    series.append(c / Q[0])
R_low = F(7389, 1000)
check("7.389 < R = (sqrt 249 - 1)/2 < 7.39", (2 * R_low + 1) ** 2 < 249 < (2 * F(739, 100) + 1) ** 2)
worst = max(abs(series[k] - A61[k % 3] / F(61) ** (k // 3) - B64[k % 3] / F(64) ** (k // 3)) * R_low ** k
            for k in range(K))
check("remainder times 7.389^k stays below 10 for k < 330", worst < 10)

# the closed form of the leading numerator at y = 1, in the ring z^3 = 61
mod = [F(-61), 0, 0, F(1)]


def red(p):
    return pdivmod(p, mod)[1]


lead = [61 * c for c in A61]
left = red(pmul(pmul(padd(lead, [F(-64)]), [F(64), 0, F(-1)]), [F(64), F(-1)]))
right = red(pmul([F(64)], padd(pmul([F(6), F(3)], [F(64), F(-1)]), pmul([F(6), 0, F(3)], [F(64), 0, F(-1)]))))
check("61 A(z) = 64 + (6+3z)/(1-z^2/64) + (6+3z^2)/(1-z/64) modulo z^3 = 61", left == right)

# --- numerical check of mean and variance of the number of frames (60-digit decimals) ---
getcontext().prec = 60
JMAX = 500
KMAX = 3 * JMAX + 2
b = Decimal(1) / 64
order = []


def visit(i):
    if i not in order:
        for j in range(7):
            if j != i and entry(i, j):
                visit(j)
        order.append(i)


visit(block[0])
G = {}
for i in order:       # G[i][k]: sums of 64^-h, h 64^-h, h^2 64^-h over the histories from class i with count k
    G[i] = []
    q = M[i].get((i, 0), 0) * b
    for k in range(KMAX + 1):
        s0, s1, s2 = Decimal(k == 0), Decimal(0), Decimal(0)
        for (j, kk), n in M[i].items():
            if (j == i and kk == 0) or kk > k:
                continue
            m0, m1, m2 = G[j][k - kk]
            s0, s1, s2 = s0 + n * b * m0, s1 + n * b * (m1 + m0), s2 + n * b * (m2 + 2 * m1 + m0)
        m0 = s0 / (1 - q)
        m1 = (s1 + q * m0) / (1 - q)
        m2 = (s2 + q * (2 * m1 + m0)) / (1 - q)
        G[i].append((m0, m1, m2))
top = G[block[0]]
check("the recursion reproduces the weights a_k for k < 330 to 50 digits",
      all(abs(top[k][0] * series[k].denominator / series[k].numerator - 1) < Decimal(10) ** -50 for k in range(K)))
for r in range(3):
    stats = []
    for j in (JMAX - 1, JMAX):
        m0, m1, m2 = top[3 * j + r]
        stats.append((m1 / m0, m2 / m0 - (m1 / m0) ** 2))
    dm, dv = stats[1][0] - stats[0][0], stats[1][1] - stats[0][1]
    check(f"r = {r}: increments at j = 500 agree with 64/61 and 192/3721 to 1e-6",
          abs(dm - Decimal(64) / 61) < Decimal("1e-6") and abs(dv - Decimal(192) / 3721) < Decimal("1e-6"))
finish()
