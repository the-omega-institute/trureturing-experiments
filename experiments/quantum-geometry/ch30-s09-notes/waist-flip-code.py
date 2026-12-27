"""Check program for waist-flip-code.md (standard library only, exact arithmetic)."""
from collections import defaultdict
from fractions import Fraction as F

from exact_tools import a_interval, add, check, div, finish, floor_a, mul, sub

LO, HI = a_interval()


def frac_cut(k):
    """The point {k lam} as (p, k): p + k*lam."""
    return -floor_a(k), k


def value(p):
    return p[0] + p[1] * LO


N = 497                                 # letters read forward from each phase
cuts = sorted({frac_cut(-j) for j in range(-62, N + 1)} | {(0, 0)}, key=value) + [(1, 0)]
low = [p + q * (LO if q > 0 else HI) for p, q in cuts]
high = [p + q * (HI if q > 0 else LO) for p, q in cuts]
check("the order of all cuts is certified by the enclosure of lam", all(x < y for x, y in zip(high, low[1:])))


def letters(cell):
    """Letters at offsets -62 .. N-1 for the phases in the cell that starts at this cut."""
    p, k = cell
    v = [p + floor_a(k + j) for j in range(-62, N + 1)]
    return [y - x for x, y in zip(v, v[1:])]


rows = []                               # (left, right, letters, history at step j)
for lo, hi in zip(cuts, cuts[1:]):
    s = letters(lo)
    assert set(s) <= {0, 1}
    rows.append((lo, hi, s))
print(f"      {len(rows)} phase cells")


def hist(s, j):
    return tuple(s[j:j + 62])


graph = defaultdict(dict)
for _, _, s in rows:
    graph[hist(s, 0)][s[62]] = hist(s, 1)
branches = [h for h in graph if len(graph[h]) == 2]
check("histories of 62 letters, continuations, branching histories",
      (len(graph), sum(map(len, graph.values())), len(branches)), (63, 64, 1))
branch = branches[0]


def circuit(m):
    h, path = branch, []
    while True:
        path.append((h, m))
        h = graph[h][m]
        if h == branch:
            return path
        (m,) = graph[h]


loop_s, loop_m = circuit(0), circuit(1)
check("S loop: 63 steps, 8 letters M, 71 laps, every history once",
      (len(loop_s), sum(m for _, m in loop_s), sum(1 + m for _, m in loop_s), len({h for h, _ in loop_s})),
      (63, 8, 71, 63))
check("M loop: 55 steps, 62 laps, all edges but the first are in the S loop",
      (len(loop_m), sum(1 + m for _, m in loop_m), all(e in loop_s for e in loop_m[1:])), (55, 62, True))

# the code: bit = code[history] xor parity
code, parity = {}, 0
for i, (h, m) in enumerate(loop_s):
    code[h] = (i + parity) % 2
    parity ^= 1 - m                     # S one lap, M two laps
check("the parity is reversed after the S loop", parity, 1)
flips = {(h, m): (code[h] ^ code[graph[h][m]] ^ (1 - m)) == 1 for h in graph for m in graph[h]}
check("the code flips on every edge except the branching M",
      [e for e in flips if not flips[e]] == [(branch, 1)])


def width(cells):
    return (sum(hi[0] - lo[0] for lo, hi in cells), sum(hi[1] - lo[1] for lo, hi in cells))


fault_cells = [(lo, hi) for lo, hi, s in rows if (hist(s, 0), s[62]) == (branch, 1)]
check("the fault interval starts at 1 - lam and has width 63 lam - 8",
      (fault_cells[0][0], width(fault_cells)), ((1, -1), (-8, 63)))

first, returns, dep_ok = defaultdict(list), defaultdict(list), True
for lo, hi, s in rows:
    edges = [(hist(s, j), s[62 + j]) for j in range(N)]
    hits = [j for j, e in enumerate(edges) if not flips[e]]
    first[hits[0]].append((lo, hi))
    if hits[0] == 0:
        returns[hits[1]].append((lo, hi))
    par, seen = 0, set()
    for h, m in edges[:181]:
        if (h, m) == (branch, 0):
            seen.add(par)
        par ^= 1 - m
    dep_ok &= seen == {0, 1}
check("first returns to the fault interval and their widths",
      {k: width(v) for k, v in returns.items()}, {433: (-63, 496), 496: (55, -433)})
check("phases with 495 flips in a row are exactly [0, 55 - 433 lam)",
      [c for j, v in first.items() if j >= 495 for c in v], [((0, 0), (55, -433))])
check("no phase gives 496 flips in a row", max(first), 495)
check("within 181 steps every phase leaves the branch along S at both parities", dep_ok)

lam = (LO, HI)
w = sub(55, mul(433, lam))
print(f"      55 - 433 lam = {float(w[0]):.14f}")
check("the probability is 0.179 percent after rounding", F("0.001785") < w[0] and w[1] < F("0.001795"))

# --- preparation ---
beta = div(lam, add(1, lam))
Hh = sub(1, beta)
crit = div(mul(Hh, w), 2)
print(f"      error at which the guaranteed share vanishes: {float(crit[0]):.14f} turns")
check("2 eps < 1 for every eps < beta, and the vanishing error is below beta",
      2 * beta[1] < 1 and crit[1] < beta[0])
finish()
