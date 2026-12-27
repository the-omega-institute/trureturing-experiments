"""Exact and interval checks for four-address-intensities.md.

Needs python-flint (tested with 0.9.0).  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/four-address-intensities.py
"""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import log, pi, sin

from flint import acb, arb, ctx

from notes_common import check, close, finish

ctx.prec = 200
PRIMES = (2, 3, 5, 7, 11, 13)
FIRST, COUNT = 270, 380
Q = 2**58
ZEROS = [z.imag for z in acb.zeta_zeros(FIRST, COUNT)]
RATE = [arb(p).log()/arb.pi() for p in PRIMES]
PHASE = [[int((Q*g*r).floor().unique_fmpz()) for g in ZEROS] for r in RATE]


def role(h):
    return bin(h & (h >> 3)).count("1") % 2


def sign_classes(bits):
    """Directions of the clocks in `bits` up to a common reversal."""
    for tail in product((1, -1), repeat=len(bits) - 1):
        yield (1,) + tail


def sums(bits, signs):
    return [sum(s*x for s, x in zip(signs, col)) for col in zip(*(PHASE[k] for k in bits))]


def folded(bits, signs, period):
    """Distance of the signed phase of all 72010 pairs to the multiples of `period`; each error is below len(bits)."""
    v = sums(bits, signs)
    out = []
    for i, a in enumerate(v):
        for b in v[i + 1:]:
            x = (b - a) % period
            out.append(x if 2*x <= period else period - x)
    return out


# --- section 1: one reading at the address 30030 ---------------------------------------------------------------------
FULL = range(6)
table = []
for signs in sign_classes(FULL):
    table += folded(FULL, signs, Q)
total = len(table)
table += [Q//2 - x for x in table]                    # role 1: the second route turns I into 1 - I
table.sort()
least = min(b - a for a, b in zip(table, table[1:]))
check("30030: %d readings, all phases differ by more than the error 12" % len(table), len(table) == 64*72010 and least > 12)


def gap(a, b, off):
    return sin(pi*(a + b + off)/Q)*sin(pi*(b - a + off)/Q)


edge = [(gap(a, b, -12), gap(a, b, 12), a, b) for a, b in zip(table, table[1:]) if b - a < 2*10**11 or a + b < 10**15 or a + b > Q - 10**15]
best_upper = min(e[1] for e in edge)
close_pairs = [e for e in edge if e[0]*(1 - 1e-9) <= best_upper]
far = 2*10**11*pi/Q*sin(pi*10**15/Q)*.9
check("30030: %d pairs of neighbours remain for the smallest gap" % len(close_pairs), far > best_upper and len(close_pairs) < 20)
wanted = {x for e in close_pairs for x in e[2:]}
names = defaultdict(list)
for signs in sign_classes(FULL):
    v = sums(FULL, signs)
    for i, a in enumerate(v):
        for j in range(i + 1, COUNT):
            x = (v[j] - a) % Q
            x = min(x, Q - x)
            for route, y in ((0, x), (1, Q//2 - x)):
                if y in wanted:
                    names[y].append((i, j, signs, route))


def reading(name):
    i, j, signs, route = name
    x = (ZEROS[j] - ZEROS[i])*sum(s*arb(p).log() for s, p in zip(signs, PRIMES))
    return x.cos()**2 if route else x.sin()**2


exact = [abs(reading(names[a][0]) - reading(names[b][0])) for _, _, a, b in close_pairs]
smallest = min(exact, key=lambda v: v.mid())
check("30030: least gap of the readings %s" % smallest.str(15, radius=False), abs(smallest - arb("1.68435699248096e-14")) < arb("1e-27"))
del table, edge

# --- section 2: free mounting ----------------------------------------------------------------------------------------------
worst = None
for m in range(1, 7):
    for bits in combinations(range(6), m):
        values = []
        for signs in sign_classes(bits):
            values += folded(bits, signs, Q//2)
        values.sort()
        low = min(b - a for a, b in zip(values, values[1:])) - 2*m
        worst = low if worst is None else min(worst, low)
check("63 supports: folded sums of different pairs or directions differ by at least %d/2^58" % worst, worst == 4974)
quarter = None
for m in range(1, 7):
    for bits in combinations(range(6), m):
        for signs in sign_classes(bits):
            v = sorted(x % (Q//4) for x in sums(bits, signs))
            low = min([b - a for a, b in zip(v, v[1:])] + [v[0] + Q//4 - v[-1]]) - m
            quarter = low if quarter is None else min(quarter, low)
check("no signed sum of one pair is closer than %d/2^58 to a quarter turn" % quarter, quarter == 2259392162)
delta = [arb(worst)/Q, 2*arb(quarter)/Q]
safe = [(arb.pi()*d/2).sin()**2/2 for d in delta]
check("safe half-width %s, for a known pair of zeros %s" % (safe[0].str(6), safe[1].str(6)),
      safe[0] > arb("3.6740e-28") and safe[1] > arb("3.0323e-16"))


def coverings(roles, addresses):
    """All pairs (D class, S class) as sets of addresses, for a change of the directions in `cut`, with or without the route."""
    for flip in (0, 1):
        for cut in range(32):
            if not flip and not cut:
                continue
            d, s = defaultdict(int), defaultdict(int)
            for h in addresses:
                word = roles[h] if flip else 0
                d[h & cut, word] |= 1 << h
                s[h & (63 ^ cut), word] |= 1 << h
            yield flip, bin(cut).count("1"), max(bin(x | y).count("1") for x in d.values() for y in s.values())


ROLE = [role(h) for h in range(64)]
largest = defaultdict(int)
for flip, size, n in coverings(ROLE, range(64)):
    largest[flip, size] = max(largest[flip, size], n)
check("full table: same route at most 2^c + 2^(6-c) - 1, other route 37 or at most 34 equal readings",
      all(n == 2**c + 2**(6 - c) - 1 for (f, c), n in largest.items() if not f) and largest[1, 0] == 37
      and max(n for (f, c), n in largest.items() if f and c) <= 34)


def equal_readings(menu):
    return max([2] + [n for _, _, n in coverings(ROLE, menu)])


balanced = [(a, b, c, a ^ b ^ c) for a, b, c in combinations(range(64), 3) if a ^ b ^ c > c and (a ^ b) | (a ^ c) == 63]
MENUS = [m for m in balanced if sum(ROLE[h] for h in m) == 2]
check("%d sets of four use each bit twice, %d of them each role twice" % (len(balanced), len(MENUS)),
      len(balanced) == 1936 and len(MENUS) == 696 and (7, 11, 52, 56) in MENUS)
check("addresses 30, 42, 715, 1001 are the masks 7, 11, 52, 56", [2*3*5, 2*3*7, 5*11*13, 7*11*13] == [30, 42, 715, 1001]
      and [sum(1 << k for k, p in enumerate(PRIMES) if n % p == 0) for n in (30, 42, 715, 1001)] == [7, 11, 52, 56])
check("each of the 696 sets has at most three equal readings", all(equal_readings(m) <= 3 for m in MENUS))
pairs = [(h, 63 ^ h) for h in range(32)]
mixed, zero, one = ([p for p in pairs if ROLE[p[0]] + ROLE[p[1]] == k] for k in (1, 0, 2))
ok = [len(mixed), len(zero), len(one)] == [16, 10, 6]
for e in range(27):
    k = e + 2
    u = min(16, k)
    u -= (k - u) % 2
    menu = [h for p in mixed[:u] + zero[:(k - u)//2] + one[:(k - u)//2] for h in p]
    ok = ok and len(set(menu)) == 2*k and equal_readings(menu) == k + 1
check("e = 0..26: 2e + 4 addresses with at most e + 3 equal readings", ok)

# --- section 3: the laws of the 696 sets ----------------------------------------------------------------------------------------


def record(menu):
    """Three groups of columns with relative signs: the role group first, the other two in any order."""
    a, b, c, d = sorted(menu, key=role)
    groups = [[], [], []]
    for bit in range(6):
        k = next(j for j, x in enumerate((b, c, d)) if not (a ^ x) >> bit & 1)
        groups[k].append((bit + 1)*(-1 if a >> bit & 1 else 1))
    lines = [tuple(x if g[0] > 0 else -x for x in g) for g in groups]
    return (lines[0],) + tuple(sorted(lines[1:]))


def family(rec):
    return "midpoint" if not rec[0] else "parallel" if not rec[1] else "free"


kinds = Counter(family(record(m)) for m in MENUS)
check("120 parallel, 60 midpoint and 516 free sets", kinds == {"parallel": 120, "midpoint": 60, "free": 516})
signs = Counter()
for m in MENUS:
    rec = record(m)
    single = [(PRIMES[abs(g[0]) - 1], -1 if i == 0 else 1) for i, g in enumerate(rec) if len(g) == 1]
    assert not single or family(rec) == "free"
    c = sum(s*log(p)**2/p**8 for p, s in single)
    signs[(c > 0) - (c < 0)] += 1
    if m in ((0, 11, 53, 62), (1, 2, 60, 63)):
        check("%s keeps the single columns %s" % (m, single), single == ([(2, -1)] if m[0] == 0 else [(2, 1), (3, 1)]))
check("limit coefficient positive, negative, zero for 288, 144, 264 sets", (signs[1], signs[-1], signs[0]) == (288, 144, 264))

classes = defaultdict(list)
for m in MENUS:
    classes[record(m)].append(m)
check("654 records, 612 with one and 42 with two sets", len(classes) == 654
      and Counter(map(len, classes.values())) == {1: 612, 2: 42} and [(0, 15, 54, 57), (6, 9, 48, 63)] in classes.values())


def tail_cosine(rec, h):
    values = []
    for g in rec:
        v = {h[abs(x) - 1]*(1 if x > 0 else -1) for x in g}
        if len(v) > 1:
            return 0
        values.append(v.pop() if v else 0)
    return -1 if values[0] else 1


probes = [h for h in product((-1, 0, 1), repeat=6) if any(h)]
check("the limits of the conditional cosines separate the 654 records",
      len({tuple(tail_cosine(rec, h) for h in probes) for rec in classes}) == 654)


def separation(phases):
    """L for two points of role 0 and two points of role 1 on the circle R/Z, by the four arc midpoints."""
    out = []
    for i in (0, 2):
        for turn in (0, .5):
            c = (phases[i] + phases[i + 1])/2 + turn
            z = [sin(pi*(x - c))**2 for x in phases]
            a, b = max(z[:2]), max(z[2:])
            out.append(a*b/(a + b) if a + b else 0)
    return min(out)**.5


close("parallel and free sets reach 1/sqrt 3", separation((0, .5, .25, .75)), 3**-.5)
top = max(separation((0, x/60, y/60, (x - y)/60)) for x in range(60) for y in range(60))
close("midpoint sets reach at most 1/2 on a grid", top, .5)
grid, eps = 40, .05
for name, shape in (("parallel", lambda x, y, z: (0, x, y, x + y)), ("free", lambda x, y, z: (0, x, y, z))):
    top = max(separation(shape(x/grid, y/grid, z/grid)) for x in range(grid) for y in range(grid)
              for z in (range(grid) if name == "free" else (0,)))
    check("%s sets stay below 1/sqrt 3 on a grid: %.6f" % (name, top), top <= 3**-.5 + 1e-12)
finish()
