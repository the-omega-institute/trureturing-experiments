"""Exact and interval checks for addresses-and-fixed-readings.md.

Needs python-flint (tested with 0.9.0) for the last section.  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/addresses-and-fixed-readings.py
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod

from flint import acb, arb, arb_series, ctx

from notes_common import QI, SIGNS, UNITS, check, conj, finish, mm, qmul, rotation, transpose

PRIMES = (2, 3, 5, 7, 11, 13)
ADDRESSES = [prod(p**b for p, b in zip(PRIMES, bits)) for bits in product((0, 1), repeat=6)]

# --- section 1: two devices that sometimes share a gate ---------------------------------------------------------------
IDENT, HALF = rotation((1, 0, 0, 0)), rotation((0, 0, 0, 1))
ROT = [rotation(UNITS[s]) for s in SIGNS]
apart, straight, bent = Counter(), Counter(), Counter()
single_i, single_k = Counter(), Counter()
for l, r in product(ROT, ROT):
    x, y = mm(l, transpose(r)), mm(mm(l, HALF), transpose(r))
    single_i[x] += 1
    single_k[y] += 1
    straight[x, x] += 1
    bent[x, y] += 1
check("one gate gives the same law of 12 attitudes from I and from K", single_i == single_k and len(single_i) == 12)
for x, y in product(single_i, single_i):
    apart[x, y] = single_i[x]*single_i[y]          # over 64^2, the shared laws are over 64


def kind(pair):
    return 0 if pair[0] == pair[1] else 1 if pair in bent else 2


def law(shared):
    out = [F(0)]*3
    for pair, n in apart.items():
        out[kind(pair)] += F(9, 10)*F(n, 4096)
    for pair, n in shared.items():
        out[kind(pair)] += F(1, 10)*F(n, 64)
    return out


p, q = law(straight), law(bent)
check("shared gates never give equal attitudes on the bent route", bent.keys().isdisjoint(straight))


def risk(u, v, n):
    """Mean error of the best test for n independent records with laws u and v and equal priors."""
    den = 1
    for x in u + v:
        den = max(den, x.denominator)
    a, b = [int(x*den) for x in u], [int(x*den) for x in v]
    assert all(F(x, den) == y for x, y in zip(a + b, u + v))
    total = 0
    if len(u) == 2:
        for i in range(n + 1):
            total += comb(n, i)*min(a[0]**i*a[1]**(n - i), b[0]**i*b[1]**(n - i))
    else:
        for i in range(n + 1):
            for j in range(n + 1 - i):
                k = n - i - j
                total += comb(n, i)*comb(n - i, j)*min(a[0]**i*a[1]**j*a[2]**k, b[0]**i*b[1]**j*b[2]**k)
    return F(total, 2*den**n)


two, three = risk([p[0], p[1] + p[2]], [q[0], q[1] + q[2]], 100), risk(p, q, 100)
check("100 records equal or different: error %.6f" % float(two), abs(two - F(67734, 10**6)) < F(1, 10**6))
check("100 records in three classes: error %.6f" % float(three), abs(three - F(34818, 10**6)) < F(1, 10**6))


# --- section 2: one prime for each address modulo 71 -------------------------------------------------------------------
def legendre(n, p):
    v = pow(n, (p - 1)//2, p)
    return -1 if v == p - 1 else v


def is_prime(n):
    return n > 1 and all(n % d for d in range(2, int(n**.5) + 1))


table = {71: (1, 1, 1, -1, -1, -1), 191: (-1, -1, -1, -1, -1, 1), 479: (1, 1, 1, 1, 1, -1)}
got = {m: tuple(legendre(r, m) for r in PRIMES) for m in table}
check("71: +++ on 2, 3, 5 and --- on 7, 11, 13", got[71] == table[71])
ok = True
for bits, n in zip(product((0, 1), repeat=6), ADDRESSES):
    x, y, z = (2*b - 1 for b in bits[3:])
    b = UNITS[(x, y, z)]
    image = qmul(qmul(b, QI), conj(b))[2]
    ok = ok and image == F(x*y + z, 2) and legendre(n, 71) == -x*y*z and legendre(n, 191) == x*y and legendre(n, 479) == -z
    ok = ok and F(1 - legendre(n, 71), 2) == image**2 and image == F(legendre(n, 191) - legendre(n, 479), 2)
check("characters modulo 71, 191, 479 are -xyz, xy, -z and give the j component", ok)
classes = defaultdict(list)
for n in ADDRESSES:
    classes[n % 71].append(n)
lifts = {r: [m for m in range(r, 5000, 71) if is_prime(m)] for r in classes}
need = {r: lifts[r][len(v) - 1] for r, v in classes.items()}
check("42 residues, at most 3 addresses each", len(classes) == 42 and max(map(len, classes.values())) == 3)
check("the largest prime needed is 1583, for the residue 21 with the addresses 21 and 3003",
      max(need.values()) == 1583 and need[21] == 1583 and sorted(classes[21]) == [21, 3003] and lifts[21][:2] == [163, 1583]
      and sum(v == 1583 for v in need.values()) == 1)

# --- section 3: one Hopf reading and two divisibility bits ---------------------------------------------------------------
start = (2, 1, 0, 0)
report = {}
for bits, n in zip(product((0, 1), repeat=6), ADDRESSES):
    s = [2*b - 1 for b in bits]
    x = qmul(qmul(UNITS[tuple(s[:3])], start), conj(UNITS[tuple(s[3:])]))
    report[n] = qmul(qmul(x, QI), conj(x))[1:]
groups = defaultdict(list)
for n, v in report.items():
    groups[v].append(n)
check("16 readings with 4 addresses each, entries 0, +-3, +-4",
      len(groups) == 16 and all(len(v) == 4 for v in groups.values()) and all(sorted(map(abs, v)) == [0, 3, 4] for v in groups))
check("the group of 30 is 30, 455, 715, 2310", sorted(groups[report[30]]) == [30, 455, 715, 2310])


def separates(primes):
    return len({(report[n],) + tuple(n % p == 0 for p in primes) for n in ADDRESSES}) == 64


check("no single prime is enough", not any(separates((p,)) for p in PRIMES))
check("the pairs (2,7), (7,11), (7,13), (11,13) and no others",
      [c for c in combinations(PRIMES, 2) if separates(c)] == [(2, 7), (7, 11), (7, 13), (11, 13)])

# --- section 4: heights read in a fixed coordinate -------------------------------------------------------------------------
ctx.prec = 128
ZEROS = {n: acb.zeta_zero(n).imag for n in range(4, 16)}
check("the zeros with ordinates in [31, 62] are number 5 to 14", ZEROS[4] < 31 and ZEROS[5] > 31 and ZEROS[14] < 62 and ZEROS[15] > 62)
gap = arb("9.6")
PAIRS = [(m, n) for m, n in combinations(range(5, 15), 2) if ZEROS[n] - ZEROS[m] > gap]
assert all(ZEROS[n] - ZEROS[m] < gap for m, n in combinations(range(5, 15), 2) if (m, n) not in PAIRS)
check("24 pairs of zeros are at least 48/5 apart", len(PAIRS) == 24)


def chord(pair, s):
    """Difference of (W_k, W_j) for the two heights, W = (h^2 - s^2, 2 s h)/(h^2 + s^2)."""
    a, b = ZEROS[pair[0]], ZEROS[pair[1]]
    u, v = 1/(a*a + s*s), 1/(b*b + s*s)
    return (b*b - s*s)*v - (a*a - s*s)*u, 2*s*b*v - 2*s*a*u


FIRST, SECOND = (10, 14), (8, 11)
check("the coordinate W_j separates the pair (8, 11) by at most log(g11/g8)/2 < 0.101", (ZEROS[11]/ZEROS[8]).log()/2 < arb("0.101"))


def upper(fun, target):
    """Proves fun(s) < target for 1 <= s <= 1000 by bisection with the mean value form."""
    todo, count = [(arb(k)/10, arb(k + 1)/10) for k in range(10, 100)] + [(arb(k), arb(k + 1)) for k in range(10, 1000)], 0
    while todo:
        x, y = todo.pop()
        mid = ((x + y)/2).mid()
        count += 1
        if all(v < target for v in fun(x, mid, y)):
            continue
        if not y - x > arb("1e-14"):
            return 0
        todo += [(x, mid), (mid, y)]
    return count


def taylor(expr, x, mid, y):
    """Upper bound of expr on [x, y] from its value at mid and its derivative on the interval."""
    ctx.cap = 2
    value = expr(arb_series([mid, 1]))[0]
    slope = expr(arb_series([x.union(y), 1]))[1]
    return value + abs(slope)*(y - x)/2


def fixed(x, mid, y):
    """min of the two W_k differences: it is enough that one of them is below the target."""
    parts = [taylor(lambda s, w=w: chord(w, s)[0], x, mid, y) for w in (FIRST, SECOND)]
    return [min(parts, key=lambda c: c.mid() + c.rad())]


def free(x, mid, y):
    """For every axis e: min |e.c1|, |e.c2| <= max |m c1 +- (1 - m) c2| for any constant 0 <= m <= 1."""
    c, d = chord(FIRST, mid), chord(SECOND, mid)
    e = (c[0] - d[0], c[1] - d[1])
    m = -(d[0]*e[0] + d[1]*e[1])/(e[0]*e[0] + e[1]*e[1])
    m = m.mid() if 0 < m < 1 else arb(int(m.mid() > .5))

    def size(s, sign, m):
        c, d = chord(FIRST, s), chord(SECOND, s)
        return ((m*c[0] + sign*(1 - m)*d[0])**2 + (m*c[1] + sign*(1 - m)*d[1])**2).sqrt()

    return [taylor(lambda s: size(s, 1, m), x, mid, y), taylor(lambda s: size(s, -1, arb(1)/2), x, mid, y)]


# W_k: the two differences cross at one scale
x, y = arb(51), arb(52)
for _ in range(100):
    s = ((x + y)/2).mid()
    if chord(FIRST, s)[0] > chord(SECOND, s)[0]:
        y = s
    elif chord(FIRST, s)[0] < chord(SECOND, s)[0]:
        x = s
    else:
        break
s = x.union(y)
value = chord(FIRST, s)[0]
check("scale lambda = 2 s = %s, least difference %s" % ((2*s).str(12, radius=False), value.str(18, radius=False)),
      abs(2*s - arb("103.30203838791094")) < arb("1e-13") and abs(value - arb("0.199161841928199091")) < arb("1e-17"))
check("there every other pair differs more in W_k", all(chord(w, s)[0] > value for w in PAIRS if w not in (FIRST, SECOND)))
n = upper(fixed, value + arb("1e-13"))
check("no scale 1 <= s <= 1000 gives more than %s + 1e-13 for W_k (%d intervals)" % (value.str(12, radius=False), n), n)
# any axis
best = arb("0.199161842087979")
s = (arb(2668)).sqrt()
c, d = chord(FIRST, s), chord(SECOND, s)
e = (c[1] - d[1], d[0] - c[0])
norm = (e[0]*e[0] + e[1]*e[1]).sqrt()
reading = {w: abs(chord(w, s)[0]*e[0] + chord(w, s)[1]*e[1])/norm for w in PAIRS}
low = min(reading.values(), key=lambda v: v.mid())
check("s^2 = 2668 with a tilted axis reaches %s" % low.str(15, radius=False),
      all(v > arb("0.19916184208523335") for v in reading.values()))
n = upper(free, best + arb("1e-12"))
check("no axis and no scale 1 <= s <= 1000 gives more than 0.199161842087979 + 1e-12 (%d intervals)" % n, n)
top = arb(0)
for k in range(-200, 201):
    s = (arb(2668) + arb(k)/50).sqrt()
    c, d = chord(FIRST, s), chord(SECOND, s)
    e = (c[1] - d[1], d[0] - c[0])
    norm = (e[0]*e[0] + e[1]*e[1]).sqrt()
    top = top.max(min((abs(chord(w, s)[0]*e[0] + chord(w, s)[1]*e[1])/norm for w in PAIRS), key=lambda v: v.mid()))
check("and %s is reached" % top.str(15, radius=False), top > best - arb("1e-12"))
check("outside this range of s the first pair gives less than 0.07",
      2*(1/ZEROS[10] - 1/ZEROS[14]) < arb("0.07") and 2*(ZEROS[14] - ZEROS[10])/1000 < arb("0.07"))
finish()
