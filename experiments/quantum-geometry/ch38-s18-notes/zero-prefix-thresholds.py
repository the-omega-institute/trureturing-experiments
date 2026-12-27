"""Exact comparison for zero-prefix-thresholds.md.  Standard library only, about two minutes.  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/zero-prefix-thresholds.py
Input: zero-prefix-words.txt, certified by zero-prefix-words.py.
"""

from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations, product
from pathlib import Path

from notes_common import Q8, SIGNS, T24, UNITS, check, finish, mm, rotation, transpose

ALPHABET = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz-_"
DIGEST = "5e2a4c73583aeb00cef84462bf1b576a12110ee78b5112375b2ef14dd9148f0b"
raw = Path(__file__).with_name("zero-prefix-words.txt").read_bytes()
text = raw.decode("ascii").replace("\n", "")
LAST = 32768
check("word file: digest and length", sha256(raw).hexdigest() == DIGEST and len(text) == 2*LAST)

T = sorted({rotation(q) for q in T24})
IDX = {m: i for i, m in enumerate(T)}
V = [IDX[m] for m in sorted({rotation(q) for q in Q8})]
MUL = [[IDX[mm(a, b)] for b in T] for a in T]
TRI = [IDX[rotation(UNITS[tuple(1 - 2*(n >> j & 1) for j in range(3))])] for n in range(8)]
E = IDX[rotation((1, 0, 0, 0))]


def times(g, h):
    return 12*MUL[g//12][h//12] + MUL[g % 12][h % 12]


ONEBEAT = [12*TRI[w & 7] + TRI[w >> 3] for w in range(64)]
ENDS = []
for i in range(0, 2*LAST, 2):
    g0, g1 = ONEBEAT[ALPHABET.index(text[i])], ONEBEAT[ALPHABET.index(text[i + 1])]
    ENDS.append((g0, times(g1, g0)))

# Stabilisers.
CUBE = []
for p in permutations(range(3)):
    even = p in ((0, 1, 2), (1, 2, 0), (2, 0, 1))
    for s in SIGNS:
        if s[0]*s[1]*s[2] == (1 if even else -1):
            CUBE.append(tuple(tuple(F(s[i]) if p[i] == j else F(0) for j in range(3)) for i in range(3)))
stabs, orders = set(), []
for q in ((1, 2, 4, 8), (2, 1, 0, 0), (2, 1, 1, 1), (1, 0, 0, 0)):
    Q = rotation(q)
    fam = set()
    for a, b in product(CUBE, repeat=2):
        P = mm(mm(a, Q), transpose(b))
        inv = transpose(P)
        fam.add(tuple(12*i + IDX[r] for i, l in enumerate(T) for r in [mm(mm(inv, l), P)] if r in IDX))
    orders.append((len(next(iter(fam))), len(fam)))
    stabs |= fam
check("stabilisers (order, number): %s" % orders, orders == [(1, 1), (2, 9), (3, 32), (12, 24)] and len(stabs) == 66)

VV = [12*a + b for a in V for b in V]


def comparison(S, h):
    """Pairs of index lists: g in kS and g with g h in kS, for each coset kS."""
    seen, out = set(), {}
    for g in range(144):
        if g not in seen:
            cos = tuple(sorted(times(g, s) for s in S))
            seen.update(cos)
            for x in cos:
                out[x] = cos[0]
    first, second = {}, {}
    for g in range(144):
        first.setdefault(out[g], []).append(g)
        second.setdefault(out[times(g, h)], []).append(g)
    rows = []
    for k, u in first.items():
        v = second[k]
        both = set(u) & set(v)
        u, v = [x for x in u if x not in both], [x for x in v if x not in both]
        if u or v:
            rows.append((u, v))
    return rows


SAME = [comparison((12*E + E,), h) for h in VV]
OTHER = []
for S in sorted(stabs):
    near = {times(v, s) for v in VV for s in S}
    done = set()
    for h in range(144):
        if h not in near and h not in done:
            done.update(times(h, s) for s in S)
            OTHER.append(comparison(S, h))
check("16 + 1920 comparisons", len(SAME) == 16 and len(OTHER) == 1920)

# Compile the 1936 sums into two functions of the weight list.


def compiled(tables):
    terms = []
    for rows in tables:
        parts = ["abs(%s-(%s))" % ("+".join("c[%d]" % x for x in u) or "0", "+".join("c[%d]" % x for x in v) or "0") for u, v in rows]
        terms.append("+".join(parts) or "0")
    return eval("lambda c: [" + ",".join(terms) + "]")


same_of, other_of = compiled(SAME), compiled(OTHER)


def scan(start, stop, step_bound, value):
    """Yield (N, value(N, 6N A_N, 6N B_N)); skip steps on which the sign of the value cannot change."""
    c, n = [0]*144, 0
    target = start
    while target <= stop:
        while n < target:
            a, b = ENDS[n]
            c[a] += 1
            c[b] += 2
            n += 1
        v = value(n, max(same_of(c)), min(other_of(c)))
        yield n, v
        target = n + max(1, -(-abs(v)//step_bound))


signs, evaluations, prev = [], 0, None
for n, v in scan(1, LAST, 12, lambda n, a, b: b - a):
    evaluations += 1
    s = (v > 0) - (v < 0)
    if not signs or signs[-1][1] != s:
        signs.append((n, s))
print("     %d evaluations for %d prefixes" % (evaluations, LAST))
check("sign table of B_N - A_N", signs == [
    (1, -1), (18568, 1), (18570, 0), (18571, 1), (18572, -1), (18574, 1), (18580, 0), (18581, -1), (18582, 1)])


def at(n):
    c = [0]*144
    for a, b in ENDS[:n]:
        c[a] += 1
        c[b] += 2
    return F(max(same_of(c)), 6*n), F(min(other_of(c)), 6*n)


want = {4096: (F(959, 6144), F(685, 6144)), 18568: (F(3331, 27852), F(2221, 18568)), 32768: (F(2609, 24576), F(1991, 16384))}
for n, w in want.items():
    check("N = %d: A = %s, B = %s" % (n, *w), at(n) == w)
check("gap 1/55704 at N = 18568", at(18568)[1] - at(18568)[0] == F(1, 55704))
lo, hi = F(2221, 18605), F(668, 5595)
check("ends of the common interval: A_18605 and B_18650", at(18605)[0] == lo and at(18650)[1] == hi and lo < hi)
check("A_18604 = 1111/9302 > 668/5595", at(18604)[0] == F(1111, 9302) and F(1111, 9302) > hi)
check("A_N <= 2221/18605 for N = 18605..32768",
      all(v <= 0 for _, v in scan(18605, LAST, 6 + 6*lo, lambda n, a, b: a - 6*n*lo)))
check("B_N >= 668/5595 for N = 18605..32768",
      all(v >= 0 for _, v in scan(18605, LAST, 6 + 6*hi, lambda n, a, b: b - 6*n*hi)))
finish()
