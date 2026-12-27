#!/usr/bin/env python3
"""Check every integer cut certificate in cut-certificates.txt.xz.

Each line holds the sorted integer weights of one type, then the label
coefficients by weight class and the pair coefficients by class pair (see
cut-certificates.md).  A line without coefficients is a type that
coordinate-limits.py or fixed-weights-58.py treats.  Standard library only; the
run takes about twenty seconds.
"""

import lzma
import re
from fractions import Fraction as F
from itertools import groupby
from math import gcd
from pathlib import Path

from layers import FIVES, FULL, PAIRS, Checks, by_classes, classes

HERE = Path(__file__).parent
ok = Checks()

# upper end of the interval: certified types, layers, largest bound, types left to the other programs
EXPECTED = {
    F(5, 44): (65, 37028, F(181, 207), 1),
    F(4, 35): (82, 45629, F(13401, 15320), 0),
    F(7, 61): (91, 49783, F(54655, 62464), 0),
    F(3, 26): (284, 157946, F(44799, 51200), 2),
    F(7, 60): (728, 393350, F(22399, 25600), 1),
    F(2, 17): (1274, 687520, F(44799, 51200), 3),
    F(9, 76): (1364, 725596, F(44799, 51200), 1),
    F(5, 42): (1969, 1050422, F(28097, 32112), 9),
    F(11, 92): (1724, 909833, F(1786, 2043), 0),
    F(3, 25): (2238, 1187893, F(445, 509), 1),
    F(19, 158): (1041, 545457, F(440, 503), 0),
    F(13, 108): (719, 385008, F(443, 507), 0),
    F(23, 191): (4, 1964, F(215, 254), 0),
    F(10, 83): (617, 324889, F(443, 507), 0),
    F(7, 58): (1765, 935451, F(114625, 131069), 2),
    F(18, 149): (168, 82349, F(27, 31), 0),
    F(15, 124): (1547, 818388, F(111, 127), 1),
}
ENDS = [F(61, 540), *EXPECTED]

# The table of weight-types.cpp: number of types and hash of the sorted type list.
TABLE = {}
for line in (HERE / "weight-types-table.inc").read_text().splitlines():
    if m := re.match(r"\s*\{(.*)\},", line):
        x = [y.strip() for y in m[1].split(",")]
        TABLE[F(int(x[2]), int(x[3]))] = (int(x[9]), int(x[11].rstrip("ULL"), 16))


def fnv(types):
    h = 14695981039346656037
    for w in sorted(types, reverse=True):
        for ch in (",".join(map(str, w)) + "\n").encode():
            h = (h ^ ch) * 1099511628211 % 2 ** 64
    return h


def check(weights, u, v):
    """Bound and number of layers, or an assertion failure."""
    total = sum(weights)
    sums = [0] * 2048
    for m in range(1, 2048):
        low = m & -m
        sums[m] = sums[m ^ low] + weights[low.bit_length() - 1]
    shores = [m for m in FIVES if 2 * sums[m] == total]
    row = [[0] * 11 for _ in range(11)]
    for (i, j), x in zip(PAIRS, v):
        row[i][j] = row[j][i] = x
    single = [a + sum(r) for a, r in zip(u, row)]
    assert shores and min(v) >= 0 and sum(u) < 0
    value = {0: 0}
    for s in shores:
        for side in (s, FULL ^ s):
            part, subsets = side, []
            while part:
                subsets.append(part)
                part = (part - 1) & side
            for m in reversed(subsets):  # increasing masks: m without its lowest label comes first
                if m in value:
                    continue
                low = m & -m
                i = low.bit_length() - 1
                rest = m ^ low
                x = value[rest] + single[i]
                r = row[i]
                while rest:
                    b = rest & -rest
                    x -= 2 * r[b.bit_length() - 1]
                    rest ^= b
                assert x >= 0, weights
                value[m] = x
    return F(sum(v), -sum(u)), len(value) - 1


entries = []
for line in lzma.decompress((HERE / "cut-certificates.txt.xz").read_bytes()).decode().splitlines():
    entries.append([tuple(map(int, field.split(","))) for field in line.split()])
for e in entries:
    w = e[0]
    assert len(w) == 11 and list(w) == sorted(w, reverse=True) and gcd(*w) == 1
ok.equal("number of types", len({e[0] for e in entries}), 15701)


def interval(e):
    m = F(e[0][0], sum(e[0]))
    assert m > ENDS[0]
    return next(end for end in ENDS if m <= end)


seen = []
for end, group in groupby(sorted(entries, key=interval), key=interval):
    group = list(group)
    types, layers, largest = 0, 0, F(0)
    for e in group:
        if len(e) == 1:
            continue
        value, count = check(e[0], *by_classes(classes(e[0]), e[1], e[2]))
        types += 1
        layers += count
        largest = max(largest, value)
    want = EXPECTED[end]
    print(f"m <= {end}: {types} certificates, {layers} layers, largest bound {largest}, "
          f"{len(group) - types} types left")
    ok.equal(f"{end} certificates", types, want[0])
    ok.equal(f"{end} layers", layers, want[1])
    ok.equal(f"{end} largest bound", largest, want[2])
    ok.true(f"{end} below 7/8", largest < F(7, 8))
    ok.equal(f"{end} other types", len(group) - types, want[3])
    ok.equal(f"{end} type list", (len(group), fnv(e[0] for e in group)), TABLE[end])
    seen.append(end)
ok.equal("intervals", seen, list(EXPECTED))

# Finer statements about single intervals
by_end = {end: list(group) for end, group in groupby(sorted(entries, key=interval), key=interval)}


def maxima(end):
    counts = {}
    for e in by_end[end]:
        m = F(e[0][0], sum(e[0]))
        counts[m] = counts.get(m, 0) + 1
    return counts


low = maxima(F(5, 42))
ok.equal("smallest maximum weight above 9/76", (min(low), low[min(low)]), (F(41, 346), 11))
ok.equal("maximum weights up to 10/83", maxima(F(10, 83)), {F(33, 274): 217, F(10, 83): 400})
ok.equal("maximum weights up to 18/149", maxima(F(18, 149)), {F(25, 207): 2, F(43, 356): 25, F(18, 149): 141})
four = []
for e in by_end[F(23, 191)]:
    w = e[0]
    shores = [m for m in FIVES if 2 * sum(w[i] for i in range(11) if m >> i & 1) == sum(w)]
    four.append((len(shores), *check(w, *by_classes(classes(w), e[1], e[2]))))
ok.equal("the four types up to 23/191", sorted(four, key=lambda x: x[2]),
         [(10, F(212, 253), 487), (10, F(421, 507), 488), (10, F(423, 506), 494), (10, F(215, 254), 495)])
ok.done()
