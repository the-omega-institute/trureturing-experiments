#!/usr/bin/env python3
"""Exact checks for fixed-weights-50.md (standard library only)."""

import json
import lzma
from fractions import Fraction as F
from itertools import combinations, permutations, product
from pathlib import Path

from layers import (LABELS, Checks, certify, classes, cloud_radius, layers_of, margins, mask, members,
                    shores_of)

DATA = json.loads(lzma.decompress((Path(__file__).with_name("fixed-weights-50.json.xz")).read_bytes()))
ok = Checks()
w = DATA["weights"]
S = shores_of(w)
LAYERS = layers_of(S)
groups = [mask(g) for g in classes(w)]
SYMMETRY = [sum(p, ()) for p in product(*(tuple(permutations(g)) for g in classes(w)))]


def pattern(s):
    return tuple((s & g).bit_count() for g in groups)


def move(s, p):
    return mask(p[i] for i in members(s))


ok.equal("shores and layers", (len(S), len(LAYERS), len(SYMMETRY)), (51, 869, 216))
FIVE = sorted(s for s in S if pattern(s) == (3, 1, 0, 0, 1))   # one for each label of weight 5
FOUR = sorted(s for s in S if pattern(s) == (3, 0, 1, 1, 0))   # one for each label of weight 4
BLOCK = [sorted(s for s in S if s & 7 in (1 << i, 7 ^ 1 << i)) for i in range(3)]
ok.equal("two triples and three blocks", ([len(x) for x in (FIVE, FOUR, *BLOCK)], len({*FIVE, *FOUR, *sum(BLOCK, [])})),
         ([3, 3, 15, 15, 15], 51))

# ---------------------------------------------------------------------------
# Covering all choices of n shores by the shore sets that a certificate allows.
bit = {s: 1 << k for k, s in enumerate(S)}
ACTION = [[(bit[s], bit[move(s, p)]) for s in S] for p in SYMMETRY]
SIDES = {s: layers_of([s]) for s in S}


def allowed_sets(duals, radius):
    """Images under relabelling of the shores on which a certificate holds."""
    safe = set()
    for z in duals:
        u, v = z[:11], z[11:]
        assert len(v) == 55 and all(isinstance(x, int) for x in z) and min(v) >= 0 and sum(u) < 0
        assert F(sum(v), -sum(u)) <= radius
        value = margins(u, v, LAYERS)
        good = sum(bit[s] for s in S if all(value[m] >= 0 for m in SIDES[s]))
        safe.update(sum(b for a, b in p if a & good) for p in ACTION)
    return safe


# A family of subsets of a block is an integer whose bit x tells whether the subset with mask x belongs to it.
HAS = [sum(1 << x for x in range(1 << 15) if x >> i & 1) for i in range(15)]
SIZE = [sum(1 << mask15 for mask15 in range(1 << 15) if mask15.bit_count() == k) for k in range(16)]


def down_closure(family):
    for i in range(15):
        family |= (family & HAS[i]) >> (1 << i)
    return family


def elements(family):
    while family:
        low = family & -family
        yield low.bit_length() - 1
        family ^= low


def projector(block):
    """Map from sets of shores (51-bit) to subsets of the block (15-bit)."""
    row = [bit[s] for s in block]
    cache = {}

    def project(x):
        x &= whole
        if x not in cache:
            cache[x] = sum(1 << k for k, b in enumerate(row) if x & b)
        return cache[x]

    whole = sum(row)
    lift = lambda sub: sum(b for k, b in enumerate(row) if sub >> k & 1)
    return whole, project, lift


SIDE = [projector(b) for b in BLOCK]


def cover(safe, n):
    """Check that every n-element set of shores lies in an allowed set.

    Relabelling the weights 5 and 4 fixes which shores of the two triples are
    chosen once their numbers are fixed; relabelling the weights 6 permutes the
    blocks, so the block sizes may be taken nondecreasing.
    """
    (all0, pr0, up0), (all1, pr1, up1), (all2, pr2, up2) = SIDE
    first = second = 0
    for g, f in product(range(4), repeat=2):
        base = sum(bit[s] for s in FIVE[:g] + FOUR[:f])
        pool = [h for h in safe if h & base == base]
        rest = n - g - f
        done0 = down_closure(union(pr0(h) for h in pool if h & (all1 | all2) == all1 | all2))
        for a in range(rest // 3 + 1):
            for x in elements(SIZE[a] & ~done0):
                first += 1
                pick = up0(x)
                sub = [h for h in pool if h & pick == pick]
                done1 = down_closure(union(pr1(h) for h in sub if h & all2 == all2))
                for b in range(a, (rest - a) // 2 + 1):
                    if b > 15 or rest - a - b > 15:
                        continue
                    for y in elements(SIZE[b] & ~done1):
                        second += 1
                        pick1 = up1(y)
                        done2 = down_closure(union(pr2(h) for h in sub if h & pick1 == pick1))
                        assert not SIZE[rest - a - b] & ~done2
    return first, second


def union(subsets):
    family = 0
    for x in set(subsets):
        family |= 1 << x
    return family


expected = {10: (1235, 216103), 25: (204, 36457), 28: (303, 54997), 29: (198, 34389)}
upper = {}
for b in DATA["budgets"]:
    n, radius = b["coordinates"], F(b["bound"])
    safe = allowed_sets(b["duals"], radius)
    ok.equal(f"{n} coordinates: certificates and allowed sets", (len(b["duals"]), len(safe)), expected[n])
    print(f"{n} coordinates: R <= {radius}, cases {cover(safe, n)}", flush=True)
    ok.count += 1
    upper[n] = radius
ok.equal("upper bounds", upper, {10: F(587, 680), 25: F(481, 550), 28: F(2887, 3300), 29: F(3631, 4150)})

# ---------------------------------------------------------------------------
# Point clouds: lower bounds in 10, 24, 26, 29 and 30 coordinates.
clouds = {}
for c in DATA["clouds"]:
    n = len(c["shores"])
    assert len(set(c["shores"])) == n
    clouds[n] = cloud_radius(w, c["shores"], [[F(x) for x in p] for p in c["points"]])
ok.equal("clouds", clouds, {
    10: (F(5677, 7002), F(1316, 3501), 1),
    24: (F(481, 550), F(8, 11), 1),
    26: (F(2887, 3300), F(8, 11), 1),
    29: (F(3631, 4150), F(123, 166), 1),
    30: (F(7, 8), F(19, 24), 1),
})
ok.equal("differences", (F(7, 8) - F(3631, 4150), F(2887, 3300) - F(481, 550)), (F(1, 16600), F(1, 3300)))
z = DATA["ten_shore_dual"]
ok.equal("optimum on the shores of the ten-coordinate cloud",
         certify(DATA["clouds"][0]["shores"], z["u"], z["v"]), (F(5677, 7002), 485))

# ---------------------------------------------------------------------------
# Thirty coordinates for 7/8: the argument by blocks.
T = DATA["thirty"]
ALL = frozenset(S)
duals = inequalities = 0


def strict(shores, z):
    """A certificate below 7/8 on the given shores."""
    global duals, inequalities
    value, layers = certify(shores, z["u"], z["v"])
    assert value == F(z["cap"]) < F(7, 8)
    duals += 1
    inequalities += layers


def images(family, perms):
    return {frozenset(move(s, p) for s in family) for p in perms}


clauses = set()
for z in T["omissions"]:
    omitted = frozenset(s for s in S if pattern(s) == tuple(z["pattern"]) and s & z["mask"] == z["mark"])
    assert omitted
    strict(ALL - omitted, z)
    clauses |= images(omitted, SYMMETRY)
forced = frozenset().union(*(c for c in clauses if len(c) == 1))
ok.equal("sets to hit and forced shores", (len(T["omissions"]), len(clauses), forced), (9, 45, frozenset(FIVE + FOUR)))


def hits(shores):
    return all(shores & c for c in clauses)


FIXED = [p for p in SYMMETRY if p[:3] == (0, 1, 2)]  # relabellings that keep every block


def to_block(family, i):
    p = list(LABELS)
    p[0], p[i] = p[i], p[0]
    return frozenset(move(s, p) for s in family)


blocks = [frozenset(b) for b in BLOCK]
ok.true("blocks are relabellings of the first", all(to_block(blocks[0], i) == blocks[i] for i in (1, 2)))
survivors, orbits = {}, {}
for n in (6, 7, 8):
    legal = {frozenset(c) for c in combinations(BLOCK[0], n) if hits(ALL - blocks[0] | frozenset(c))}
    covered, left, kept = set(), set(), 0
    for z in T["slices"][str(n)]:
        part = frozenset(z["selected"])
        orbit = images(part, FIXED)
        assert not orbit & covered
        covered |= orbit
        if z.get("keep"):
            left |= orbit
            kept += 1
        else:
            strict(ALL - blocks[0] | part, z)
    ok.equal(f"{n} shores in a block", covered, legal)
    survivors[n], orbits[n] = left, (len(T["slices"][str(n)]), kept)
ok.equal("orbits and survivors", orbits, {6: (17, 0), 7: (57, 1), 8: (102, 14)})
anchor = frozenset(T["anchor"])
ok.equal("one orbit of seven shores", images(anchor, FIXED), survivors[7])
stable = [p for p in FIXED if images(anchor, [p]) == {anchor}]

# 29 = 6 + 23 and at least seven per block leave the sizes (7,7,9) and (7,8,8).
ok.equal("block sizes", [(a, b, 23 - a - b) for a in range(7, 16) for b in range(a, 16) if 23 - a - b >= b],
         [(7, 7, 9), (7, 8, 8)])
seen, needed, tally = set(), {}, {7: [0, 0], 8: [0, 0]}
for z in T["pairs"]:
    part = frozenset(z["b"])
    orbit = images(part, stable)
    assert not orbit & seen
    seen |= orbit
    tally[len(part)][0] += 1
    if z.get("keep"):
        tally[len(part)][1] += 1
        two = forced | anchor | to_block(part, 1)
        needed[part] = {c for c in survivors[8] if hits(two | to_block(c, 2))}
    else:
        strict(forced | anchor | to_block(part, 1) | blocks[2], z)
ok.equal("second block", (seen == survivors[7] | survivors[8], tally), (True, {7: [10, 0], 8: [209, 9]}))
done = {part: set() for part in needed}
for z in T["triples"]:
    b, c = frozenset(z["b"]), frozenset(z["c"])
    orbit = images(c, [p for p in stable if images(b, [p]) == {b}])
    assert not orbit & done[b]
    done[b] |= orbit
    strict(forced | anchor | to_block(b, 1) | to_block(c, 2), z)
ok.equal("third block", (done == needed, len(T["triples"])), (True, 832))
ok.equal("strict certificates and inequalities", (duals, inequalities), (1212, 917903))
ok.done()
