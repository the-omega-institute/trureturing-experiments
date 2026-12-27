#!/usr/bin/env python3
"""Exact checks for fixed-weights-58.md (standard library only)."""

import json
from fractions import Fraction as F
from itertools import combinations, permutations, product
from pathlib import Path

from layers import LABELS, Checks, certify, classes, cloud_radius, mask, members, shores_of, widths_radius

DATA = json.loads((Path(__file__).with_name("fixed-weights-58.json")).read_text())
ok = Checks()
w = DATA["weights"]
S = shores_of(w)
groups = [mask(g) for g in classes(w)]


def pattern(s):
    return tuple((s & g).bit_count() for g in groups)


PATTERNS = [(1, 2, 2, 0, 0), (1, 3, 0, 1, 0), (2, 0, 3, 0, 0), (2, 1, 1, 1, 0), (2, 2, 0, 0, 1)]
KIND = {p: [s for s in S if pattern(s) == p] for p in PATTERNS}
SYMMETRY = [sum(p, ()) for p in product(*(tuple(permutations(g)) for g in classes(w)))]


def orbit(family):
    return {frozenset(mask(p[i] for i in members(s)) for s in family) for p in SYMMETRY}


ok.equal("shores", len(S), 44)
ok.equal("shores by pattern", [len(KIND[p]) for p in PATTERNS], [18, 4, 1, 18, 3])

# All shores: a dual certificate and rational widths with the same value.
best, layers = certify(S, DATA["all"]["u"], DATA["all"]["v"])
ok.equal("optimum with all shores", (best, layers), (F(51, 58), 820))
radius, far = widths_radius(S, {m: F(x) for m, x in DATA["all"]["widths"]})
ok.equal("widths with all shores", (radius, far <= 1), (F(51, 58), True))

# A pattern with fewer shores than choices misses a choice.
missing = {}
for e in DATA["choice_missing"]:
    p = tuple(e["pattern"])
    omitted = frozenset(e["omit"])
    choices = orbit(omitted)
    value, layers = certify([s for s in S if s not in omitted], e["u"], e["v"])
    ok.equal("choice bound", value, F(e["bound"]))
    # each shore of the pattern makes exactly one of the six choices
    ok.equal("choices", (len(choices), sum(map(len, choices)), len(frozenset().union(*choices))),
             (6, len(KIND[p]), len(KIND[p])))
    missing[p] = value
ok.equal("bounds with a missing choice", missing,
         {(1, 2, 2, 0, 0): F(26555, 30798), (2, 1, 1, 1, 0): F(8563, 9802)})

# Up to three selected shores of one pattern, all shores of the others.
largest = {p: {} for p in PATTERNS}
covered = {p: set() for p in PATTERNS}
inequalities = 0
for e in DATA["selected"]:
    p = tuple(e["pattern"])
    chosen = frozenset(e["shores"])
    assert chosen <= set(KIND[p])
    value, layers = certify([s for s in S if s in chosen or pattern(s) != p], e["u"], e["v"])
    assert value == F(e["bound"])
    images = orbit(chosen)
    assert not images & covered[p]
    covered[p] |= images
    largest[p][len(chosen)] = max(largest[p].get(len(chosen), F(0)), value)
    inequalities += layers
for p in PATTERNS:
    ok.equal("subsets covered", covered[p], {frozenset(c) for k in range(4) for c in combinations(KIND[p], k)})
ok.equal("representatives", (len(DATA["selected"]), sum(map(len, covered.values())), inequalities), (68, 2001, 48017))


def least(p, excluded):
    """Fewest shores of pattern p that the certificates allow at a radius r with excluded(bound) false."""
    for k in range(len(KIND[p]) + 1):
        caps = [largest[p][k]] if k in largest[p] else []
        if p in missing and k < 6:
            caps.append(missing[p])
        if not any(excluded(c) for c in caps):
            return k
    raise AssertionError


edge = F(26555, 30798)
ok.equal("above 26555/30798", [least(p, lambda c: c <= edge) for p in PATTERNS], [6, 1, 0, 4, 1])
ok.equal("at least 7/8", [least(p, lambda c: c < F(7, 8)) for p in PATTERNS], [6, 4, 1, 6, 2])
ok.equal("at 51/58", [least(p, lambda c: c < best) for p in PATTERNS], [6, 4, 1, 6, 3])
ok.equal("two shores of the last pattern", largest[PATTERNS[4]][2], F(33113, 37816))
ok.true("order", edge < F(7, 8) < F(33113, 37816) < best)

c = DATA["cloud"]
ok.equal("cloud", cloud_radius(w, c["shores"], [[F(x) for x in p] for p in c["points"]]), (best, F(424, 957), 1))
ok.equal("cloud shores by pattern", [sum(pattern(s) == p for s in set(c["shores"])) for p in PATTERNS], [6, 4, 1, 6, 3])
ok.done()
