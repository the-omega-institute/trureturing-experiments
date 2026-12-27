#!/usr/bin/env python3
"""Exact checks for coordinate-limits.md (standard library only)."""

import json
from fractions import Fraction as F
from itertools import combinations, permutations
from pathlib import Path

from layers import (LABELS, Checks, by_classes, certify, classes, cloud_radius,
                    layers_of, mask, members, shores_of, widths_radius)

DATA = json.loads((Path(__file__).with_name("coordinate-limits.json")).read_text())
ok = Checks()
SYLVESTER = F(7, 8)


def coefficients(weights, entry):
    if "class_u" in entry:
        return by_classes(entry.get("groups") or classes(weights), entry["class_u"], entry["class_v"])
    return entry["u"], entry["v"]


def bound(name, weights, shores, entry, layers, below=None):
    """Check a certificate on the given shores against its stated bound."""
    value, count = certify(shores, *coefficients(weights, entry))
    ok.equal(name + " bound", value, F(entry["bound"]))
    ok.equal(name + " layers", count, layers)
    if below is not None:
        ok.true(name + " comparison", value < below)
    return value


def attained(name, weights, shores, entry):
    """Check rational widths that attain the certified bound on these shores."""
    if "orbits" in entry:
        groups = [mask(g) for g in classes(weights)]
        layers = layers_of(shores)
        widths = {}
        for counts, total in entry["orbits"]:
            orbit = [m for m in layers if [(m & g).bit_count() for g in groups] == counts]
            for m in orbit:
                widths[m] = F(total) / len(orbit)
    else:
        widths = {m: F(w) for m, w in entry["widths"]}
    radius, far = widths_radius(shores, widths)
    ok.equal(name + " widths", radius, F(entry["bound"]))
    ok.true(name + " distances", far <= 1)


def counts(weights):
    groups = [mask(g) for g in classes(weights)]
    return lambda s: tuple((s & g).bit_count() for g in groups)


def orbit(weights, family):
    """Images of a set of shores under permutations of equal-weight labels."""
    images = {tuple(LABELS)}
    for g in classes(weights):
        images = {tuple(q[p[i]] for i in LABELS) for p in images
                  for q in ({**{i: i for i in LABELS}, **dict(zip(g, r))} for r in permutations(g))}
    return {frozenset(mask(p[i] for i in members(s)) for s in family) for p in images}


# --- (5^4,4^5,2^2)/44 -------------------------------------------------------
d = DATA["44"]
w = d["weights"]
S = shores_of(w)
kind = counts(w)
ok.equal("44 shore patterns", sorted((kind(s) for s in S)), sorted([(2, 3, 0)] * 60 + [(4, 0, 1)] * 2))
bound("44 all shores", w, S, d["all"], 866)
attained("44 all shores", w, S, d["all"])
ok.true("44 all shores exceed 7/8", F(d["all"]["bound"]) > SYLVESTER)
for e in d["missing_pairs"]:
    bad = [mask(p) for p in e["missing"]]
    middle = mask(range(4, 9))
    kept = [s for s in S if not (kind(s) == (2, 3, 0) and middle & ~s in bad)]
    ok.equal("44 kept shores", len(kept), 50)
    bound("44 missing pairs", w, kept, e, 784, SYLVESTER)

# --- (6^4,5^3,4^2,3,2)/52 ---------------------------------------------------
d = DATA["52"]
w = d["weights"]
bound("52 all shores", w, shores_of(w), d["all"], 866)
attained("52 all shores", w, shores_of(w), d["all"])

# --- (3^5,2^5,1)/26 ---------------------------------------------------------
d = DATA["26"]
w = d["weights"]
S = shores_of(w)
kind = counts(w)
ok.equal("26 shore patterns", {kind(s) for s in S}, {(4, 0, 1), (3, 2, 0)})
bound("26 all shores", w, S, d["all"], 1047)
attained("26 all shores", w, S, d["all"])
kept = [s for s in S if kind(s) == (3, 2, 0) or s & 3 != 3]
bound("26 light shores omit one of two", w, kept, d["light_omits_first_two"], 1020)
expected = {"352/403": 975, "179/208": 923, "7/8": 939}
for e in d["missing_pairs"]:
    bad = [mask(p) for p in e["missing"]]
    kept = [s for s in S if kind(s) == (4, 0, 1) or s & mask(range(5, 10)) not in bad]
    bound("26 missing pairs", w, kept, e, expected[e["bound"]])
# Any three of the ten pairs contain two disjoint pairs, or form a triangle or a star.
for three in combinations(list(combinations(range(5), 2)), 3):
    disjoint = any(not set(a) & set(b) for a, b in combinations(three, 2))
    ground = set().union(*three)
    star = bool(set(three[0]) & set(three[1]) & set(three[2]))
    assert disjoint + (len(ground) == 3) + star == 1
ok.count += 1

# --- (7^4,6^2,5^2,4,3^2)/60 -------------------------------------------------
d = DATA["60"]
w = d["weights"]
S = shores_of(w)
kind = counts(w)
ok.equal("60 shores", len(S), 42)
bound("60 all shores", w, S, d["all"], 821)
attained("60 all shores", w, S, d["all"])
grid = [s for s in S if kind(s) == (3, 0, 1, 1, 0)]
ok.equal("60 grid shores", len(grid), 8)
for a, b in combinations(range(4), 2):  # a four-cycle of K_{4,2}
    cell = {(i, j): mask([k for k in range(4) if k != i] + [6 + j, 8]) for i in (a, b) for j in (0, 1)}
    assert set(cell.values()) <= set(grid)
    assert all((cell[a, 0] >> i & 1) + (cell[b, 1] >> i & 1) == (cell[a, 1] >> i & 1) + (cell[b, 0] >> i & 1)
               for i in LABELS)
ok.count += 1
first = mask([0, 1, 2, 6, 8])
ok.equal("60 omitted shore orbit", orbit(w, [first]), {frozenset([s]) for s in grid})
bound("60 one shore omitted", w, [s for s in S if s != first], d["omit_one"], 813, SYLVESTER)

# --- (24,23,22,21,20,19,18,16,15,14,12)/204 ---------------------------------
d = DATA["204"]
w = d["weights"]
S = shores_of(w)
ok.equal("204 shores", len(S), 12)
mass = [F(x, 30) for x in (0, 2, 5, 1, 6, 0, 5, 4, 0, 3, 4)]


def separated(s, centre, m):
    side = s >> centre & 1
    return sum(m[j] for j in LABELS if s >> j & 1 != side)


ok.equal("204 mass", sum(mass), 1)
ok.equal("204 separated mass", min(separated(s, 0, mass) for s in S), F(3, 5))
worst = []
for i, q in enumerate(d["centre_duals"]):  # shore weights bounding every mass distribution
    assert min(q) >= 0
    worst.append(max(F(sum(x for x, s in zip(q, S) if (s >> i & 1) != (s >> j & 1)), sum(q))
                     for j in LABELS if j != i))
ok.equal("204 best centre", (max(worst), worst.index(max(worst))), (F(3, 5), 0))

# --- (4^4,3^4,2^3)/34 -------------------------------------------------------
d = DATA["34a"]
w = d["weights"]
S = shores_of(w)
kind = counts(w)
ok.equal("34a patterns", [sum(kind(s) == p for s in S) for p in ((2, 3, 0), (3, 1, 1))], [24, 48])
ok.equal("34a shores", len(S), 72)
kept = [s for s in S if not (kind(s) == (2, 3, 0) and s & 15 == 3)]
bound("34a heavy pair missing", w, kept, d["pair_missing"], 899, SYLVESTER)
kept = [s for s in S if not s >> 8 & 1 or not s & 1]
ok.equal("34a kept shores", len(kept), 60)
bound("34a light label in one shore", w, kept, d["light_in_one"], 884, SYLVESTER)

# --- (4^4,3^5,2,1)/34 -------------------------------------------------------
d = DATA["34b"]
w = d["weights"]
S = shores_of(w)
kind = counts(w)
ok.equal("34b patterns", {kind(s) for s in S}, {(2, 3, 0, 0), (3, 1, 1, 0), (4, 0, 0, 1)})
kept = [s for s in S if not (kind(s) == (2, 3, 0, 0) and s & mask([4, 5]) == 0)]
ok.equal("34b kept shores", len(kept), 75)
bound("34b pair never omitted", w, kept, d["pair_never_omitted"], 951, SYLVESTER)

# --- (22,...,13,11)/186 -----------------------------------------------------
d = DATA["186"]
w = d["weights"]
S = shores_of(w)
ok.equal("186 shores", len(S), 12)
ok.equal("186 omitted shores", sorted(e["omit"] for e in d["stars"]), [k for k in range(1, 13) if k != 8])
least = []
for e in d["stars"]:
    assert min(e["mass"]) >= 0 and e["mass"][e["center"]] == 0
    m = [F(x, sum(e["mass"])) for x in e["mass"]]
    least.append(min(separated(s, e["center"], m) for k, s in enumerate(S, 1) if k != e["omit"]))
ok.equal("186 least separation", min(least), F(26, 45))
ok.true("186 radius", 1 / (2 * min(least)) == F(45, 52) < SYLVESTER)

# --- nine types with 9/76 < m <= 5/42 ---------------------------------------
sizes = 0
values = {}
for e in DATA["5/42"]:
    w = e["weights"]
    S = shores_of(w)
    value, count = certify(S, e["u"], e["v"])
    sizes += count
    values[tuple(w)] = value
    ok.equal("nine types bound", value, F(e["bound"]))
    attained("nine types", w, S, e)
ok.equal("nine types layers", sizes, 5762)
ok.equal("nine types below 7/8", sum(v < SYLVESTER for v in values.values()), 6)
ok.equal("nine types at 7/8", sum(v == SYLVESTER for v in values.values()), 1)
ok.equal("nine types above 7/8", sorted(v for v in values.values() if v > SYLVESTER), [F(3085, 3507), F(37, 42)])

# --- the two types at 5/42 --------------------------------------------------
null = {5: 1, 4: -2, 3: 2, 2: -1}
for key, pair_group, number, layers in (("42a", 0, 9, 870), ("42b", 1, 6, 893)):
    d = DATA[key]
    w = d["weights"]
    S = shores_of(w)
    kind = counts(w)
    groups = classes(w)
    ok.equal(key + " patterns", {kind(s) for s in S} - {(1, 4, 0, 0)}, {(2, 2, 1, 0), (3, 1, 0, 1), (3, 0, 2, 0)})
    ok.equal(key + " patterns with a lightest label", {kind(s) for s in S if kind(s)[3]}, {(3, 1, 0, 1)})
    mixed = [s for s in S if kind(s) == (2, 2, 1, 0)]
    choices = [frozenset(s for s in mixed if s & mask(p) == mask(p) and s >> l & 1)
               for p in combinations(groups[pair_group], 2) for l in groups[2]]
    ok.equal(key + " choices", (len(choices), len(set().union(*choices))), (number, len(mixed)))
    last = mask(groups[pair_group][:2] + groups[2][:1])
    omitted = frozenset(s for s in mixed if s & last == last)
    ok.equal(key + " choices equivalent", orbit(w, omitted), set(choices))
    bound(key + " choice missing", w, [s for s in S if s not in omitted], d["mixed_missing"], layers, SYLVESTER)
    ok.equal(key + " null vector on the all-ones row", sum(null[x] for x in w), 0)
    ok.true(key + " null vector", all(sum(null[w[i]] for i in members(s)) == 0
                                      for s in S if kind(s) in {(2, 2, 1, 0), (3, 1, 0, 1)}))
d = DATA["42b"]
w = d["weights"]
S = shores_of(w)
only = mask([0, 1, 2, 4, 9])
kept = [s for s in S if not s >> 9 & 1 or s == only]
ok.equal("42b shores with a lightest label", orbit(w, [only]), {frozenset([s]) for s in S if counts(w)(s)[3]})
bound("42b lightest label in one shore", w, kept, d["single_shore"], 855, SYLVESTER)

# --- (6^3,5^3,4^3,3,2)/50 ---------------------------------------------------
d = DATA["50"]
w = d["weights"]
S = shores_of(w)
kind = counts(w)
ok.equal("50 shores", len(S), 51)
bound("50 all shores", w, S, d["all"], 869)
attained("50 all shores", w, S, d["all"])
expected = {(2, 1, 2, 0, 0): (9, 3, 852, F(283, 325)), (3, 1, 0, 0, 1): (3, 1, 859, F(971, 1120))}
needed = 0
for e in d["restricted"]:
    number, size, layers, cap = expected[tuple(e["pattern"])]
    of_kind = [s for s in S if kind(s) == tuple(e["pattern"])]
    omitted = frozenset(s for s in of_kind if s & e["mask"] == e["mark"])
    images = orbit(w, omitted)
    ok.equal("50 choices", (len(images), len(omitted), len(set().union(*images))), (number, size, len(of_kind)))
    ok.equal("50 value", bound("50 choice missing", w, [s for s in S if s not in omitted], e, layers, SYLVESTER), cap)
    needed += number
ok.equal("50 coordinates covering all choices", needed, 12)

# --- (21,21,20,19,18,16,14,13,12,11,9)/174 and (29,29,...,10)/240 -----------
d = DATA["174"]
w = d["weights"]
ok.equal("174 shores", len(shores_of(w)), 17)
bound("174 all shores", w, shores_of(w), d["all"], 608, SYLVESTER)
attained("174 all shores", w, shores_of(w), d["all"])
d = DATA["240"]
w = d["weights"]
ok.equal("240 shores", len(shores_of(w)), 11)
value = bound("240 all shores", w, shores_of(w), d["all"], 495, SYLVESTER)
c = d["cloud"]
ok.equal("240 cloud", cloud_radius(w, c["shores"], [[F(x) for x in p] for p in c["points"]]), (value, F(127, 256), 1))
ok.equal("240 cloud coordinates", len(set(c["shores"])), 10)
ok.done()
