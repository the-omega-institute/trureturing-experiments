"""Check the folded cap-1293 single-cylinder enlargement from five pinned inputs."""

import ast
from collections import Counter
from fractions import Fraction
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import combinations_with_replacement, product
import json
from math import factorial, prod
from pathlib import Path
import sys

Q = Fraction
INPUTS = {
    "chapter": "219455afa723123716c4fd50205c6d0f17244848628b3bbdf83352ffcae2848d",
    "checker": "796a81334d1985fd105ebc17a0105e5997d2dcf970b5c7cfc57d2022b04f28e7",
    "r137_dispatch": "a3583257eb6d8cdbaf2956b8bf665d2b2d54facb8fae6a07e168f939029c2494",
    "r217_capture": "b923aa39125fc97cceeb3d6609d42b4a6137e18babdc2ef79bd144a9d897aaa4",
    "r3297_grid": "d2a1fbacd8c5a947c1ca1eccac89cb685f09769f20f3e07cefa85e6ba20edfce",
}

if not __debug__ or len(sys.argv) != 6:
    raise SystemExit("With assertions enabled, pass chapter checker dispatch support packed-grid.")

blobs = {key: Path(path).read_bytes() for key, path in zip(INPUTS, sys.argv[1:], strict=True)}
assert {key: sha256(blob).hexdigest() for key, blob in blobs.items()} == INPUTS

source = blobs["checker"]
assignments = {
    node.targets[0].id: node.value
    for node in ast.parse(source).body
    if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name)
}
den = ast.literal_eval(assignments["den"])
null = ast.literal_eval(assignments["nulls"])
attained = ast.literal_eval(assignments["signal_attained"])
outer = attained + ast.literal_eval(assignments["signal_outer"].right)
charge = Q(*(ast.literal_eval(term) for term in assignments["a"].args))
alpha, beta = Q(387867, 10**6), Q(632699, 10**6)
assert b"Fraction(387867, 10**6), Fraction(632699, 10**6)" in source
assert INPUTS["r137_dispatch"].encode() in source
w = alpha + beta
p_star = alpha / w
symbols = range(9)
u, v = (7, 2), (8, 3)
free = {(5, 1), u, v}
late = {(j, k) for j in range(5, 9) for k in symbols}
controlled = late - free
n1, n5, signal = [tuple(Q(term, den) for term in row) for row in (null[1], null[5], attained[0])]
weighted_null = [alpha * a + beta * b for a, b in zip(n1, n5, strict=True)]
cap = Q(1, 100)
budget = (1 + w) * (cap - charge) / (1 - charge)

leaves, dispatch = {}, {}
for line in blobs["r137_dispatch"].splitlines():
    tag, *fields = line.split()
    if tag in (b"leaf", b"dispatch"):
        index, *fields = map(int, fields)
        table = leaves if tag == b"leaf" else dispatch
        assert index not in table
        table[index] = fields
assert set(dispatch) == set(symbols) and all(len(row) == 9 for row in dispatch.values())
assert [dispatch[j][k] for j, k in sorted(free)] == [7638, 7827, 7818]
assert len(controlled) == 33
bounds = {(j, k): leaves[dispatch[j][k]] for j in symbols for k in symbols}
eps = Q(1, 6_000_000)

# Check the native rows against the independently packed grid and landed checker.
rows = {h: [] for h in (1291, 1292)}
for line in blobs["r217_capture"].splitlines(keepends=True):
    fields = line.split()
    if len(fields) == 3 and fields[0] in (b"1291", b"1292"):
        rows[int(fields[0])].append(line)
row_hashes = {h: sha256(b"".join(lines)).hexdigest() for h, lines in rows.items()}
assert row_hashes[1292].encode() in source
cells = {}
for h, lines in rows.items():
    parsed = [tuple(map(int, line.split())) for line in lines]
    assert [index for _, index, _ in parsed] == list(range(-16000, 16001))
    cells[h] = {index: cell for _, index, cell in parsed}
packed = decompress(blobs["r3297_grid"])
stride = 32001 * 6
assert len(packed) == 8 * stride
assert tuple(cells[1291].values()) == tuple(
    int.from_bytes(packed[pos:pos + 6], "big") for pos in range(7 * stride, 8 * stride, 6)
)


@cache
def slope(index):
    return Q(1023, 1000) * Q(1001, 1000)**index


@cache
def support(horizon, target):
    if target == 0:
        return Q(0)
    lo, hi = -16000, 16000
    assert slope(lo) <= target < slope(hi)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if slope(mid) <= target:
            lo = mid
        else:
            hi = mid
    low, high = cells[horizon][lo], cells[horizon][hi]
    numerator = low + (target - slope(lo)) * (high - low) / (slope(hi) - slope(lo))
    return Q(numerator.numerator // numerator.denominator, 2**48 - 1)


def masses(j, k, weight):
    return (weighted_null[j] * (weight * n1[k] + (1 - weight) * n5[k]),
            signal[j] * signal[k])


def child_score(j, k, weight, released):
    n, f = masses(j, k, weight)
    directed = f * support(1291, n / f)
    if (j, k) in released:
        return directed
    al, _, bl, _ = bounds[j, k]
    floors = n * (Q(al, 10**24) - eps) + f * (Q(bl, 10**24) - eps)
    return max(floors, directed)


def fold(j, weight, released, omit):
    return sum(child_score(j, k, weight, released) for k in symbols if (j, k) not in omit)


first = [s * support(1292, n / s) for n, s in zip(weighted_null, signal, strict=True)]
anchors = {u, v}
nu, fu = masses(*u, 1)
nv, fv = masses(*v, 1)
assert nu == 0 and nv == w * (fu + fv)
pooled = (fu + fv) * support(1291, w)
assert support(1291, w) * (2**48 - 1) == 5673319286607


def best_parent(j, released):
    return max(first[j], *(fold(j, p, released, anchors) for p in (0, p_star, 1)))


def excess(released):
    outside = sum(first[:5]) + best_parent(5, released) + best_parent(6, released)
    outside += fold(7, 1, released, anchors) + fold(8, 1, released, anchors)
    return outside + pooled - budget


maxima = [tuple(Q(max(row[k] for row in bank), den) for k in symbols) for bank in (null, outer)]
c = w * fu


def losses(word):
    return tuple(coef * prod(columns[k] for k in word) for coef, columns in zip((c, fu), maxima))


def charged_floor(margin):
    return cap + (1 - charge) * margin


def classify(terms, delta):
    return ("neither", "signal_only", "null_only", "both")[
        2 * (terms[0] < delta) + (terms[1] < delta)
    ]


def census(depth, delta):
    counts, good = Counter(), []
    for word in combinations_with_replacement(symbols, depth):
        terms = losses(word)
        category = classify(terms, delta)
        orders = factorial(depth) // prod(factorial(n) for n in Counter(word).values())
        counts[category] += orders
        if category != "neither":
            good.append((delta - min(terms), word))
    assert sum(counts.values()) == 9**depth
    margin, weakest_word = min(good)
    return dict(counts=counts, weakest_word=weakest_word, margin=margin,
                charged_miss_floor=charged_floor(margin))


delta = excess(free)
five, six = census(5, delta), census(6, delta)
six_bound = fu * max(maxima[1])**6
assert delta - six_bound == six["margin"] > 0
# The five-record antecedent is classified on all ordered words to identify
# exactly the six-record containers that lie outside its certified words.
refinements = Counter()
first_new = None
for word in product(symbols, repeat=5):
    terms = losses(word)
    if classify(terms, delta) == "neither":
        for k in symbols:
            extended = tuple(term * column[k] for term, column in zip(terms, maxima))
            refinements[classify(extended, delta)] += 1
            if first_new is None:
                first_new = word + (k,)
assert refinements == {"both": 9 * five["counts"]["neither"]}

release_excesses = {prefix: excess(free | {prefix}) for prefix in sorted(controlled)}
release_all_six = [prefix for prefix, value in release_excesses.items() if value > six_bound]
release_worst = min(release_excesses[prefix] for prefix in release_all_six)

# A separate fixed-row five-record result with one new release and an equality.
second_pair = {(5, 1), (7, 0)}
all_omitted = anchors | second_pair
shared_masses = [masses(5, 1, 0), masses(7, 0, 1)]
shared_n, shared_f = map(sum, zip(*shared_masses, strict=True))
shared_release = free | second_pair
shared_delta = (sum(first[:5]) + best_parent(6, shared_release)
                + sum(fold(j, p, shared_release, all_omitted) for j, p in ((5, 0), (7, 1), (8, 1)))
                + shared_f * support(1291, shared_n / shared_f) + pooled - budget)
shared_five = census(5, shared_delta)
shared_signal_loss = fu * max(maxima[1])**5
assert shared_delta - shared_signal_loss == shared_five["margin"] > 0


def witness(word, rejects=()):
    # Column products at the changed leaves, then a row maximum at each dispatch layer.
    def worst(bank, values):
        return max(sum(Q(x, den) * y for x, y in zip(row, values, strict=True)) for row in bank)

    p_null, p_signal = (prod(column[k] for k in word) for column in maxima)
    assert p_null < Q(bounds[u][0], 10**24)
    upper = {prefix: Q(leaf[1], 10**24) for prefix, leaf in bounds.items()}
    upper[u], upper[v] = p_null, Q(0)
    for prefix in rejects:
        upper[prefix] = Q(0)
    violated_size_floors = [
        prefix for prefix in rejects if prefix in controlled and Q(bounds[prefix][0], 10**24) > eps
    ]
    score = worst(null, [worst(null, [upper[j, k] for k in symbols]) for j in symbols])
    charged_size = charge + (1 - charge) * score
    assert charged_size < cap
    return dict(word=word, null_cylinder_upper=p_null, signal_cylinder_upper=p_signal,
                charged_size_upper=charged_size, violated_old_size_floors=violated_size_floors)


result = {
    "input_sha256": INPUTS,
    "capture_row_sha256": row_hashes,
    "delta": delta,
    "coefficients": [c, fu],
    "five_record": five,
    "six_record": six,
    "six_record_signal_loss_ceiling": six_bound,
    "new_children_by_class": refinements,
    "enlarged_container_count": 9**5 - five["counts"]["neither"] + sum(refinements.values()),
    "enlarged_uniform_charged_miss_floor": min(five["charged_miss_floor"], six["charged_miss_floor"]),
    "strict_enlargement_witness": witness(first_new),
    "extra_release": {
        "excesses": [(prefix, value) for prefix, value in release_excesses.items()],
        "all_six_record_releases": release_all_six,
        "uniform_charged_miss_floor": charged_floor(release_worst - six_bound),
        "release_6_1_five_record": census(5, release_excesses[6, 1]),
        "release_6_1_six_record_witness": witness(first_new, ((6, 1),)),
    },
    "shared_dispatch": {
        "pair": sorted(second_pair),
        "extra_release": [7, 0],
        "excess": shared_delta,
        "five_record_signal_loss_ceiling": shared_signal_loss,
        "five_record": shared_five,
        "witness": witness(first_new[:5], tuple(sorted(second_pair))),
    },
}
print(json.dumps(result, default=str, indent=2, sort_keys=True, allow_nan=False))
