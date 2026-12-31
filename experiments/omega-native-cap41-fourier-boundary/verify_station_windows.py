"""Replay a common native table and the two cap-41 station-count windows."""
from fractions import Fraction as Q
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path
import json
import sys

directory = Path(__file__).resolve().parent
if not __debug__ or len(sys.argv) != 2:
    raise SystemExit("Use python3 -I -B verify_station_windows.py stationary-cap41-native.py")
kernel = Path(sys.argv[1]).resolve()
prior = directory / "verify.py"
sys.argv = [str(prior), str(kernel)]
base = run_path(str(prior))
doubled = base["doubled"]
apply = base["K"]["apply"]
bridge = json.loads((directory / "bridge-data.json").read_text())

old_launches = [(tuple(word), tuple(seed)) for seed, word in base["words"]]
bridge_launches = [(tuple(word), tuple(seed)) for word, seed in bridge["launches"]]
assert len(old_launches) == 70 and len(bridge_launches) == 28
assert sum(len(word) for word, _ in bridge_launches) == 613
launches = list(dict.fromkeys(old_launches + bridge_launches))


def canonical(word):
    # index returns the first eligible start for words with rotational symmetry.
    rotations = [word[i:] + word[:i] for i in range(len(word))]
    representative = min(rotations)
    phase = (-rotations.index(representative)) % len(word)
    assert representative[phase:] + representative[:phase] == word
    return representative, phase


tag_source = base["K"]["tags"]()
blocks = {}
rows = []
for word, seed in launches:
    assert 2 <= len(word) <= 41 and gcd(*seed) == 1
    assert all(0 <= gate < len(doubled) for gate in word)
    representative, _ = canonical(word)
    if representative in blocks:
        continue
    tags = [next(tag_source) for _ in word]
    blocks[representative] = (len(rows), tags)
    for t, gate in enumerate(representative):
        rows.append((tags[(t + 1) % len(tags)], 2 * tags[t], gate))
assert len(blocks) == 80 and len(rows) == 1759
identity = len(rows)
rows.append((1, 2, 0))

cycles = {}
tagged = {}
for word, seed in launches:
    representative, phase = canonical(word)
    offset, tags = blocks[representative]
    payload = initial = tuple(2 * v for v in seed)
    orbit = []
    row_indices = []
    for t, gate in enumerate(word):
        address = (phase + t) % len(word)
        orbit.append(payload)
        row_indices.append(offset + address)
        raw = apply(doubled[gate], payload)
        assert all(v % 2 == 0 for v in raw)
        payload = tuple(v // 2 for v in raw)
    assert payload == initial
    full = [tuple(tags[(phase + t) % len(word)] * v for v in payload)
            for t, payload in enumerate(orbit)]
    assert len(set(full)) == len(word)
    for t, state in enumerate(full):
        transition = (row_indices[t], full[(t + 1) % len(full)])
        assert tagged.setdefault(state, transition) == transition
    cycles[(word, seed)] = orbit

constant = (1, 0, 0, 0)
assert constant not in tagged
tagged[constant] = (identity, constant)
for state, (designated, successor) in tagged.items():
    images = [apply(gate, state) for gate in doubled]
    passing = []
    for index, (numerator, denominator, gate) in enumerate(rows):
        if all((numerator * v) % denominator == 0 for v in images[gate]):
            passing.append(index)
            if index == designated:
                assert tuple((numerator * v) // denominator for v in images[gate]) == successor
    assert passing == ([designated, identity] if state != constant else [identity])
print(f"Checked {len(tagged)} full tagged states against one fixed {len(rows)}-row table.")

def inverse_for(family, indices, lags):
    assert len(indices) == len(set(indices)) == lags
    assert all(0 <= i < len(family) for i in indices)
    D = [[base["deficit"](cycles[family[i]], j) for i in indices]
         for j in range(1, lags + 1)]
    return base["checked_inverse"](D)


# The inherited arithmetic replays for the 70 launches also apply to their
# normalized cycles in the combined table. Supply the small missing extension.
count, start, old_end = base["limits"][0]
new_end = Q("0.00026608")
assert count == 21 and start == Q("0.0000000099") and old_end == Q("0.00026595")
inverse = inverse_for(old_launches, base["data"]["bases"][0][-1], count)
weights = [base["pairing"](row, old_end, new_end) for row in inverse]
assert min(weight.lo for weight in weights) > Q(1, 40)
assert sum(weight.hi for weight in weights) * new_end / (41 * base["M"].lo) < Q(3, 500)
print(f"The common table matches 22 stations throughout [{start}, {new_end}].")

# Certify 23 matches up to the first span covered by the pinned 70-word proof.
lo, hi = Q("0.000675"), Q("0.00084665")
assert hi == base["extension_lo"]
bases = bridge["corner_bases"]
assert len(bases) == 4
for indices, (log_point, step_point) in zip(bases, product((lo, hi), repeat=2), strict=True):
    inverse = inverse_for(bridge_launches, indices, 22)
    weights = [base["pairing"](row, lo, hi, log_point, step_point) for row in inverse]
    assert min(weight.lo for weight in weights) > Q(1, 250)
    assert sum(weight.hi for weight in weights) * hi / (41 * base["M"].lo) < Q(1, 50)
old_hi = base["limits"][1][2]
assert old_hi == Q("0.006")
print(f"The common table matches 23 stations throughout [{lo}, {old_hi}].")

# The older proof checks positivity of this functional at all 265 nonzero
# cap-41 Fourier nodes. Extend its arithmetic sign below the older window.
normal = base["wider"]
assert len(normal) == 23
bounds = [base["pairing"](normal, new_end, hi, log_point, step_point).hi
          for log_point, step_point in product((new_end, hi), repeat=2)]
assert max(bounds) < -3000000
print(f"The inherited 23-lag functional excludes 24 stations throughout [{new_end}, {old_hi}].")
