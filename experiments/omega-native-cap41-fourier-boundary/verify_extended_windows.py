"""Check two proposed extensions using one union of the stationary launch families."""
import json
import sys
from fractions import Fraction as Q
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path

if not __debug__ or len(sys.argv) != 2:
    raise SystemExit("Use python3 -I -B verify_extended_windows.py stationary-cap41-native.py")
directory = Path(__file__).resolve().parent
prior = directory / "verify_station_windows.py"
kernel = Path(sys.argv[1]).resolve()
sys.argv = [str(prior), str(kernel)]
station = run_path(str(prior))
base = station["base"]
groups = json.loads((directory / "extension-data.json").read_text())


def launch(pair):
    word, seed = pair
    return tuple(word), tuple(seed)


original = station["launches"]
families = [list(map(launch, group["launches"])) for group in groups]
extension = [key for family in families for key in family]
assert [len(family) for family in families] == [26, 22]
launches = list(dict.fromkeys(original + extension))
address_source = base["K"]["tags"]()
blocks, rows, cycles, transitions = {}, [], {}, {}
letters, apply = station["doubled"], station["apply"]
for word, seed in launches:
    assert 2 <= len(word) <= base["cap"] and len(seed) == 4 and gcd(*seed) == 1
    assert all(0 <= gate < len(letters) for gate in word)
    representative, phase = station["canonical"](word)
    if representative not in blocks:
        tags = [next(address_source) for _ in representative]
        blocks[representative] = len(rows), tags
        for i, gate in enumerate(representative):
            rows.append((tags[(i + 1) % len(tags)], 2 * tags[i], gate))
    offset, tags = blocks[representative]
    current = start = tuple(2 * value for value in seed)
    orbit, full, indices = [], [], []
    for i, gate in enumerate(word):
        address = (phase + i) % len(word)
        orbit.append(current)
        full.append(tuple(tags[address] * value for value in current))
        indices.append(offset + address)
        mapped = apply(letters[gate], current)
        assert all(value % 2 == 0 for value in mapped)
        current = tuple(value // 2 for value in mapped)
    assert current == start and len(set(full)) == len(word)
    if (word, seed) in station["cycles"]:
        assert orbit == station["cycles"][word, seed]
    cycles[word, seed] = orbit
    for i, state in enumerate(full):
        transition = indices[i], full[(i + 1) % len(full)]
        assert transitions.setdefault(state, transition) == transition

constant = (1, 0, 0, 0)
hold = len(rows)
assert constant not in transitions
transitions[constant] = hold, constant
rows.append((1, 2, 0))
for state, (designated, successor) in transitions.items():
    images = [apply(letter, state) for letter in letters]
    passing = []
    for i, (numerator, denominator, gate) in enumerate(rows):
        if all(numerator * value % denominator == 0 for value in images[gate]):
            passing.append(i)
            if i == designated:
                mapped = tuple(numerator * value // denominator for value in images[gate])
                assert mapped == successor
    assert passing == ([designated, hold] if state != constant else [hold])

assert (len(rows), len(blocks), len(transitions)) == (1929, 85, 2125)
print(f"One {len(rows)}-row table: {len(blocks)} blocks, {len(transitions)} full tagged states.")
spans = [tuple(map(Q, group["span"])) for group in groups]
assert spans == [(Q("0.000660"), Q("0.000675")), (Q("0.006"), Q("0.00620"))]
for group, family, (lo, hi) in zip(groups, families, spans, strict=True):
    minimum_weights, upper_masses, wider_signs = [], [], []
    for basis, (log_point, step_point) in zip(group["corner_bases"], product((lo, hi), repeat=2), strict=True):
        assert all(0 <= index < len(family) for index in basis)
        keys = [family[index] for index in basis]
        assert len(set(keys)) == len(keys) == 22
        matrix = [[base["deficit"](cycles[key], lag) for key in keys] for lag in range(1, 23)]
        inverse = base["checked_inverse"](matrix)
        weights = [base["pairing"](row, lo, hi, log_point, step_point) for row in inverse]
        minimum_weights.append(min(weight.lo for weight in weights))
        upper_masses.append(sum(weight.hi for weight in weights) * hi / (41 * base["M"].lo))
        wider_signs.append(base["pairing"](base["wider"], lo, hi, log_point, step_point).hi)
    assert min(minimum_weights) > Q(1, 1000)
    assert max(upper_masses) < Q(1, 10) and max(wider_signs) < -1900
    print(f"On [{lo}, {hi}] the first excluded count is 24.")
    print(f"Bounds for display: weight > {float(min(minimum_weights)):.6g}, "
          f"mass < {float(max(upper_masses)):.6g}, separator < {float(max(wider_signs)):.6g}.")

# The original all-period separator is already nonnegative on every native
# stationary law. Enclose its unique target-pairing zero locally.
data = json.loads((directory / "separator-data.json").read_text())
normal = [Q(value, data["denominator"]) for value in data["lag_coefficients"]]
lower = Q("0.000266087888")
upper = Q("0.000266088144")
ramp = -sum(j * c for j, c in enumerate(normal, 1))
error = Q(2, 41) * sum(j*j*abs(c) for j, c in enumerate(normal, 1))
assert ramp > 0 and ramp/(2*upper) > error
assert base["exact_pairings"]([normal], lower)[0].hi < 0
assert base["exact_pairings"]([normal], upper)[0].lo > 0

# The finite inequalities have positive slack relative to the first lag.
cosine, interval = base["cosine"], base["I"]
nodes = 0
for period in range(2, 42):
    key = str(period)
    residual = Q(data["two_step_residual"].get(key, 0), data["denominator"])
    strides = [(int(s), Q(c, data["denominator"]))
               for s, c in data["stride_accelerations"].get(key, {}).items()]
    assert residual >= 0 and all(1 <= s <= period//2 and c > 0 for s,c in strides)
    for h in range(1, period//2 + 1):
        q = Q(h, period)
        first_lag = 1 - cosine(q)
        slack = sum((coefficient*(1-cosine(j*q))
                     for j, coefficient in enumerate(normal, 1)), interval(0))
        if residual:
            slack -= residual * base["two_step_residual"](q)
        for stride, coefficient in strides:
            energy = 2 - 2*cosine(stride*q)
            slack -= coefficient * energy * (energy - Q(1, 9))
        assert (slack - Q(1, 10**15)*first_lag).lo > 0
        nodes += 1
assert nodes == 420
assert (base["log"](interval(41/upper))/2 - base["cusp"] - 2*upper/41).lo > 0
print("All-period slack excludes the separator zero itself and a neighborhood on its right.")

# Verify that the very same old basis still matches the first 21 deficits
# through the new strict lower bound, using the phase-preserved cycles.
old_count, old_start, _ = base["limits"][0]
old_end = station["new_end"]
assert old_count == 21 and old_start == Q("9.9e-9") and old_end == Q("0.00026608")
indices = base["data"]["bases"][0][-1]
matrix = [[base["deficit"](cycles[station["old_launches"][index]], lag)
           for index in indices] for lag in range(1, 22)]
assert len(indices) == len(set(indices)) == 21
inverse = base["checked_inverse"](matrix)
weights = [base["pairing"](row, old_end, lower) for row in inverse]
assert min(weight.lo for weight in weights) > Q(1, 40)
assert sum(weight.hi for weight in weights)*lower/(41*base["M"].lo) < Q(3, 500)
print(f"The all-period separator has one zero in ({lower}, {upper}).")
print(f"The first excluded count is 23 on [{old_start}, {lower}].")
