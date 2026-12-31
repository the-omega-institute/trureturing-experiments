"""Exact cap-41 dual certificate for the frozen 23-station target."""
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import prod
from pathlib import Path
from runpy import run_path
import json
import sys

root = Path(__file__).resolve().parent
if not __debug__ or len(sys.argv) != 2:
    raise SystemExit("Use python3 -I -B verify_separator.py stationary-cap41-native.py")
kernel = Path(sys.argv[1]).resolve()
prior = root / "verify.py"
sys.argv = [str(prior), str(kernel)]
base = run_path(str(prior))
alphabet = base["doubled"]
identity = alphabet[0]


def compose(left, right):
    entries = tuple(tuple(sum(left[i][k] * right[k][j] for k in range(4))
                          for j in range(4)) for i in range(4))
    assert all(value % 2 == 0 for row in entries for value in row)
    return tuple(tuple(value // 2 for value in row) for row in entries)


def difference(left, right):
    return tuple(tuple(a - b for a, b in zip(first, second))
                 for first, second in zip(left, right))


def gram(matrix):
    cols = tuple(zip(*matrix))
    return tuple(tuple(sum(a * b for a, b in zip(left, right)) for right in cols)
                 for left in cols)


group = {identity}
frontier = [identity]
while frontier:
    state = frontier.pop()
    for letter in alphabet:
        successor = compose(letter, state)
        if successor not in group:
            group.add(successor)
            frontier.append(successor)
assert len(group) == 288
remaining = set(group)
representatives = []
while remaining:
    representative = min(remaining)
    representatives.append(representative)
    orbit = {compose(compose(h, representative), tuple(zip(*h))) for h in group}
    assert orbit <= group
    remaining -= orbit
assert len(representatives) == 25

subsets = [s for size in range(1, 5) for s in combinations(range(4), size)]
terms = {s: [(p, (-1) ** sum(a > b for a, b in combinations(p, 2)))
             for p in permutations(s)] for s in subsets}
for g in representatives:
    first = difference(g, identity)
    first_gram = gram(first)
    for h in group:
        second = difference(compose(h, g), g)
        second_gram = gram(second)
        acceleration = gram(difference(second, first))
        test = [[18 * acceleration[i][j] - first_gram[i][j] - second_gram[i][j]
                 for j in range(4)] for i in range(4)]
        for subset in subsets:
            assert sum(sign * prod(test[i][j] for i, j in zip(subset, p))
                       for p, sign in terms[subset]) >= 0
print(f"Checked {len(representatives) * len(group) * len(subsets)} exact group-pair principal minors.")

data = json.loads((root / "separator-data.json").read_text())
denominator = data["denominator"]
normal = [Q(n, denominator) for n in data["lag_coefficients"]]
assert len(normal) == 22 and base["cap"] == 41
cosine = base["cosine"]
interval = base["I"]
nodes = 0
for period in range(2, 42):
    residual = Q(data["two_step_residual"].get(str(period), 0), denominator)
    strides = [(int(s), Q(n, denominator))
               for s, n in data["stride_accelerations"].get(str(period), {}).items()]
    assert residual >= 0 and all(1 <= s <= period // 2 and c > 0 for s, c in strides)
    for frequency in range(1, period // 2 + 1):
        q = Q(frequency, period)
        test = sum((c * (1 - cosine(j * q)) for j, c in enumerate(normal, 1)), interval(0))
        if residual:
            test -= residual * base["two_step_residual"](q)
        for stride, weight in strides:
            difference_energy = 2 - 2 * cosine(stride * q)
            test -= weight * difference_energy * (difference_energy - Q(1, 9))
        assert test.lo >= 0, (period, frequency)
        nodes += 1
assert nodes == 420
print(f"Checked {nodes} exact period-frequency inequalities.")

# The derivative form in the prior proof is uniform below the right endpoint.
upper = Q("0.00026608")
ramp = -sum(j * coefficient for j, coefficient in enumerate(normal, 1))
error = Q(2, 41) * sum(j * j * abs(coefficient) for j, coefficient in enumerate(normal, 1))
assert ramp > 0 and ramp / (2 * upper) > error
value = base["exact_pairings"]([normal], upper)[0]
assert value.hi < -Q(8, 1000000)
print(f"Full native stationary closure excluded for every 0 < T <= {upper}.")
