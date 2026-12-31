"""Replay a common cap-41 law for the signed lift and all Hopf axes."""
from fractions import Fraction as Q
from hashlib import sha256
from math import gcd, isqrt
from pathlib import Path
from runpy import run_path
import json
import sys

if not __debug__ or len(sys.argv) != 2:
    raise SystemExit("Use python3 -I -B verify_joint_match.py stationary-cap41-native.py")

kernel = Path(sys.argv[1]).resolve()
assert sha256(kernel.read_bytes()).hexdigest() == (
    "e3f810b14612eeb84230829b1c68556088527193056ecb90bb387b559722d74c"
)
K = run_path(str(kernel))
I, exp, log, apply, multiply = (K[name] for name in ("I", "exp", "log", "apply", "multiply"))
cap = K["P"]
assert cap == 41
data = json.loads(Path(__file__).with_name("hopf24-masks.json").read_text())
center, radius = Q(data["span"]), Q(data["radius"])
lo, hi = center - radius, center + radius
assert (center, radius) == (Q(3, 50), Q(1, 10**9))
spacing = I(lo, hi) / cap
masks = [tuple(item) for item in data["masks"]]
assert len(masks) == len(set(masks)) == 23
assert all(2 <= p <= cap and 0 < mask < (1 << p) - 1 for p, mask in masks)
words = [[(mask >> j) & 1 for j in range(p)] for p, mask in masks]
lags = range(1, 24)

def dot(a, b):
    return sum(x*y for x,y in zip(a, b, strict=True))

def conjugate(q):
    return (q[0], *(-n for n in q[1:]))

axes = ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))
pure = tuple(tuple(2 * n for n in axis) for axis in axes)
scalar = (2, 0, 0, 0)
tetrahedron = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
pairs = [(pure[a], pure[b], Q(1, 5)) for a,b in ((0, 1), (1, 2), (2, 0))]
pairs.extend((scalar, (-1, *signs), Q(1, 10)) for signs in tetrahedron)
assert sum(weight for _, _, weight in pairs) == 1

doubled = tuple(tuple(tuple(int(2 * v) for v in row) for row in matrix)
                for matrix in K["LETTERS"])
assert len(doubled) == 65
chosen_payloads = {q for left, right, _ in pairs for q in (left, right)}
for q in chosen_payloads:
    assert dot(q, q) == 4
    for gate in doubled:
        image = apply(gate, q)
        assert dot(image, image) == 16 and gcd(*image) in (1, 2, 4)

def rotation(q, axis):
    return multiply(multiply(q, axis), conjugate(q))

assert sum(weight * Q(dot(left, right), 4) for left,right,weight in pairs) == Q(-1, 5)
for row, a in enumerate(axes):
    for col, b in enumerate(axes):
        for flip in (False, True):
            value = sum(weight * Q(dot(rotation(right if flip else left, a),
                                       rotation(left if flip else right, b)), 16)
                        for left,right,weight in pairs)
            assert value == Q(-int(row == col), 5)

tag_source = K["tags"]()
all_tags = set()
all_states = set()
for left, right, _ in pairs:
    endpoints = (left, right)
    transitions = {(a, b): next(index for index, gate in enumerate(doubled)
                                if apply(gate, endpoints[a]) == tuple(2 * n for n in endpoints[b]))
                   for a in (0, 1) for b in (0, 1)}
    for word in words:
        tags = [next(tag_source) for _ in word]
        for j, (bit, tag) in enumerate(zip(word, tags, strict=True)):
            k = (j + 1) % len(word)
            next_bit, next_tag = word[k], tags[k]
            assert tag > 2 and not any(tag % d == 0 for d in range(2, isqrt(tag) + 1))
            assert tag not in all_tags and tag != next_tag
            all_tags.add(tag)
            state = tuple(tag * n for n in endpoints[bit])
            assert state not in all_states
            all_states.add(state)
            image = apply(doubled[transitions[bit, next_bit]], state)
            assert tuple(Q(next_tag * n, 2 * tag) for n in image) == tuple(
                next_tag * n for n in endpoints[next_bit])

# Every wrong row has an odd denominator prime absent from the two
# numerator tags and from the gcd of the doubled-gate payload.
count = len(all_states)
assert count == len(all_tags) == 7 * sum(map(len, words))
assert doubled[0] == tuple(tuple(2 * int(i == j) for j in range(4)) for i in range(4))
assert all(gcd(*apply(gate, (1, 0, 0, 0))) in (1, 2) for gate in doubled)
assert (1, 0, 0, 0) not in all_states

matrix = [[Q(6, 5) * Q(sum(value != word[(i + lag) % len(word)]
                           for i, value in enumerate(word)), len(word))
           for word in words] for lag in lags]
inverse = K["inverse"](matrix)
for i, row in enumerate(matrix):
    for j, column in enumerate(zip(*inverse)):
        assert sum(a * b for a, b in zip(row, column, strict=True)) == int(i == j)

terms = []
for lag in lags:
    t = lag * spacing
    assert 0 < t.lo and t.hi < Q(1, 20)
    q = exp(-t)
    ep, em = exp(t / 2), exp(-t / 2)
    trivial = 1 - (1 + 1 / q) * log(1 + q) / 2 + (1 / q - 1) * log(1 - q) / 2
    terms.append((2 - ep * (1 - t) - em * trivial, em - 1, 1 - ep))
log_two_pi = log(2 * K["PI"])
weights = []
for row in inverse:
    core, log_weight, gamma_weight = (
        sum((a * b for a, b in zip(row, column, strict=True)), I(0))
        for column in zip(*terms)
    )
    weights.append((core + log_two_pi * log_weight - K["LN2"] * sum(row)
                    + K["GAMMA"] * gamma_weight) / spacing)

minimum = min(weight.lo for weight in weights)
mass = (sum(weights, I(0)) * spacing / K["M"]).hi
print(f"{count} exact tagged states plus the constant, {count + 1} ordered rows.")
print(f"Minimum scaled weight > {float(minimum):.9f}; total mass < {float(mass):.9f}.")
assert minimum > Q(1, 200) and mass < Q(3, 4)
print(f"One stationary law matches the signed lift and all Hopf axes on [{lo}, {hi}].")
