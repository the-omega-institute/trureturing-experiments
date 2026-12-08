"""Classify optimal references by their exact jointly admitted addresses."""

from collections import Counter, defaultdict
from functools import cache
from itertools import permutations, product
from math import prod
from pathlib import Path
from runpy import run_path

import sympy as sp


source = run_path(str(Path(__file__).with_name("native-quotient-two-parameter-optimum-replay.py")))
labels = list(product(range(4), repeat=2))[1:]
index = {label: i for i, label in enumerate(labels)}
identity, score = (1, 0, 0, 0), (0, 1, 0, 0)
zero = (0, 0, 0, 0)


def scale(scalar, form):
    return tuple(scalar * coefficient for coefficient in form)


def add(*forms):
    return tuple(map(sum, zip(*forms)))


m, b, k = (source[name] for name in ("score", "coupling", "radical"))
a = 2 * m * k / 3
basis = (sp.eye(2), *source["pauli"])
coefficients = tuple(
    source["reduce_radical"]((source["matrix"] * sp.kronecker_product(basis[i], basis[j])).trace() / 4)
    for i, j in labels
)
base = []
monomials = (sp.Integer(1), m, b, m*k)
for coefficient in coefficients:
    polynomial = sp.Poly(coefficient, m, b, k)
    form = tuple(polynomial.coeff_monomial(term) for term in monomials)
    assert coefficient == sum(value * term for value, term in zip(form, monomials))
    form = (*form[:3], form[3] * 3 / 2)
    assert all(value.is_Integer for value in form)
    base.append(tuple(map(int, form)))
base = tuple(base)


@cache
def bounds(form):
    expression = sum(c * t for c, t in zip(form, (1, m, b, a)))
    return source["interval"](expression)


def sign(form):
    if form == zero:
        return 0
    lower, upper = bounds(form)
    assert lower > 0 or upper < 0, form
    return 1 if lower > 0 else -1


trigrams = tuple(product((-1, 1), repeat=3))
rotations = []
for order in permutations(range(3)):
    parity = (-1)**sum(order[i] > order[j] for i in range(3) for j in range(i+1, 3))
    for flips in trigrams:
        if prod(flips) == parity:
            rotations.append(((0, *(i+1 for i in order)), (1, *flips)))
assert len(rotations) == 24
right_rotations = [
    (order, tuple(sign * (-1)**((i == 2) + (order[i] == 2)) for i, sign in enumerate(flips)))
    for order, flips in rotations
]


def spin_flip(state):
    return tuple(scale(-1 if 0 in label else 1, form) for label, form in zip(labels, state))


images = set()
for (left, ls), (right, rs), exchange in product(rotations, right_rotations, (False, True)):
    image = []
    for i, j in labels:
        p, q = left[i], right[j]
        form = base[index[(q, p) if exchange else (p, q)]]
        conjugation = (-1)**((p == 2) + (q == 2)) if exchange else 1
        image.append(scale(ls[i] * rs[j] * conjugation, form))
    images.update((tuple(image), spin_flip(image)))


def quadratures(left, right, state):
    right = (right[0], -right[1], right[2])
    real = add(identity, *(scale(left[i-1] * right[j-1], state[index[i, j]])
                           for i, j in labels if i and j))
    imaginary = add(*(scale(right[j-1] if j else -left[i-1], state[index[i, j]])
                      for i, j in labels if not i or not j))
    return real, imaginary


def passes_guard(left, right, state):
    real, imaginary = quadratures(left, right, state)
    return sign(add(real, scale(-2, identity))) == 0 and sign(imaginary) == 0


def clears_half_unit(left, right, state):
    real, imaginary = quadratures(left, right, state)
    assert imaginary[:3] == (0, 0, 0)
    skew = scale(2 * imaginary[3], score)
    return any(sign(add(scale(s, real), scale(-4, score))) >= 0 for s in (-1, 1)) or any(
        sign(add(scale(s, real), scale(t, skew), scale(-8, score))) >= 0
        for s, t in product((-1, 1), repeat=2)
    )


half_units = [(l, r) for l, r in product(trigrams, repeat=2) if prod(l) != prod(r)]
guard_letters = [
    (prod(p for p, s in zip((2, 3, 5, 7, 11, 13), l+r) if s == 1), l, r)
    for l, r in half_units if sum(x != y for x, y in zip(l, r)) == 1
]
assert len(guard_letters) == 24 and len(half_units) == 32


def multiply(left, right):
    w, x, y, z = left
    a, b, c, d = right
    values = (w*a-x*b-y*c-z*d, w*b+x*a+y*d-z*c, w*c-x*d+y*a+z*b, w*d+x*c-y*b+z*a)
    assert all(value % 2 == 0 for value in values)
    return tuple(value // 2 for value in values)


def projective(unit):
    return min(unit, tuple(-value for value in unit))


def signed(pair):
    return min(pair, tuple(tuple(-value for value in unit) for unit in pair))


def inverse(unit):
    return (unit[0], *(-value for value in unit[1:]))


def conjugate(prefix, move):
    return tuple(multiply(multiply(p, q), inverse(p)) for p, q in zip(prefix, move))


def registered_action(pair, state):
    left, right = pair
    return multiply(multiply(left, state), inverse(right))


def relative_moves(addresses):
    return [((1, *l), (1, *r)) for n, l, r in guard_letters if n in addresses]


@cache
def generates_catalogue(addresses):
    letters = relative_moves(addresses)
    identity_pair = ((-2, 0, 0, 0),) * 2
    seen = {identity_pair}
    frontier = [identity_pair]
    for pair in frontier:
        for move in letters:
            target = tuple(projective(multiply(p, q)) for p, q in zip(pair, move))
            if target not in seen:
                frontier.append(target)
                seen.add(target)
    return len(seen) == 48


admitted = defaultdict(set)
for image in images:
    addresses = tuple(sorted(
        n for n, l, r in guard_letters
        if passes_guard(l, r, image)
    ))
    if not generates_catalogue(addresses):
        continue
    for (i, j), moment in zip(labels, image):
        if 0 in (i, j):
            assert moment[:3] == zero[:3] and abs(moment[3]) in (1, 3)
        else:
            assert any(sign(add(scale(s, moment), scale(-1, score))) >= 0 for s in (-1, 1))
    assert all(clears_half_unit(l, r, image) for l, r in half_units)
    admitted[addresses].add(image)

coordinate_forms = set(form for state in images for form in state)
for first, second in product(coordinate_forms, repeat=2):
    assert (sign(add(first, scale(-1, second))) == 0) == (first == second)
assert len(images) == 1152
assert len(admitted) == 120
iy = signed(((2, 0, 0, 0), (0, 0, -2, 0)))
probe_depths = []
guard_separation = []
unit = (2, 0, 0, 0)
axes = [tuple(2 * int(i == j) for i in range(4)) for j in range(1, 4)]
local_words = [(unit, axis) for axis in axes] + [(axis, unit) for axis in axes]
analyzer_axes = Counter()
for addresses, states in admitted.items():
    assert len(addresses) == 6 and len(states) == 2
    state = next(iter(states))
    assert states == {state, spin_flip(state)}
    assert state[index[0, 2]][3] in (-3, -1, 1, 3)
    blank = signed(((2, 0, 0, 0),) * 2)
    layer = {blank}
    targets = (iy, signed(((2, 0, 0, 0), (0, 0, 2, 0))))
    first_depth = None
    for depth in range(1, 4):
        layer = {
            signed(tuple(multiply(p, q) for p, q in zip(pair, move)))
            for pair, move in product(layer, relative_moves(addresses))
        }
        if first_depth is None and any(target in layer for target in targets):
            first_depth = depth
    assert blank in layer and all(target in layer for target in targets)
    assert first_depth in (2, 3)
    probe_depths.append(first_depth)
    moves = set(relative_moves(addresses))
    viable = []
    for axis_index, word in enumerate(local_words):
        if signed(word) not in layer:
            continue
        common = moves & {conjugate(word, move) for move in moves}
        if common:
            viable.append((axis_index, word, common))
    assert len(viable) == 1
    axis, word, common = viable[0]
    analyzer_axes[axis] += 1
    assert len(common) == 4
    endpoint = registered_action(word, unit)
    for gate in common:
        first = registered_action(gate, unit)
        second = registered_action(gate, endpoint)
        assert all(abs(value) == 1 for value in (*first, *second))
        assert sorted(a*b for a, b in zip(first, second)) == [-1, -1, 1, 1]
    for n, l, r in guard_letters:
        if n in addresses:
            continue
        real, imaginary = quadratures(l, r, state)
        quadrature_bounds = [bounds(add(real, scale(-2, identity))), bounds(imaginary)]
        guard_separation.append(max(max(lo, -hi) for lo, hi in quadrature_bounds) / 4)

assert probe_depths.count(2) == 40 and probe_depths.count(3) == 80
assert min(guard_separation) > 1 / sp.Integer(100)
assert analyzer_axes == Counter({axis: 20 for axis in range(6)})

address_sets = sorted(admitted)
word_address = prod((2, 3, 5, 7, 11, 13))
for addresses in address_sets:
    assert set(addresses) == {word_address // address for address in addresses}
test_addresses = sorted(address for address, _, _ in guard_letters if address < word_address // address)
assert len(test_addresses) == 12
test_masks = [
    sum(1 << i for i, addresses in enumerate(address_sets) if address in addresses)
    for address in test_addresses
]


@cache
def minimum_worst_tests(candidates):
    if candidates.bit_count() <= 1:
        return 0
    passing = [candidates & test for test in test_masks]
    return 1 + min(
        max(minimum_worst_tests(part), minimum_worst_tests(candidates ^ part))
        for part in passing if part and part != candidates
    )


assert minimum_worst_tests((1 << len(address_sets)) - 1) == 10
print("PASS. There are 120 exact six-address sets, each identifying an optimal spin-flip pair.")
print("Exactly ten binary guard tests are necessary in the worst case to identify the address set.")
print(f"The signed IY probe is reachable in at most {max(probe_depths)} legs.")
print("At length three both probe signs and the stationary identity are available for every address set.")
print("One signed IY quadrature resolves each pair with a uniform margin at least 2*m/sqrt(3).")
print("For each set, exactly one local Pauli axis admits a common fourth guard step and unbiased coordinate erasure.")
