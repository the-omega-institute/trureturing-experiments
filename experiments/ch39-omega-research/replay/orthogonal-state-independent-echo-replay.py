"""Exact replay of the signed quaternion readout and guarded averaging."""

from fractions import Fraction
from itertools import combinations, product


BASIS = tuple(
    tuple(Fraction(int(row == col)) for row in range(4)) for col in range(4)
)
ONE, I, J, K = BASIS
ROOTS = tuple(
    tuple(Fraction(component, 2) for component in (1, *signs))
    for signs in product((1, -1), repeat=3)
)


def multiply(a, b):
    w, x, y, z = a
    v, p, q, r = b
    return (
        w*v-x*p-y*q-z*r,
        w*p+x*v+y*r-z*q,
        w*q-x*r+y*v+z*p,
        w*r+x*q-y*p+z*v,
    )


def conjugate(q):
    return (q[0], *(-component for component in q[1:]))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def action(a, b, x):
    return multiply(multiply(a, x), conjugate(b))


def gate(address):
    left, right = divmod(address, 8)
    return ROOTS[left], ROOTS[right]


def composed_pair(first, second):
    left, right = gate(first)
    next_left, next_right = gate(second)
    return multiply(next_left, left), multiply(next_right, right)


def symmetric_gain(left, right, x):
    forward = action(left, right, x)
    backward = action(conjugate(left), conjugate(right), x)
    return tuple((a+b)/2 for a, b in zip(forward, backward))


single_letter_choices = tuple(gate(address) for address in (0, 24, 40, 48))
assert tuple(
    tuple(dot(x[0], y[0]) for y in single_letter_choices)
    for x in single_letter_choices
) == BASIS
assert len({right for _, right in single_letter_choices}) == 1

skew_neighbors = {address: set() for address in range(64)}
for first, second in combinations(skew_neighbors, 2):
    a, b = gate(first)
    c, d = gate(second)
    if (a == c and dot(b, d) == 0) or (b == d and dot(a, c) == 0):
        skew_neighbors[first].add(second)

minimal_menus = set()
for first, neighbors in skew_neighbors.items():
    for second, third, fourth in combinations(sorted(neighbors), 3):
        if third in skew_neighbors[second] and fourth in (
            skew_neighbors[second] & skew_neighbors[third]
        ):
            minimal_menus.add((first, second, third, fourth))

expected_menus = set()
for fixed in range(8):
    for parity in range(2):
        varying = [index for index in range(8) if bin(index).count('1') % 2 == parity]
        expected_menus.add(tuple(8*index+fixed for index in varying))
        expected_menus.add(tuple(8*fixed+index for index in varying))
assert minimal_menus == expected_menus and len(minimal_menus) == 32

guarded_pairs = ((1, 62), (1, 14), (2, 37), (1, 22))
two_letter_choices = tuple(composed_pair(*pair) for pair in guarded_pairs)
assert two_letter_choices == tuple((unit, ONE) for unit in BASIS)
for (first, second), (unit, _) in zip(guarded_pairs, two_letter_choices):
    intermediate = action(*gate(first), ONE)
    endpoint = action(*gate(second), intermediate)
    assert endpoint == unit
    assert dot(ONE, intermediate) == dot(intermediate, endpoint) == Fraction(1, 2)

first_guard_count = 0
for address in range(64):
    left, right = gate(address)
    if dot(ONE, action(left, right, ONE)) == Fraction(1, 2):
        assert multiply(left, right)[0] == 0
        first_guard_count += 1
assert first_guard_count == 24

relative_pairs = {
    (multiply(conjugate(left), next_left), multiply(conjugate(right), next_right))
    for (left, right), (next_left, next_right) in product(map(gate, range(64)), repeat=2)
}

for left, right in relative_pairs:
    a, b = left[0], right[0]
    left_imag = (0, *left[1:])
    right_imag = (0, *right[1:])
    for x in BASIS:
        mixed = multiply(multiply(left_imag, x), right_imag)
        assert symmetric_gain(left, right, x) == tuple(a*b*y-z for y, z in zip(x, mixed))
    for choices in (single_letter_choices, two_letter_choices):
        transformed = tuple(
            (multiply(multiply(conjugate(c), left), c),
             multiply(multiply(conjugate(d), right), d)) for c, d in choices
        )
        for x in BASIS:
            terms = [symmetric_gain(l, r, x) for l, r in transformed]
            average = tuple(sum(values)/4 for values in zip(*terms))
            assert average == tuple(a*b*value for value in x)

for relative in (*ROOTS, (Fraction(12, 13), Fraction(5, 13), 0, 0)):
    inverse = conjugate(relative)
    for chord, direction, component in ((I, J, 3), (J, K, 1), (K, I, 2)):
        left = multiply(conjugate(chord), relative)
        tangent_skew = action(relative, relative, direction)[component]
        transpose_skew = action(inverse, inverse, direction)[component]
        assert (tangent_skew-transpose_skew)/4 == left[0]*relative[0]

print(f"PASS: {len(relative_pairs)} exact bilateral relative actions, both averaging menus.")
print(f"PASS: all {len(minimal_menus)} minimal one-letter menus.")
print("PASS: four guarded two-letter words, 24 single-letter obstructions and directed skew.")
