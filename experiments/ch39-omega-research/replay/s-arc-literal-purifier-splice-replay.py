"""Verify the actual S-arc stations for transported cube trigrams."""

from itertools import permutations, product

from sympy import Matrix, Rational, simplify, solve, sqrt, symbols


u = symbols("u", real=True)
signs = (-1, 1)
possible = set()
for first, second, third, target in product(signs, repeat=4):
    affine = (2*first-third-target)*u + third-target
    polynomial = affine**2 - 4*u*(1-u)
    for value in solve(polynomial, u):
        if not value.is_real or not 0 <= value <= 1:
            continue
        residual = affine.subs(u, value) + 2*second*sqrt(value*(1-value))
        if simplify(residual) == 0:
            possible.add(value)
assert possible == {0, Rational(1, 5), Rational(1, 2), 1}

vertices = [Matrix(entries) for entries in product(signs, repeat=3)]
rotations = []
for order, flips in product(permutations(range(3)), product(signs, repeat=3)):
    rotation = Matrix(3, 3, lambda i, j: flips[i] if j == order[i] else 0)
    if rotation.det() == 1:
        rotations.append(rotation)
assert len(rotations) == 24
for target in (-1, 1):
    pairs = [(left, right) for left, right in product(vertices, repeat=2)
             if left.dot(right) == target]
    assert len(pairs) == 24
    first = pairs[0]
    images = {(tuple(rotation*first[0]), tuple(rotation*first[1])) for rotation in rotations}
    assert images == {(tuple(left), tuple(right)) for left, right in pairs}
print("PASS. One moving literal trigram has only four candidate S-arc station values.")
print("PASS. A transported nonparallel cube pair forces a proper signed permutation.")
