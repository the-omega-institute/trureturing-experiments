#!/usr/bin/env python3
"""Exact C5 Lefschetz traces, Serre weights and Yukawa support."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from runpy import run_path


geometry = run_path(str(Path(__file__).with_name("ch39-metric-serre-three-charge-self-dual-bundle.py")))
determinant = geometry["determinant"]
multiply = geometry["multiply"]
bilinear = geometry["bilinear"]
pfaffian = geometry["pfaffian"]

FIVE = range(5)
AXES = range(4)
PAIRS = tuple(combinations(AXES, 2))
G = tuple(tuple(Q(int(i == j)) - Q(1, 5) for j in AXES) for i in AXES)
SHIFT = tuple(tuple(int(i == j + 1) if j < 3 else -1 for j in AXES) for i in AXES)
PENTAGRAM = (0, 1, -1, 0, 1, 0)
ORIGIN = (0, 0, 0, 0)
FIXED_GENERATOR = tuple(Q(i - 4, 5) for i in AXES)
CHARACTERS = frozenset(FIVE)


def transform(matrix, vector):
    return tuple(sum(a * b for a, b in zip(row, vector)) for row in matrix)


def cyclotomic(terms):
    """Reduce an integral sum of powers of zeta in Z[zeta]/Phi_5."""
    coefficients = [0] * 5
    for exponent, coefficient in terms:
        coefficients[exponent % 5] += coefficient
    return tuple(value - coefficients[4] for value in coefficients[:4])


def check_geometry():
    identity = tuple(tuple(int(i == j) for j in AXES) for i in AXES)
    form = [[0] * 4 for _ in AXES]
    for (i, j), value in zip(PAIRS, PENTAGRAM):
        form[i][j], form[j][i] = value, -value
    form = tuple(tuple(row) for row in form)
    transpose = tuple(zip(*SHIFT))
    assert multiply(multiply(transpose, G), SHIFT) == G
    assert multiply(multiply(transpose, form), SHIFT) == form
    assert pfaffian(PENTAGRAM) == -1

    power = identity
    for k in range(1, 6):
        power = multiply(power, SHIFT)
        difference = tuple(
            tuple(value - unit for value, unit in zip(left, right))
            for left, right in zip(power, identity)
        )
        if k < 5:
            assert determinant(difference) == 5
    assert power == identity
    image = transform(SHIFT, FIXED_GENERATOR)
    assert tuple(a - b for a, b in zip(image, FIXED_GENERATOR)) == (1, 0, 0, 0)
    holonomy = tuple(bilinear(FIXED_GENERATOR, form, row) for row in identity)
    assert holonomy == (Q(1, 5), Q(1, 5), Q(-4, 5), Q(1, 5))
    assert tuple(value % 1 for value in holonomy) == (Q(1, 5),) * 4

    signs = []
    for generator_values in product(range(2), repeat=4):
        def quadratic(vector):
            linear = sum(a * b for a, b in zip(generator_values, vector))
            polar = sum(form[i][j] * vector[i] * vector[j] for i, j in PAIRS)
            return (linear + polar) % 2

        if all(quadratic(transform(SHIFT, row)) == quadratic(row) for row in identity):
            signs.append(generator_values)
    assert signs == [(1, 1, 1, 1)]

    spin_fixed = [
        row for row in product(range(2), repeat=4)
        if all((a - b) % 2 == 0 for a, b in zip(transform(transpose, row), row))
    ]
    assert spin_fixed == [ORIGIN]

    # The positive complex eigenspaces of -G^-1 f have sin(4 pi k/5)>0.
    tangent = tuple(k for k in FIVE if 0 < (2 * k) % 5 <= 2)
    canonical = -sum(tangent) % 5
    spin = next(k for k in FIVE if 2 * k % 5 == canonical)
    assert (tangent, canonical, spin) == ((1, 3), 1, 3)
    assert {(k + spin) % 5 for k in tangent} == {1, 4}
    assert {spin, (sum(tangent) + spin) % 5} == {2, 3}
    fiber_powers = []
    for t in FIVE:
        vector = tuple(t * value for value in FIXED_GENERATOR)
        # The phase is exp(pi i * (t + f(tx, t e_1))).
        phase = Q(t + bilinear(vector, form, (t, 0, 0, 0)), 2)
        fiber_powers.append(int(5 * (phase % 1)))
        assert (phase % 1) == Q(fiber_powers[-1], 5)
    assert fiber_powers == [0, 3, 2, 2, 3]
    return tangent, canonical, spin, fiber_powers


def check_flat_orbits():
    transpose = tuple(zip(*SHIFT))

    def fixed(weights, denominator):
        image = transform(transpose, weights)
        return all((a - b) % denominator == 0 for a, b in zip(image, weights))

    invariant = {row for row in product(FIVE, repeat=4) if fixed(row, 5)}
    assert invariant == {(t,) * 4 for t in FIVE}
    for step, charge in product(range(30), (1, -4, 2, -3, 6, 0)):
        k = step * charge
        assert fixed((0, 0, k, -k), 30) == (k % 30 == 0)


def lefschetz(tangent, fiber_powers, tensor_power, character_shift):
    """Recover multiplicities with all nonidentity trace identities."""
    dimension = tensor_power ** 2
    for weights in combinations_with_replacement(FIVE, dimension):
        for k in range(1, 5):
            fixed_sum = cyclotomic(
                (k * (tensor_power * value + character_shift), 1)
                for value in fiber_powers
            )
            numerator = cyclotomic(
                (k * (weight - bits[0] * tangent[0] - bits[1] * tangent[1]),
                 (-1) ** sum(bits))
                for weight in weights
                for bits in product(range(2), repeat=2)
            )
            if fixed_sum != numerator:
                break
        else:
            yield frozenset(weights)


def check_serre(tangent, canonical, spin, fiber_powers):
    assert list(lefschetz(tangent, fiber_powers, 1, 0)) == [{2}]
    assert list(lefschetz(tangent, fiber_powers, 2, 0)) == [CHARACTERS - {2}]
    physical = {}
    for s in FIVE:
        shift = fiber_powers[s]
        squared_weights, = lefschetz(tangent, fiber_powers, 2, -2 * shift)
        dual_weights = {(-weight - canonical) % 5 for weight in squared_weights}
        extension_weight, = CHARACTERS - dual_weights
        lift = next(k for k in FIVE if (extension_weight - 2 * k) % 5 == 0)
        assert lift == (1 + shift) % 5

        section_weights = {}
        for t in FIVE:
            character_shift = lift - fiber_powers[(s + t) % 5]
            weights, = lefschetz(tangent, fiber_powers, 1, character_shift)
            section_weights[t], = weights
        for t in FIVE:
            first = section_weights[t]
            second = (-canonical - section_weights[(-t) % 5]) % 5
            assert first != second
            cohomology = CHARACTERS - {first, second}
            physical[s, t] = frozenset((k + spin) % 5 for k in cohomology)
            base = {0, 1, 4} if t in (1, 4) else {0, 2, 3}
            assert physical[s, t] == {(k - s * t) % 5 for k in base}
        for t in FIVE:
            assert {(-k) % 5 for k in physical[s, t]} == physical[s, (-t) % 5]
    return physical


def check_yukawa(physical):
    histogram = Counter()
    for s, left_twist, conjugate_twist, higgs in product(FIVE, repeat=4):
        left = physical[s, left_twist]
        all_left = physical[s, conjugate_twist]
        right = physical[s, (-conjugate_twist) % 5]
        bilinear_mask = {(a, (-b) % 5) for a in left for b in all_left if (a + b + higgs) % 5 == 0}
        hermitian_mask = {(a, b) for a in left for b in right if (a + higgs - b) % 5 == 0}
        assert bilinear_mask == hermitian_mask
        rank = len(hermitian_mask)
        assert len({a for a, _ in hermitian_mask}) == len({b for _, b in hermitian_mask}) == rank
        same_type = (left_twist in (1, 4)) == (conjugate_twist in (1, 4))
        assert (rank == 3) == (same_type and (higgs - s * (left_twist + conjugate_twist)) % 5 == 0)
        histogram[rank] += 1
    assert histogram == {1: 190, 2: 370, 3: 65}

    for s, t in product(FIVE, repeat=2):
        left = physical[s, t]
        up_right = physical[s, (4 * t) % 5]
        down_right = physical[s, (-2 * t) % 5]
        up_ranks = [len({(k + h) % 5 for k in left} & up_right) for h in FIVE]
        down_ranks = [len({(k + h) % 5 for k in left} & down_right) for h in FIVE]
        assert max(up_ranks) == 3
        assert max(down_ranks) == (2 if t else 3)
    return histogram


def main():
    tangent, canonical, spin, fiber_powers = check_geometry()
    check_flat_orbits()
    physical = check_serre(tangent, canonical, spin, fiber_powers)
    histogram = check_yukawa(physical)
    print("tangent", tangent, "canonical", canonical, "spin", spin)
    print("symmetric theta fiber weights", fiber_powers)
    print("H0(L0) weight 2, H0(L0^2) missing weight 2")
    for s in FIVE:
        print(f"s={s}: " + " ".join("".join(map(str, sorted(physical[s, t]))) for t in FIVE))
    print("625 Yukawa supports, rank ceilings", dict(sorted(histogram.items())))
    print("nontrivial invariant common hypercharge: max rank up=3, down=2")


if __name__ == "__main__":
    main()
