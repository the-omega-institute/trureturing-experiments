"""Recompute the finite arithmetic in the ordinary-spin anomaly proof."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import json


def power_sum(forms, degree):
    """Coefficient map for the sum of powers of integer linear forms."""
    coefficients = Counter()
    for form in forms:
        for indices in product(range(len(form)), repeat=degree):
            coefficient = 1
            for index in indices:
                coefficient *= form[index]
            coefficients[tuple(sorted(indices))] += coefficient
    return {term: value for term, value in coefficients.items() if value}


def gf2_image(rows, columns):
    """Enumerate the image of a small binary matrix from its row vectors."""
    return {
        tuple(sum(a * b for a, b in zip(row, vector)) % 2 for row in rows)
        for vector in product((0, 1), repeat=columns)
    }


def certificate():
    parent_kernel = [
        (source, target, shell)
        for source, target, shell in product(range(5), range(10), range(3))
        if (-Fraction(source, 5) + Fraction(shell, 3)).denominator == 1
        and (Fraction(target, 10) + Fraction(shell, 3)).denominator == 1
    ]
    scalar_kernel = [
        (source, target)
        for source, target in product(range(5), range(10))
        if (Fraction(target, 10) - Fraction(2 * source, 5)).denominator == 1
    ]
    locked_kernel = sorted(
        (color, weak, circle)
        for color, weak, circle in product(range(3), range(2), range(6))
        if Fraction(color - circle, 3).denominator == 1
        and Fraction(weak + circle, 2).denominator == 1
    )
    assert parent_kernel == [(0, 0, 0)]
    assert scalar_kernel == [(source, 4 * source % 10) for source in range(5)]
    assert locked_kernel == sorted((circle % 3, circle % 2, circle) for circle in range(6))

    # The fifth Cartan coordinate is minus the sum of the four independent ones.
    defining = [tuple(int(i == j) for j in range(4)) for i in range(4)]
    defining.append((-1, -1, -1, -1))
    wedge = [tuple(a + b for a, b in zip(x, y)) for x, y in combinations(defining, 2)]
    defining_cubic = power_sum(defining, 3)
    assert defining_cubic and power_sum(wedge, 3) == defining_cubic
    assert power_sum(wedge, 2) == {
        term: 3 * value for term, value in power_sum(defining, 2).items()
    }

    # The connected incoming d2 for SU(5) x SU(10) in the two c2/c3 bases.
    assert len(gf2_image(((1, 0), (0, 1)), 2)) == 4
    # Enlarged incoming d2: input dual to (c3(source), c1^3, c1*c2, c3(target)).
    # The outgoing functional on (c2(source), c2(target), c1^2) is (0, 0, 1).
    enlarged_image = gf2_image(((1, 0, 0, 0), (0, 0, 1, 1), (0, 0, 0, 0)), 4)
    outgoing_kernel = {vector for vector in product((0, 1), repeat=3) if vector[2] == 0}
    assert enlarged_image == outgoing_kernel

    # Rows give dimension, shell charges, and quadratic indices for both factors.
    fields = (
        (5, (1, 1, 1), (1, 0)),
        (10, (1, 1, 1), (0, 1)),
        (10, (0, 1, -1), (3, 0)),
        (10, (0, 1, -1), (0, 1)),
    )
    linear = sum(dim * sum(charges) for dim, charges, _ in fields)
    cubic = sum(dim * sum(charge**3 for charge in charges) for dim, charges, _ in fields)
    mixed = tuple(
        sum(sum(charges) * indices[factor] for _, charges, indices in fields)
        for factor in range(2)
    )
    assert (linear, cubic, mixed) == (45, 45, (3, 3))
    pure_lens_turns = -Fraction(linear, 9)
    assert pure_lens_turns.denominator == 1 and cubic % 9 == linear % 3 == 0
    assert all(value % 3 == 0 for value in mixed)
    local_coefficients = [
        (heavy - light, light - heavy) for light, heavy in ((3, 3), (9, 3), (3, 0))
    ]
    assert local_coefficients == [(0, 0), (-6, 6), (-3, 3)]

    for source, target, offset in ((2, 0, 1), (1, 1, 0), (0, 0, 0)):
        for a in (0, 1, -1):
            b = -a - offset
            assert ((source - a) + (-target - b)) % 3 == 0

    square_charge_difference = sum(charge**2 for charge in fields[1][1])
    square_charge_difference -= sum(charge**2 for charge in fields[3][1])
    plumbing_entry = Fraction(-2, (-2) * (-2) - 1)
    determinant_lens_turns = square_charge_difference * plumbing_entry / 2
    determinant_instanton_sum = sum(fields[1][1]) + sum(fields[3][1])
    assert determinant_lens_turns == Fraction(-1, 3)
    assert determinant_instanton_sum == 3

    # The 25 indices are the output of the separately pinned spectral certificate.
    fiber_indices = (
        (0, 1, 1, 1, 1),
        (1, 1, 1, 1, 2),
        (0, 0, 0, 0, 0),
        (1, 0, 1, 0, 0),
        (1, 1, 0, 1, 1),
    )
    magnetic_index = sum(map(sum, fiber_indices))
    assert magnetic_index == 16
    line_indices = (0, magnetic_index, magnetic_index)
    link_exponents = (0, 1, -1, 1, -1)
    rough_weights = [
        -line_indices[-a % 3]
        + sum(line_indices[(a + b) % 3] for j, b in enumerate(link_exponents) if i != j)
        for i, a in enumerate(link_exponents)
    ]
    rough_character_weight = 3 * (rough_weights[0] - rough_weights[1])
    assert rough_weights == [64, 16, 16, 16, 16] and rough_character_weight == 144

    return {
        "parent_center_kernel": parent_kernel,
        "locking_scalar_center_kernel": scalar_kernel,
        "covering_kernel": locked_kernel,
        "trace_identity_nonzero_monomials": {
            "cubic": len(defining_cubic),
            "quadratic": len(power_sum(defining, 2)),
        },
        "connected_ahss": {
            "incoming_image_orders": [4, len(enlarged_image)],
            "enlarged_outgoing_kernel_order": len(outgoing_kernel),
        },
        "local_cubic_coefficients": local_coefficients,
        "shell_linear_sum": linear,
        "shell_cubic_sum": cubic,
        "pure_lens_turns_mod_one": str(pure_lens_turns % 1),
        "shell_mixed_instanton_sums": mixed,
        "determinant_instanton_sum": determinant_instanton_sum,
        "determinant_lens_turns": str(determinant_lens_turns),
        "rough_index": magnetic_index,
        "rough_weights_per_family": rough_weights,
        "rough_character_weight_three_families": rough_character_weight,
    }


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2, sort_keys=True))
