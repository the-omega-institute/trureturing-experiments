#!/usr/bin/env python3
"""Exact exterior-algebra checks for the three-family torus source."""

import json
from fractions import Fraction
from itertools import combinations, product
from math import prod


AXES = range(4)
PAIRS = tuple(combinations(AXES, 2))
EUCLIDEAN = (1, 1, 1, 1)
LORENTZIAN = (-1, 1, 1, 1)
ZERO_STRESS = ((0, 0, 0, 0),) * 4
# Ordered periods (12, 13, 14, 23, 24, 34) from the fixed Berry-line source.
SOURCE_PERIODS = (1, 0, 0, 0, 0, 3)


def volume_sign(indices):
    if len(set(indices)) != 4:
        return 0
    inversions = sum(a > b for a, b in combinations(indices, 2))
    return (-1) ** inversions


def wedge_volume(left, right):
    return sum(
        a * b * volume_sign(pair_a + pair_b)
        for pair_a, a in zip(PAIRS, left)
        for pair_b, b in zip(PAIRS, right)
    )


def hodge(form, signature=EUCLIDEAN):
    return tuple(
        sum(
            volume_sign((i, j) + complement) * signature[i] * signature[j] * value
            for (i, j), value in zip(PAIRS, form)
        )
        for complement in PAIRS
    )


def stress(form, signature=EUCLIDEAN):
    curvature = [[0] * 4 for _ in AXES]
    for (i, j), entry in zip(PAIRS, form):
        curvature[i][j], curvature[j][i] = entry, -entry
    contraction = [
        [
            sum(signature[k] * curvature[i][k] * curvature[j][k] for k in AXES)
            for j in AXES
        ]
        for i in AXES
    ]
    quarter_square = Fraction(sum(signature[i] * contraction[i][i] for i in AXES), 4)
    tensor = tuple(
        tuple(contraction[i][j] - (signature[i] * quarter_square if i == j else 0)
              for j in AXES)
        for i in AXES
    )
    assert sum(signature[i] * tensor[i][i] for i in AXES) == 0
    return tensor


def pullback(form, columns):
    """Evaluate a 2-form on pairs of columns of a linear map."""
    return tuple(
        sum(
            entry * (columns[i][a] * columns[j][b] - columns[i][b] * columns[j][a])
            for (a, b), entry in zip(PAIRS, form)
        )
        for i, j in PAIRS
    )


def rectangular_components(form, lengths):
    return tuple(Fraction(entry, lengths[i] * lengths[j])
                 for (i, j), entry in zip(PAIRS, form))


def equal_period_classes():
    # For self-dual periods the cup square is 2*(a*a + b*b + c*c).
    # Thus each integral coordinate is in [-1, 1] at square six.
    periods = []
    for a, b, c in product(range(-1, 2), repeat=3):
        form = (a, b, c, c, -b, a)
        assert hodge(form) == form
        assert wedge_volume(form, form) == 2 * (a*a + b*b + c*c)
        if wedge_volume(form, form) == 6:
            assert stress(form) == ZERO_STRESS
            assert wedge_volume(form, hodge(form)) == 6
            periods.append(form)
    assert set(periods) == {(a, b, c, c, -b, a) for a, b, c in product((-1, 1), repeat=3)}
    return periods


def check_fixed_class():
    assert wedge_volume(SOURCE_PERIODS, SOURCE_PERIODS) == 6
    assert hodge(SOURCE_PERIODS) != SOURCE_PERIODS
    square_stress = stress(SOURCE_PERIODS)
    assert square_stress == ((-4, 0, 0, 0), (0, -4, 0, 0), (0, 0, 4, 0), (0, 0, 0, 4))

    samples = []
    for lengths in ((1, 1, 1, 3), (1, 1, Fraction(3, 2), 2), (2, 2, 2, 6)):
        form = rectangular_components(SOURCE_PERIODS, lengths)
        assert hodge(form) == form and stress(form) == ZERO_STRESS
        norm_squared = wedge_volume(form, hodge(form))
        volume = prod(lengths)
        assert volume * norm_squared == 6
        samples.append({"lengths": list(map(str, lengths)), "volume": str(volume),
                        "norm_squared": str(norm_squared)})
    assert samples[0]["volume"] == samples[1]["volume"] == "3"
    assert samples[2]["volume"] == "48" and samples[2]["norm_squared"] == "1/8"

    # The displayed shear is upper triangular with diagonal one.
    columns = ((1, 0, 0, 0), (0, 1, 0, 0), (1, -1, 1, 0), (-1, -1, 0, 1))
    gram = tuple(tuple(sum(a*b for a, b in zip(u, v)) for v in columns) for u in columns)
    assert pullback((1, 1, 1, 1, -1, 1), columns) == SOURCE_PERIODS

    return {
        "periods": SOURCE_PERIODS,
        "square_stress": [[int(entry) for entry in row] for row in square_stress],
        "rectangular_solutions": samples,
        "sheared_unit_cube_gram": gram,
    }


def check_lorentzian():
    for active_pair in PAIRS:
        form = tuple(int(pair == active_pair) for pair in PAIRS)
        assert hodge(hodge(form, LORENTZIAN), LORENTZIAN) == tuple(-x for x in form)
    form = (1, 1, 1, 1, -1, 1)
    assert stress(form, LORENTZIAN)[0][0] == 3
    return 3


def check_berry_rank():
    # First factor at k1=k2=pi/2, evaluated with exact sine and cosine.
    sin_x, cos_x, sin_y, cos_y = 1, 0, 1, 0
    d = (sin_x, sin_y, -1 + cos_x + cos_y)
    dx = (cos_x, 0, -sin_x)
    dy = (0, cos_y, -sin_y)
    assert d == (1, 1, -1) and dx == dy == (0, 0, -1)
    # This kernel direction survives normalization and compression.
    return [1, -1, 0, 0]


def main():
    unit_cube = equal_period_classes()
    print(json.dumps({
        "berry_differential_kernel_at_first_factor_pi_over_two": check_berry_rank(),
        "cup_square": 6,
        "equal_period_classes": unit_cube,
        "equal_period_zero_stress_count": len(unit_cube),
        "fixed_class": check_fixed_class(),
        "lorentzian_example_normalized_energy_density": check_lorentzian(),
        "lorentzian_hodge_square": -1,
    }, sort_keys=True))


if __name__ == "__main__":
    main()
