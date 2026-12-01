"""Exact coordinate replay for a two-dimensional Lorentzian Killing fibre."""

import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import product


AXES = range(4)
BASE = range(2)
ETA = ((-1, 0), (0, 1))
ZERO_DERIVATIVE = ((0, 0), (0, 0))


def pair(matrix, left, right):
    return sum(left[i] * entry * right[j] for i, row in enumerate(matrix)
               for j, entry in enumerate(row))


def inverse_2(matrix):
    (a, b), (c, d) = matrix
    determinant = F(a * d - b * c)
    return ((d / determinant, -b / determinant),
            (-c / determinant, a / determinant))


def coordinate_ricci(curvature, fibre, flux, derivative=ZERO_DERIVATIVE):
    """Contract coordinate curvature using only the metric's two-jet."""
    first = defaultdict(F)
    second = defaultdict(F)
    curvature = F(curvature)

    # In normal coordinates the area density has no linear term.
    # A = (p(0)/2 + (x dp_x + y dp_y)/3)(-y dx + x dy) has the
    # required jet through order two. derivative[i] is dp in direction i.
    potential_gradient = ((0, F(1, 2)), (F(-1, 2), 0))
    lowered_flux = tuple(sum(entry * component for entry, component in zip(row, flux))
                         for row in fibre)
    for a, i, alpha in product(BASE, repeat=3):
        entry = potential_gradient[a][i] * lowered_flux[alpha]
        first[a, i, alpha + 2] = first[a, alpha + 2, i] = entry

    for a, b, i, alpha in product(BASE, repeat=4):
        entry = F(2, 3) * sum(
            fibre[alpha][j] * (potential_gradient[a][i] * derivative[b][j]
                               + potential_gradient[b][i] * derivative[a][j])
            for j in BASE
        )
        second[a, b, i, alpha + 2] = second[a, b, alpha + 2, i] = entry

    for a, b, i, j in product(BASE, repeat=4):
        base_entry = -curvature / 3 * (
            2 * (i == j) * (a == b) - (i == a) * (j == b) - (i == b) * (j == a)
        )
        # Derivatives of A^T G A, using d(GA) from the mixed block.
        second[a, b, i, j] = base_entry + sum(
            flux[alpha] * (
                potential_gradient[a][i] * first[b, j, alpha + 2]
                + potential_gradient[b][i] * first[a, j, alpha + 2]
            )
            for alpha in BASE
        )

    inverse_fibre = inverse_2(fibre)
    inverse = ((1, 0, 0, 0), (0, 1, 0, 0),
               (0, 0, *inverse_fibre[0]), (0, 0, *inverse_fibre[1]))
    inverse_gradient = {
        (a, i, j): -sum(inverse[i][r] * first[a, r, s] * inverse[s][j]
                        for r, s in product(AXES, repeat=2))
        for a, i, j in product(AXES, repeat=3)
    }
    connection = {}
    gradient = {}
    for i, j, k in product(AXES, repeat=3):
        lowered = tuple((first[j, l, k] + first[k, l, j] - first[l, j, k]) / 2
                        for l in AXES)
        connection[i, j, k] = sum(inverse[i][l] * lowered[l] for l in AXES)
        for a in AXES:
            gradient[a, i, j, k] = sum(
                inverse_gradient[a, i, l] * lowered[l]
                + inverse[i][l] * (second[a, j, l, k] + second[a, k, l, j]
                                   - second[a, l, j, k]) / 2
                for l in AXES
            )

    ricci = tuple(
        tuple(
            sum(gradient[i, i, j, k] - gradient[k, i, j, i] for i in AXES)
            + sum(connection[i, i, m] * connection[m, j, k]
                  - connection[i, j, m] * connection[m, i, k]
                  for i, m in product(AXES, repeat=2))
            for k in AXES
        )
        for j in AXES
    )
    scalar = sum(inverse[i][j] * ricci[i][j] for i, j in product(AXES, repeat=2))
    return ricci, scalar


def check_ricci():
    tilted = ((-1, F(1, 2)), (F(1, 2), 2))
    cases = (
        (-4, ETA, (0, 0)),
        (-4, ETA, (F(3, 2), 0)),
        (-4, ETA, (2, 0)),
        (-4, ETA, (3, 0)),
        (-4, ETA, (F(5, 2), F(3, 2))),
        (-4, ETA, (F(3, 4), F(5, 4))),
        (-4, ETA, (1, 1)),
        (F(1, 2), ETA, (0, 1)),
        (0, ETA, (1, -1)),
        (F(-7, 3), tilted, (F(7, 5), F(-3, 4))),
        (F(2, 3), tilted, (F(1, 5), F(3, 4))),
    )
    for curvature, fibre, flux in cases:
        ricci, scalar = coordinate_ricci(curvature, fibre, flux)
        lowered = tuple(sum(fibre[i][j] * flux[j] for j in BASE) for i in BASE)
        norm = pair(fibre, flux, flux)
        horizontal = curvature - F(norm, 2)
        expected = ((horizontal, 0, 0, 0), (0, horizontal, 0, 0),
                    (0, 0, lowered[0] ** 2 / F(2), lowered[0] * lowered[1] / F(2)),
                    (0, 0, lowered[0] * lowered[1] / F(2), lowered[1] ** 2 / F(2)))
        assert ricci == expected, (curvature, fibre, flux, ricci, expected)
        assert scalar == 2 * curvature - F(norm, 2)
    return len(cases)


def check_variable_ricci():
    tilted = ((-1, F(1, 2)), (F(1, 2), 2))
    cases = (
        (-4, ETA, (2, 0), ((F(1, 10), 0), (0, F(1, 10)))),
        (0, ETA, (0, 0), ((1, F(-1, 3)), (F(1, 2), 0))),
        (F(3, 5), ETA, (1, -1), ((F(2, 3), 1), (1, F(-2, 5)))),
        (F(-7, 3), tilted, (F(7, 5), F(-3, 4)), ((0, F(4, 5)), (1, F(-3, 7)))),
    )
    for curvature, fibre, flux, derivative in cases:
        actual, scalar = coordinate_ricci(curvature, fibre, flux, derivative)
        constant, constant_scalar = coordinate_ricci(curvature, fibre, flux)
        expected = [list(row) for row in constant]
        rotated_derivatives = (derivative[1], tuple(-entry for entry in derivative[0]))
        for i, alpha in product(BASE, repeat=2):
            mixed = sum(fibre[alpha][j] * rotated_derivatives[i][j] for j in BASE) * F(1, 2)
            expected[i][alpha + 2] = expected[alpha + 2][i] = mixed
        assert actual == tuple(map(tuple, expected)), (curvature, fibre, actual, expected)
        assert scalar == constant_scalar
    return len(cases)


def null_ricci(curvature, flux, horizontal, vertical, derivative=ZERO_DERIVATIVE):
    assert sum(x * x for x in horizontal) + pair(ETA, vertical, vertical) == 0
    tensor, _ = coordinate_ricci(curvature, ETA, flux, derivative)
    direction = (*horizontal, *vertical)
    return pair(tensor, direction, direction)


def boost(scale):
    scale = F(scale)
    return (scale + 1 / scale) / 2, (scale - 1 / scale) / 2


def check_null_directions():
    e = (F(3, 5), F(4, 5))
    rest = (1, 0)
    boosted = (F(5, 4), F(3, 4))
    tilted_time = (F(5, 2), F(3, 2))
    tilted_space = (F(3, 4), F(5, 4))
    witnesses = (
        (-4, (F(3, 2), 0), e, rest, F(-7, 4)),
        (-4, (2, 0), e, rest, 0),
        (-4, (3, 0), e, rest, 5),
        (-4, tilted_time, e, boosted, 0),
        (-4, tilted_space, e, boosted, F(-9, 2)),
        (F(1, 2), tilted_space, e, boosted, 0),
        (F(1, 4), tilted_space, e, boosted, F(-1, 4)),
        (0, (1, 1), (0, 0), (1, 1), 0),
        (0, (1, 1), (0, 0), (1, -1), 2),
        (-4, (2, 0), (0, 0), (1, 1), 2),
        (0, (0, 0), e, rest, 0),
        (-4, (0, 0), e, rest, -4),
    )
    for curvature, flux, horizontal, vertical, expected in witnesses:
        assert null_ricci(curvature, flux, horizontal, vertical) == expected
    scales = (F(1), F(2), F(9), F(100))
    curvatures = (-4, 0)
    for scale in scales:
        vertical = ((scale + 1 / scale) / 2, (scale - 1 / scale) / 2)
        correction = 1 / (2 * scale**2)
        for curvature in curvatures:
            assert null_ricci(curvature, (1, 1), e, vertical) == curvature + correction
    return len(witnesses) + len(scales) * len(curvatures)


def check_variable_null_directions():
    # Each pair is for X=e_1 and -X, with dp tabulated in directions e_1, e_2.
    cases = (
        (-4, (2, 0), ((F(1, 10), 0), (0, F(1, 10))), 2, (F(6, 5), F(21, 20))),
        (0, (0, 0), ((0, 0), (1, 0)), 1, (-1, 1)),
        # The minimizing boost sees zero in both critical examples.
        (-4, (2, 0), ((0, 0), (0, 1)), 1, (0, 0)),
        (F(1, 2), (0, 1), ((0, 0), (0, 1)), 1, (0, 0)),
        # A nearby boost detects transverse dp at both critical values.
        (-4, (2, 0), ((0, 0), (0, 1)), F(3, 2), (F(55, 72), F(-5, 72))),
        (F(1, 2), (0, 1), ((0, 0), (0, 1)), F(3, 2), (F(145, 288), F(-95, 288))),
        (0, (1, 1), ((0, 0), (1, 1)), 2, (F(-3, 8), F(5, 8))),
        (-1, (1, 1), ((0, 0), (1, 1)), 2, (F(-11, 8), F(-3, 8))),
    )
    for curvature, flux, derivative, scale, expected in cases:
        vertical = boost(scale)
        actual = tuple(null_ricci(curvature, flux, (x, 0), vertical, derivative)
                       for x in (1, -1))
        assert actual == expected, (curvature, flux, derivative, scale, actual, expected)
        assert sum(actual) / 2 == null_ricci(curvature, flux, (1, 0), vertical)
    return len(cases)


def check_boost_elimination():
    curvature, bound = F(1, 3), F(2)
    cases = (
        (F(3, 2), F(1, 8), F(2, 3), F(1, 16)),
        (F(-3, 2), F(-1, 8), F(2, 3), F(1, 16)),
        (F(3, 2), F(0), F(2, 3), F(0)),
    )
    for r, q, dr, dq in cases:
        scale = bound / abs(q) if q else F(64)
        flux = ((r + q) / 2, (r - q) / 2)
        derivative = ((0, 0), ((dr + dq) / 2, (dr - dq) / 2))
        readings = []
        for parameter in (scale, 2 * scale):
            plus, minus = (null_ricci(curvature, flux, (x, 0), boost(parameter), derivative)
                           for x in (1, -1))
            average = (plus + minus) / 2
            assert 0 <= min(plus, minus)
            assert average == curvature + r * q / 2 + (r / parameter + parameter * q)**2 / 8
            assert average <= curvature + 2 * bound**2
            readings.append(minus - plus)
        first, second = readings
        assert second - first / 2 == F(3, 2) * scale * dq
        assert abs(dq) <= 2 * (curvature + 2 * bound**2) / scale
    return len(cases)


def check_time_gradient_equality():
    cases = tuple(product((1, F(3, 2), 2), (0, 1)))
    for scale, space_gradient in cases:
        derivative = ((1, 0), (0, space_gradient))
        tensor, _ = coordinate_ricci(0, ETA, (1, 0), derivative)
        vertical = boost(scale)
        directional_slopes = tuple(
            2 * sum(tensor[i][j + 2] * vertical[j] for j in BASE) for i in BASE
        )
        average = 1 + vertical[1]**2 / 2
        gap = average**2 - sum(slope**2 for slope in directional_slopes)
        assert gap == vertical[1]**4 / 4 - space_gradient**2 * vertical[1]**2
        assert (gap < 0) == (scale != 1 and space_gradient != 0)
    return len(cases)


def integral_period(curvature, flux, generators):
    """Use period generators in units of 2 pi and a genus-three base."""
    period = tuple(-4 * F(component) / curvature for component in flux)
    return in_period_lattice(period, generators)


def in_period_lattice(period, generators):
    time, space = period
    if not generators:
        return (time, space) == (0, 0)
    if len(generators) == 1:
        t, z = generators[0]
        coefficient = time / t if t else space / z
        return coefficient.denominator == 1 and (coefficient * t, coefficient * z) == (
            time, space
        )
    (t0, z0), (t1, z1) = generators
    inverse = inverse_2(((t0, t1), (z0, z1)))
    return all((row[0] * time + row[1] * space).denominator == 1 for row in inverse)


def check_periods():
    tilted_space = (F(3, 4), F(5, 4))
    timelike_flux = (2, 0)
    rank_two = ((1, 2), (1, -2))
    cases = (
        (-4, (0, 0), (), True),
        (-4, timelike_flux, (), False),
        (-4, timelike_flux, ((0, 1),), False),
        (-4, (0, 1), ((0, 1),), True),
        (-3, (0, 1), ((0, 1),), False),
        (-4, tilted_space, (tilted_space,), True),
        (-4, timelike_flux, (tilted_space,), False),
        (-4, timelike_flux, ((1, 0),), True),
        (-4, (1, 1), ((1, 1),), True),
        (-4, timelike_flux, rank_two, True),
    )
    for curvature, flux, generators, expected in cases:
        assert integral_period(curvature, flux, generators) == expected
    assert pair(ETA, tilted_space, tilted_space) == 1
    assert pair(ETA, (1, 1), (1, 1)) == 0
    assert all(pair(ETA, v, v) == 3 for v in rank_two)
    assert tuple(a + b for a, b in zip(*rank_two)) == timelike_flux
    assert pair(ETA, timelike_flux, timelike_flux) == -4
    return len(cases)


def check_variable_period():
    # Weighted contributions to P/(2 pi) with the same time orientation.
    samples = ((F(1, 3), (2, 1)), (F(2, 3), (3, F(-1, 2))))
    period = tuple(sum(weight * flux[axis] for weight, flux in samples) for axis in BASE)
    assert period == (F(8, 3), 0)
    assert all(pair(ETA, flux, flux) < 0 and flux[0] > 0 for _, flux in samples)
    assert pair(ETA, period, period) == F(-64, 9)
    cases = (
        ((), False),
        (((0, 1),), False),
        (((F(3, 4), F(5, 4)),), False),
        (((1, 1),), False),
        (((F(4, 3), 0),), True),
        (((F(4, 3), 2), (F(4, 3), -2)), True),
    )
    for generators, expected in cases:
        assert in_period_lattice(period, generators) == expected
    return len(cases)


def check_sphere():
    # The vertical period in units of 2 pi is the integral of (2+z)/4 on [-1, 1].
    def primitive(z):
        return (2 * z + z**2 / 2) / 4

    space_period = primitive(F(1)) - primitive(F(-1))
    assert (0, space_period) == (0, 1)
    assert in_period_lattice((0, space_period), ((0, 1),))
    assert pair(ETA, (0, space_period), (0, space_period)) == 1

    directions = 0
    for z, height_gradient in ((0, 1), (1, 0), (-1, 0), (F(3, 5), F(4, 5)),
                               (F(-3, 5), F(4, 5)), (F(-1, 2), None)):
        z = F(z)
        space_flux = (2 + z) / 4
        gradient_squared = (1 - z**2) / 16
        assert (2 + z)**2 - 3 * (1 - z**2) == (2 * z + 1)**2
        assert gradient_squared / space_flux**2 <= F(1, 3)
        assert 1 - space_flux**2 / 2 - gradient_squared / (2 * space_flux**2) >= F(53, 96)
        if height_gradient is None:
            assert gradient_squared / space_flux**2 == F(1, 3)
            continue
        assert height_gradient**2 == 1 - z**2
        for scale, x in product((1, 2, F(3, 2)), (1, -1)):
            derivative = ((0, 0), (0, F(height_gradient) / 4))
            actual = null_ricci(1, (0, space_flux), (x, 0), boost(scale), derivative)
            assert actual >= F(53, 96)
            directions += 1
    return directions


def check_radial_causality():
    # Recover sinh and cosh at w = tanh(kappa * r / 2) exactly.
    cases = ((2, F(999, 1000), F(1999, 1000000)),
             (3, F(1, 2), F(7, 16)),
             (3, F(2, 3), 0),
             (3, F(3, 4), F(-17, 64)))
    kappa = 2
    for q, w, expected_angular_norm in cases:
        sinh = 2 * w / (1 - w**2)
        cosh = (1 + w**2) / (1 - w**2)
        base_angular_norm = (sinh / kappa)**2
        potential = q * (cosh - 1) / kappa**2
        block = ((-1, -potential), (-potential, base_angular_norm - potential**2))
        assert block[1][1] / base_angular_norm == expected_angular_norm
        assert inverse_2(block)[0][0] == -expected_angular_norm
    return len(cases)


if __name__ == "__main__":
    print(json.dumps({
        "coordinate_ricci_cases": check_ricci(),
        "variable_coordinate_ricci_cases": check_variable_ricci(),
        "null_direction_witnesses": check_null_directions(),
        "variable_null_pairs": check_variable_null_directions(),
        "boost_elimination_cases": check_boost_elimination(),
        "time_gradient_equality_cases": check_time_gradient_equality(),
        "genus_three_period_cases": check_periods(),
        "variable_period_cases": check_variable_period(),
        "sphere_null_direction_witnesses": check_sphere(),
        "radial_causality_cases": check_radial_causality(),
    }, sort_keys=True))
