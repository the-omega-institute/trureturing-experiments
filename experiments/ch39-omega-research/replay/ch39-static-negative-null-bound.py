#!/usr/bin/env python3
"""Replay the examples for the static negative null Ricci bound with Python 3."""

from fractions import Fraction as Q
from math import acosh, cosh, log, pi, sqrt, sinh, tan


def static_ricci(curvature_rate, v, dv, ddv, time_scale):
    """Compute Ricci from the metric jets at x=0 in coordinates (t', x, y, z)."""
    # g = v(z)^(-2) diag(-time_scale^(-2), 1, exp(2*k*x), 1).
    axes = range(4)
    signs = (-1 / time_scale**2, Q(1), Q(1), Q(1))
    metric = [sign / v**2 for sign in signs]
    z_log_derivative = -2 * dv / v
    zz_log_derivative = -2 * ddv / v + 2 * (dv / v)**2
    log_derivative = [
        (0, 2 * curvature_rate if component == 2 else 0, 0, z_log_derivative)
        for component in axes
    ]

    def first(axis, row, column):
        if row != column:
            return 0
        return metric[row] * log_derivative[row][axis]

    def second(axis, other, row, column):
        if row != column:
            return 0
        log_product = log_derivative[row][axis] * log_derivative[row][other]
        log_second = zz_log_derivative if axis == other == 3 else 0
        return metric[row] * (log_product + log_second)

    def connection(upper, left, right):
        numerator = first(left, upper, right) + first(right, upper, left)
        numerator -= first(upper, left, right)
        return numerator / (2 * metric[upper])

    def derivative(axis, upper, left, right):
        numerator = second(axis, left, upper, right)
        numerator += second(axis, right, upper, left)
        numerator -= second(axis, upper, left, right)
        return numerator / (2 * metric[upper]) - (
            connection(upper, left, right) * log_derivative[upper][axis]
        )

    return [
        [
            sum(
                derivative(a, a, i, j) - derivative(j, a, i, a)
                + sum(
                    connection(a, a, b) * connection(b, i, j)
                    - connection(a, j, b) * connection(b, i, a)
                    for b in axes
                )
                for a in axes
            )
            for j in axes
        ]
        for i in axes
    ]


def contract(tensor, vector):
    return sum(
        value * vector[i] * vector[j]
        for i, row in enumerate(tensor)
        for j, value in enumerate(row)
    )


def check_curvature():
    axes = range(4)
    directions = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (Q(3, 5), 0, Q(4, 5))]
    variable_rate = Q(1, 2)
    cases = [
        (Q(1), Q(1), Q(0), Q(0)),
        (variable_rate, Q(3, 2), Q(0), Q(-1, 2)),
        (variable_rate, Q(1), Q(-1, 2), Q(0)),
        (variable_rate, Q(1, 2), Q(0), Q(1, 2)),
    ]
    comparisons = 0
    for rate, v, dv, ddv in cases:
        for scale in (Q(1), Q(3)):
            ricci = static_ricci(rate, v, dv, ddv, scale)
            assert all(ricci[0][i] == ricci[i][0] == 0 for i in range(1, 4))
            metric_diagonal = (-1 / (v * scale)**2, 1 / v**2, 1 / v**2, 1 / v**2)
            trace = sum(ricci[i][i] / metric_diagonal[i] for i in axes)
            # Einstein tensor with Lambda=7, before multiplying by c^4/(8*pi*G).
            source = [row.copy() for row in ricci]
            for i in axes:
                source[i][i] += (7 - trace / 2) * metric_diagonal[i]
            for direction in directions:
                k = (Q(1), *(component / scale for component in direction))
                observer_null = tuple(v * scale * component for component in k)
                assert sum(metric_diagonal[i] * k[i]**2 for i in axes) == 0
                circle_component_sq = direction[2]**2
                unscaled = -rate**2 * (1 - circle_component_sq)
                unscaled += 2 * ddv / v * circle_component_sq
                assert contract(ricci, k) == unscaled / scale**2
                assert contract(source, observer_null) == v**2 * unscaled
                comparisons += 1
    print(f"exact_rational_curvature_cases={comparisons}")
    eps = Q(1, 2)
    a, upper_v = 1 - eps, 1 + eps
    ratio = upper_v / a
    comparison_factor = (ratio + 1 / ratio) / 2
    negative = max(variable_rate**2 / 2, eps / upper_v)
    negative_observer = max(variable_rate**2 * upper_v**2 / 2, eps * upper_v)
    assert (negative, negative_observer) == (Q(1, 3), Q(3, 4))
    assert comparison_factor == Q(5, 3) < ratio == 3
    # At z=0 and e=∂_z both worst values are attained.
    v = upper_v
    ricci = static_ricci(variable_rate, v, Q(0), -eps, Q(3))
    assert -contract(ricci, (1, 0, 0, Q(1, 3))) / 2 == negative / 9
    assert -contract(ricci, (3 * v, 0, 0, v)) / 2 == negative_observer
    print(f"variable_lapse R={ratio} C={comparison_factor} A={negative} "
          f"A_tprime={negative / 9} A_observer={negative_observer}")


def check_words():
    letters = (1, -1, 2, -2)
    layer = {()}
    counts = []
    for length in range(1, 7):
        layer = {
            (*word, letter)
            for word in layer
            for letter in letters
            if not word or letter != -word[-1]
        }
        assert len(layer) == 4 * 3**(length - 1)
        counts.append(len(layer))
    print("F2_word_counts_lengths_1_to_6=" + ",".join(map(str, counts)))


def hyperbolic_disk(radius):
    return 4 * pi * sinh(radius / 2)**2


def product_ball(radius, panels=8192):
    step = radius / panels
    total = hyperbolic_disk(radius)
    for i in range(1, panels):
        z = i * step
        weight = 4 if i % 2 else 2
        total += weight * hyperbolic_disk(sqrt((radius - z) * (radius + z)))
    return 2 * step * total / 3


def check_product():
    # Curvature -1 on the closed genus-2 surface, with constant v=1.
    d = 2 * acosh(1 / tan(pi / 8))
    lower = (log(3) / (2 * d))**2
    assert 0 < lower < 0.5
    print(f"genus2_product D={d:.9f} A_lower={lower:.9f} "
          f"A=0.500000000 h_vol=1.000000000 h_upper={sqrt(2):.9f}")
    for radius in (4, 8, 16, 32, 64):
        volume = product_ball(radius)
        assert 2 * hyperbolic_disk(sqrt(radius**2 - 1)) < volume
        assert volume < 2 * radius * hyperbolic_disk(radius)
        print(f"product_ball radius={radius} log_volume_over_radius={log(volume)/radius:.9f}")

    # Closed hyperbolic 3-manifolds with v=1 have universal cover H^3.
    for radius in (4, 8, 16):
        volume = pi * (sinh(2 * radius) - 2 * radius)
        assert volume > 0
        print(f"hyperbolic3_ball radius={radius} log_volume_over_radius={log(volume)/radius:.9f}")
    print(f"time_rescale alpha=3 D_tprime={3*d:.9f} h_tprime={1/3:.9f}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without Python optimization so the checks are enabled.")
    check_curvature()
    check_words()
    check_product()
