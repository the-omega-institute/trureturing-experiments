"""Check Hopf phase decision distances using integer arithmetic."""

from fractions import Fraction
from itertools import combinations, product


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


def multiply(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return (
        a * e - b * f - c * g - d * h,
        a * f + b * e + c * h - d * g,
        a * g - b * h + c * e + d * f,
        a * h + b * g - c * f + d * e,
    )


def conjugate(quaternion):
    return (quaternion[0], *(-component for component in quaternion[1:]))


def triangle_area(q0, q1, q2):
    edge_01 = multiply(conjugate(q0), q1)
    edge_12 = multiply(conjugate(q1), q2)
    edge_02 = multiply(conjugate(q0), q2)
    return tuple(edge_01[i] + edge_12[i] - edge_02[i] for i in range(1, 4))


def check_native_area(addresses):
    factors = [tuple(Fraction(component, 2) for component in (1, *address)) for address in addresses]
    seeds = (
        (1, 0, 0, 0),
        (0, 1, 0, 0),
        (Fraction(1, 2),) * 4,
        (0, Fraction(1, 3), Fraction(2, 3), Fraction(2, 3)),
        (Fraction(3, 5), 0, Fraction(4, 5), 0),
    )
    for left, right, q0 in product(factors, factors, seeds):
        q1 = multiply(multiply(left, q0), conjugate(right))
        q2 = multiply(multiply(left, q1), conjugate(right))
        assert q2 == multiply(multiply(conjugate(left), q0), right)
        common_overlap = dot(q0, q1)
        assert common_overlap == dot(q0, q2) == dot(q1, q2)
        assert triangle_area(q0, q1, q2) == tuple(-2 * (1 - common_overlap) * x for x in right[1:])
        conjugated = tuple(conjugate(quaternion) for quaternion in (q0, q1, q2))
        assert triangle_area(*conjugated) == tuple(-2 * (1 - common_overlap) * x for x in left[1:])


def outputs(rows, addresses):
    return {address: tuple(dot(row, address) for row in rows) for address in addresses}


def check_tight_frame(rows, row_norm_squared, addresses):
    columns = list(zip(*rows, strict=True))
    scale = Fraction(len(rows) * row_norm_squared, 3)
    assert all(dot(row, row) == row_norm_squared for row in rows)
    for i, j in product(range(3), repeat=2):
        assert dot(columns[i], columns[j]) == (scale if i == j else 0)

    phases = outputs(rows, addresses)
    for address, other in combinations(addresses, 2):
        first, second = phases[address], phases[other]
        distance = sum(x != y for x, y in zip(address, other, strict=True))
        assert dot(first, first) == dot(second, second) == 3 * scale
        assert dot(first, second) == (3 - 2 * distance) * scale
        bisector_distance_squared = Fraction(dot(first, first) - dot(first, second), 2)
        assert bisector_distance_squared / row_norm_squared == Fraction(len(rows) * distance, 3)


def squared_bisector_gap(norm_squared, other_norm_squared, inner_product, threshold_squared):
    bound = 1 - Fraction(2 * threshold_squared, min(norm_squared, other_norm_squared))
    assert bound > 0
    if inner_product <= 0:
        return bound
    return bound * bound * norm_squared * other_norm_squared - inner_product * inner_product


def check_two_axes(addresses):
    rows = ((9, 5, 8), (9, -5, -8))
    assert all(dot(row, row) == 170 for row in rows)
    phases = outputs(rows, addresses)
    threshold_squared = 18  # After dividing by the squared row norm, this is 9/85.
    attainments = 0
    for address, other in combinations(addresses, 2):
        first, second = phases[address], phases[other]
        gap = squared_bisector_gap(dot(first, first), dot(second, second), dot(first, second), threshold_squared)
        assert gap >= 0
        attainments += gap == 0
    assert attainments == 6
    assert 2 > Fraction(237, 170) ** 2


def check_bilateral_axes(addresses):
    left_axis = (4, 7, 21)
    right_axis = (7, 9, 20)
    left_squared = dot(left_axis, left_axis)
    right_squared = dot(right_axis, right_axis)
    left_values = {dot(left_axis, address) for address in addresses}
    right_values = {dot(right_axis, address) for address in addresses}
    assert (left_squared, right_squared) == (506, 530)
    assert {abs(item) for item in left_values} == {10, 18, 24, 32}
    assert {abs(item) for item in right_values} == {4, 18, 22, 36}

    def phase_inner_product(first, second):
        return Fraction(first[0] * second[0], left_squared) + Fraction(first[1] * second[1], right_squared)

    phases = tuple(product(left_values, right_values))
    assert len(phases) == 64
    threshold_squared = Fraction(19, 1000) ** 2
    for first, second in combinations(phases, 2):
        first_norm = phase_inner_product(first, first)
        second_norm = phase_inner_product(second, second)
        inner_product = phase_inner_product(first, second)
        assert squared_bisector_gap(first_norm, second_norm, inner_product, threshold_squared) > 0


def check_circular_phases(addresses):
    amplitudes = [Fraction(i, 12) for i in range(1, 7)]
    for address, other in combinations(addresses, 2):
        for amplitude, other_amplitude in product(amplitudes, repeat=2):
            differences = [
                abs(amplitude * sign - other_amplitude * other_sign)
                for sign, other_sign in zip(address, other, strict=True)
            ]
            distance_squared = sum(min(gap, 2 - gap) ** 2 for gap in differences)
            assert distance_squared >= (amplitude + other_amplitude) ** 2
    # On the tetrahedral design at amplitude pi/2, 8 - 4*sqrt(3) < 4/3.
    assert Fraction(5, 3) ** 2 < 3


addresses = list(product((-1, 1), repeat=3))
check_native_area(addresses)
coordinate_axes = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
tetrahedral_axes = tuple(address for address in addresses if address[0] * address[1] * address[2] > 0)
for rows, row_norm_squared in ((coordinate_axes, 1), (tetrahedral_axes, 3), (2 * coordinate_axes, 1)):
    check_tight_frame(rows, row_norm_squared, addresses)
check_two_axes(addresses)
check_circular_phases(addresses)
check_bilateral_axes(addresses)
print("320 exact native triangles and their conjugates satisfy the address area formula.")
print("112 exact address-pair comparisons passed: three tight frames and two unequal-gap axes.")
print("1,008 exact circular phase comparisons and the tetrahedral wrapping obstruction passed.")
print("2,016 full-letter phase comparisons passed the 19/1000 decision-radius bound.")
