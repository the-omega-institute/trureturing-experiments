"""Replay the squeezed oscillator and reciprocal-lattice estimates."""

import math
from pathlib import Path
import sys


def gap_coefficient(number, pair):
    return math.sqrt(number**2 - abs(pair)**2)


def centered_floor(number, pair):
    return -abs(pair)**2 / (number + gap_coefficient(number, pair))


def squeezing_parameter(number, pair):
    return -pair.conjugate() / (number + gap_coefficient(number, pair))


def log_overlap(first, second):
    product = first.conjugate() * second
    log_denominator = 0.5 * math.log1p(-2 * product.real + abs(product)**2)
    return (
        (math.log1p(-abs(first)**2) + math.log1p(-abs(second)**2)) / 4
        - log_denominator / 2
    )


def ground_coefficients(parameter):
    coefficient = (1 - abs(parameter)**2) ** 0.25
    result = [coefficient]
    for number in range(2, 62, 2):
        coefficient *= parameter * math.sqrt((number - 1) / number)
        result.append(coefficient)
    return result


def ground_energy(number, pair, coefficients):
    diagonal = sum(4 * index * number * abs(value)**2 for index, value in enumerate(coefficients))
    cross = sum(math.sqrt((2 * index + 1) * (2 * index + 2)) * left.conjugate() * right
                for index, (left, right) in enumerate(zip(coefficients, coefficients[1:])))
    return diagonal + 2 * (pair * cross).real - centered_floor(number, pair)


def verify_oscillators():
    first, second = 0.7 + 0.16j, -0.3 + 0.57j
    weight = 0.37
    for amplitude in (0.006, 0.002, 0.0007):
        first_pair, second_pair = amplitude * first, amplitude * second
        first_z = squeezing_parameter(0.25, first_pair)
        second_z = squeezing_parameter(0.25, second_pair)
        first_series = ground_coefficients(first_z)
        second_series = ground_coefficients(second_z)
        series_overlap = sum(left.conjugate() * right
                             for left, right in zip(first_series, second_series, strict=True))
        assert math.isclose(math.log(abs(series_overlap)), log_overlap(first_z, second_z), abs_tol=1e-15)
        leading = -abs(first_pair - second_pair)**2
        assert math.isclose(leading, log_overlap(first_z, second_z), rel_tol=0.001)
        mixed = weight * first_pair + (1 - weight) * second_pair
        first_floor = centered_floor(0.25, first_pair)
        second_floor = centered_floor(0.25, second_pair)
        mixed_floor = centered_floor(0.25, mixed)
        excess = mixed_floor - weight * first_floor - (1 - weight) * second_floor
        expected = 2 * weight * (1 - weight) * abs(first_pair - second_pair)**2
        assert math.isclose(excess, expected, rel_tol=0.001)
        mixed_series = ground_coefficients(squeezing_parameter(0.25, mixed))
        first_mean = ground_energy(0.25, first_pair, mixed_series)
        second_mean = ground_energy(0.25, second_pair, mixed_series)
        assert math.isclose(weight * first_mean + (1 - weight) * second_mean, excess, abs_tol=1e-15)
        midpoint_series = ground_coefficients(squeezing_parameter(0.25, (first_pair + second_pair) / 2))
        midpoint_means = [ground_energy(0.25, pair, midpoint_series) for pair in (first_pair, second_pair)]
        assert math.isclose(max(midpoint_means), abs(first_pair - second_pair)**2 / 2, rel_tol=0.001)


def verify_lattice():
    def radial_sums(spacing):
        weighted_one = 0.0
        weighted_two = 0.0
        hard_overlap = 0.0
        radius = math.ceil(3.5 / spacing)
        for first in range(-radius, radius + 1):
            for second in range(-radius, radius + 1):
                for third in range(-radius, radius + 1):
                    momentum = spacing * math.sqrt(first**2 + second**2 + third**2)
                    if not 0 < momentum <= 3.5:
                        continue
                    difference = spacing**1.5 * momentum * math.exp(-momentum**2)
                    weighted_one += difference**2 / momentum
                    weighted_two += (difference / momentum)**2
                    if momentum > 0.5:
                        hard_overlap += (difference / momentum)**2
        return weighted_one, weighted_two, hard_overlap

    expected_one = math.pi / 2
    expected_two = (math.pi / 2)**1.5
    hard_primitive = lambda radius: expected_two * math.erf(math.sqrt(2) * radius) - math.pi * radius * math.exp(-2 * radius**2)
    expected_hard = expected_two - hard_primitive(0.5)
    for spacing, tolerance in ((0.22, 0.016), (0.16, 0.009), (0.125, 0.004)):
        weighted_one, weighted_two, hard = radial_sums(spacing)
        assert math.isclose(weighted_one, expected_one, rel_tol=tolerance)
        assert math.isclose(weighted_two, expected_two, rel_tol=tolerance)
        assert math.isclose(hard, expected_hard, rel_tol=0.045)

    cutoff = 0.64
    gap = 2 * gap_coefficient(0.25 * 0.65, 0.011 + 0.01j)
    assert gap > cutoff / 3
    thresholds = (0.006, 0.009)
    assert max(thresholds) < gap
    packet_limit = min(bound / coefficient for bound, coefficient in zip(thresholds, (2.0, 0.7)))
    assert all(coefficient * (packet_limit / 2) < bound
               for coefficient, bound in zip((2.0, 0.7), thresholds))


def main():
    if len(sys.argv) == 3:
        torus, floors = (Path(argument).read_text() for argument in sys.argv[1:])
        for marker in (r"a^{-4}e^{-2iP\eta}", r"h=4\pi/(\mathcal V^{1/3}a_T)", r"\tag{2}"):
            assert marker in torus, marker
        for marker in (r"\delta^2/4", r"e^{-\|\Delta v\|^2/2}", r"\tag{3}"):
            assert marker in floors, marker
    verify_oscillators()
    verify_lattice()
    print("27 oscillator, lattice, hard-gap and common packet checks passed")


if __name__ == "__main__":
    main()
