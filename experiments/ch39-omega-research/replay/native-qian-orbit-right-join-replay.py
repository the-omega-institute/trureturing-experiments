"""Exact Taylor coefficients of right-join tests on the Qian orbit."""

from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path


native = run_path(str(Path(__file__).with_name("native-short-guard-register-replay.py")))
dot = native["dot"]
displacement = native["displacement"]
difference = native["difference"]
trigrams = native["TRIGRAMS"]


def rotate(axis, vector):
    return tuple(x + d for x, d in zip(vector, displacement(axis, vector)))


def orbit_of_jet(seed):
    orbit = {seed}
    frontier = {seed}
    while frontier:
        frontier = {
            (rotate(axis, first), rotate(axis, second))
            for axis, (first, second) in product(trigrams, frontier)
        } - orbit
        orbit.update(frontier)
    return orbit


def add(*pairs):
    return tuple(map(sum, zip(*pairs)))


def scale(factor, pair):
    return tuple(factor * coefficient for coefficient in pair)


def angular(left, right):
    return dot(left, right) - Fraction(sum(left) * sum(right), 3)


def metric(left, right):
    angular_part = angular(left, right)
    meridional_part = Fraction(sum(left) * sum(right), 3)
    # Pairs encode a + b sqrt(6).
    return (Fraction(5, 6) * angular_part + meridional_part / 2, -angular_part / 3)


def metric_derivative(direction, left, right):
    radial = sum(direction) * angular(left, right)
    mixed = sum(right) * angular(direction, left) + sum(left) * angular(direction, right)
    return (-(2 * radial + mixed) / 9, (radial + mixed) / 9)


def christoffel_pair(vector, test):
    # g(Gamma(vector, vector), test) in the normal coordinate chart.
    return add(metric_derivative(vector, vector, test),
               scale(Fraction(-1, 2), metric_derivative(test, vector, vector)))


def count_right_join_coefficients(seed, second_scale):
    orbit = orbit_of_jet(seed)
    assert len(orbit) == len({first for first, _ in orbit}) == 12
    cubic_counts = Counter()
    candidates = 0
    for (start, start_second), (mid, mid_second), (end, end_second) in product(orbit, repeat=3):
        incoming = difference(mid, start)
        outgoing = difference(end, mid)
        if not any(incoming) or not any(outgoing):
            continue
        candidates += 1
        if metric(incoming, outgoing) != (0, 0):
            continue
        incoming_second = scale(second_scale, difference(mid_second, start_second))
        outgoing_second = scale(second_scale, difference(end_second, mid_second))
        connection = add(christoffel_pair(outgoing, incoming),
                         scale(-1, christoffel_pair(incoming, outgoing)))
        cubic = add(metric(incoming_second, outgoing), metric(incoming, outgoing_second),
                    metric_derivative(mid, incoming, outgoing), scale(Fraction(1, 2), connection))
        cubic_counts[cubic] += 1

    assert candidates == 1452
    return cubic_counts


def check_right_joins():
    expected_positive_rational_part = {
        (Fraction(2, 9), Fraction(-1, 9)): 24,
        (Fraction(17, 9), Fraction(-7, 9)): 24,
        (Fraction(19, 9), Fraction(-8, 9)): 12,
        (Fraction(5, 3), Fraction(-2, 3)): 12,
    }
    expected = Counter(expected_positive_rational_part)
    expected.update({scale(-1, coeff): count for coeff, count in expected_positive_rational_part.items()})
    assert count_right_join_coefficients(((-1, 0, 1), (0, -1, 0)), 1) == expected
    assert count_right_join_coefficients(((-3, 1, 2), (-7, -7, -7)), Fraction(1, 3)) == {
        (Fraction(17, 9), Fraction(-5, 9)): 6,
    }
    print("Verified 1,452 ordered joins at each calibration, including all 144 and 6 leading-right cases.")


if __name__ == "__main__":
    check_right_joins()
