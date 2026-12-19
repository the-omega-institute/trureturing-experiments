#!/usr/bin/env python3
"""Replay the weighted retarded identity and exhibit moment cancellation."""

import argparse
from hashlib import sha256
from math import isclose, log, sqrt
from pathlib import Path


def integrate(function, lower, upper, intervals=4096):
    step = (upper - lower) / intervals
    values = [function(lower + step * index) for index in range(intervals + 1)]
    return step * (
        values[0] + values[-1] + 4 * sum(values[1:-1:2]) + 2 * sum(values[2:-1:2])
    ) / 3


def weight_integral(time, scale):
    # Change variables to y=s/(s+tau) in the translated weight.
    # Subtract before integrating to remove the singular endpoint.
    split = time / (time + scale)
    left = integrate(lambda y: y**3 / (1 - y), 0, split)
    right = integrate(lambda y: -(1 / y + 1 + y + y*y), split, 1)
    return (left + right) / time**4


def check_weight():
    for time in (1., 1.4, 2.):
        for scale in (.5, 1., 3.):
            value = weight_integral(time, scale)
            expected = (log(time / scale) - 11 / 6) / time**4
            assert isclose(value, expected, rel_tol=1e-8, abs_tol=1e-10)


def bump_integrals(start):
    end = start + .5

    def shape(time):
        return ((time - start) * (end - time))**6

    def potential(time):
        bump = (time - start) * (end - time)
        slope = start + end - 2 * time
        return 30 * bump**4 * slope**2 + 12 * bump**5 * (slope / time - 1)

    moments = [
        integrate(lambda t: shape(t) * t**-2, start, end),
        integrate(lambda t: shape(t) * t**-6, start, end),
        integrate(lambda t: shape(t) * t**-6 * log(t), start, end),
    ]
    log_scale = sqrt(2) * 1.7
    via_potential = integrate(
        lambda t: potential(t) * t**-4 * (log(log_scale * t*t) - 1), start, end
    )
    via_pulse = integrate(
        lambda t: shape(t) * t**-6 * (30 * log(log_scale * t*t) - 52), start, end
    )
    assert isclose(via_potential, via_pulse, rel_tol=1e-9, abs_tol=1e-21)
    return moments, via_potential


def check_regenerated_moment():
    data = [bump_integrals(start) for start in (1., 2., 4.)]
    # Normalize the three disjoint shapes by their own s^-6 moments.
    first = [moment[0] / moment[1] for moment, _ in data]
    logs = [moment[2] / moment[1] for moment, _ in data]
    coeffs = [first[1] - first[2], first[2] - first[0], first[0] - first[1]]
    coeffs = [coefficient / max(abs(value) for value in coeffs) for coefficient in coeffs]
    assert abs(sum(coeffs)) < 1e-14
    assert abs(sum(coefficient * weight for coefficient, weight in zip(coeffs, first))) < 1e-12
    log_moment = sum(coefficient * weight for coefficient, weight in zip(coeffs, logs))
    assert abs(log_moment) > .3
    potential_sum = sum(coefficient * result / moments[1]
                        for coefficient, (moments, result) in zip(coeffs, data))
    assert isclose(potential_sum, 60 * log_moment, rel_tol=1e-9)
    print(f"Cancelled first-step moments, remaining logarithmic moment {log_moment:.9f}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    source = root / "radiation-conformal-retarded-kernel" / "README.md"
    assert sha256(source.read_bytes()).hexdigest() == (
        "7791c73c73aad9da17d8a028d6d2f2bf3dc80ce753dbdaa07db7a9be31a45d4a"
    )
    check_weight()
    check_regenerated_moment()
    print("Thirteen weighted-kernel and moment fixtures passed")


if __name__ == "__main__":
    main()
