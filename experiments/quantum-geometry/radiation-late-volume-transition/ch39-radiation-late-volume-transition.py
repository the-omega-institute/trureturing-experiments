#!/usr/bin/env python3
"""Replay the oscillator characteristic function at the volume transition."""

import argparse
import cmath
from hashlib import sha256
from math import factorial, isclose, sqrt
from pathlib import Path


def squeezed_characteristic(number_weight, pair, parameter):
    frequency = sqrt(number_weight**2 - abs(pair)**2)
    deficit = abs(pair)**2 / (number_weight + frequency)
    squared_tangent = deficit / (number_weight + frequency)
    phase = cmath.exp(4j * parameter * frequency)
    return cmath.exp(-1j * parameter * deficit) * cmath.sqrt(
        (1 - squared_tangent) / (1 - squared_tangent * phase)
    )


def vacuum_coefficient(number_weight, pair, parameter):
    phase = 4j * parameter * number_weight
    return abs(pair)**2 / (8 * number_weight**2) * (cmath.exp(phase) - 1 - phase)


def apply_oscillator(vector, number_weight, pair):
    result = [0j] * len(vector)
    # This array contains only even occupations. Pair terms connect
    # consecutive entries, and the number term acts diagonally.
    for index, value in enumerate(vector):
        occupation = 2 * index
        result[index] += 2 * number_weight * occupation * value
        if index:
            result[index - 1] += pair * sqrt(occupation * (occupation - 1)) * value
        if index + 1 < len(vector):
            result[index + 1] += pair.conjugate() * sqrt((occupation + 1) * (occupation + 2)) * value
    return result


def apply_exponential(vector, number_weight, pair, parameter):
    # Divide the time step so the Taylor sum is evaluated with small
    # argument throughout the finite-dimensional reference matrix.
    for _ in range(8):
        summed = vector[:]
        term = vector
        for order in range(1, 33):
            term = [1j * parameter / (8 * order) * value
                    for value in apply_oscillator(term, number_weight, pair)]
            summed = [a + b for a, b in zip(summed, term)]
        vector = summed
    return vector


def predicted_order(windows):
    answer = 0j
    for i, (d, e, s) in enumerate(windows):
        answer += vacuum_coefficient(d, e, s)
        left = (cmath.exp(4j * s * d) - 1) / (4 * d)
        for j in range(i + 1, len(windows)):
            other_d, other_e, other_s = windows[j]
            right = (cmath.exp(4j * other_s * other_d) - 1) / (4 * other_d)
            phase = cmath.exp(4j * sum(
                middle_s * middle_d for middle_d, _, middle_s in windows[i + 1:j]
            ))
            answer += 2 * e * other_e.conjugate() * left * right * phase
    return answer


def check_squeezed_expansion():
    for d in (.3, .8, 1.2):
        for s in (-.5, .7):
            errors = []
            for size in (.012, .006):
                pair = complex(size, size / 2)
                observed = cmath.log(squeezed_characteristic(d, pair, s))
                expected = vacuum_coefficient(d, pair, s)
                errors.append(abs(observed - expected))
            assert errors[-1] < errors[0] / 12
            assert errors[-1] < 1e-8


def check_ordered_expansion():
    specifications = ((.3, .4 + .7j, .8), (.8, -.6 + .1j, -.4), (.5, .5 - .2j, 1.))
    for order in (specifications, specifications[::-1]):
        errors = []
        for scale in (.02, .01, .005):
            windows = [(d, scale * pair, s) for d, pair, s in order]
            vector = [1 + 0j] + [0j] * 11
            for d, pair, s in reversed(windows):
                vector = apply_exponential(vector, d, pair, s)
            predicted = predicted_order(windows)
            errors.append(abs(cmath.log(vector[0]) - predicted))
        assert errors[-1] < 1e-8
        assert errors[-1] < errors[0] / 64
    asymmetry = predicted_order(specifications) - predicted_order(specifications[::-1])
    assert abs(asymmetry) > .01


def check_three_regimes():
    # The model consists of a single normalized intensity profile with
    # jumps proportional to r and a fixed second moment.
    s = .4
    variance = 1.5
    for ratio, bound in ((.001, .001), (.01, .01)):
        exponent = variance * (cmath.exp(1j * s * ratio) - 1 - 1j * s * ratio) / ratio**2
        assert abs(exponent + variance * s**2 / 2) < bound
    ratio = .8
    intensity = variance / ratio**2
    assert isclose(intensity * factorial(2) * (ratio**2 / 2), variance)
    for ratio in (1000., 10000.):
        exponent = variance * (cmath.exp(1j * s * ratio) - 1 - 1j * s * ratio) / ratio**2
        assert abs(exponent) < 1 / ratio


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    source = root / "radiation-retarded-source-weight" / "README.md"
    assert sha256(source.read_bytes()).hexdigest() == (
        "5b138e3150bff88ca4652b3e0536604be4dc37df43a5453fd895895ff0e718d8"
    )
    check_squeezed_expansion()
    check_ordered_expansion()
    check_three_regimes()
    print("Seventeen vacuum, ordered-product and transition fixtures passed")


if __name__ == "__main__":
    main()
