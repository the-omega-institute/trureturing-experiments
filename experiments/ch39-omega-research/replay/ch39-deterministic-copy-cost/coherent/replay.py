#!/usr/bin/env python3
"""Replay the spin reduction and calibration with exact rational arithmetic."""

from fractions import Fraction
from math import comb
from pathlib import Path
import json
import sys


HALF = Fraction(1, 2)
IDENTITY_HALF = (HALF, Fraction(0), HALF)


def multiplicity(copies, index):
    return comb(copies, index) - (comb(copies, index - 1) if index else 0)


def spin_multiplier(copies, determinant):
    assert copies > 0 and copies % 2 == 1
    powers = [Fraction(1)]
    symmetric_weights = [Fraction(1), Fraction(1)]
    for _ in range(copies // 2):
        powers.append(powers[-1] * determinant)
    for _ in range(2, copies + 1):
        symmetric_weights.append(symmetric_weights[-1] - determinant * symmetric_weights[-2])

    trace = multiplier = Fraction(0)
    for index in range(copies // 2 + 1):
        size = copies - 2 * index
        weight = multiplicity(copies, index) * powers[index]
        trace += weight * symmetric_weights[size]
        for excitations in range(size // 2 + 1):
            difference = size - 2 * excitations
            multiplier += (weight * Fraction(difference, size) * powers[excitations]
                           * symmetric_weights[difference - 1])
    assert trace == 1
    return multiplier


def check_spin_multiplier():
    # Direct eigenbasis sum independent of the symmetric-polynomial recurrence.
    for copies in (1, 3, 5, 9, 15):
        for q in (Fraction(1, 4), Fraction(1, 13), Fraction(1, 77)):
            p = 1 - q
            excitation = Fraction(0)
            for index in range(copies // 2 + 1):
                size = copies - 2 * index
                for h in range(size + 1):
                    weight = multiplicity(copies, index) * p**(copies-index-h) * q**(index+h)
                    excitation += weight * Fraction(h, size)
            assert spin_multiplier(copies, p*q) * (p-q) == 1 - 2*excitation


def reporting_probabilities(plus_probabilities, copies):
    reported = []
    for count in range(copies + 1):
        empirical = Fraction(count, copies)
        reported.append(min(range(len(plus_probabilities)),
                            key=lambda label: abs(plus_probabilities[label] - empirical)))
    assert set(reported) == set(range(len(plus_probabilities)))

    rows = []
    for probability in plus_probabilities:
        plus = probability.numerator
        minus = probability.denominator - plus
        weight = minus**copies
        counts = [0] * len(plus_probabilities)
        for count, label in enumerate(reported):
            counts[label] += weight
            if count != copies:
                weight, remainder = divmod(weight * (copies-count) * plus, (count+1) * minus)
                assert remainder == 0
        total = probability.denominator**copies
        assert sum(counts) == total
        rows.append([Fraction(count, total) for count in counts])
    return rows


def solve(matrix, target):
    augmented = [row + [value] for row, value in zip(matrix, target, strict=True)]
    dimension = len(augmented)
    for column in range(dimension):
        pivot = next(index for index in range(column, dimension) if augmented[index][column])
        augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
        divisor = augmented[column][column]
        augmented[column] = [entry / divisor for entry in augmented[column]]
        for row in range(dimension):
            if row != column:
                factor = augmented[row][column]
                augmented[row] = [
                    entry - factor * pivot_entry
                    for entry, pivot_entry in zip(augmented[row], augmented[column], strict=True)
                ]
    return [row[-1] for row in augmented]


def scale_bloch(matrix, multiplier):
    return tuple(center + multiplier * (entry - center)
                 for entry, center in zip(matrix, IDENTITY_HALF, strict=True))


def normalized_square(matrix):
    upper, off_diagonal, lower = matrix
    trace = upper**2 + 2*off_diagonal**2 + lower**2
    return ((upper**2 + off_diagonal**2)/trace,
            (upper + lower)*off_diagonal/trace,
            (lower**2 + off_diagonal**2)/trace)


def replay(case):
    x = Fraction(case["x"])
    r = Fraction(case["r"])
    spin_copies = case["spin_copies"]
    measurement_copies = case["measurement_copies"]
    assert 0 < r < 1 and x > 0
    slopes = [Fraction(slope) for slope in case["slopes"]]
    assert len(set(slopes)) == len(slopes) >= 2 and min(slopes) > 0

    inputs = []
    spin_outputs = []
    multipliers = []
    target_strengths = []
    for slope in slopes:
        t = slope*x
        rho = (1/(1+t*t), r*t/(1+t*t), t*t/(1+t*t))
        determinant = rho[0]*rho[2] - rho[1]**2
        multiplier = spin_multiplier(spin_copies, determinant)
        inputs.append(rho)
        spin_outputs.append(scale_bloch(rho, multiplier))
        multipliers.append(multiplier)
        target_strengths.append(1 - 1/((1-2*determinant)*multiplier))
    assert all(0 < strength < 1 for strength in target_strengths)
    reporting = reporting_probabilities([HALF + rho[1] for rho in inputs], measurement_copies)
    depolarizations = solve(reporting, target_strengths)
    assert all(0 < strength < Fraction(2, 3) for strength in depolarizations)

    outputs = []
    for probabilities, rho, spin_output in zip(reporting, inputs, spin_outputs, strict=True):
        conditional = [scale_bloch(spin_output, 1-strength) for strength in depolarizations]
        output = tuple(sum(probability * state[entry] for probability, state in
                           zip(probabilities, conditional, strict=True)) for entry in range(3))
        assert output == normalized_square(rho)
        outputs.append(output)
    return {
        "inputs": case,
        "total_copies": spin_copies + measurement_copies,
        "spin_multipliers": multipliers,
        "reporting_probabilities": reporting,
        "label_target_depolarizations": target_strengths,
        "applied_depolarizations": depolarizations,
        "minimum_bell_overlap": 1 - Fraction(3, 4) * max(depolarizations),
        "exact_output_entries_00_01_11": outputs,
    }


def main():
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    cases = json.loads(Path(sys.argv[1]).read_text())
    check_spin_multiplier()
    certificates = [replay(case) for case in cases]
    print(json.dumps(certificates, indent=2, default=str))


if __name__ == "__main__":
    main()
