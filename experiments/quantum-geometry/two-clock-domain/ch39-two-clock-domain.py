#!/usr/bin/env python3
"""Exact finite-mode checks for weighted Bogoliubov domains."""

from collections import defaultdict
from fractions import Fraction


def add_action(total, vector, mode, amplitude, creation):
    """Apply a creation or annihilation operator in a monomial basis."""
    for occupation, value in vector.items():
        count = occupation[mode]
        if creation or count:
            changed = list(occupation)
            changed[mode] += 1 if creation else -1
            coefficient = 1 if creation else count
            total[tuple(changed)] += amplitude * coefficient * value


def transformed_number(vector, weights, transforms):
    total = defaultdict(Fraction)
    for mode, (weight, (alpha, beta)) in enumerate(zip(weights, transforms)):
        first = defaultdict(Fraction)
        add_action(first, vector, mode, alpha, False)
        add_action(first, vector, mode, beta, True)
        add_action(total, first, mode, weight * alpha, True)
        add_action(total, first, mode, weight * beta, False)
    return {key: value for key, value in total.items() if value}


def normal_ordered_number(vector, weights, transforms):
    total = defaultdict(Fraction)
    for occupation, value in vector.items():
        for mode, (weight, (alpha, beta)) in enumerate(zip(weights, transforms)):
            count = occupation[mode]
            total[occupation] += weight * ((1 + 2 * beta**2) * count + beta**2) * value
            created = list(occupation)
            created[mode] += 2
            total[tuple(created)] += weight * alpha * beta * value
            if count >= 2:
                annihilated = list(occupation)
                annihilated[mode] -= 2
                total[tuple(annihilated)] += weight * alpha * beta * count * (count - 1) * value
    return {key: value for key, value in total.items() if value}


def test_occupation_row():
    parameters = (Fraction(1, 3), Fraction(-1, 4), Fraction(1, 7))
    weights = (1, 4, 9)
    transforms = [((1 + t**2) / (1 - t**2), 2 * t / (1 - t**2)) for t in parameters]
    assert all(alpha**2 - beta**2 == 1 for alpha, beta in transforms)
    eta = (1, 0, 0)
    vector = {eta: Fraction(5, 8), (1, 2, 0): Fraction(1, 7),
              (1, 4, 0): Fraction(-1, 9), (1, 2, 2): Fraction(1, 11)}
    transformed = transformed_number(vector, weights, transforms)
    assert transformed == normal_ordered_number(vector, weights, transforms)

    _, (alpha, beta) = weights[1], transforms[1]
    r_one = weights[1] * alpha * beta
    alpha, beta = transforms[2]
    r_two = weights[2] * alpha * beta
    alpha, beta = transforms[0]
    diagonal = weights[0] * (1 + 3 * beta**2)
    diagonal += weights[1] * (2 + 5 * transforms[1][1]**2)
    diagonal += weights[2] * transforms[2][1]**2
    expected = (diagonal * vector[(1, 2, 0)] + r_one * vector[eta]
                + 12 * r_one * vector[(1, 4, 0)] + 2 * r_two * vector[(1, 2, 2)])
    assert transformed[(1, 2, 0)] == expected
    print("Exact nontrivial occupation row agrees with the pair-creation decomposition.")


def test_gravitating_weights():
    density = Fraction(3, 2)
    shift = Fraction(2, 3)
    lower_operator_cost = shift**2 / 4
    for cutoff in (8, 32, 128):
        occupation_cost = Fraction(0)
        form_cost = Fraction(0)
        operator_cost = Fraction(0)
        for n in range(1, cutoff + 1):
            weight = n**2 / density
            beta_squared = (density * shift / (2 * n**2))**2
            occupation_cost += 2 * beta_squared
            form_cost += 2 * weight * beta_squared
            operator_cost += 2 * weight**2 * (1 + beta_squared) * beta_squared
        assert occupation_cost < (density * shift)**2
        assert form_cost < density * shift**2
        assert operator_cost > 2 * cutoff * lower_operator_cost
        print(f"N={cutoff:3d}, pairing squared norm {float(operator_cost):.9f}")


if __name__ == "__main__":
    test_occupation_row()
    test_gravitating_weights()
