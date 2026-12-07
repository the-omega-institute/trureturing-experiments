"""Exact momentum and phase arithmetic for a moving torus reference."""

from fractions import Fraction
from math import factorial, prod


def charge_square(quanta, momentum):
    return sum((quanta * coordinate) ** 2 for coordinate in momentum)


def phase_difference(momentum, t, earlier, mass):
    """Coefficients of the phase angles, with time measured from the epoch."""
    charge_zero, charge_one, charge_two = (
        charge_square(quanta, momentum) for quanta in range(3)
    )
    first = t * (charge_two - charge_one) + earlier * (charge_one - charge_zero)
    second = t * (charge_one - charge_zero) + earlier * (charge_two - charge_one)
    return first / (2 * mass), second / (2 * mass)


def main():
    momentum = (1, 0, 0)
    assert [charge_square(n, momentum) for n in range(3)] == [0, 1, 4]
    assert prod(occupation + 1 for occupation in range(2)) == 2
    first, second = phase_difference(momentum, Fraction(1), Fraction(0), 1)
    assert (first, second) == (Fraction(3, 2), Fraction(1, 2))
    fourth_root_over_i = {1: 1, 3: -1}
    assert fourth_root_over_i[int(2 * first)] - fourth_root_over_i[int(2 * second)] == -2
    first, second = phase_difference((3, 0, 4), Fraction(5, 9), Fraction(2, 9), 7)
    coefficients = [(first**n - second**n) / factorial(n) for n in range(5)]
    assert coefficients[0] == 0
    assert coefficients[1] == Fraction(25, 21)
    assert coefficients[2] != 0
    both_at_epoch = phase_difference(momentum, Fraction(0), Fraction(0), 1)
    same_reading = phase_difference(momentum, Fraction(3, 5), Fraction(3, 5), 1)
    assert both_at_epoch[0] == both_at_epoch[1] and same_reading[0] == same_reading[1]
    print("Invariant charges, fourth-root phase readout and leading recoil term verified.")


if __name__ == "__main__":
    main()
