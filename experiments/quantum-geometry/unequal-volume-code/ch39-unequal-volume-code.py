"""Exact finite-difference checks for unequal-gap volume-clock codes."""

from fractions import Fraction
from math import gcd, isqrt


def roots_for_cube(baseline: int, gaps: tuple[int, int, int]) -> list[int]:
    energies = [
        baseline + sum(gap for bit, gap in enumerate(gaps) if word & (1 << bit))
        for word in range(8)
    ]
    roots = [isqrt(energy) for energy in energies]
    assert all(root**2 == energy for root, energy in zip(roots, energies))
    return roots


def multilinear_coefficients(roots: list[int]) -> list[int]:
    coefficients = roots.copy()
    for bit in (1, 2, 4):
        for word in range(8):
            if word & bit:
                coefficients[word] -= coefficients[word ^ bit]
    return coefficients


def main() -> None:
    roots = roots_for_cube(14400, (106704, 426496, 482625))
    assert roots == [120, 348, 664, 740, 705, 777, 961, 1015]
    coefficients = multilinear_coefficients(roots)
    assert coefficients == [120, 228, 544, -152, 585, -156, -288, 134]
    pair_gcd = gcd(coefficients[3], coefficients[5], coefficients[6])
    joint_gcd = gcd(pair_gcd, coefficients[7])
    assert (pair_gcd, joint_gcd) == (4, 2)
    first_hold_in_pi_units = Fraction(1, joint_gcd)
    relative_roots = [
        root - coefficients[0] - sum(coefficients[bit] for bit in (1, 2, 4) if word & bit)
        for word, root in enumerate(roots)
    ]
    assert all((phase * first_hold_in_pi_units) % 2 == (word == 7)
               for word, phase in enumerate(relative_roots))

    control = multilinear_coefficients(roots_for_cube(1, (528, 840, 840)))
    assert (gcd(control[3], control[5], control[6]), control[7]) == (2, 12)
    centered_phase_bound = (Fraction(1, roots[0]) - Fraction(1, roots[-1])) / 8
    assert centered_phase_bound == Fraction(179, 194880) < Fraction(1, 960)
    assert 1 - 4 * centered_phase_bound > Fraction(3, 4)
    print("exact CCZ on the energy fiber at pi/2")
    print(f"half diamond distance at most {centered_phase_bound} pi for shape energy <= 1")


if __name__ == "__main__":
    main()
