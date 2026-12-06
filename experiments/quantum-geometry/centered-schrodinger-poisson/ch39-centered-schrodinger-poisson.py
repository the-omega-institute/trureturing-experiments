"""Exact binding certificates without numerically evaluating a Green function."""

from fractions import Fraction
from itertools import product


ALPHA = Fraction(1, 4)
ORIGIN = (0, 0, 0)


def tent_kinetic_and_interaction_bound(radius, mass):
    s2 = Fraction(2 * radius**2 + 1, 3 * radius)
    s3 = Fraction(radius**2 + 1, 2 * radius)
    tent_kinetic = 6 * ALPHA * s2**2 / radius
    normalized_kinetic = mass * tent_kinetic / s2**3
    density_pairing = mass * (s3 / s2) ** 3
    interaction_lower = density_pairing**2 / tent_kinetic
    return normalized_kinetic, interaction_lower


def kinetic(field):
    zero = Fraction(0)
    total = 6 * ALPHA * sum(value**2 for value in field.values())
    for site, value in field.items():
        for axis in range(3):
            neighbor = list(site)
            neighbor[axis] += 1
            total -= 2 * ALPHA * value * field.get(tuple(neighbor), zero)
    return total


def verify_tent(radius):
    entries = {
        site: Fraction((radius - abs(site[0])) * (radius - abs(site[1])) *
                       (radius - abs(site[2])), radius**3)
        for site in product(range(1 - radius, radius), repeat=3)
    }
    norm_squared = sum(value**2 for value in entries.values())
    density_pairing = sum(value**3 for value in entries.values()) / norm_squared
    expected = tent_kinetic_and_interaction_bound(radius, Fraction(1))
    assert expected == (kinetic(entries) / norm_squared, density_pairing**2 / kinetic(entries))


def folding_gain_bound(coupling):
    left = {ORIGIN: Fraction(1)}
    right = {(1, 0, 0): Fraction(2)}
    folded = left | right
    kinetic_gain = kinetic(left) + kinetic(right) - kinetic(folded)
    assert kinetic_gain == 1
    # Positivity and the equations at zero and e_1 give this Green lower bound.
    green_neighbor_lower = 1 / (36 * ALPHA)
    return kinetic_gain + coupling * 4 * green_neighbor_lower


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable the exact checks.")

    for radius in range(1, 5):
        verify_tent(radius)

    for coupling, radius, certified_upper in (
        (Fraction(1), 32, Fraction(-1, 512)),
        (Fraction(1, 8), 256, Fraction(-1, 32768)),
        (Fraction(1, 32), 1024, Fraction(-1, 524288)),
    ):
        trial_kinetic, interaction_lower = tent_kinetic_and_interaction_bound(radius, Fraction(1))
        energy_upper = trial_kinetic - coupling * interaction_lower / 2
        assert energy_upper <= certified_upper < 0
        print(f"g = {coupling}, R = {radius}, energy is at most {certified_upper}.")

    gain = folding_gain_bound(Fraction(1, 8))
    assert gain == Fraction(19, 18)
    print(f"Folding two occupied parities lowers the test energy by at least {gain}.")


if __name__ == "__main__":
    main()
