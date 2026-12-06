"""Exact replay of flux and centered tidal identities on coarse cubes."""

from fractions import Fraction
from itertools import product


PARITIES = tuple(product(range(2), repeat=3))
CUBE = tuple(product(range(-1, 2), repeat=3))
LEVELS = tuple(Fraction(level, 51) for level in (44, 10, 4, 2))
ORIGIN = (0, 0, 0)


def shift(site, axis, distance):
    moved = list(site)
    moved[axis] += distance
    return tuple(moved)


def centered_difference(field, site, axis):
    return (field(shift(site, axis, 1)) - field(shift(site, axis, -1))) / 2


def electric(field, site, first_axis, second_axis):
    def second_difference(location):
        return centered_difference(field, location, second_axis)

    return -centered_difference(second_difference, site, first_axis) / 4


def verify_fixture(masses):
    potential = {}
    for parity, mass in masses.items():
        for coarse in CUBE:
            site = tuple(bit + 2 * coordinate for bit, coordinate in zip(parity, coarse))
            shell = sum(coordinate != 0 for coordinate in coarse)
            potential[site] = LEVELS[shell] * mass

    def value(site):
        return potential.get(site, Fraction(0))

    fluxes = {}
    for parity, mass in masses.items():
        domain = {
            tuple(bit + 2 * coordinate for bit, coordinate in zip(parity, coarse))
            for coarse in CUBE
        }
        flux = Fraction(0)
        for site in domain:
            neighbors = tuple(
                shift(site, axis, step) for axis in range(3) for step in (-2, 2)
            )
            laplacian = sum(value(site) - value(neighbor) for neighbor in neighbors) / 4
            assert laplacian == (mass if site == parity else 0)
            for neighbor in neighbors:
                if neighbor not in domain:
                    flux += 2 * (value(site) - value(neighbor))
        assert flux == 8 * mass
        fluxes[parity] = flux

    for parity in PARITIES:
        for first_axis in range(3):
            diagonal_site = shift(parity, first_axis, 2)
            diagonal = electric(value, diagonal_site, first_axis, first_axis)
            assert diagonal == -masses[parity] / 34
            for second_axis in range(first_axis + 1, 3):
                mixed_site = shift(shift(parity, first_axis, 1), second_axis, 1)
                mixed = electric(value, mixed_site, first_axis, second_axis)
                assert mixed == -7 * masses[parity] / 204
                assert electric(value, mixed_site, second_axis, first_axis) == mixed

    return fluxes


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable the exact checks.")

    concentrated = {parity: Fraction(parity == ORIGIN) for parity in PARITIES}
    balanced = dict.fromkeys(PARITIES, Fraction(1, 8))
    signed = {parity: Fraction(index - 3, 3) for index, parity in enumerate(PARITIES)}
    assert sum(concentrated.values()) == sum(balanced.values()) == 1
    assert tuple(verify_fixture(concentrated).values()) == (8, 0, 0, 0, 0, 0, 0, 0)
    assert tuple(verify_fixture(balanced).values()) == (1,) * 8
    verify_fixture(signed)
    print("Checked 648 exact Poisson site equations across three fixtures.")
    print("Unit mass in one coset yields fluxes (8, 0, 0, 0, 0, 0, 0, 0).")
    print("Balanced unit mass yields fluxes (1, 1, 1, 1, 1, 1, 1, 1).")
    print("Diagonal and mixed electric curvature match the exact parity responses.")


if __name__ == "__main__":
    main()
