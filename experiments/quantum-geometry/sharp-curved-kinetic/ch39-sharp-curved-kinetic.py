"""Rational checks for the sharp lattice coercivity and its switching axis."""

from fractions import Fraction as Q
from itertools import product


def angular_weight(direction):
    return 4 - 11 * direction + 8 * direction**2


def mode_ratio(r0, u0, wave):
    x, y, z = wave
    r = r0 * (x * x + y * y)
    u = u0 * z * z
    return angular_weight(u / (r + u)) / (r + u)


def lattice_fixture(scale, transverse_spacing, axial_spacing, expected_axes):
    r0 = scale * transverse_spacing**2
    u0 = scale**-4 * axial_spacing**2
    expected = max(4 / r0, 1 / u0)
    maximizers = set()
    for wave in product(range(-4, 5), repeat=3):
        if wave == (0, 0, 0):
            continue
        ratio = mode_ratio(r0, u0, wave)
        assert ratio <= expected
        x, y, z = wave
        if (x or y) and z:
            assert ratio < expected
        if ratio == expected:
            maximizers.add(wave)
    assert maximizers == expected_axes
    return Q(25, 14) * expected / scale**2


def main():
    horizontal = {(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0)}
    axial = {(0, 0, 1), (0, 0, -1)}
    assert angular_weight(Q(11, 16)) == Q(7, 32)
    assert lattice_fixture(Q(1), Q(1), Q(1), horizontal) == Q(50, 7)
    assert lattice_fixture(Q(2), Q(1), Q(1), axial) == Q(50, 7)
    lattice_fixture(Q(1), Q(1), Q(1, 2), horizontal | axial)

    lo, hi = Q(1), Q(3)
    endpoint_bound = Q(25, 14) * max(4 / lo**3, hi**2)
    samples = (lo, Q(5, 4), Q(3, 2), Q(2), hi)
    for scale in samples:
        axes = horizontal if scale**5 < 4 else axial
        assert lattice_fixture(scale, Q(1), Q(1), axes) <= endpoint_bound
    assert lattice_fixture(hi, Q(1), Q(1), axial) == endpoint_bound
    print("Sharp axis, mixed-mode strictness, crossover and slab endpoint verified.")


if __name__ == "__main__":
    main()
