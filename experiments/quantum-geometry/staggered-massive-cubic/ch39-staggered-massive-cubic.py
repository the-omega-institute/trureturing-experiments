"""Exact finite diagnostics for equal-mass staggered cubic phases."""

from fractions import Fraction as Q
from itertools import product


AXES = range(3)
PERIOD = 4
ZERO = (0, 0, 0)
NYQUIST = (2, 2, 2)
HALF_SINES_SQUARED = (Q(0), Q(1, 2), Q(1), Q(1, 2))
FOURTH_ROOTS = (1, 1j, -1, -1j)
SIGNS = tuple(product((-1, 1), repeat=2))
SPACING = 2


def phase_cosine(momentum, mass):
    shell = mass + sum(HALF_SINES_SQUARED[part % PERIOD] / 4 for part in momentum)
    return 1 - 2 * shell


def gram_determinant(first, second, third):
    return 1 + 2 * first * second * third - first**2 - second**2 - third**2


def check_phase_scan():
    momenta = tuple(product(range(PERIOD), repeat=3))
    strict_count, endpoint_count = 0, 0
    minimum = Q(1)
    for graviton in momenta:
        if graviton == ZERO:
            continue
        third = phase_cosine(graviton, Q(0))
        for scalar in momenta:
            other = tuple((k - p) % PERIOD for k, p in zip(graviton, scalar))
            # For three real angles in [0, π], determinant zero is equivalent to
            # cos(third angle) = cos(first angle ± second angle).
            strict = gram_determinant(
                phase_cosine(scalar, Q(1, 16)), phase_cosine(other, Q(1, 16)), third
            )
            assert strict > 0
            minimum = min(minimum, strict)
            strict_count += 1

            endpoint = gram_determinant(
                phase_cosine(scalar, Q(1, 4)), phase_cosine(other, Q(1, 4)), third
            )
            assert endpoint >= 0
            assert (endpoint == 0) == (scalar == NYQUIST or other == NYQUIST)
            endpoint_count += endpoint == 0
    assert strict_count == 4032 and endpoint_count == 126
    assert phase_cosine(ZERO, Q(1, 16)) == Q(7, 8)
    print(f"Strict scan: {strict_count} triads, positive minimum determinant {minimum}.")
    print(f"CFL endpoint: {endpoint_count} phase aliases, each with a Nyquist scalar.")


def shift(point, axis, distance):
    moved = list(point)
    moved[axis] += distance
    return tuple(moved)


def character(momentum, point):
    # Angles here are units of π and coordinates are doubled. Roots are exact
    # Gaussian integers, stored as Python numbers with components 0 or ±1.
    return FOURTH_ROOTS[sum(frequency * coordinate
                            for frequency, coordinate in zip(momentum, point)) % 4]


def staggered_pairing(left, right, polarization, representative=None):
    total = tuple(p + q for p, q in zip(left, right))
    if representative is None:
        representative = total
    pairing = Q(0)
    for i, j in product(AXES, repeat=2):
        sites = [range((axis == i) ^ (axis == j), 2 * PERIOD, 2) for axis in AXES]
        coefficient = Q(0)
        for point in product(*sites):
            bilocal = 0
            for first, second in SIGNS:
                forward = shift(shift(point, i, first), j, second)
                backward = shift(shift(point, i, -first), j, -second)
                bilocal += first * second * character(left, forward) * character(right, backward)
            weighted = -bilocal * character(tuple(-k for k in representative), point)
            assert weighted.imag == 0 and weighted.real == int(weighted.real)
            coefficient += Q(int(weighted.real), 4 * SPACING**2)
        pairing += coefficient * polarization[i][j] / PERIOD**3
    return pairing


def check_vertices():
    # Signed scalar waves at π(1,0,0) and π(0,-1,0). The negative second sign
    # is the creation placement for the number-transfer interaction.
    first, second = (1, 0, 0), (0, -1, 0)
    polarization = ((1, 1, 0), (1, 1, 0), (0, 0, -2))
    assert sum(polarization[i][i] for i in AXES) == 0
    assert all(row[0] - row[1] == 0 for row in polarization)
    assert staggered_pairing(first, second, polarization) == 1
    assert staggered_pairing(second, first, polarization) == 1
    assert staggered_pairing(first, second, polarization, (-1, 1, 0)) == 1
    assert phase_cosine((2, 0, 0), Q(1, 16)) == phase_cosine((0, 2, 0), Q(1, 16)) == Q(3, 8)
    assert phase_cosine((2, 2, 0), Q(0)) == 0
    assert sum(value**2 for row in polarization for value in row) == 8
    multiplier = 1j
    partial_sums = [0j]
    for index in range(8):
        partial_sums.append(partial_sums[-1] + multiplier**index)
    squared_sums = tuple(value.real**2 + value.imag**2 for value in partial_sums)
    assert squared_sums == (0, 1, 2, 1, 0, 1, 2, 1, 0)
    print("Strict nonzero normalized TT contraction 1/sqrt(8), multiplier i.")

    # At the endpoint the three angles are π, 2π/3, π/3. The first is the
    # inadmissible positive-frequency scalar oscillator.
    assert phase_cosine(NYQUIST, Q(1, 4)) == -1
    assert phase_cosine((0, 2, 2), Q(1, 4)) == -Q(1, 2)
    assert phase_cosine((2, 0, 0), Q(0)) == Q(1, 2)
    for transverse in (
        ((0, 0, 0), (0, 1, 0), (0, 0, -1)),
        ((0, 0, 0), (0, 0, 1), (0, 1, 0)),
    ):
        assert staggered_pairing((1, 1, 1), (0, -1, -1), transverse) == 0
        assert staggered_pairing((1, 1, 1), (0, 1, 1), transverse, (1, 0, 0)) == 0
    print("Endpoint alias (π, 2π/3, π/3): both physical TT contractions vanish.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_phase_scan()
    check_vertices()
