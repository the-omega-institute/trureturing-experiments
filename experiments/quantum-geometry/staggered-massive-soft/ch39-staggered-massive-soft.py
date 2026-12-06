"""Reproduce the massive soft TT coefficient and uniform massless-limit bound."""

from decimal import Decimal, localcontext
from fractions import Fraction
from math import cos, pi, sin, sqrt


AXES = range(3)
SIGNS = (1, 1, -1, -1)


def decimal(value):
    return Decimal(value.numerator) / Decimal(value.denominator)


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


def invariant(first, second):
    return first[0] * second[0] - dot(first[1:], second[1:])


def invariant_table(momenta):
    return tuple(tuple(invariant(first, second) for second in momenta) for first in momenta)


def check_conservation(momenta, masses):
    assert all(momentum[0] > 0 for momentum in momenta)
    assert all(dot(component, SIGNS) == 0 for component in zip(*momenta, strict=True))
    table = invariant_table(momenta)
    assert all(table[i][i] == mass ** 2 for i, mass in enumerate(masses))
    assert all(dot(row, SIGNS) == 0 for row in table)
    return table


def pair_integral(s, mass_product):
    assert s >= mass_product > 0
    if s == mass_product:
        return decimal(1 / mass_product)
    discriminant = decimal((s - mass_product) * (s + mass_product)).sqrt()
    return ((decimal(s) + discriminant) / decimal(mass_product)).ln() / discriminant


def pair_kernel(s, mass_product):
    return decimal(s ** 2 - mass_product ** 2 / 2) * pair_integral(s, mass_product)


def massive_sum(table, masses):
    return sum(
        SIGNS[i] * SIGNS[j] * pair_kernel(s, masses[i] * masses[j])
        for i, row in enumerate(table) for j, s in enumerate(row)
    )


def log_sum(table, scale_squared):
    return sum(
        SIGNS[i] * SIGNS[j] * decimal(s) * decimal(s / scale_squared).ln()
        for i, row in enumerate(table) for j, s in enumerate(row) if s
    )


def opposite_beams(first_energy, second_energy, spatial_momentum):
    zero = Fraction(0)
    return (
        (first_energy, spatial_momentum, zero, zero),
        (second_energy, -spatial_momentum, zero, zero),
        (first_energy, zero, spatial_momentum, zero),
        (second_energy, zero, -spatial_momentum, zero),
    )


def boost_x(momentum):
    energy, px, py, pz = momentum
    beta, gamma = Fraction(3, 5), Fraction(5, 4)
    assert gamma ** 2 * (1 - beta ** 2) == 1
    return gamma * (energy + beta * px), gamma * (px + beta * energy), py, pz


def projected_squared_norm(momenta, direction):
    """Evaluate the spatial TT tensor directly and include the factor 1/8."""
    projection = tuple(int(i == j) - direction[i] * direction[j] for i in AXES for j in AXES)
    tensor = [0] * 9
    for sign, momentum in zip(SIGNS, momenta, strict=True):
        spatial = momentum[1:]
        longitudinal = dot(spatial, direction)
        transverse = tuple(spatial[i] - longitudinal * direction[i] for i in AXES)
        transverse_squared = dot(transverse, transverse)
        weight = sign / (momentum[0] - longitudinal)
        for i in AXES:
            for j in AXES:
                entry = i * 3 + j
                tensor[entry] += weight * (
                    transverse[i] * transverse[j] - transverse_squared * projection[entry] / 2
                )
    return dot(tensor, tensor) / 8


def angular_quadrature(momenta):
    """Midpoint quadrature with measure dΩ/(2π)^3."""
    polar_bins, azimuth_bins = 192, 384
    momenta = tuple(tuple(map(float, momentum)) for momentum in momenta)
    azimuths = tuple(
        (cos(phase), sin(phase))
        for phase in (2 * pi * (index + 0.5) / azimuth_bins for index in range(azimuth_bins))
    )
    total = 0.0
    for index in range(polar_bins):
        z = -1 + 2 * (index + 0.5) / polar_bins
        radius = sqrt(1 - z * z)
        for cos_phi, sin_phi in azimuths:
            direction = (radius * cos_phi, radius * sin_phi, z)
            total += projected_squared_norm(momenta, direction)
    return total / (2 * pi ** 2 * polar_bins * azimuth_bins)


def check_center_of_momentum():
    momenta = opposite_beams(*map(Fraction, (5, 5, 4)))
    masses = (Fraction(3),) * 4
    table = check_conservation(momenta, masses)
    assert table == ((9, 41, 25, 25), (41, 9, 25, 25), (25, 25, 9, 41), (25, 25, 41, 9))
    assert projected_squared_norm(momenta, (0, 0, 1)) == Fraction(256, 25)

    boosted = tuple(boost_x(momentum) for momentum in momenta)
    assert boosted == (
        (Fraction(37, 4), Fraction(35, 4), 0, 0),
        (Fraction(13, 4), Fraction(-5, 4), 0, 0),
        (Fraction(25, 4), Fraction(15, 4), 4, 0),
        (Fraction(25, 4), Fraction(15, 4), -4, 0),
    )
    assert check_conservation(boosted, masses) == table
    root = Decimal(34).sqrt()
    exact_sum = 18 + Decimal(3281) / 20 * Decimal(9).ln() - 1169 / root * ((25 + 4 * root) / 9).ln()
    assert abs(massive_sum(table, masses) - exact_sum) < Decimal("1e-70")
    expected = float(exact_sum) / (16 * pi ** 2)
    center = angular_quadrature(momenta)
    boosted_value = angular_quadrature(boosted)
    assert max(abs(center - expected), abs(boosted_value - expected)) < 3e-6
    print(f"Exact COM formula = {expected:.12f}")
    print(f"Direct angular quadrature, COM = {center:.12f}, boosted = {boosted_value:.12f}")
    print("The rational boost preserves the ordered invariant table and signed conservation exactly.")


def check_pair_bound(s, mass_product):
    ratio_squared = (mass_product / s) ** 2
    beta_squared = 1 - ratio_squared
    series_terms = 32
    lower = sum(
        (1 - beta_squared ** n) / (2 * n * (4 * n * n - 1))
        for n in range(1, series_terms + 1)
    )
    upper = lower + ratio_squared / (4 * (2 * series_terms + 1))
    error = decimal(s) * decimal(2 * s / mass_product).ln() - pair_kernel(s, mass_product)
    normalized_error = error / decimal(s)
    assert decimal(lower) <= normalized_error <= decimal(upper)
    assert 0 < error <= decimal(mass_product ** 2 / (4 * s))


def light_cone_momentum(plus, mass):
    minus = mass * mass / plus
    return (plus + minus) / 2, (plus - minus) / 2, Fraction(0), Fraction(0)


def check_collinear_pairs():
    series_count = 32
    first_moment = sum(Fraction(1, 2 * (4 * n * n - 1)) for n in range(1, series_count + 1))
    assert first_moment == Fraction(1, 4) * (1 - Fraction(1, 2 * series_count + 1))
    first = (Fraction(5, 2), Fraction(3, 2), 0, 0)
    second = (Fraction(25, 4), Fraction(15, 4), 0, 0)
    assert (invariant(first, first), invariant(second, second)) == (4, 25)
    s = invariant(first, second)
    assert s == 10
    assert pair_integral(s, Fraction(10)) == Decimal("0.1")
    assert pair_kernel(s, Fraction(10)) == 5
    check_pair_bound(s, Fraction(10))

    for epsilon in (Fraction(1, 5), Fraction(1, 100), Fraction(1, 10000)):
        first_mass, second_mass = epsilon, epsilon ** 3
        first = light_cone_momentum(Fraction(2), first_mass)
        second = light_cone_momentum(Fraction(4), second_mass)
        assert invariant(first, first) == first_mass ** 2
        assert invariant(second, second) == second_mass ** 2
        s = invariant(first, second)
        assert s == first_mass ** 2 + second_mass ** 2 / 4
        check_pair_bound(s, first_mass * second_mass)
    print("The exact first-moment tail brackets the pair error at common velocity and in unequal-rate collinear limits.")


def energy_mass(plus, spatial_momentum):
    minus = spatial_momentum ** 2 / plus
    return (plus + minus) / 2, (plus - minus) / 2


def check_unequal_mass_limit():
    spatial_momentum = Fraction(4)
    limit_event = opposite_beams(spatial_momentum, spatial_momentum, spatial_momentum)
    limit = log_sum(invariant_table(limit_event), Fraction(7, 3))
    distances = []
    for epsilon in (Fraction(1, 10), Fraction(1, 100), Fraction(1, 1000)):
        first_energy, first_mass = energy_mass(spatial_momentum + epsilon, spatial_momentum)
        second_energy, second_mass = energy_mass(spatial_momentum + epsilon ** 3, spatial_momentum)
        momenta = opposite_beams(first_energy, second_energy, spatial_momentum)
        masses = (first_mass, second_mass, first_mass, second_mass)
        assert first_mass > second_mass > 0
        table = check_conservation(momenta, masses)
        massive = massive_sum(table, masses)
        reduced = log_sum(table, Fraction(7, 3))
        assert abs(reduced - log_sum(table, Fraction(1))) < Decimal("1e-70")
        assert abs(massive - reduced) <= decimal(sum(masses) ** 2 / 4)
        distances.append(abs(massive - limit))
    assert distances[0] > distances[1] > distances[2]
    print(f"Conserved unequal-mass family satisfies the summed bound and approaches massless W = {float(limit) / (16 * pi ** 2):.12f}.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    with localcontext() as context:
        context.prec = 85
        check_center_of_momentum()
        check_collinear_pairs()
        check_unequal_mass_limit()
