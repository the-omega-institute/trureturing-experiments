"""Exact pair budgets and the sharp middle mismatch for a three-cut bath."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product


MOMENTA_SQUARED = (1, 2, 3)
CUTS = ((Fraction(9, 4), Fraction(11, 4)),
        (Fraction(23, 8), Fraction(25, 8)),
        (Fraction(13, 4), Fraction(15, 4)))


def species(left_t, right_t, left_x, right_x):
    speed_squared = (right_x - left_x) / (right_t - left_t)
    mass_squared = left_x - speed_squared * left_t
    return speed_squared, mass_squared


def test_pairwise_cone_budgets():
    minimum_masses = (Fraction(11, 8), Fraction(3, 2), Fraction(9, 8))
    expected_speed_ranges = (
        (Fraction(1, 8), Fraction(7, 8)),
        (Fraction(1, 4), Fraction(3, 4)),
        (Fraction(1, 8), Fraction(7, 8)),
    )
    radius = Fraction(1, 64)
    wave_margin = Fraction(1, 2)
    atom_weight = wave_margin / 8
    smooth_weight = wave_margin * (Fraction(1, 8) - 2 * radius)
    for pair, speed_range, min_mass in zip(combinations(range(3), 2),
                                           expected_speed_ranges, minimum_masses):
        i, j = pair
        a, b = MOMENTA_SQUARED[i], MOMENTA_SQUARED[j]
        exact = [species(a, b, x, y) for x, y in product(CUTS[i], CUTS[j])]
        assert (min(s for s, _ in exact), max(s for s, _ in exact)) == speed_range
        assert min(m for _, m in exact) == min_mass
        assert all(atom_weight / (1 - s) <= wave_margin for s, _ in exact)
        for x, y, dx, dy in product(CUTS[i], CUTS[j], (-radius, radius), (-radius, radius)):
            speed, mass = species(a, b, x + dx, y + dy)
            assert 0 < speed < 1 and mass > 0
            assert smooth_weight / (1 - speed) <= wave_margin


def test_every_endpoint_coupling():
    outer_left, target_middle, outer_right = CUTS
    possible_middle = {(x + y) / 2 for x, y in product(outer_left, outer_right)}
    gap = min(abs(x - y) for x, y in product(possible_middle, target_middle))
    assert gap == Fraction(1, 8)
    # Every coupling of two fair signs has a single free parameter.
    for equal_sign_mass in (Fraction(0), Fraction(1, 5), Fraction(1, 2)):
        law = defaultdict(Fraction)
        transport_cost = Fraction(0)
        for i, j in product(range(2), repeat=2):
            mass = equal_sign_mass if i == j else Fraction(1, 2) - equal_sign_mass
            value = (outer_left[i] + outer_right[j]) / 2
            law[value] += mass
            destination = target_middle[i]
            transport_cost += mass * abs(value - destination)
        assert law[Fraction(11, 4)] == law[Fraction(13, 4)] == equal_sign_mass
        assert transport_cost == gap
    assert gap - 2 * Fraction(1, 64) == Fraction(3, 32)


if __name__ == "__main__":
    test_pairwise_cone_budgets()
    test_every_endpoint_coupling()
    print("Every pair meets the cone budget. The sharp three-cut mismatch is 1/8.")
