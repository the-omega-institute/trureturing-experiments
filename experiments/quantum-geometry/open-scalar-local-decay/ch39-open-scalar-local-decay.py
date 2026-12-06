"""Replay finite-support data for the centered scalar on an infinite grid."""

from fractions import Fraction
from itertools import chain


ORIGIN = (0, 0, 0)
ZERO = Fraction(0)
SPATIAL_STEP = 2
TIME_STEP = 1
WEIGHT = Fraction(TIME_STEP, SPATIAL_STEP) ** 2


def neighbors(site):
    for axis in range(3):
        for direction in (-1, 1):
            shifted = list(site)
            shifted[axis] += direction
            yield tuple(shifted)


def stencil_support(field):
    return set(field).union(chain.from_iterable(neighbors(site) for site in field))


def adjacent_time(current, other, center_coefficient):
    result = {}
    for site in stencil_support(current).union(other):
        value = center_coefficient * current.get(site, ZERO) - other.get(site, ZERO)
        value += WEIGHT * sum(current.get(neighbor, ZERO) for neighbor in neighbors(site))
        if value:
            result[site] = value
    return result


def energy_density(previous, current, following, site):
    value = current.get(site, ZERO)
    time_term = value**2 - following.get(site, ZERO) * previous.get(site, ZERO)
    space_term = sum(current.get(neighbor, ZERO) ** 2 - value**2 for neighbor in neighbors(site))
    return time_term / (8 * TIME_STEP**2) + space_term / (16 * SPATIAL_STEP**2)


def energy_current(forward, backward):
    neighbor = (1, 0, 0)
    plus_plus, plus_minus = forward.get(neighbor, ZERO), forward.get(ORIGIN, ZERO)
    minus_plus, minus_minus = backward.get(neighbor, ZERO), backward.get(ORIGIN, ZERO)
    point_split = -(plus_plus * minus_minus - plus_minus * minus_plus)
    improvement = plus_plus**2 - plus_minus**2 - minus_plus**2 + minus_minus**2
    return (2 * point_split + improvement) / (16 * TIME_STEP * SPATIAL_STEP)


def initial_energy(left, right, center_coefficient):
    norm_sum = sum(value**2 for value in chain(left.values(), right.values()))
    applied_left = adjacent_time(left, {}, center_coefficient)
    coupling = sum(value * applied_left.get(site, ZERO) for site, value in right.items())
    return (norm_sum - coupling) / (8 * TIME_STEP**2)


def verify_time_parity(left, right, mass_squared, expected_sum, expected_points):
    center_coefficient = 2 - 4 * TIME_STEP**2 * mass_squared - 6 * WEIGHT
    previous = adjacent_time(left, right, center_coefficient)
    current = left
    following = right
    assert initial_energy(left, right, center_coefficient) == expected_sum
    observations = []
    for _ in range(7):
        support = stencil_support(current).union(set(previous).intersection(following))
        local = {
            site: energy_density(previous, current, following, site)
            for site in support
        }
        assert sum(local.values(), ZERO) == expected_sum
        observations.append(local.get(ORIGIN, ZERO))
        previous, current = current, following
        following = adjacent_time(current, previous, center_coefficient)
    assert observations[:len(expected_points)] == expected_points
    return observations


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable the exact checks.")

    impulse = {ORIGIN: Fraction(1)}
    for mass_squared, expected_even_sum, expected_even_points, expected_current in (
        (Fraction(0), Fraction(3, 16), (3, 3, 63), Fraction(5, 512)),
        (Fraction(1, 4), Fraction(5, 16), (7, 7, 31), Fraction(-27, 512)),
    ):
        first, second, third = expected_even_points
        even = verify_time_parity(
            impulse, impulse, mass_squared, expected_even_sum,
            [Fraction(first, 32), Fraction(second, 32), Fraction(third, 512)],
        )
        odd = verify_time_parity(
            {}, {ORIGIN: Fraction(2)}, mass_squared, Fraction(1, 2),
            [Fraction(1, 2), Fraction(1, 8), Fraction(31, 128)],
        )
        center_coefficient = 2 - 4 * TIME_STEP**2 * mass_squared - 6 * WEIGHT
        even_four = adjacent_time(impulse, impulse, center_coefficient)
        current = energy_current(even_four, impulse)
        assert current == expected_current
        print(f"m^2 = {mass_squared}, global stability parameter = {3 * WEIGHT + mass_squared}")
        print(f"  Even raw energy sum = {expected_even_sum}, origin samples = {even[:3]}")
        print(f"  Odd raw energy sum = 1/2, origin samples = {odd[:3]}")
        print(f"  Mixed energy current at n=3 and fine index e_1 = {current}")
    print("Checked point-split energy sums on 28 open-lattice time slices.")


if __name__ == "__main__":
    main()
