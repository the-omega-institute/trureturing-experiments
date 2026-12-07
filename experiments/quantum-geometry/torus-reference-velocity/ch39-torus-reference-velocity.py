"""Exact momentum and spacetime-support fixtures for the recoil limit."""

from fractions import Fraction


def add(first, second):
    return tuple(a + b for a, b in zip(first, second))


def scale(factor, vector):
    return tuple(factor * component for component in vector)


def inner(first, second):
    return sum(a * b for a, b in zip(first, second))


def kinetic_increment(momentum, transfer):
    outgoing = add(momentum, transfer)
    return inner(outgoing, outgoing) - inner(momentum, momentum)


def check_shifted_kinetic_phase():
    mass = Fraction(17, 3)
    velocity = (Fraction(2, 5), Fraction(-3, 7), Fraction(1, 3))
    momentum = (5, -2, 1)
    first_transfer = (-1, 3, 2)
    second_transfer = (2, 1, -1)
    centered_momentum = add(momentum, scale(-mass, velocity))
    for transfer in (first_transfer, second_transfer):
        assert kinetic_increment(momentum, transfer) == (
            2 * inner(momentum, transfer) + inner(transfer, transfer)
        )
        original_phase_rate = kinetic_increment(momentum, transfer) / (2 * mass)
        boosted_phase_rate = inner(velocity, transfer)
        centered_phase_rate = kinetic_increment(centered_momentum, transfer) / (2 * mass)
        assert original_phase_rate == boosted_phase_rate + centered_phase_rate

    first_time = Fraction(5, 7)
    second_time = Fraction(-1, 2)
    first_then_second = (
        first_time * kinetic_increment(momentum, first_transfer)
        + second_time * kinetic_increment(add(momentum, first_transfer), second_transfer)
    ) / (2 * mass)
    second_then_first = (
        second_time * kinetic_increment(momentum, second_transfer)
        + first_time * kinetic_increment(add(momentum, second_transfer), first_transfer)
    ) / (2 * mass)
    assert first_then_second - second_then_first == (
        (second_time - first_time) * inner(first_transfer, second_transfer) / mass
    )


def check_nonuniform_creation():
    # Time increment π and unit transfer and limiting velocity along x.
    # All exponents in this fixture are in units of π.
    transfer = (1, 0, 0)
    for spectator_label in (2, 10, 100):
        momentum = (spectator_label, 0, 0)
        mass = Fraction(spectator_label) + Fraction(1, 2)
        creation_phase = kinetic_increment(momentum, transfer) / (2 * mass)
        assert creation_phase == 1  # exp(iπ) = -1 at every selected mass.
        assert abs(momentum[0] - mass) == Fraction(1, 2)
        vacuum_phase = kinetic_increment((0, 0, 0), transfer) / (2 * mass)
        assert vacuum_phase == 1 / (2 * mass)


def check_shifted_windows():
    # Coordinate torus of side 2π. Both centers and all widths are below π.
    first_center, second_center = Fraction(1), Fraction(0)
    radius = Fraction(1, 10)
    time_increment = Fraction(1, 16)
    time_radius = Fraction(1, 256)
    # For s in [1/2,3/2], all metric causal coordinate speeds are at most 4.
    min_scale, max_scale = Fraction(1, 2), Fraction(3, 2)
    coordinate_speed_bound = 4
    assert min_scale**-2 <= coordinate_speed_bound
    assert max_scale <= coordinate_speed_bound**2
    spatial_gap = first_center - second_center - 2 * radius
    spacetime_reach = coordinate_speed_bound * (time_increment + 2 * time_radius)
    assert 0 < spacetime_reach == Fraction(9, 32) < spatial_gap == Fraction(4, 5)
    velocity = (first_center - second_center) / time_increment
    assert velocity == 16
    assert first_center - velocity * time_increment == second_center
    # Even including both drift errors, the shifted spatial windows overlap.
    assert velocity * 2 * time_radius < 2 * radius


if __name__ == "__main__":
    check_shifted_kinetic_phase()
    check_nonuniform_creation()
    check_shifted_windows()
    print("Centered recoil phases, norm obstruction and spacelike-window margins verified.")
