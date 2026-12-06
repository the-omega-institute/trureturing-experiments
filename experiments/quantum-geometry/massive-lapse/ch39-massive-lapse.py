"""Replay the massive constant-lapse estimate with rational arithmetic."""

from fractions import Fraction as F
from itertools import product
from math import factorial


PERIODS = (12, 2, 1, 1)
STEPS = (1, 2, 4, 4)
MASS_SQUARED = F(1)
POINTS = tuple(product(*(range(period) for period in PERIODS)))
M = MASS_SQUARED * STEPS[0] ** 2 / 4
Y = M + sum(F(STEPS[0], step) ** 2 for step in STEPS[1:])
GAMMA = F(4, STEPS[0] ** 2) * min(M * (1 - M), Y * (1 - Y))
RESIDUAL_FACTOR = F(1, 2) + Y


def shift(point, axis, offset):
    return tuple(
        (index + offset) % PERIODS[axis] if component == axis else index
        for component, index in enumerate(point)
    )


def laplacian(field, point, axis):
    return (
        field[shift(point, axis, 1)]
        + field[shift(point, axis, -1)]
        - 2 * field[point]
    ) * F(1, STEPS[axis] ** 2)


def hessian(field):
    return {
        point: -laplacian(field, point, 0)
        + sum(laplacian(field, point, axis) for axis in (1, 2, 3))
        - MASS_SQUARED * field[point]
        for point in POINTS
    }


def mean(values):
    return sum(values) / len(POINTS)


def inner(left, right):
    return mean(left[point] * right[point] for point in POINTS)


def mean_stress(field, residual):
    squared = {point: field[point] ** 2 for point in POINTS}
    return mean(
        (
            squared[point]
            - field[shift(point, 0, 1)] * field[shift(point, 0, -1)]
        ) * F(1, 2 * STEPS[0] ** 2)
        + F(1, 4) * sum(laplacian(squared, point, axis) for axis in (1, 2, 3))
        - F(1, 2) * field[point] * residual[point]
        for point in POINTS
    )


def check_stencil():
    phase_six = (F(1), F(1, 2), F(-1, 2), F(-1), F(-1, 2), F(1, 2))
    phase_four = (F(1), F(0), F(-1), F(0))
    first_shell = {point: phase_six[point[0] % 6] for point in POINTS}
    second_shell = {
        point: phase_four[point[0] % 4] * (-1) ** point[1] for point in POINTS
    }
    nyquist = {point: F((-1) ** point[0]) for point in POINTS}
    constant = dict.fromkeys(POINTS, F(1))
    assert (M, Y, GAMMA, RESIDUAL_FACTOR) == (F(1, 4), F(5, 8), F(3, 4), F(9, 8))
    fixtures = (
        (first_shell, F(0), F(3, 8)),
        (second_shell, F(0), F(1, 2)),
        (nyquist, F(3), F(-3, 2)),
        (constant, F(-1), F(1, 2)),
    )
    for field, eigenvalue, energy in fixtures:
        residual = hessian(field)
        assert residual == {point: eigenvalue * field[point] for point in POINTS}
        assert mean_stress(field, residual) == energy

    mixed = {
        point: first_shell[point] + 2 * second_shell[point] - nyquist[point]
        + constant[point]
        for point in POINTS
    }
    residual = hessian(mixed)
    energy = mean_stress(mixed, residual)
    shift_energy = mean(
        (mixed[shift(point, 0, 2)] - mixed[point]) ** 2 * F(1, 4)
        for point in POINTS
    )
    assert energy == shift_energy - inner(mixed, residual) / 2 == F(11, 8)
    deficit = GAMMA * inner(mixed, mixed) - energy
    assert deficit > 0
    assert deficit ** 2 <= (
        RESIDUAL_FACTOR ** 2 * inner(residual, residual) * inner(mixed, mixed)
    )
    print("Exact stencil energies: 3/8, 1/2, -3/2, 1/2")
    print(f"Exact mixed energy: {energy}")


def check_symbols():
    for time_index, spatial_index in product(range(17), repeat=2):
        x = F(time_index, 16)
        y = M + (Y - M) * F(spatial_index, 16)
        residual = 4 * (x - y)
        energy = 4 * x * (1 - x) - residual / 2
        assert energy == 4 * y * (1 - y) + (F(1, 2) - x - y) * residual
        assert energy >= GAMMA - RESIDUAL_FACTOR * abs(residual)


def arctan_bounds(inverse_argument):
    partial = sum(
        F((-1) ** index, (2 * index + 1) * inverse_argument ** (2 * index + 1))
        for index in range(20)
    )
    return partial, partial + F(1, 41 * inverse_argument ** 41)


def pi_bounds():
    first_lower, first_upper = arctan_bounds(5)
    second_lower, second_upper = arctan_bounds(239)
    return 16 * first_lower - 4 * second_upper, 16 * first_upper - 4 * second_lower


def cosine_bounds(angle):
    assert 0 <= angle <= F(4, 3)
    partial = sum(
        (-1) ** index * angle ** (2 * index) / factorial(2 * index)
        for index in range(12)
    )
    return partial, partial + angle ** 24 / factorial(24)


def check_near_shell():
    pi_lower, pi_upper = pi_bounds()
    assert 3 < pi_lower < pi_upper < F(22, 7)
    largest_current_bound = F(1)
    for mode in (1, 4, 20, 100, 1000, 10000):
        period_bounds = []
        for side in (-1, 1):
            period = 6 * mode + side
            angle_lower = 2 * pi_lower * mode / period
            angle_upper = 2 * pi_upper * mode / period
            cosine_lower = cosine_bounds(angle_upper)[0]
            cosine_upper = cosine_bounds(angle_lower)[1]
            residual_lower = 1 - 2 * cosine_upper
            residual_upper = 1 - 2 * cosine_lower
            if side == -1:
                assert 0 < residual_lower <= residual_upper
                magnitude_lower, magnitude_upper = residual_lower, residual_upper
            else:
                assert residual_lower <= residual_upper < 0
                magnitude_lower, magnitude_upper = -residual_upper, -residual_lower

            assert magnitude_upper < F(44, 21 * period)
            assert 0 < cosine_lower <= cosine_upper
            energy_lower = 1 - cosine_upper ** 2 - residual_upper / 2
            energy_upper = 1 - cosine_lower ** 2 - residual_lower / 2
            assert energy_lower > GAMMA - RESIDUAL_FACTOR * magnitude_lower
            assert energy_lower <= GAMMA - magnitude_upper ** 2 / 4
            assert GAMMA - magnitude_lower ** 2 / 4 <= energy_upper
            period_bounds.append(magnitude_upper)
        largest_next_bound = max(period_bounds)
        assert largest_next_bound < largest_current_bound
        largest_current_bound = largest_next_bound
    assert largest_current_bound < F(1, 30000)
    print("Certified opposite residual signs on 12 near-shell periods")
    print("At periods 59999 and 60001, 0 < |residual| < 1/30000")


if __name__ == "__main__":
    check_stencil()
    check_symbols()
    check_near_shell()
    print("Massive constant-lapse replay passed")
