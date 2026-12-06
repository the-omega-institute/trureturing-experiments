"""Replay a staggered TT homogeneous lapse derivative in exact fractions."""

from fractions import Fraction as F
from itertools import product


PERIODS = (6, 2, 2, 1)
SPACINGS = (1, 2, 4, 4)
SITES = tuple(product(*(range(period) for period in PERIODS)))
DIMS = range(3)
PAIRS = tuple(product(DIMS, repeat=2))
COS_SIX = (F(1), F(1, 2), F(-1, 2), F(-1), F(-1, 2), F(1, 2))
COS_FOUR = (1, 0, -1, 0)
SIN_FOUR = (0, 1, 0, -1)


def average(values):
    return sum(values, F(0)) / len(SITES)


def step(site, axis, amount):
    return tuple(
        (index + amount) % PERIODS[axis] if direction == axis else index
        for direction, index in enumerate(site)
    )


def second_difference(field, site, axis):
    return (
        field[step(site, axis, 1)] + field[step(site, axis, -1)] - 2 * field[site]
    ) / SPACINGS[axis] ** 2


def wave_hessian(field, site):
    return -second_difference(field, site, 0) + sum(
        second_difference(field, site, axis) for axis in range(1, 4)
    )


def difference_norm(field, axis):
    return average(
        ((field[step(site, axis, 1)] - field[site]) / SPACINGS[axis]) ** 2
        for site in SITES
    )


def improved_scalar_mean(field, mass_squared):
    squared = {site: field[site] ** 2 for site in SITES}
    return average(
        (squared[site] - field[step(site, 0, 1)] * field[step(site, 0, -1)]) / 2
        + sum(second_difference(squared, site, axis) for axis in range(1, 4)) / 4
        - field[site] * (wave_hessian(field, site) - mass_squared * field[site]) / 2
        for site in SITES
    )


def matrix(rows):
    return tuple(tuple(row) for row in rows)


def tt_project(tensor, covector):
    length_squared = sum(value ** 2 for value in covector)
    if length_squared == 0:
        return matrix((F(0), F(0), F(0)) for _ in DIMS)
    screen = matrix(
        [F(i == j) - covector[i] * covector[j] / length_squared for j in DIMS]
        for i in DIMS
    )
    restriction = matrix(
        [
            sum(screen[i][k] * tensor[k][l] * screen[l][j] for k, l in PAIRS)
            for j in DIMS
        ]
        for i in DIMS
    )
    trace = sum(restriction[i][i] for i in DIMS)
    return matrix(
        [restriction[i][j] - trace * screen[i][j] / 2 for j in DIMS]
        for i in DIMS
    )


def spatial_character(site, offsets, phase):
    # Offsets count half-steps on the actual component grid.
    index = 2 * (site[1] + site[2]) + offsets[0] + offsets[1]
    return phase[index % 4]


def check_staggered_gauge():
    covector = (F(1), F(1, 2), F(0))
    label = (F(2), F(-3), F(0))
    gauge = matrix(
        [covector[i] * label[j] + covector[j] * label[i] for j in DIMS]
        for i in DIMS
    )
    for i, j in PAIRS:
        target = tuple(int(k == i) + int(k == j) for k in DIMS)
        for site in SITES:
            value = F(0)
            for axis, component in ((i, j), (j, i)):
                right = tuple(target[k] + int(k == axis) for k in DIMS)
                left = tuple(target[k] - int(k == axis) for k in DIMS)
                value += label[component] * (
                    spatial_character(site, right, SIN_FOUR)
                    - spatial_character(site, left, SIN_FOUR)
                ) / SPACINGS[axis + 1]
            assert value == gauge[i][j] * spatial_character(site, target, COS_FOUR)
    assert gauge[0][1] == -2
    assert all(value == 0 for row in tt_project(gauge, covector) for value in row)

    opposite_axis = (F(-1), F(1), F(1))
    tensor = matrix(
        [F(i + j + int(i == j)) for j in DIMS]
        for i in DIMS
    )
    flipped = matrix(
        [opposite_axis[i] * opposite_axis[j] * tensor[i][j] for j in DIMS]
        for i in DIMS
    )
    projected = tt_project(tensor, covector)
    flipped_projection = tt_project(
        flipped, tuple(sign * value for sign, value in zip(opposite_axis, covector))
    )
    assert any(value != 0 for row in projected for value in row)
    assert flipped_projection == matrix(
        [opposite_axis[i] * opposite_axis[j] * projected[i][j] for j in DIMS]
        for i in DIMS
    )

    # The time label indexed by n lives at n+1/2.
    time_label = {site: F(site[0] ** 2 - 2 * site[0] * site[1]) for site in SITES}
    lapse_shift = {
        site: 2 * (time_label[site] - time_label[step(site, 0, -1)])
        / SPACINGS[0]
        for site in SITES
    }
    assert any(lapse_shift.values())
    assert average(lapse_shift.values()) == 0


def check_periodic_lapse():
    cfl = sum(F(SPACINGS[0], spacing) ** 2 for spacing in SPACINGS[1:])
    assert cfl == F(3, 8)
    profile = {
        site: COS_SIX[site[0]] * (-1) ** site[1]
        for site in SITES
    }
    assert all(wave_hessian(profile, site) == 0 for site in SITES)
    polarization = ((F(0), F(0), F(0)), (F(0), F(1), F(0)), (F(0), F(0), F(-1)))
    assert tt_project(polarization, (F(1), F(0), F(0))) == polarization
    polarization_norm_squared = sum(value ** 2 for row in polarization for value in row)
    tensor_norms = tuple(
        polarization_norm_squared * difference_norm(profile, axis) for axis in range(4)
    )
    assert tensor_norms == (F(1), F(1), F(0), F(0))
    scalar_charge = improved_scalar_mean(profile, F(0))
    assert scalar_charge == F(3, 8)

    metric_derivative = sum(tensor_norms) / 8
    scalar_derivative = scalar_charge / 2
    assert (metric_derivative, scalar_derivative) == (F(1, 4), F(3, 16))
    for coupling in (F(-2, 3), F(5, 4)):
        increment = F(2, 7)
        difference = sum(
            side * coupling * (side * increment) * (metric_derivative + scalar_derivative)
            for side in (-1, 1)
        )
        assert difference / (2 * increment * coupling) == F(7, 16)

    massive_scalar = {site: COS_SIX[site[0]] for site in SITES}
    assert cfl + F(1, 4) < 1
    assert all(wave_hessian(massive_scalar, site) == massive_scalar[site] for site in SITES)
    assert improved_scalar_mean(massive_scalar, F(1)) == scalar_charge
    print(f"Periodic lapse derivative / coupling: {metric_derivative} + {scalar_derivative} = 7/16")


def check_continuum_lapse():
    # Standing TT wave at t=0. The spatial average of sin(x)^2 is 1/2.
    metric_derivative = F(1, 8) * 2 * 2 ** 2 * F(1, 2)
    # A spatially homogeneous massless scalar with unit velocity.
    scalar_derivative = F(1, 4)
    # The homogeneous metric's first-order extrinsic curvature at N=1.
    diagonal_curvature = (F(1, 2),) * 3
    kinetic = sum(value ** 2 for value in diagonal_curvature) - sum(diagonal_curvature) ** 2
    trace_derivative = kinetic / 2
    assert (metric_derivative, scalar_derivative, trace_derivative) == (
        F(1, 2), F(1, 4), F(-3, 4)
    )
    assert metric_derivative + scalar_derivative + trace_derivative == 0
    print("Open-time continuum lapse derivative: 1/2 + 1/4 - 3/4 = 0")


if __name__ == "__main__":
    check_staggered_gauge()
    check_periodic_lapse()
    check_continuum_lapse()
    print("TT homogeneous lapse replay passed")
