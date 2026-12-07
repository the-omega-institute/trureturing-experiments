"""Replay a spatially varying cold crossing with exact coefficient checks."""

from fractions import Fraction as F
from math import sqrt


def check_weighted_rows():
    # These rational values are local coefficients and their material derivatives.
    scalar, velocity, density = F(2), F(-3, 2), F(5, 3)
    scalar_gradient = F(5, 7)
    gap_factor, gap_factor_rate = F(7, 6), F(-1, 9)
    drive, drive_rate, feedback, matter = F(6, 5), F(2, 11), F(-1), F(7, 5)
    delta = F(1, 4)
    for time, weight_rate in ((F(-1, 2), -1), (F(-1, 7), 0), (F(0), 0), (F(1, 3), 1)):
        weight = max(abs(time), delta)
        scalar_rate = feedback * density - time * gap_factor * scalar_gradient
        velocity_rate = drive * scalar_gradient
        density_rate = -matter * velocity
        w = weight**2 * gap_factor * velocity + time * drive * scalar
        z = weight * density
        w_rate_direct = (
            (2 * weight * weight_rate * gap_factor + weight**2 * gap_factor_rate) * velocity
            + weight**2 * gap_factor * velocity_rate
            + (drive + time * drive_rate) * scalar + time * drive * scalar_rate
        )
        z_rate_direct = weight_rate * density + weight * density_rate
        diagonal = 2 * weight_rate / weight + gap_factor_rate / gap_factor
        derivative_coefficient = (weight**2 - time**2) * gap_factor * drive
        w_rate_weighted = (
            diagonal * w + (drive + time * drive_rate - diagonal * time * drive) * scalar
            + time / weight * drive * feedback * z + derivative_coefficient * scalar_gradient
        )
        z_rate_weighted = (
            weight_rate / weight * z - matter / (weight * gap_factor) * w
            + time * matter * drive / (weight * gap_factor) * scalar
        )
        assert w_rate_direct == w_rate_weighted
        assert z_rate_direct == z_rate_weighted
        if abs(time) >= delta:
            assert derivative_coefficient == 0


def product(first, field, above, below):
    # Multiply by a Fourier multiplier with these three spatial coefficients,
    # then project back to the represented frequencies.
    return tuple(
        first * value + above * left + below * right
        for left, value, right in zip((0j,) + field[:-1], field, field[1:] + (0j,))
    )


def derivative(field, cutoff):
    return tuple(1j * k * value for k, value in zip(range(-cutoff, cutoff + 1), field))


def rhs(time, state, cutoff):
    scalar, velocity, density = state
    scalar_x = derivative(scalar, cutoff)
    velocity_x = derivative(velocity, cutoff)
    density_x = derivative(density, cutoff)
    # b=sin(x)/10, a=b+t(1+cos(x)/8), F=1+cos(x)/16,
    # beta=-1, D=1. The speed gap factor stays above 7/8.
    s_transport = product(time, scalar_x, time / 16 - 1j / 20, time / 16 + 1j / 20)
    v_transport = product(0, velocity_x, -1j / 20, 1j / 20)
    d_transport = product(0, density_x, -1j / 20, 1j / 20)
    drive = product(1, scalar_x, 1 / 32, 1 / 32)
    return (
        tuple(-left - right for left, right in zip(s_transport, density)),
        tuple(left - right for left, right in zip(drive, v_transport)),
        tuple(-left - right for left, right in zip(velocity, d_transport)),
    )


def update(state, slopes, step):
    return tuple(tuple(x + step * dx for x, dx in zip(field, field_slopes))
                 for field, field_slopes in zip(state, slopes))


def evolve(cutoff, steps):
    mode_numbers = range(-cutoff, cutoff + 1)
    state = (
        tuple(complex(abs(k) == 2) / 2 for k in mode_numbers),
        tuple(0j for _ in mode_numbers),
        tuple(complex(abs(k) == 1) / 4 for k in mode_numbers),
    )
    step = 0.6 / steps
    for index in range(steps):
        time = -0.3 + index * step
        k1 = rhs(time, state, cutoff)
        k2 = rhs(time + step / 2, update(state, k1, step / 2), cutoff)
        k3 = rhs(time + step / 2, update(state, k2, step / 2), cutoff)
        k4 = rhs(time + step, update(state, k3, step), cutoff)
        slopes = tuple(
            tuple((a + 2 * b + 2 * c + d) / 6 for a, b, c, d in zip(*fields))
            for fields in zip(k1, k2, k3, k4)
        )
        state = update(state, slopes, step)
    return state


def norm(state):
    return sqrt(sum(abs(value)**2 for field in state for value in field))


if __name__ == "__main__":
    check_weighted_rows()
    print("Four rational jets satisfy the two weighted rows exactly.")
    low_cutoff = 16
    high_cutoff = 24
    low = evolve(low_cutoff, 400)
    high = evolve(high_cutoff, 800)
    shift = high_cutoff - low_cutoff
    restricted = tuple(field[shift:-shift] for field in high)
    difference = tuple(tuple(a - b for a, b in zip(left, right))
                       for left, right in zip(low, restricted))
    assert norm(difference) < 1e-7
    print(f"Finite Fourier fixture norm={norm(high):.9f}; common-mode difference={norm(difference):.3e}.")
