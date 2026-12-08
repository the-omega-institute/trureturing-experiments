"""Exact axial Bianchi I control of the expanding local-volume clock."""

from fractions import Fraction as F
from math import prod


def check_volume_clock(scale, anisotropy_factor, parameter, clock_rate):
    # The anisotropy factor here is exp(beta), which can be chosen rational.
    metric = (
        scale**2 * anisotropy_factor**2,
        scale**2 * anisotropy_factor**2,
        scale**2 / anisotropy_factor**4,
    )
    volume = scale**3
    assert prod(metric) == volume**2

    assert abs(parameter) < 1 and clock_rate > 0
    denominator = 1 - parameter**2
    shape_momentum = 12 * scale * parameter / denominator
    trace = -3 * scale * (1 + parameter**2) / denominator
    assert trace < 0
    assert trace**2 == shape_momentum**2 / 4 + 9 * scale**2

    # Pull back the diagonal ADM momentum one-form to Q and beta.
    planar = trace / 3 + shape_momentum / 12
    axial = trace / 3 - shape_momentum / 6
    diagonal_momentum = (planar, planar, axial)
    assert sum(diagonal_momentum) == trace
    assert sum(
        coefficient * momentum
        for coefficient, momentum in zip((2, 2, -4), diagonal_momentum)
    ) == shape_momentum
    kinetic = 2 * (sum(momentum**2 for momentum in diagonal_momentum) - trace**2 / 2) / volume
    assert kinetic == -trace**2 / (3 * volume) + shape_momentum**2 / (12 * volume)
    assert kinetic + 3 / scale == 0

    lapse = 3 * volume * clock_rate / (-2 * trace)
    assert lapse > 0
    assert lapse * (-2 * trace) / (3 * volume) == clock_rate
    true_hamiltonian = -clock_rate * trace
    assert true_hamiltonian > 0
    parent_shape_velocity = lapse * shape_momentum / (6 * volume)

    # Differentiate the negative root at fixed Q using 2 T dT/dp_beta = p_beta/2.
    trace_momentum_derivative = shape_momentum / (4 * trace)
    reduced_shape_velocity = -clock_rate * trace_momentum_derivative
    assert parent_shape_velocity == reduced_shape_velocity

    # Since Q = 2 log(scale), differentiating the root also gives its clock evolution.
    trace_clock_derivative = 9 * scale**2 / (2 * trace)
    scalar_clock_derivative = (
        trace**2 / (2 * volume) - shape_momentum**2 / (8 * volume) - F(3, 2) / scale
    )
    assert -lapse * scalar_clock_derivative == clock_rate * trace_clock_derivative
    print(f"parameter={parameter}, T={trace}, N={lapse}, "
          f"H_true={true_hamiltonian}, beta_dot={reduced_shape_velocity}")


if __name__ == "__main__":
    cases = (
        (F(1), F(1), F(0), F(1)),
        (F(5, 4), F(3, 2), F(1, 3), F(2, 3)),
        (F(3, 2), F(4, 5), F(-2, 5), F(7, 4)),
        (F(2, 3), F(5, 7), F(3, 4), F(3, 8)),
        (F(7, 5), F(5, 4), F(-5, 6), F(9, 7)),
    )
    for case in cases:
        check_volume_clock(*case)
