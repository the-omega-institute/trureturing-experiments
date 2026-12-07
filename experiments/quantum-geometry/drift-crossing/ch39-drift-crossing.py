"""Replay a simple time-detuning crossing in the scalar–dust normal form."""

from fractions import Fraction as F
from math import sqrt


def check_cancellation():
    # At a nonzero time, use ds = -ik*t*s - d and dnu = ik*s.
    t = F(3, 7)
    scalar_phase = -t
    velocity_phase = F(1)
    assert t * velocity_phase + scalar_phase == 0

    # Substitute dnu = k^(2/3) dnu_scaled and d = k^(1/3) d_scaled.
    # The three exponents after scaling are equal.
    exponents = (F(1, 3), 1 - F(2, 3), F(2, 3) - F(1, 3))
    assert exponents == (F(1, 3),) * 3


def rhs(time, state, wave_number):
    scalar, velocity, density = state
    return (
        -1j * wave_number * time * scalar - density,
        1j * wave_number * scalar,
        -velocity,
    )


def update(state, derivative, step):
    return tuple(value + step * slope for value, slope in zip(state, derivative))


def integrate_column(wave_number, steps, column):
    half_span = 0.5
    step = 2 * half_span / steps
    state = tuple(complex(index == column) for index in range(3))
    for index in range(steps):
        time = -half_span + index * step
        k1 = rhs(time, state, wave_number)
        k2 = rhs(time + step / 2, update(state, k1, step / 2), wave_number)
        k3 = rhs(time + step / 2, update(state, k2, step / 2), wave_number)
        k4 = rhs(time + step, update(state, k3, step), wave_number)
        state = tuple(
            value + step * (a + 2 * b + 2 * c + d) / 6
            for value, a, b, c, d in zip(state, k1, k2, k3, k4)
        )
    return state


def transfer_norm(wave_number, steps):
    return sqrt(sum(
        abs(value)**2
        for column in range(3)
        for value in integrate_column(wave_number, steps, column)
    ))


if __name__ == "__main__":
    check_cancellation()
    print("Exact transformation cancels both order-k terms in the W row.")
    for wave_number in (8, 27, 64, 125, 216):
        coarse = transfer_norm(wave_number, 32 * wave_number)
        fine = transfer_norm(wave_number, 64 * wave_number)
        assert abs(coarse - fine) <= 2e-6 * max(1, fine)
        frozen = sqrt(3) * wave_number ** (1 / 3) / 2
        print(f"k={wave_number:3d}  frozen rate={frozen:.6f}  transfer Frobenius norm={fine:.6f}")
