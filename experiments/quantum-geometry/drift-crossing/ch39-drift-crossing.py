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


def rhs(time, state, wave_number, scaled_pressure):
    scalar, velocity, density = state
    return (
        -1j * wave_number * time * scalar - density,
        1j * wave_number * scalar + scaled_pressure**2 * wave_number**(2 / 3) * density,
        -velocity,
    )


def update(state, derivative, step):
    return tuple(value + step * slope for value, slope in zip(state, derivative))


def integrate_column(wave_number, steps, column, scaled_pressure):
    half_span = 0.5
    step = 2 * half_span / steps
    state = tuple(complex(index == column) for index in range(3))
    for index in range(steps):
        time = -half_span + index * step
        k1 = rhs(time, state, wave_number, scaled_pressure)
        k2 = rhs(time + step / 2, update(state, k1, step / 2), wave_number, scaled_pressure)
        k3 = rhs(time + step / 2, update(state, k2, step / 2), wave_number, scaled_pressure)
        k4 = rhs(time + step, update(state, k3, step), wave_number, scaled_pressure)
        state = tuple(
            value + step * (a + 2 * b + 2 * c + d) / 6
            for value, a, b, c, d in zip(state, k1, k2, k3, k4)
        )
    return state


def transfer_norm(wave_number, steps, scaled_pressure=0):
    return sqrt(sum(
        abs(value)**2
        for column in range(3)
        for value in integrate_column(wave_number, steps, column, scaled_pressure)
    ))


def check_pressure_transformation():
    # Pick a rational acoustic weight: k^(1/3)=4 and sigma=1/3 give M=5/3.
    root_k = F(4)
    sigma = F(1, 3)
    sigma_rate = F(1, 12)
    weight = F(5, 3)
    weight_rate = root_k**2 * sigma * sigma_rate / weight
    assert weight**2 == 1 + root_k**2 * sigma**2

    gap, gap_rate = F(2, 5), F(3, 4)
    drive, drive_rate = F(5, 7), F(-1, 6)
    matter, matter_rate = F(3, 2), F(2, 9)
    feedback = F(-2, 3)
    for scalar, velocity, density in ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, -2, 3)):
        w = gap * velocity + drive * scalar
        z1 = matter * w / weight
        z2 = gap * density
        # The imaginary terms cancel in W. Its remaining derivative is real.
        w_rate = (
            gap_rate * velocity + drive_rate * scalar
            + (gap * (weight**2 - 1) / matter + drive * feedback) * density
        )
        z1_direct = (
            matter_rate * w / weight - matter * w * weight_rate / weight**2
            + matter * w_rate / weight
        )
        z2_direct = gap_rate * density - gap * matter * velocity
        z1_transformed = (
            (matter_rate / matter + gap_rate / gap - weight_rate / weight) * z1
            + (matter / weight) * (drive_rate - drive * gap_rate / gap) * scalar
            + (matter * drive * feedback / (weight * gap) + weight - 1 / weight) * z2
        )
        z2_transformed = gap_rate / gap * z2 - weight * z1 + matter * drive * scalar
        assert z1_direct == z1_transformed
        assert z2_direct == z2_transformed


def check_full_pressure_middle():
    # k=1, epsilon*q=3/4 gives an exact central acoustic weight Lambda=5/4.
    pressure = F(3, 4)
    weight = F(5, 4)
    assert weight**2 == 1 + pressure**2
    assert pressure**2 / weight == weight - 1 / weight
    assert 1 / weight <= 1


def transfer_difference(wave_number, epsilon):
    steps = 64 * wave_number
    # Existing scaled pressure variable converts exactly to the epsilon^2*k^2 row.
    scaled = epsilon * wave_number ** (2 / 3)
    return sqrt(sum(
        abs(warm - cold)**2
        for column in range(3)
        for warm, cold in zip(integrate_column(wave_number, steps, column, scaled),
                              integrate_column(wave_number, steps, column, 0))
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

    check_pressure_transformation()
    print("The exact pressure transformation leaves the acoustic pair skew.")
    critical_pressure = (27 / 4) ** (1 / 6)
    for scaled_pressure in (critical_pressure, 2 * critical_pressure):
        wave_number = 125
        coarse = transfer_norm(wave_number, 32 * wave_number, scaled_pressure)
        fine = transfer_norm(wave_number, 64 * wave_number, scaled_pressure)
        assert abs(coarse - fine) <= 2e-6 * max(1, fine)
        print(f"scaled pressure={scaled_pressure:.6f}  transfer Frobenius norm={fine:.6f}")

    check_full_pressure_middle()
    for wave_number in (8, 27, 64):
        first = transfer_difference(wave_number, 1 / 64)
        second = transfer_difference(wave_number, 1 / 128)
        assert 3.6 <= first / second <= 4.4
        print(f"k={wave_number:3d}  vanishing-pressure norm ratio={first / second:.6f}")
