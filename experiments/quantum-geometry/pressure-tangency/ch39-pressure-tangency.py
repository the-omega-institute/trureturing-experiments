"""Exact row checks and finite-mode replay for pressure through tangency."""

from fractions import Fraction as F
from math import sqrt


def check_outer_rows():
    half_gap = F(1, 2)
    gap_size = half_gap**2
    pressure = F(5)
    weight = F(3, 2)
    assert weight**2 == 1 + gap_size * pressure
    gap_log_rate = F(-2, 3)
    pressure_rate = F(1, 5)
    weight_log_rate = gap_size * (pressure * gap_log_rate + pressure_rate) / (2 * weight**2)
    density_factor = F(4, 3)
    density_rate = F(-1, 7)
    drive = F(2, 5)
    drive_rate = F(1, 9)
    feedback = F(-3, 4)

    for sign in (-1, 1):
        gap = sign * gap_size
        for scalar, velocity, density in ((1, 0, 0), (0, 1, 0), (0, 0, 1), (2, -1, 3)):
            w = gap * velocity + drive * scalar
            x = scalar / half_gap
            y = density_factor * w / (weight * half_gap)

            # The two terms with ik cancel before differentiating the weight.
            w_rate = (
                gap_log_rate * gap * velocity + drive_rate * scalar
                + (gap * pressure / density_factor + drive * feedback) * density
            )
            direct_y_rate = (
                (density_rate / density_factor - weight_log_rate - gap_log_rate / 2) * y
                + density_factor * w_rate / (weight * half_gap)
            )
            transformed_y_rate = (
                (density_rate / density_factor + gap_log_rate / 2 - weight_log_rate) * y
                + density_factor * (drive_rate - gap_log_rate * drive) * x / weight
                + (density_factor * drive * feedback / (weight * half_gap)
                   + sign * (weight - 1 / weight) / half_gap) * density
            )
            assert direct_y_rate == transformed_y_rate
            assert -density_factor * velocity == sign * (density_factor * drive * x - weight * y) / half_gap


def check_warm_signs():
    sigma = 2
    kappa = 1
    assert 27 * kappa**2 < 4 * sigma**6
    for detuning in (0, 2, 8):
        f = lambda y: (y + detuning) * (sigma**2 - y**2)
        # One crossing below the negative acoustic root and two within the acoustic band.
        assert f(-detuning - sigma - 1) > kappa
        assert f(-sigma) == 0
        assert f(1) > kappa
        assert f(sigma) == 0
    for y in (-4, -3, -2, -1, 0, 1, 2, 3):
        assert (y - sigma) * (sigma**2 - y**2) == -(y - sigma)**2 * (y + sigma)


def evolve_column(order, scale, start, finish, steps, column):
    def slope(time, state):
        scalar, velocity, density = state
        return scale * (-1j * time**order * scalar - density), scale * (1j * scalar + 4 * density), -scale * velocity

    def offset(state, change, duration):
        return tuple(value + duration * rate for value, rate in zip(state, change))

    state = tuple(complex(index == column) for index in range(3))
    step = (finish - start) / steps
    for index in range(steps):
        time = start + index * step
        a = slope(time, state)
        b = slope(time + step / 2, offset(state, a, step / 2))
        c = slope(time + step / 2, offset(state, b, step / 2))
        d = slope(time + step, offset(state, c, step))
        rate = tuple((aa + 2 * bb + 2 * cc + dd) / 6 for aa, bb, cc, dd in zip(a, b, c, d))
        state = offset(state, rate, step)
    return state


def matrix_norm(order, scale, start, finish, steps):
    return sqrt(sum(
        abs(value)**2
        for column in range(3)
        for value in evolve_column(order, scale, start, finish, steps, column)
    ))


if __name__ == "__main__":
    check_outer_rows()
    check_warm_signs()
    print("Exact pressure rows and opposite detuning signs verified.")
    resonance = -(2 ** (1 / 3))
    for order, start, finish in ((3, resonance - 0.2, resonance + 0.2), (4, 0, 0.4)):
        gains = []
        for base in (2, 4, 8):
            scale = base ** (order - 2)
            coarse = matrix_norm(order, scale, start, finish, 800)
            fine = matrix_norm(order, scale, start, finish, 1600)
            assert abs(coarse - fine) / fine < 4e-6
            gains.append(fine)
        if order == 3:
            assert gains[2] > 2 * gains[0]
        else:
            assert max(gains) < 3
        print(f"order={order} warm balanced transfer norms:", ", ".join(f"{gain:.6f}" for gain in gains))
