"""Replay the central detuning window at the first three tangency orders."""

from cmath import exp
from fractions import Fraction
from math import pi, sqrt


def check_scales(base, order):
    wave_number = base ** (3 * order)
    kappa = base**order
    delta = Fraction(1, base**2)
    assert kappa**3 == wave_number
    assert kappa**2 * delta**order == 1
    assert kappa * delta == Fraction(base**order, base**2)
    return float(kappa * delta)


def evolve(order, scale, steps, half_width=0.3):
    # The independent variable is t/delta. In (s,nu/kappa²,d/kappa),
    # B(0) has eigenvalue exp(i*pi/6) with this corresponding eigenvector.
    root = exp(1j * pi / 6)
    state = (1 + 0j, 1j / root, -root)

    def rhs(time, row):
        s, velocity, density = row
        return (
            scale * (-1j * time**order * s - density),
            scale * 1j * s,
            -scale * velocity,
        )

    def add_scaled(row, slope, step):
        return tuple(value + step * drift for value, drift in zip(row, slope))

    step = 2 * half_width / steps
    for index in range(steps):
        time = -half_width + index * step
        k1 = rhs(time, state)
        k2 = rhs(time + step / 2, add_scaled(state, k1, step / 2))
        k3 = rhs(time + step / 2, add_scaled(state, k2, step / 2))
        k4 = rhs(time + step, add_scaled(state, k3, step))
        slope = tuple((a + 2 * b + 2 * c + d) / 6 for a, b, c, d in zip(k1, k2, k3, k4))
        state = add_scaled(state, slope, step)

    return sqrt(sum(abs(value)**2 for value in state) / 3)


if __name__ == "__main__":
    for order in (1, 2, 3):
        results = []
        for base in (2, 4, 8):
            scale = check_scales(base, order)
            coarse = evolve(order, scale, 400)
            fine = evolve(order, scale, 800)
            assert abs(fine - coarse) / fine < 1e-6
            results.append(fine)
        if order == 2:
            assert results[0] == results[1] == results[2]
        if order == 3:
            assert results[-1] > 30
        print(f"order={order} balanced window gains: " + ", ".join(f"{value:.6f}" for value in results))
