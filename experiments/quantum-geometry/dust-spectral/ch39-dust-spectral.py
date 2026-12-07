"""Exact coefficients and finite-frequency replay for the dust resonance."""

import cmath
from fractions import Fraction as F


def root_for_frequency(frequency, scalar_speed, coupling):
    growth_limit = (coupling / (2 * scalar_speed)) ** (1 / 3)
    root = growth_limit * cmath.exp(1j * cmath.pi / 6)
    weight = frequency ** (-2 / 3)

    def polynomial(z):
        return weight * z**4 - 2j * scalar_speed * z**3 - coupling

    for _ in range(15):
        derivative = 4 * weight * root**3 - 6j * scalar_speed * root**2
        root -= polynomial(root) / derivative
    assert abs(polynomial(root)) < 1e-13
    return root


def main():
    speed_squared = F(7, 25)
    normal_velocity_squared = 1 / (1 - speed_squared)
    trace_velocity = F(50, 7)
    metric_contraction = F(64, 25)
    force = (1 - speed_squared) * metric_contraction / 2
    assert force == F(576, 625)

    # Unit m and D. All squared coefficients below are rational.
    density_projection_squared = normal_velocity_squared * (metric_contraction / 2) ** 2
    coupling_squared = force**2 * density_projection_squared / trace_velocity**2
    coefficient_squared = coupling_squared / (4 * speed_squared)
    assert coefficient_squared == F(10752, 15625) ** 2 / 14

    scalar_speed = float(speed_squared) ** 0.5
    coupling = float(coupling_squared) ** 0.5
    limiting_real = 3**0.5 * float(coefficient_squared) ** (1 / 6) / 2
    previous_error = float("inf")
    for frequency in (64, 512, 4096, 32768, 262144):
        root = root_for_frequency(frequency, scalar_speed, coupling)
        assert root.real > 0
        error = abs(root.real - limiting_real)
        assert error < previous_error
        previous_error = error
        print(f"rho={frequency:6d}  Re(lambda)/rho^(1/3)={root.real:.10f}")
    assert previous_error < 5e-5
    print(f"Limit from the exact resonant coefficient: {limiting_real:.10f}")


if __name__ == "__main__":
    main()
