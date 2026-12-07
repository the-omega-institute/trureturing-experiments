"""Exact normalized initial detuning coefficients at the tuned rotating cell."""

from fractions import Fraction as F


def initial_jet(velocity_square, pressure_ratio, expansion, directional_expansion):
    # Solve simultaneously for log density and fractional speed derivative.
    denominator = 1 - pressure_ratio * velocity_square
    log_density_rate = (-expansion + velocity_square * directional_expansion) / denominator
    speed_rate_ratio = (
        (1 - velocity_square) * (pressure_ratio * expansion - directional_expansion) / denominator
    )
    assert log_density_rate == -expansion - velocity_square * speed_rate_ratio / (1 - velocity_square)
    assert speed_rate_ratio == -(1 - velocity_square) * (
        directional_expansion + pressure_ratio * log_density_rate
    )
    return log_density_rate, speed_rate_ratio


if __name__ == "__main__":
    tuned_square = F(7, 25)
    cold = initial_jet(tuned_square, F(0), F(1), F(-1, 2))
    warm = initial_jet(tuned_square, F(1, 4), F(1), F(-1, 2))
    assert cold == (F(-57, 50), F(9, 25))
    assert warm == (F(-38, 31), F(18, 31))

    for pressure in (F(0), F(1, 27), F(1, 8), F(1, 4)):
        for directional_expansion in (F(-1, 2), F(-3, 8), F(-1, 4)):
            _, rate_ratio = initial_jet(tuned_square, pressure, F(1), directional_expansion)
            assert rate_ratio >= F(9, 50)
    print("The cold initial detuning is nonzero and the warm rational fixture satisfies both rows.")
    print("Twelve rational cells satisfy the uniform positive drift-rate bound.")
