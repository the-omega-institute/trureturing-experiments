"""Rational checks of the projected constraint inverses and mean lapse root."""

from fractions import Fraction


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def check_constraint_inverse():
    for k in ((1, 0, 0), (0, 0, 3), (2, -3, 5)):
        radius_squared = dot(k, k)
        lapse_source = Fraction(7, 11)
        phi = lapse_source / (4 * radius_squared)
        assert 4 * radius_squared * phi == lapse_source

        momentum_source = (Fraction(-7, 5), Fraction(2, 3), Fraction(5, 7))
        longitudinal_weight = dot(k, momentum_source) / radius_squared
        recovered = tuple(
            -(entry - longitudinal_weight * xi / 4) / radius_squared
            for entry, xi in zip(momentum_source, k)
        )
        recovered_divergence = dot(k, recovered)
        assert tuple(-radius_squared * entry - xi * recovered_divergence / 3
                     for entry, xi in zip(recovered, k)) == momentum_source


def check_mean_constraint():
    scalar_wave_speed_squared = Fraction(13, 63)
    assert scalar_wave_speed_squared == Fraction(13, 12) / (2 + 3 * Fraction(13, 12))
    # Two orthogonal standing polarizations at t=0, each with A=cos z and Ẋ=cos z.
    energy_per_volume = 2 * (Fraction(3, 4) + 1) / 4
    trace_coefficient = (Fraction(2, 3) + Fraction(13, 12)) / 2
    assert energy_per_volume == trace_coefficient == Fraction(7, 8)

    def mean_lapse_coefficient(trace):
        return 2 * (trace_coefficient * trace**2 - energy_per_volume)

    assert mean_lapse_coefficient(Fraction(1)) == 0
    for step in (Fraction(1, 3), Fraction(1, 7), Fraction(1, 100)):
        assert mean_lapse_coefficient(1 - step) < 0 < mean_lapse_coefficient(1 + step)
        derivative = (mean_lapse_coefficient(1 + step) - mean_lapse_coefficient(1 - step)) / (
            2 * step
        )
        assert derivative == Fraction(7, 2)


if __name__ == "__main__":
    check_constraint_inverse()
    check_mean_constraint()
    print("Projected constraint inverses, standing energy and simple lapse root verified.")
