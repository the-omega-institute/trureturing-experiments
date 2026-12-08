"""Exact proper-time transport of the quadratic radiation constraint defect."""

from dataclasses import dataclass
from fractions import Fraction as F


@dataclass(frozen=True)
class Jet:
    """Coefficients through order two in the perturbation parameter."""

    constant: F
    linear: F = F(0)
    quadratic: F = F(0)

    def __add__(self, other):
        return Jet(
            self.constant + other.constant,
            self.linear + other.linear,
            self.quadratic + other.quadratic,
        )

    def __sub__(self, other):
        return self + other.scale(-1)

    def __mul__(self, other):
        return Jet(
            self.constant * other.constant,
            self.constant * other.linear + self.linear * other.constant,
            self.constant * other.quadratic + self.linear * other.linear
            + self.quadratic * other.constant,
        )

    def scale(self, factor):
        return Jet(factor * self.constant, factor * self.linear, factor * self.quadratic)

    def unit_power(self, exponent):
        assert self.constant == 1
        return Jet(
            F(1),
            exponent * self.linear,
            exponent * self.quadratic + exponent * (exponent - 1) * self.linear**2 / 2,
        )

    def reciprocal(self):
        return self.scale(1 / self.constant).unit_power(-1).scale(1 / self.constant)


ONE = Jet(F(1))


def scaled_defect(initial_scale, initial_momentum, background_scale):
    """Solve the fixed proper-time equations and return both density defects."""
    initial_squared = initial_scale * initial_scale
    energy = (ONE - initial_momentum * initial_momentum) * initial_scale.reciprocal()
    assert energy.constant == energy.linear == 0

    # Integrate dt/da = a/(2 sqrt(1 - a H)). Here H^2 vanishes
    # in the jet ring because the data are tangent to the constraint.
    time = (background_scale**2 - 1) / 4
    zeroth_scale = Jet(background_scale)
    scale_cube_difference = zeroth_scale * zeroth_scale * zeroth_scale - initial_squared * initial_scale
    energy_correction = (energy * scale_cube_difference).scale(F(1, 12))
    scale_squared = initial_squared + Jet(4 * time) - energy_correction.scale(4)
    scale = scale_squared.scale(1 / background_scale**2).unit_power(F(1, 2))
    scale = scale.scale(background_scale)
    assert scale * scale == scale_squared
    elapsed = (scale * scale - initial_squared).scale(F(1, 4)) + energy_correction
    assert elapsed == Jet(time)

    momentum_squared = ONE - energy * scale
    momentum = momentum_squared.unit_power(F(1, 2)).scale(-1)
    assert momentum.constant == -1
    assert (ONE - momentum * momentum) * scale.reciprocal() == energy

    # Differentiate the proper-time integral and the negative momentum
    # branch independently, then compare both with Hamilton's equations.
    time_derivative = scale.scale(F(1, 2)) + (energy * scale_squared).scale(F(1, 4))
    scale_velocity = time_derivative.reciprocal()
    momentum_velocity = (energy * momentum_squared.unit_power(F(-1, 2))
                         * scale_velocity).scale(F(1, 2))
    assert scale_velocity == (momentum * scale.reciprocal()).scale(-2)
    assert momentum_velocity == energy * scale.reciprocal()

    density = momentum_squared.unit_power(F(3, 4))
    initial_density = (initial_momentum * initial_momentum).unit_power(F(3, 4))
    expansion = 2 / background_scale**2
    material_derivative = F(4, 3) / background_scale
    kappa = -2 * expansion / material_derivative
    raw = density - ONE
    normalized = raw.scale(1 / kappa)
    assert raw == (initial_density - ONE).scale(background_scale)
    assert normalized == energy.scale(background_scale**2 / 4)
    return normalized.quadratic


def check_proper_time_flow():
    background_scales = (F(1), F(5, 4), F(3, 2), F(2))
    for scale_linear, scale_quadratic, momentum_quadratic in (
        (F(2, 7), F(-5, 9), F(3, 8)),
        (F(-4, 5), F(1, 6), F(-7, 11)),
        (F(3, 4), F(2, 5), F(0)),
    ):
        initial_scale = Jet(F(1), scale_linear, scale_quadratic)
        initial_momentum = Jet(F(-1), F(0), momentum_quadratic)
        values = [
            scaled_defect(initial_scale, initial_momentum, scale)
            for scale in background_scales
        ]
        assert values == [momentum_quadratic * scale**2 / 2 for scale in background_scales]
        print(f"initial momentum coefficient {momentum_quadratic}, transported rows {values}")


def check_off_shell_momentum():
    # Pure affine momentum perturbations keep a(0)=1 but have a linear defect.
    for amplitude in (F(2, 5), F(-5, 7)):
        negative_momentum = Jet(F(1), amplitude)
        defect = negative_momentum.unit_power(F(3, 2)) - ONE
        momentum_velocity = ONE - negative_momentum * negative_momentum
        defect_velocity = (negative_momentum.unit_power(F(1, 2))
                           * momentum_velocity).scale(F(-3, 2))
        assert defect.linear == 3 * amplitude / 2
        assert defect.quadratic == 3 * amplitude**2 / 8
        assert defect_velocity.quadratic == 3 * amplitude**2
        assert defect_velocity.quadratic == 4 * (2 * defect.quadratic)
        print(f"off-shell momentum amplitude {amplitude}, quadratic derivative "
              f"{defect_velocity.quadratic}, tangent-law value {2 * defect.quadratic}")


def transported_moment(coefficients, power):
    # Integrate t^power (1 + 4t) chi(t) over [0, 1].
    return sum(
        coefficient * (F(1, degree + power + 1) + F(4, degree + power + 2))
        for degree, coefficient in enumerate(coefficients)
    )


def check_transverse_windows():
    # These positive polynomial windows on the interval give rational checks
    # of the weighting. The continuum statement assumes compact smooth tests.
    first_window = (0, 0, 1, -2, 1)  # chi(t) = t^2 (1 - t)^2
    first_constant = transported_moment(first_window, 0)
    assert first_constant == F(1, 10)
    alpha = F(2, 5)
    cosine = first_constant * alpha
    assert cosine == F(1, 25) and first_constant > cosine > 0
    # The +/-1 Fourier coefficients are half the cosine coefficient. Their
    # transverse squared-pair slope acquires the multiplier squared.
    baseline_harmonic_weight = 2 * (alpha / 2)**2
    effective_harmonic_weight = 2 * (cosine / 2)**2
    assert effective_harmonic_weight == F(1, 1250)
    assert effective_harmonic_weight / baseline_harmonic_weight == F(1, 100)

    second_window = (0, 1, -1)  # chi(t) = t (1 - t)
    second_constant = transported_moment(second_window, 0)
    weighted_mean = transported_moment(second_window, 1) / second_constant
    assert second_constant == F(1, 2) and weighted_mean == F(17, 30)
    # The profile 1 + (t - weighted_mean) cos(x) is positive throughout
    # the interval and has a nonzero harmonic at both sampled times.
    assert max(weighted_mean, 1 - weighted_mean) < 1
    assert F(1, 4) - weighted_mean < 0 < F(3, 4) - weighted_mean
    effective_cosine = transported_moment(second_window, 1) - weighted_mean * second_constant
    assert effective_cosine == 0
    assert F(1, 12) - weighted_mean * F(1, 6) == -F(1, 90)  # Without transport weighting.
    print(f"effective first profile {first_constant} + {cosine} cos(x), "
          f"squared-pair multiplier {effective_harmonic_weight / baseline_harmonic_weight}")
    print(f"effective second profile {second_constant}, cosine coefficient {effective_cosine}")


if __name__ == "__main__":
    check_proper_time_flow()
    check_off_shell_momentum()
    check_transverse_windows()
