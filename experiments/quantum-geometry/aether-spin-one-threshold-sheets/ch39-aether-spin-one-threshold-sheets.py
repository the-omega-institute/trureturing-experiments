import cmath
from fractions import Fraction as Q


def check_channel_bounds():
    mass_diagonal = Q(147, 64)
    # Light energy squared at zero is at most 19/32. Adding C r² for r <= 1
    # increases this by at most 3/4.
    assert Q(19, 32) + Q(3, 4) < Q(7, 6)**2
    assert mass_diagonal + 16 < Q(43, 10)**2
    one_small_radius = Q(7, 6) + Q(43, 10)
    assert one_small_radius**2 < 32
    # For both radii >= 1, convex upper bounding gives its maximum at 1 and K-1.
    assert mass_diagonal + Q(1, 4) < Q(8, 5)**2
    assert mass_diagonal + Q(49, 4) < Q(77, 20)**2
    both_radii_at_least_one = Q(8, 5) + Q(77, 20)
    assert both_radii_at_least_one**2 < 32
    # The bounding curves grow at most at slope 1/2 while s1=1/sqrt(2).
    assert Q(1, 4) < Q(1, 2) < Q(3, 4)


FREQUENCY = 2.0
SHIFT_STIFFNESS = -3.0
WAVE_RESPONSE = complex(1 / 2, 1)
WAVE_SLOPE = complex(1 / 3, -1 / 7)
MIXED_RESPONSE = complex(2 / 5, 1 / 6)
SHIFT_RESPONSE = complex(1 / 4, 1 / 3)
BRANCH_WEIGHTS = (0.7, 0.14, 0.028)


def scaled_root(t, sheet):
    zeta = -WAVE_RESPONSE / (2 * FREQUENCY)
    for _ in range(7):
        square_root = cmath.sqrt(-zeta)
        branch = sheet * t**3 * square_root**3
        branch_derivative = -1.5 * sheet * t**3 * square_root
        wave = WAVE_RESPONSE + WAVE_SLOPE * t**2 * zeta + BRANCH_WEIGHTS[0] * branch
        mixed = MIXED_RESPONSE + BRANCH_WEIGHTS[1] * branch
        shift = SHIFT_RESPONSE + BRANCH_WEIGHTS[2] * branch
        denominator = SHIFT_STIFFNESS - t**2 * shift
        equation = -2 * FREQUENCY * zeta - t**2 * zeta**2 - wave - t**2 * mixed**2 / denominator
        derivative = -2 * FREQUENCY - 2 * t**2 * zeta - t**2 * WAVE_SLOPE
        derivative -= BRANCH_WEIGHTS[0] * branch_derivative
        derivative -= 2 * t**2 * mixed * BRANCH_WEIGHTS[1] * branch_derivative / denominator
        derivative -= t**4 * mixed**2 * BRANCH_WEIGHTS[2] * branch_derivative / denominator**2
        zeta -= equation / derivative
    assert abs(equation) < 1e-13
    assert zeta.imag < 0
    return zeta


def main():
    check_channel_bounds()
    first = -WAVE_RESPONSE / (2 * FREQUENCY)
    integer_second = -(first**2 + WAVE_SLOPE * first + MIXED_RESPONSE**2 / SHIFT_STIFFNESS) / (
        2 * FREQUENCY
    )
    fractional = -BRANCH_WEIGHTS[0] * cmath.sqrt(-first)**3 / (2 * FREQUENCY)
    errors = []
    for t in (0.1, 0.05, 0.025):
        upper = scaled_root(t, 1)
        lower = scaled_root(t, -1)
        second_estimate = ((upper + lower) / 2 - first) / t**2
        fractional_estimate = (upper - lower) / (2 * t**3)
        assert abs(second_estimate - integer_second) < 2e-3
        errors.append(abs(fractional_estimate - fractional))
    assert errors[2] < errors[1] < errors[0] and errors[-1] < 3e-5
    print("Exact light-light regular-window bounds verified.")
    print("Predicted symmetric half-separation coefficient:", fractional)
    print("Extrapolated symmetric half-separation coefficient:", fractional_estimate)


if __name__ == "__main__":
    main()
