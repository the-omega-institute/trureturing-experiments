"""Exact checks of the source powers, endpoint equations and radial witnesses."""
from fractions import Fraction


def require(condition, description):
    if not condition:
        raise ArithmeticError(description)


def eliminator(power):
    return (power - 4) * (power - 12)


def derivative(terms, order):
    """Logarithmic derivative at M/M0=1; terms are (power, energy there)."""
    return sum(coefficient * power**order for power, coefficient in terms)


def endpoint_terms(energy, extra, rest_value, rest_slope):
    return (
        (4, (12 * energy - 12 * rest_value + rest_slope + 4 * extra) / 8),
        (12, (-4 * energy + 4 * rest_value - rest_slope - 12 * extra) / 8),
    )


def main():
    flux_powers = tuple(8 - 4 + 2 * degree for degree in range(5))
    tension_powers = tuple(8 - wrapped for wrapped in range(5))
    require(flux_powers == (4, 6, 8, 10, 12), "internal magnetic flux powers")
    require(tension_powers == (8, 7, 6, 5, 4), "wrapped source powers")
    require(tuple(map(eliminator, flux_powers)) == (0, -12, -16, -12, 0), "flux signs")
    require(tuple(map(eliminator, tension_powers)) == (-16, -15, -12, -7, 0), "tension signs")
    require(8 - 4 + 3 * 4 == 16 and eliminator(16) == 48, "cubic norm power")

    # Evaluate the logarithmic derivatives independently on rational monomials.
    epsilon = Fraction(5, 7)
    rest = ((6, Fraction(2, 5)), (8, Fraction(11, 7)), (12, Fraction(-3)))
    rest_value = derivative(rest, 0)
    rest_slope = derivative(rest, 1)
    deficit = -sum(eliminator(power) * value for power, value in rest)
    threshold = epsilon + deficit / 48
    for margin in (Fraction(-1, 4), Fraction(0), Fraction(1, 4)):
        extra = threshold + margin
        total = endpoint_terms(epsilon, extra, rest_value, rest_slope) + rest + ((16, extra),)
        require(derivative(total, 0) == epsilon, "specified energy")
        require(derivative(total, 1) == 0, "stationary at M0")
        require(derivative(total, 2) == 48 * margin, "sharp two-sided threshold")
    total = endpoint_terms(epsilon, threshold, rest_value, rest_slope) + rest + ((16, threshold),)
    require(derivative(total, 3) > 0, "local-source threshold has nonzero cubic derivative")
    simple = endpoint_terms(Fraction(1), Fraction(2), Fraction(0), Fraction(0)) + ((16, 2),)
    require(simple == ((4, Fraction(5, 2)), (12, Fraction(-7, 2)), (16, 2)), "simple witness")
    require(derivative(simple, 0) == 1 and derivative(simple, 1) == 0, "simple stationary energy")
    require(derivative(simple, 2) == 48, "simple witness curvature")

    # Verify the derivative identities also for a non-polynomial rest jet.
    rest_jet = tuple(map(Fraction, (5, -8, 6, -13, 19)))
    value, slope, second, third, fourth = rest_jet
    deficit = -(second - 16 * slope + 48 * value)
    deficit_slope = -(third - 16 * second + 48 * slope)
    deficit_second = -(fourth - 16 * third + 48 * second)
    epsilon = (deficit_slope - 16 * deficit) / 768
    extra = epsilon + deficit / 48
    additions = endpoint_terms(epsilon, extra, value, slope) + ((16, extra),)
    require(derivative(additions, 2) + second == 0, "vanishing quadratic jet")
    require(derivative(additions, 3) + third == 0, "vanishing cubic jet")
    require(derivative(additions, 4) + fourth == 16 * deficit_slope - deficit_second, "quartic jet")

    weight_upper = 8 * (20 * (1 + Fraction(1, 2)) + 10 * (1 + Fraction(1, 4)))
    heat_upper = 24 * weight_upper / (16 * 2 * 3**6)
    require(weight_upper == 340 and heat_upper == Fraction(85, 243), "uniform scalar bound")

    print(f"Magnetic flux exponents: {flux_powers}")
    print(f"Wrapped tension exponents: {tension_powers}")
    print("Exact endpoint tuning, both sides of the threshold and degenerate jets verified.")
    print(f"Uniform dimensionless scalar upper bound: {heat_upper} times the fixed mass-ratio sum.")
    print(f"Simple witness D^2 V / epsilon: {derivative(simple, 2)}")


if __name__ == "__main__":
    main()
