from fractions import Fraction
from math import comb


def multiply(*polynomials):
    result = [1]
    for polynomial in polynomials:
        coefficients = [0] * (len(result) + len(polynomial) - 1)
        for i, left in enumerate(result):
            for j, right in enumerate(polynomial):
                coefficients[i + j] += left * right
        result = coefficients
    return result


def scaled_sum(*terms):
    coefficients = [0] * max(len(polynomial) for _, polynomial in terms)
    for weight, polynomial in terms:
        for index, value in enumerate(polynomial):
            coefficients[index] += weight * value
    return coefficients


def shifted_power_coefficients(polynomial, point):
    """Return the power coefficients after substituting u = point + v."""
    return [
        sum(
            coefficient * comb(power, index) * point ** (power - index)
            for power, coefficient in enumerate(polynomial)
            if power >= index
        )
        for index in range(len(polynomial))
    ]


def bernstein_coefficients(polynomial, lower, upper):
    """Return the Bernstein coefficients of p(lower + (upper - lower) v)."""
    degree = len(polynomial) - 1
    shifted = shifted_power_coefficients(polynomial, lower)
    return [
        sum(
            shifted[j] * (upper - lower) ** j * Fraction(comb(i, j), comb(degree, j))
            for j in range(i + 1)
        )
        for i in range(degree + 1)
    ]


def certify_threshold_convexity():
    u = (0, 1)
    u_squared = (0, 0, 1)
    u_fifth = (0, 0, 0, 0, 0, 1)
    radius_numerator = (-48, 13, 48)
    light_energy_numerator = (-9, 10, 3)
    heavy_energy_numerator = (-3, 10, 9)
    light_slope_numerator = (3, 0, 1)
    heavy_slope_numerator = (1, 0, 3)
    common = (1, 0, 1)
    common_squared = multiply(common, common)
    common_sixth = multiply(common_squared, common_squared, common_squared)

    light_velocity = scaled_sum(
        (484, multiply(light_energy_numerator, common_squared)),
        (-25, multiply(radius_numerator, light_slope_numerator, light_slope_numerator)),
    )
    light_curvature = scaled_sum(
        (4, multiply(light_energy_numerator, common_sixth)),
        (-1, multiply(radius_numerator, radius_numerator, u_fifth)),
    )
    heavy_curvature_numerator = scaled_sum(
        (48, multiply(heavy_energy_numerator, heavy_slope_numerator, common_squared)),
        (-3, multiply(radius_numerator, heavy_slope_numerator, heavy_slope_numerator, common)),
        (8, multiply(radius_numerator, heavy_energy_numerator, u_squared)),
    )
    heavy_curvature = scaled_sum(
        (1, multiply(u, heavy_curvature_numerator, heavy_curvature_numerator)),
        (-256, multiply(
            heavy_energy_numerator, heavy_energy_numerator, heavy_energy_numerator, common_sixth
        )),
    )

    for polynomial, lower_bound in (
        (light_velocity, 1604),
        (light_curvature, 192),
        (heavy_curvature, 14356724),
    ):
        coefficients = bernstein_coefficients(polynomial, Fraction(6, 7), Fraction(2))
        assert min(coefficients) > lower_bound

    assert min(shifted_power_coefficients(light_velocity, 2)) == 252
    assert min(shifted_power_coefficients(light_curvature, 2)) == 12

    assert 3 * (Fraction(6, 7) - Fraction(7, 6)) < -Fraction(13, 16)
    radius_squared = Fraction(85, 16)
    heavy_energy_squared = Fraction(53, 8)
    heavy_slope = Fraction(13, 20)
    heavy_velocity_squared = radius_squared * heavy_slope**2 / heavy_energy_squared
    assert heavy_velocity_squared == Fraction(2873, 8480) > Fraction(121, 400)

    light_energy_squared = Fraction(23, 8)
    light_slope = Fraction(7, 20)
    light_slope_derivative = -Fraction(8, 375)
    curvature_numerator = light_energy_squared * (
        light_slope + 2 * radius_squared * light_slope_derivative
    ) - radius_squared * light_slope**2
    assert curvature_numerator == -Fraction(5687, 19200)


if __name__ == "__main__":
    certify_threshold_convexity()
    print("The light branch bends downward at r² = 85/16.")
    print("Every stationary heavy–light momentum split has positive radial curvature.")
