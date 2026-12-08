"""Rational chart checks and finite curvature-transfer replay for positive pressure."""

from fractions import Fraction
from math import ceil, cos, isclose, sin, sqrt


IDENTITY = (1.0, 0.0, 0.0, 1.0)


def multiply(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return (a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h)


def determinant(matrix):
    a, b, c, d = matrix
    return a * d - b * c


def inverse(matrix):
    a, b, c, d = matrix
    det = determinant(matrix)
    return (d / det, -b / det, -c / det, a / det)


def maximum_difference(left, right):
    return max(abs(a - b) for a, b in zip(left, right))


def rotation(phase):
    cosine, sine = cos(phase), sin(phase)
    return (cosine, sine, -sine, cosine)


def beta(matrix):
    a, b, c, d = matrix
    return complex(a - d, c + b) / 2


def chart_data(eos, radius, eta):
    nu = (1 + 3 * eos) / 2
    hubble = 1 / (nu * eta)
    x = 2 * radius**2 / (9 * (1 + eos) * hubble**2)
    y = x / (1 + x)
    g = nu * (1 + y) * hubble
    d = 2 * nu * hubble
    k = -eos * radius**2 + hubble**2 * (1 - nu + 2 * nu**2 * y)
    return nu, hubble, y, g, k, d


def check_chart_identity(eos, radius, eta):
    assert 0 < eos < 1 and radius > 0
    nu, hubble, y, g, k, d = chart_data(eos, radius, eta)
    chart = (g, 1, k, d)

    # Divide out the common -F so all entries and derivatives are rational.
    factor_squared = y / (eos * radius**2)
    assert factor_squared * determinant(chart) == 1
    hubble_prime = -nu * hubble**2
    y_prime = 2 * nu * hubble * y * (1 - y)
    g_prime = nu * (y_prime * hubble + (1 + y) * hubble_prime)
    d_prime = 2 * nu * hubble_prime
    k_prime = (
        2 * hubble * hubble_prime * (1 - nu + 2 * nu**2 * y)
        + 2 * hubble**2 * nu**2 * y_prime
    )
    log_factor_prime = y_prime / (2 * y)
    derivatives = (g_prime, 0, k_prime, d_prime)

    leading = eos * radius**2
    marked_frequency = leading - hubble**2 * (1 - nu + nu**2 * y + 3 * nu**2 * y**2)
    curvature_frequency = leading - hubble**2 * (1 - nu)
    marked = (0, 1, -marked_frequency, 0)
    curvature = (0, 1, -curvature_frequency, 0)
    converted = tuple(
        derivative + log_factor_prime * value + product
        for derivative, value, product in zip(derivatives, chart, multiply(chart, marked))
    )
    assert converted == multiply(curvature, chart)


def rk4(generator, steps):
    step = 1 / steps
    state = IDENTITY
    left = generator(1)
    for index in range(steps):
        eta = 1 + index * step
        middle = generator(eta + step / 2)
        right = generator(eta + step)
        first = multiply(left, state)
        second = multiply(middle, tuple(y + step * k / 2 for y, k in zip(state, first)))
        third = multiply(middle, tuple(y + step * k / 2 for y, k in zip(state, second)))
        fourth = multiply(right, tuple(y + step * k for y, k in zip(state, third)))
        state = tuple(
            y + step / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            for y, k1, k2, k3, k4 in zip(state, first, second, third, fourth)
        )
        left = right
    return state


def transfer(eos, radius, marked, steps):
    carrier = sqrt(eos) * radius

    def interaction(eta):
        nu, hubble, y, _, _, _ = chart_data(eos, radius, eta)
        defect = 1 - nu
        if marked:
            defect += nu**2 * y * (1 + 3 * y)
        perturbation = hubble**2 * defect / carrier
        angle = carrier * (eta - 1)
        cosine, sine = cos(angle), sin(angle)
        return (-perturbation * sine * cosine, -perturbation * sine**2,
                perturbation * cosine**2, perturbation * cosine * sine)

    return multiply(rotation(carrier), rk4(interaction, steps))


def normalized_chart(eos, radius, eta):
    nu, hubble, y, g, k, d = chart_data(eos, radius, eta)
    carrier = sqrt(eos) * radius
    factor = -sqrt(y) / carrier
    chart = (factor * g, factor * carrier, factor * k / carrier, factor * d)
    assert abs(determinant(chart) - 1) < 1e-14

    # Expand the normalized beta without subtracting the leading rotation.
    expected = factor * complex(
        -nu * hubble * (1 - y), hubble**2 * (1 - nu + 2 * nu**2 * y) / carrier
    ) / 2
    assert abs(beta(chart) - expected) < 3e-16
    return chart


def check_transfer(eos):
    radiation = eos == Fraction(1, 3)
    eos = float(eos)
    print(f"w={eos:.8g}")
    for radius in (16, 32, 64, 128, 256, 512):
        carrier = sqrt(eos) * radius
        steps = ceil(carrier / 0.08)
        initial = normalized_chart(eos, radius, 1)
        final = normalized_chart(eos, radius, 2)
        curvature = rotation(carrier) if radiation else transfer(eos, radius, False, 2 * steps)
        expected = multiply(multiply(inverse(final), curvature), initial)
        coarse = transfer(eos, radius, True, steps)
        refined = transfer(eos, radius, True, 2 * steps)

        assert abs(determinant(refined) - 1) < 1e-9
        coarse_error = maximum_difference(coarse, expected)
        refined_error = maximum_difference(refined, expected)
        assert refined_error < coarse_error and refined_error < 4e-9
        scaled_beta_error = radius**2 * abs(beta(refined) - beta(expected))
        assert scaled_beta_error < 1e-4
        scaled_initial = radius**2 * abs(beta(initial))
        scaled_final = radius**2 * abs(beta(final))
        scaled_marked = radius**2 * abs(beta(refined))
        assert 0 < scaled_initial < 8 and 0 < scaled_final < 8 and 0 < scaled_marked < 12
        print(
            f"r={radius:3d}, transfer error={refined_error:.3g}, "
            f"r^2|beta_marked|={scaled_marked:.8g}, "
            f"r^2|beta_chart| endpoints={scaled_initial:.8g}, {scaled_final:.8g}"
        )

    if radiation:
        assert isclose(scaled_initial, 3, rel_tol=1e-4)
        assert isclose(scaled_final, 3 / 4, rel_tol=1e-4)


if __name__ == "__main__":
    for eos in (Fraction(1, 3), Fraction(1, 5)):
        for radius in (1, 7, 32):
            for eta in (Fraction(1), Fraction(7, 5), Fraction(2)):
                check_chart_identity(eos, radius, eta)
        check_transfer(eos)
    print("rational chart determinant and differential identity passed in 18 controls")
