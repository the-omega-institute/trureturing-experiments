"""Rational checks of the null-frequency moments and the compact TT symbol."""

from fractions import Fraction
from math import comb, factorial


def wave(polynomial, frequency):
    """Coefficients in ascending powers after applying D_u² + k²."""
    return [
        frequency**2 * coefficient
        + ((index + 2) * (index + 1) * polynomial[index + 2]
           if index + 2 < len(polynomial) else 0)
        for index, coefficient in enumerate(polynomial)
    ]


def fourier_moment(polynomial, moment, frequency, degree=72):
    """Enclose the real and imaginary parts of ∫₀¹ u^moment p(u)e^(-iku) du."""
    real = Fraction()
    imaginary = Fraction()
    for power in range(degree + 1):
        integral = sum(
            Fraction(coefficient, index + moment + power + 1)
            for index, coefficient in enumerate(polynomial) if coefficient
        )
        term = integral * Fraction(frequency**power, factorial(power))
        if power % 2 == 0:
            real += (-1)**(power // 2) * term
        else:
            imaginary -= (-1)**(power // 2) * term

    # Taylor's integral remainder uses |(d/du)^j exp(-iku)| = |k|^j.
    integral_bound = sum(
        Fraction(abs(coefficient), index + moment + 1)
        for index, coefficient in enumerate(polynomial) if coefficient
    )
    error = Fraction(abs(frequency)**(degree + 1), factorial(degree + 1)) * integral_bound
    return (real, imaginary), error


def rotate(parts, power):
    """Multiply by i^power, keeping real and imaginary parts rational."""
    real, imaginary = parts
    return ((real, imaginary), (-imaginary, real),
            (-real, -imaginary), (imaginary, -real))[power % 4]


def check_moments(frequency):
    # u^14(1-u)^14 on [0,1] and zero outside. The endpoint zeros support
    # integration by parts through every derivative used in this fixture.
    width = 14
    bump = [0] * width + [(-1)**j * comb(width, j) for j in range(width + 1)]
    base, base_error = fourier_moment(bump, 0, frequency)
    assert max(map(abs, base)) > base_error
    history = bump
    source = wave(wave(history, frequency), frequency)
    for order in range(4):
        for moment in range(order + 2):
            parts, error = fourier_moment(source, moment, frequency)
            assert error < Fraction(1, 10**20)
            assert all(abs(part) <= error for part in parts)

        first = order + 2
        parts, error = fourier_moment(source, first, frequency)
        factor = factorial(first) * (-2 * frequency)**first
        predicted = tuple(factor * part for part in rotate(base, first))
        overlap_radius = error + abs(factor) * base_error
        assert overlap_radius < Fraction(1, 10**20)
        assert all(abs(got - want) <= overlap_radius for got, want in zip(parts, predicted))
        assert max(map(abs, parts)) > error
        history_moment, history_error = fourier_moment(history, order, frequency)
        # The leading half-wave amplitude is M_(m+2)/2. The two extra
        # time derivatives in the null jet produce i² = -1.
        half_wave_factor = -2 * frequency**2 * (order + 1) * (order + 2)
        half_wave_error = error / 2 + abs(half_wave_factor) * history_error
        assert half_wave_error < Fraction(1, 10**20)
        assert all(abs(observed / 2 - half_wave_factor * original) <= half_wave_error
                   for observed, original in zip(parts, history_moment))
        history = wave(history, frequency)
        source = wave(source, frequency)
        print(f"omega={frequency:+d}, m={order}: {first} vanishing moments, "
              f"first coefficient magnitude {abs(complex(*parts)):.8e}")


def check_tt_symbol():
    for q in [(0, 0, 0), (1, 0, 0), (1, 2, 3), (-1, 0, 2), (0, 0, -2)]:
        x, y, z = q
        k_squared = x*x + y*y + z*z
        u = (-z*x, -z*y, k_squared - z*z)
        v = (y, -x, 0)
        symbol = [[u[i]*u[j] - k_squared*v[i]*v[j] for j in range(3)] for i in range(3)]
        assert all(symbol[i][j] == symbol[j][i] for i in range(3) for j in range(3))
        assert sum(symbol[i][i] for i in range(3)) == 0
        assert all(sum(row[j] * q[j] for j in range(3)) == 0 for row in symbol)
        assert any(value != 0 for row in symbol for value in row) == bool(x or y)
    print("TT symbol: symmetry, zero trace, transversality and exact nonzero cases passed")


if __name__ == "__main__":
    for frequency in (-2, -1, 1, 2):
        check_moments(frequency)
    print("Half-wave prefactor: all sixteen rational enclosures passed")
    check_tt_symbol()
