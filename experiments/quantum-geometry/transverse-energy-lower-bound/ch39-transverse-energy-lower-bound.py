"""Analytic Gaussian oscillator replay of the half-line energy bound.

The fixture uses a Gaussian on the full time line. The transverse theorem
uses smooth, compactly supported time windows.
"""

from itertools import product
from math import erfc, exp, expm1, fsum, isclose, pi, sqrt


SQRT_PI = sqrt(pi)
FOURIER_SCALE = sqrt(2 * pi)


def gaussian_transform(frequency):
    return FOURIER_SCALE * exp(-frequency**2 / 2)


def simpson(function, right, panels=32768):
    step = right / panels
    odd = fsum(function(index * step) for index in range(1, panels, 2))
    even = fsum(function(index * step) for index in range(2, panels, 2))
    return step / 3 * (function(0) + function(right) + 4 * odd + 2 * even)


def check_parseval_coefficients():
    modes = ((0.25, 1.0), (1.5, -0.6), (3.0, 0.4))
    maximum_error = 0.0
    for (left_frequency, left_amplitude), (right_frequency, right_amplitude) in product(
        modes, repeat=2
    ):
        def number_integrand(alpha):
            annihilation = gaussian_transform(alpha - left_frequency) * gaussian_transform(
                alpha - right_frequency
            )
            creation = gaussian_transform(alpha + left_frequency) * gaussian_transform(
                alpha + right_frequency
            )
            return (annihilation + creation) / pi

        def pair_integrand(alpha):
            first = gaussian_transform(alpha - left_frequency) * gaussian_transform(
                alpha + right_frequency
            )
            second = gaussian_transform(alpha - right_frequency) * gaussian_transform(
                alpha + left_frequency
            )
            return (first + second) / pi

        amplitude = left_amplitude * right_amplitude
        right = max(left_frequency, right_frequency) + 9
        number = amplitude * simpson(number_integrand, right)
        pair = amplitude * simpson(pair_integrand, right)

        # Time smearing g^2 gives the Fourier transform of exp(-eta^2).
        expected_number = 2 * SQRT_PI * amplitude * exp(-(left_frequency - right_frequency)**2 / 4)
        expected_pair = 2 * SQRT_PI * amplitude * exp(-(left_frequency + right_frequency)**2 / 4)
        assert isclose(number, expected_number, rel_tol=2e-9)
        assert isclose(pair, expected_pair, rel_tol=2e-9)
        maximum_error = max(
            maximum_error,
            abs(number / expected_number - 1),
            abs(pair / expected_pair - 1),
        )
    print(f"half-line coefficients agree for three modes, maximum relative error {maximum_error:.3g}")


def check_vacuum_tail_and_ground():
    for frequency in (0.125, 0.5, 1, 2, 4, 8):
        right = frequency + 9
        numerical_tail = simpson(
            lambda alpha: gaussian_transform(alpha + frequency)**2 / pi, right
        )
        vacuum_tail = SQRT_PI * erfc(frequency)
        assert isclose(numerical_tail, vacuum_tail, rel_tol=2e-8)

        # The ground energy of A N + B(a^2 + a†^2)/2 is
        # (sqrt(A^2 - B^2) - A)/2. Rationalize to retain small energies.
        number = 2 * SQRT_PI
        pair = number * exp(-frequency**2)
        diagonal_frequency = number * sqrt(-expm1(-2 * frequency**2))
        ground_energy = -pair**2 / (2 * (number + diagonal_frequency))
        assert -vacuum_tail < ground_energy < 0

        previous = vacuum_tail
        for cutoff in (1, 2, 4):
            total_frequency = cutoff + frequency
            remaining = SQRT_PI * erfc(total_frequency)
            assert 0 < remaining < previous
            assert remaining < exp(-total_frequency**2) / total_frequency
            previous = remaining
        print(f"omega={frequency:g}, lower bound={-vacuum_tail:.8g}, ground={ground_energy:.8g}")


if __name__ == "__main__":
    check_parseval_coefficients()
    check_vacuum_tail_and_ground()
