"""Replay the phase, gamma kernel, and pure covariance normalization."""

from cmath import exp as complex_exp
from decimal import Decimal, localcontext
from fractions import Fraction
from hashlib import sha256
from math import comb, factorial, isclose, sqrt
from pathlib import Path
import sys


def verify_phase_and_support():
    for shift in (2.0, 7.0):
        for degree in (1, 3, 8):
            length = shift / (2 * degree)
            for frequency in (0.1, 1.0, 2.0):
                z = length * frequency
                phase = complex_exp(1j * shift * frequency) * ((1 - 1j*z) / (1 + 1j*z))**degree
                polynomial = complex_exp(1j * shift * frequency) * (1 - 1j*z)**(2*degree)
                assert isclose(abs(phase), 1, abs_tol=2e-14)
                assert abs(phase * (1 + z*z)**degree - polynomial) <= 2e-13 * abs(polynomial)
            # At zero the phase has no linear term, and the cubic coefficient
            # is M^3/(12 n^2). Probe a moderate frequency to avoid roundoff.
            z = length / 20
            value = complex_exp(1j * shift / 20) * ((1 - 1j*z) / (1 + 1j*z))**degree
            predicted = shift**3 / (12 * degree**2 * 20**3)
            assert isclose(value.imag, predicted, rel_tol=0.03)
    width, onset = Fraction(1, 3), Fraction(4)
    for deadline in (8, 14, 33):
        shift = deadline + 2
        # A finite differential operator leaves the original enclosing support.
        left, right = -shift-width, -shift+width
        assert left < right < 2*onset-deadline


def gamma_coefficients(degree):
    return [(-1)**order * 2**order * comb(2*degree, order) for order in range(2*degree+1)]


def verify_gamma_transform():
    for degree in (1, 2, 4, 8):
        coefficients = gamma_coefficients(degree)
        assert coefficients[0] == 1
        # Each normalized one-sided gamma density has Laplace transform (1+z)^(-order).
        for z in (Fraction(0), Fraction(1, 5), Fraction(3, 2), Fraction(7)):
            expanded = sum(coefficient / (1+z)**j for j, coefficient in enumerate(coefficients))
            assert expanded == ((1-z)/(1+z))**(2*degree)


def hankel_value(t, s, shift, degree):
    length = shift / (2 * degree)
    x = (t + s + 2 * shift) / length
    coefficients = gamma_coefficients(degree)
    polynomial = sum(Decimal(coefficient) * x**(order-1) / factorial(order-1)
                     for order, coefficient in enumerate(coefficients[1:], 1))
    return (-x).exp() * polynomial / length


def verify_hankel_fixture():
    with localcontext() as context:
        context.prec = 95
        shift, start = Decimal(1), Decimal(1)
        c = Decimal(1) / 4
        log_ratio = ((1+c)/(1-c)).ln()
        assert shift * (log_ratio - 2*c) < c * start
        # Tail at the near corner decreases as the pole recedes. The fixture
        # evaluates signed gamma sums with high precision to track cancellation.
        magnitudes = [abs(hankel_value(start, start, shift, degree)) for degree in (4, 8, 16, 32)]
        assert all(0 < later < earlier for earlier, later in zip(magnitudes, magnitudes[1:]))
        degree = 16
        nodes = [start + Decimal(index) / 4 for index in range(5)]
        matrix = [[hankel_value(t, s, shift, degree) / 4 for s in nodes] for t in nodes]
        norm = max(sum(abs(value) for value in row) for row in matrix)
        assert 0 < norm < Decimal('1e-4')
        rhs = [-(Decimal(6) / t**4) for t in nodes]
        correction = rhs
        for _ in range(4):
            correction = [target - sum(value * amplitude for value, amplitude in zip(row, correction))
                          for row, target in zip(matrix, rhs)]
        residual = [amplitude + sum(value * entry for value, entry in zip(row, correction)) - target
                    for amplitude, row, target in zip(correction, matrix, rhs)]
        assert max(abs(value) for value in residual) <= norm**5 * max(abs(value) for value in rhs)


def verify_covariance():
    for k, numerator, cross in ((0.05, 1.2, 0.005), (0.21, 1.2, 0.021), (1.5, -3.0, 0.1)):
        vacuum = k
        velocity = numerator / k**2
        radius = sqrt(vacuum**2 + velocity**2 / 4 + cross**2)
        shift, degree = 2.0, 4
        z = shift * k / degree
        phase = complex_exp(2j * shift * k) * ((1 - 1j*z) / (1 + 1j*z))**degree
        values = []
        for sign in (-1, 1):
            pairing = phase * complex(-velocity/2, sign*cross)
            # Compute the smaller diagonal from the product to avoid the
            # low-momentum cancellation in radius minus the larger magnitude.
            off_diagonal = -pairing.imag
            larger = radius + abs(pairing.real)
            smaller = (vacuum**2 + off_diagonal**2) / larger
            position, momentum = (smaller, larger) if pairing.real < 0 else (larger, smaller)
            assert isclose(abs(pairing), sqrt(radius**2 - vacuum**2), rel_tol=2e-13)
            assert position > 0 and momentum > 0
            assert isclose(position*momentum-off_diagonal**2, vacuum**2, rel_tol=2e-8)
            values.append(k*k * (position+momentum-2*vacuum))
        assert isclose(values[0], values[1], rel_tol=2e-13)
        assert 0 <= radius - sqrt(vacuum**2 + velocity**2 / 4) <= abs(cross)


def main():
    root = Path(__file__).resolve().parent.parent
    sources = {
        'radiation-pure-covariance-delay': '8c383d1fd36a651603dac8d1e4e7837f94bc383e38b9c689062aae13be20e85e',
        'radiation-pure-infrared-anomaly': '0777df15a493aba458d0dd8c959eef519763e9279d74ea51f1fec9f03ef9232a',
        'radiation-covariance-reconstruction': '3a286e7fa5fff2895fd2b242a769631c9426fcf718a4b67772630c96ca9f8d90',
        'radiation-causal-weyl-observation': '00e566c3e3ec4d842896e6fd2d593f25847fdf8c4cef2badb82d28fffe3d9d0b',
    }
    paths = [Path(argument) for argument in sys.argv[1:]] or [root / slug / 'README.md' for slug in sources]
    for path, expected in zip(paths, sources.values(), strict=True):
        assert sha256(path.read_bytes()).hexdigest() == expected
    verify_phase_and_support()
    verify_gamma_transform()
    verify_hankel_fixture()
    verify_covariance()
    print('All-pass phase, rational gamma transform, Hankel contraction and pure covariance passed')


if __name__ == '__main__':
    main()
