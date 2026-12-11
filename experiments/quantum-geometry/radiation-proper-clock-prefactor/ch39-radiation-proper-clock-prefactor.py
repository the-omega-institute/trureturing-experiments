"""Check the two-dimensional phase, signed inverse, and clock prefactor."""

from fractions import Fraction
from hashlib import sha256
from math import exp, isclose, log, pi, sqrt
from pathlib import Path
import sys


def verify_hessian():
    for source, edge in ((1, 4), (4, 9), (4, Fraction(1, 4))):
        a, g = sqrt(source), sqrt(edge)
        length = 2 * a + g
        x, z = a / length, g / length
        diagonal = 2 * source / x**3 + 2 * edge / z**3
        off_diagonal = 2 * edge / z**3
        determinant = diagonal**2 - off_diagonal**2
        assert determinant > 0
        assert isclose(determinant, 4 * length**7 / (source * g))
        gaussian_coefficient = (x**4 / source**2) * (2 * pi / sqrt(determinant))
        assert isclose(gaussian_coefficient, pi * a * sqrt(g) / length**7.5)


def verify_inverse_sign():
    hbar, hubble, coupling = Fraction(3, 7), Fraction(7, 2), Fraction(5, 9)
    wick_difference = Fraction(1, 40)
    physical_residual = -coupling * (-hubble * wick_difference / 2)
    normalized = 4 * physical_residual / (coupling * hbar * hubble)
    assert normalized == 2 * wick_difference / hbar > 0
    # For a fixed positive inverse kernel, the signed response uses +d.
    singular_response = -normalized
    kernel_mass = Fraction(1, 25)
    potential_difference = -kernel_mass * singular_response
    assert potential_difference > 0


def verify_clock_factor():
    beta, beta_two, phase = 1.25, -0.3, 9.0
    exponent_shift = phase * beta_two / beta**2
    errors = []
    for amplitude in (0.01, 0.001, 0.0001):
        delta = beta * amplitude + beta_two * amplitude**2
        exponential_ratio = exp(phase * beta_two / (beta * (beta + beta_two * amplitude)))
        normalized = (delta / amplitude)**7 * exponential_ratio * log(1 / amplitude) / log(1 / delta)
        errors.append(abs(normalized / (beta**7 * exp(exponent_shift)) - 1))
    assert errors[0] < 0.04 and errors[1] < 0.04 and errors[2] < 0.03


def main():
    root = Path(__file__).resolve().parent.parent
    sources = {
        'radiation-fixed-clock-exponential-rate': 'bff69f6847963c21691e803b35bf0a6ad02176c35c54e73fa17c6b4e42eb1a64',
        'radiation-fixed-clock-probe-endpoint': '98077657470e6820df3f8834aa567f4760bf659d83ea01a3ca5f73042c54903e',
        'radiation-nonlinear-causal-constraint': '88b3e96a10232573a78ce2a4e5a96674acfd00f2f7dec4d2c5330db15d2d1641',
        'radiation-linear-retarded-constraint': '61a48f2fdc0af26e7778e0f8326cb5945cea9400ef549bc613a9f4221ee29897',
    }
    paths = [Path(arg) for arg in sys.argv[1:]] or [root / slug / 'README.md' for slug in sources]
    for path, digest in zip(paths, sources.values(), strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    verify_hessian()
    verify_inverse_sign()
    verify_clock_factor()
    print('Hessian coefficient, positive inverse response and second-order clock factor passed')


if __name__ == '__main__':
    main()
