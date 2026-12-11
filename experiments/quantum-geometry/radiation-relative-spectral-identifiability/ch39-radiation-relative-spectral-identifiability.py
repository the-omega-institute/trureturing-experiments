"""Replay logarithmic Ingham cutoff and the finite all-pass difference."""

from fractions import Fraction
from hashlib import sha256
from cmath import exp
from math import exp as real_exp, isclose, log, sin
from pathlib import Path
import sys


def verify_threshold():
    # Integrate u^(-p) after the change of variable u=log(x).
    for upper_exponent in (2, 4, 8):
        upper = 2**upper_exponent
        critical_integral = log(upper)
        assert isclose(critical_integral, upper_exponent * log(2))
        integrable_case = 1 - 1 / upper
        assert 0 < integrable_case < 1


def verify_uniform_convolution():
    p = 2
    a = 0.01
    coefficient = a / 2
    cutoff = 100
    def width(index):
        return a / (index * log(real_exp(1) + index)**p)

    # The decreasing upper comparison a/(j log(j)^2) bounds the tail.
    support_upper = sum(width(j) for j in range(1, cutoff + 1)) + a / log(cutoff)
    assert support_upper < 0.1
    for radius in (100000, 1000000, 10000000):
        count = int(coefficient * radius / log(real_exp(1) + radius)**p)
        assert count >= 1
        log_product = 0.0
        for index in range(1, count + 1):
            argument = radius * width(index)
            assert argument >= 2
            factor = abs(sin(argument) / argument)
            assert factor <= 0.5
            log_product += log(factor)
        assert log_product <= -count * log(2)


def verify_all_pass_difference():
    for n in (1, 4, 16):
        ell = Fraction(3, 2 * n)
        for k in (Fraction(1, 10), Fraction(1), Fraction(5)):
            z = float(2 * ell * k)
            unit_phase = exp(6j * float(k)) * ((1 - 1j*z)/(1 + 1j*z))**n
            multiplied_phase = unit_phase * float((1 + 4*ell*ell*k*k)**n)
            pure_polynomial = exp(6j * float(k)) * (1 - 1j*z)**(2*n)
            assert isclose(abs(unit_phase), 1)
            assert abs(multiplied_phase - pure_polynomial) <= 1e-12 * abs(pure_polynomial)
            assert abs(multiplied_phase) > 0


def main():
    root = Path(__file__).resolve().parent.parent
    sources = (
        ("radiation-covariance-reconstruction", "3a286e7fa5fff2895fd2b242a769631c9426fcf718a4b67772630c96ca9f8d90"),
        ("radiation-pure-arbitrary-horizon", "1b285db1e0d2f769239185c995a1b8eea8aa4a003f865aa790ef3037663de803"),
        ("radiation-causal-weyl-observation", "00e566c3e3ec4d842896e6fd2d593f25847fdf8c4cef2badb82d28fffe3d9d0b"),
    )
    paths = [Path(argument) for argument in sys.argv[1:]] or [root / slug / "README.md" for slug, _ in sources]
    for path, (_, digest) in zip(paths, sources, strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    verify_threshold()
    verify_uniform_convolution()
    verify_all_pass_difference()
    print("Logarithmic threshold, compact uniform convolution and all-pass difference passed")


if __name__ == "__main__":
    main()
