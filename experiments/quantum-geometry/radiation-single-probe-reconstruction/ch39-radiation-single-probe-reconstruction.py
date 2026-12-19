"""Check the shifted support and scaling of the two causal probe convolutions."""

from fractions import Fraction
from hashlib import sha256
from math import factorial
from pathlib import Path
import sys


def integrate_cubic(function, width):
    return width * (function(Fraction(0)) + 4 * function(width / 2) + function(width)) / 6


def verify_linear_window():
    onset = Fraction(3)
    delay = Fraction(2)

    def potential(v):
        return v - 4 * v**2

    for t in (onset + delay - 1, onset + delay, onset + delay + Fraction(1, 16), onset + delay + 1):
        width = max(Fraction(0), t - onset - delay)
        actual = integrate_cubic(lambda v: potential(v) * (width - v), width)
        assert actual == width**3 / 6 - width**4 / 3
        assert (actual != 0) == (t > onset + delay)


def verify_pairing_window():
    onset, late, delay = Fraction(3), Fraction(1), Fraction(3, 2)
    first_visible = 2 * onset - late + delay

    def primitive(v):
        return v - 3 * v**2

    def convolved_primitive(v):
        return v**3 / 6 - v**4 / 2 + 3 * v**5 / 10

    # The shifted signed fixture is g(w)=(w−delay) when w≥delay.
    for t in (first_visible - 1, first_visible, first_visible + Fraction(1, 16), first_visible + 1):
        width = max(Fraction(0), t - first_visible)
        expected = width**5 / 120 - width**6 / 60 + width**7 / 140
        expanded_product = sum(
            first * second * factorial(m) * factorial(n) * width**(m+n+3) / factorial(m+n+3)
            for m, first in ((1, 1), (2, -3))
            for n, second in ((1, 1), (2, -3))
        )
        assert expected == expanded_product
        assert (expected != 0) == (t > first_visible)
        assert width < t - onset
        if width == 0:
            continue

        # Grouping by z=x+y gives p*p, and the original density
        # is P(x)/2 with Jacobian 2 for each of the two measure factors.
        for fraction in (Fraction(1, 8), Fraction(1, 2), Fraction(7, 8)):
            z = width * fraction
            for subdivision in (Fraction(1, 3), Fraction(2, 3)):
                x, y = z * subdivision, z * (1 - subdivision)
                left = 2 * onset - t
                r, other = left + 2 * x, left + 2 * y
                assert left < r < t and left < other < t
                argument = late - (r + other) / 2 - delay
                assert argument == width - z
                assert 4 * (primitive(x) / 2) * (primitive(y) / 2) * argument == primitive(x) * primitive(y) * (width - z)

            # This product has degree four, so Boole's rule is exact.
            nodes = [z * index / 4 for index in range(5)]
            weights = (7, 32, 12, 32, 7)
            actual = z * sum(weight * primitive(x) * primitive(z - x) for weight, x in zip(weights, nodes, strict=True)) / 90
            assert actual == convolved_primitive(z)


def main():
    root = Path(__file__).resolve().parent.parent
    paths = [Path(arg) for arg in sys.argv[1:]] or [
        root / "radiation-covariance-reconstruction" / "README.md",
        root / "radiation-trajectory-identification" / "README.md",
        root / "radiation-causal-weyl-observation" / "README.md",
    ]
    digests = (
        "3a286e7fa5fff2895fd2b242a769631c9426fcf718a4b67772630c96ca9f8d90",
        "bf1fa3ef56a02f01d32d874dd9d5e110476df9cf0ef1629270d26aa7314c9867",
        "00e566c3e3ec4d842896e6fd2d593f25847fdf8c4cef2badb82d28fffe3d9d0b",
    )
    for path, digest in zip(paths, digests, strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    verify_linear_window()
    verify_pairing_window()
    print("Linear lag and shifted quadratic pairing convolutions passed")


if __name__ == "__main__":
    main()
