"""Replay the separated infrared kernel and the first surviving renewal coefficient."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import sys


def separated_terms(eta, source, slope, offset, gamma):
    return (
        eta**2 * (slope / 2 + gamma / source**3),
        eta * (-slope * source - 3 * gamma / (2 * source**2)),
        slope * source**2 / 2 + offset + gamma / source,
    )


def verify_kernel():
    for eta, source in ((3, 1), (7, 3), (30, 4), (65, 20)):
        eta, source = Fraction(eta), Fraction(source)
        slope, offset, gamma = Fraction(2, 3), Fraction(-1, 5), Fraction(1, 360)
        lag = eta - source
        primitive = slope * lag**2 / 2 + offset + gamma / lag
        geometry = (
            eta * lag / source**3 + lag / (eta * source)
            - eta / (2 * source**2) + source**2 / (2 * eta**3)
        )
        remainder = gamma * (source / (eta * lag) + source**2 / (2 * eta**3))
        assert primitive + gamma * geometry == (
            sum(separated_terms(eta, source, slope, offset, gamma)) + remainder
        )


def verify_renewal():
    for exponent, expected in ((Fraction(1, 4), 0), (Fraction(3, 4), 0),
                               (Fraction(5, 4), Fraction(8, 5))):
        multiplier = 1 - Fraction(3, 16) * (1 / exponent + 1 / (1 - exponent))
        assert multiplier == expected
    exponent = Fraction(-1, 4)
    assert exponent * (exponent - 1) * Fraction(8, 5) == Fraction(1, 2)


def verify_moments_and_scale_factor():
    # Two point masses in proper time illustrate the moment arguments. Their
    # supports have rational quarter powers, making the replay exact.
    slope, offset, gamma = Fraction(2, 3), Fraction(-1, 5), Fraction(1, 360)
    gravitational_coefficient, amplitude = Fraction(8), Fraction(4)
    weights = []
    for root in (Fraction(3), Fraction(5)):
        source = root**2  # A=2
        common = -4 / (2 * root)
        separated = separated_terms(1, source, slope, offset, gamma)
        b0, _, b2 = [common * value for value in separated]
        leading = 2 * gravitational_coefficient * root + b0
        assert leading > 0
        weights.append((leading, b2))
    (first, first_b2), (second, second_b2) = weights
    assert first_b2 / first != second_b2 / second

    # The exact missing integrals for W(t)=amplitude*t^(-9/4) from t to infinity.
    for root in (Fraction(2), Fraction(3), Fraction(7)):
        time = root**4
        quarter_tail = amplitude / time
        three_quarters_tail = 2 * amplitude / root**2
        assert -quarter_tail + three_quarters_tail / root**2 == amplitude / time


def main():
    root = Path(__file__).resolve().parent.parent
    slugs = ("radiation-exact-background-growth", "radiation-matched-growth",
             "radiation-retarded-compatible-decay")
    paths = [Path(name) for name in sys.argv[1:]] if len(sys.argv) == 4 else [
        root / slug / "README.md" for slug in slugs
    ]
    expected = (
        "163912c7f5b1b8ddd033d305b35f3304f002613c64a0681315af12799d23c51c",
        "2ce84c8d799b5ead19b06cc3064e161afb7245863dbe5229cd59909718e3a103",
        "29ad2cb56d96df56e77ee5eec0a1b799663a14957a53abb8fcdbf7944dddb44b",
    )
    for path, digest in zip(paths, expected, strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    verify_kernel()
    verify_renewal()
    verify_moments_and_scale_factor()
    print("Infrared kernel separation, renewal coefficients and attainable moments passed")


if __name__ == "__main__":
    main()
