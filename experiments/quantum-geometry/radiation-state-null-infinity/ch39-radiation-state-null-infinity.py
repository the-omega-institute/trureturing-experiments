"""Replay the infrared covariance correction and its far-field normalization."""

from fractions import Fraction
from hashlib import sha256
from math import comb, factorial
from pathlib import Path
import sys


def verify_null_covariance():
    slope = Fraction(7, 5)
    anomaly = Fraction(1, 360)
    intercept = Fraction(4, 9)
    for source_time in (Fraction(2), Fraction(5, 2), Fraction(3)):
        limit = intercept - anomaly / source_time
        errors = []
        for distance in (Fraction(20), Fraction(40), Fraction(80)):
            # These are the exact primitives after dropping the decaying
            # sine transform of the radial position departure.
            stationarity = -slope * distance**2 / 2 + intercept - anomaly / distance
            pairing = (
                slope * (source_time * distance + distance**2 / 2)
                - anomaly / source_time + anomaly / (source_time + distance)
            )
            covariance = (stationarity + pairing) / distance
            scaled_difference = distance * (covariance - slope * source_time)
            exact_error = -anomaly * source_time / (distance * (source_time + distance))
            assert scaled_difference - limit == exact_error
            errors.append(abs(exact_error))
        assert all(later < earlier / 3 for earlier, later in zip(errors, errors[1:]))


def time_fixture(degree=9):
    # Compact polynomial test on [2, 3], with derivatives up to order eight
    # vanishing at its endpoints. Purely spatial Laplacians integrate to zero.
    polynomial = [0] * (2 * degree + 1)
    for i in range(degree + 1):
        for j in range(degree + 1):
            polynomial[i + j] += (
                comb(degree, i) * (-2)**(degree - i)
                * comb(degree, j) * 3**(degree - j) * (-1)**j
            )
    return polynomial


def integral_over_s(polynomial, derivative):
    # After differentiating, divide term by term by s and integrate on [2,3].
    rational = Fraction(0)
    logarithmic = 0
    for degree, coefficient in enumerate(polynomial):
        if degree < derivative:
            continue
        value = coefficient * factorial(degree) // factorial(degree - derivative)
        exponent = degree - derivative
        if exponent:
            rational += Fraction(value * (3**exponent - 2**exponent), exponent)
        else:
            logarithmic += value
    return rational, logarithmic


def verify_anomaly_sign():
    from decimal import Decimal, localcontext

    polynomial = time_fixture()
    with localcontext() as context:
        context.prec = 76
        log_ratio = (Decimal(3) / 2).ln()
        for m in (2, 3, 4):
            rational, logarithmic = integral_over_s(polynomial, 2 * m)
            integral = Decimal(rational.numerator) / rational.denominator + logarithmic * log_ratio
            # A midpoint box of width 1/2 has (s-2)(3-s) >= 3/16.
            lower_bound = Fraction(factorial(2 * m), 2 * 3**(2 * m + 1)) * Fraction(3, 16)**9
            assert integral > Decimal(lower_bound.numerator) / lower_bound.denominator
            print(f"m={m}: integrated T(P^m h / t) positive, time factor {integral:.8e}")


def main():
    root = Path(__file__).resolve().parent.parent
    sources = (
        ("radiation-pure-infrared-anomaly", "0777df15a493aba458d0dd8c959eef519763e9279d74ea51f1fec9f03ef9232a"),
        ("radiation-causal-weyl-observation", "00e566c3e3ec4d842896e6fd2d593f25847fdf8c4cef2badb82d28fffe3d9d0b"),
        ("radiation-wick-null-infinity", "17804ffde9c2cd128010b796ef18c5b07768e55725092c7f2de7da225a1f1026"),
    )
    paths = [Path(argument) for argument in sys.argv[1:]] or [root / slug / "README.md" for slug, _ in sources]
    for path, (_, digest) in zip(paths, sources, strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    verify_null_covariance()
    verify_anomaly_sign()


if __name__ == "__main__":
    main()
