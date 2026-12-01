"""Enclose M(t) = 1 + theta(t)/pi at the twelve frozen physical-window guards."""

import json
from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
from runpy import run_path


SOURCE_COMMIT = "81a588da17e9cd5a853e626b0f7684c9b738598b"
HEIGHTS = (
    ("58850-2^-20", 61708697599, 2**20),
    ("58850+2^-20", 61708697601, 2**20),
    ("e1-", 7898843997425, 2**27),
    ("e1+", 7898843997937, 2**27),
    ("e2-", 15797746643271, 2**28),
    ("e2+", 15797746643783, 2**28),
    ("e3-", 31595677209597, 2**29),
    ("e3+", 31595677211645, 2**29),
    ("e4-", 63191588501641, 2**30),
    ("e4+", 63191588501769, 2**30),
    ("58854-2^-20", 61712891903, 2**20),
    ("58854+2^-20", 61712891905, 2**20),
)

# Reuse the published binary interval operations, bounded log, and pair product.
arithmetic = run_path(str(Path(__file__).with_name("ch39-integer-hardy-readout.py")))
Ball = arithmetic["Ball"]
UNIT = arithmetic["UNIT"]
ONE = arithmetic["ONE"]
LOG_TWO = arithmetic["LOG_TWO"]
log_ratio = arithmetic["log_ratio"]
times = arithmetic["times"]

ATAN_TERMS = 40
# Coefficients of z^(1-2k), k = 1,...,5. The last retained term and
# the first omitted term are both explicit for each replay mode.
STIRLING = (
    Fraction(1, 12),
    Fraction(-1, 360),
    Fraction(1, 1260),
    Fraction(-1, 1680),
    Fraction(1, 1188),
)


def enclose(rational):
    return ONE.scale(rational.numerator, rational.denominator)


def atan_small(ratio):
    """Enclose arctan between the 40- and 41-term alternating sums."""
    assert 0 <= ratio <= Fraction(1, 5)
    power = ratio
    square = ratio * ratio
    partial = Fraction(0)
    for k in range(ATAN_TERMS):
        partial += (-1)**k * power / (2 * k + 1)
        power *= square
    tail = power / (2 * ATAN_TERMS + 1)
    return Ball(enclose(partial).lo, enclose(partial + tail).hi)


def log_positive(value):
    """Enclose log(value) for a rational value >= 1 by binary reduction."""
    assert value >= 1
    numerator, denominator = value.numerator, value.denominator
    exponent = numerator.bit_length() - denominator.bit_length()
    reduced_denominator = denominator << exponent
    if numerator < reduced_denominator:
        exponent -= 1
        reduced_denominator >>= 1
    return LOG_TWO.scale(exponent) + log_ratio(numerator, reduced_denominator)


PI = atan_small(Fraction(1, 5)).scale(16) - atan_small(Fraction(1, 239)).scale(4)
LOG_PI = Ball(log_positive(Fraction(PI.lo, UNIT)).lo,
              log_positive(Fraction(PI.hi, UNIT)).hi)


def archimedean_factor(height, shift, terms):
    x, y = Fraction(1, 4), height / 2
    shifted_x = x + shift
    ratio = shifted_x / y
    y_over_two = y / 2
    # In the imaginary Stirling main term, subtracting the shift's m
    # logarithms leaves (x - 1/2) * pi/2 = -pi/8.
    theta = enclose(y) * (log_positive(y) - LOG_PI - ONE) - PI.scale(1, 8)
    theta += enclose(y_over_two) * log_positive(1 + ratio**2)
    theta += enclose(Fraction(1, 2) - shifted_x) * atan_small(ratio)
    # Apply the log-Gamma recurrence on its real-axis-normalized branch.
    for offset in range(shift):
        theta += atan_small((x + offset) / y)

    norm_squared = shifted_x**2 + y**2
    inverse = (shifted_x / norm_squared, -y / norm_squared)
    inverse_squared = times(inverse, inverse)
    power = inverse
    correction = Fraction(0)
    for coefficient in STIRLING[:terms]:
        correction += coefficient * power[1]
        power = times(power, inverse_squared)

    # DLMF 5.11(ii): sec(arg(z)/2)^(2n) times the first omitted term,
    # with n = terms + 1. In the right half-plane sec^2 < 2 and |z| >= y.
    remainder = 2**(terms + 1) * abs(STIRLING[terms]) / y**(2 * terms + 1)
    radius = enclose(remainder).hi
    theta += enclose(correction) + Ball(-radius, radius)
    return ONE + theta * PI.reciprocal()


def certificate(recheck=False):
    shift, terms, scale = (16, 4, 10**38) if recheck else (0, 3, 10**30)
    endpoints = []
    for label, numerator, denominator in HEIGHTS:
        value = archimedean_factor(Fraction(numerator, denominator), shift, terms)
        lower = value.lo * scale // UNIT
        upper = -(-value.hi * scale // UNIT)
        if lower <= 0 or upper != lower + 1:
            raise ArithmeticError(f"{label}: expected a positive one-unit M enclosure at scale {scale}")
        endpoints.append({
            "label": label,
            "t": {"numerator": numerator, "denominator": denominator},
            "m_interval": [str(lower), str(upper)],
        })
    return {
        "source_commit": SOURCE_COMMIT,
        "gamma_shift": shift,
        "stirling_terms": terms,
        "m_scale": str(scale),
        "endpoints": endpoints,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--recheck", action="store_true",
                        help="shift Gamma by 16 and use one more Stirling term")
    args = parser.parse_args()
    print(json.dumps(certificate(args.recheck), indent=2))


if __name__ == "__main__":
    main()
