"""Replay the exact radiation coefficients and the cosine inversion."""

from fractions import Fraction
from hashlib import sha256
import math
from pathlib import Path
import sys


def weighted_integral(function, stop, count=65536):
    step = stop / count
    odd = math.fsum(function(index * step) for index in range(1, count, 2))
    even = math.fsum(function(index * step) for index in range(2, count, 2))
    return (step / 3) * (function(0) + function(stop) + 4 * odd + 2 * even)


def line_shape(momentum):
    return (math.sin(momentum) / momentum)**8 if momentum else 1.0


def wick_square(spectrum, time, cutoff):
    def integrand(momentum):
        factor = math.sin(momentum * time) / momentum if momentum else time
        return spectrum(momentum) * factor**2

    return weighted_integral(integrand, cutoff)


def verify_trace_energy():
    gamma = Fraction(1, 360)
    for eta in map(Fraction, (2, 3, 5, 8)):
        square = 4 * eta**2 + 7 * eta - gamma / eta**2
        first = 8 * eta + 7 + 2 * gamma / eta**3
        second = 8 - 6 * gamma / eta**4
        trace = (second - 2 * first / eta + 2 * square / eta**2) / (2 * eta**4)
        assert trace + 1 / (60 * eta**8) == 0
        energy = -first / (2 * eta) + square / (2 * eta**2) + 1 / (240 * eta**4)
        assert energy == -2
        linear_square = square - 4 * eta**2
        linear_first = first - 8 * eta
        assert -linear_first / (2 * eta) + linear_square / (2 * eta**2) + 1 / (240 * eta**4) == 0


def verify_compact_autocorrelation():
    # This spline fixture has a cosine transform supported on |2t| <= 8.
    # In the integral for B0, the omitted constant tail contributes 1/(2 cutoff).
    cutoff = 48

    def deficit(momentum):
        return (1 - line_shape(momentum)) / momentum**2 if momentum else 4 / 3

    intercept = (weighted_integral(deficit, cutoff) + 1 / cutoff) / 2
    plateau = weighted_integral(line_shape, cutoff) / 2
    for time in (4.125, 4.7, 6.25, 8.0):
        assert math.isclose(wick_square(line_shape, time, cutoff),
                            math.pi * time / 2 - intercept, abs_tol=1e-10)
        raised = wick_square(lambda k: k**2 * line_shape(k), time, cutoff)
        assert math.isclose(raised, plateau, abs_tol=3e-11)
        cosine = 2 * weighted_integral(lambda k: line_shape(k) * math.cos(2 * k * time), cutoff)
        assert abs(cosine) < 1e-10


def verify_signed_inversion():
    # Independent analytic transform with the same inverse-square leading tail.
    gamma = 1 / 360
    spectrum = lambda k: -2 * gamma * k**2 * (2 * k - 1) * math.exp(-2 * k)
    assert spectrum(0.25) > 0 > spectrum(1)
    for time in (0.0, 0.3, 1.7, 4.5, 9):
        direct = -gamma * time**2 / (1 + time**2)**2
        assert math.isclose(wick_square(spectrum, time, 40), direct, abs_tol=1e-13)
    velocity = lambda k: math.exp(-k**2)
    for time in (0.0, 0.1, 2, 12):
        pointwise_energy = 0.5 * weighted_integral(
            lambda k: velocity(k) * (math.sin(k * time)**2 + math.cos(k * time)**2), 10
        )
        assert math.isclose(pointwise_energy, math.sqrt(math.pi) / 4, abs_tol=1e-13)


def main():
    source = Path(sys.argv[1]) if len(sys.argv) == 2 else (
        Path(__file__).resolve().parent.parent / "radiation-conformal-retarded-kernel" / "README.md"
    )
    assert sha256(source.read_bytes()).hexdigest() == "7791c73c73aad9da17d8a028d6d2f2bf3dc80ce753dbdaa07db7a9be31a45d4a"
    verify_trace_energy()
    verify_compact_autocorrelation()
    verify_signed_inversion()
    print("34 exact coefficients, compact autocorrelation, signed inversion and energy checks passed")


if __name__ == "__main__":
    main()
