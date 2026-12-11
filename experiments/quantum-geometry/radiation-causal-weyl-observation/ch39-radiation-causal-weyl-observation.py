"""Replay the angular averaging and exact equal-time covariance recovery."""

from fractions import Fraction
from hashlib import sha256
from math import cos, isclose, sin
from pathlib import Path
import sys


def verify_angular_average():
    for k in (0.03, 0.8, 3.5):
        for center, radius in ((-2.5, 0.2), (0.0, 1.4), (2.1, 0.9)):
            lower = 2 * k * (center - radius / 2)
            upper = 2 * k * (center + radius / 2)
            sinc = sin(k * radius) / (k * radius)
            cosine_average = (sin(upper) - sin(lower)) / (2 * k * radius)
            sine_average = (cos(lower) - cos(upper)) / (2 * k * radius)
            assert isclose(cosine_average, cos(2 * k * center) * sinc, abs_tol=2e-14)
            assert isclose(sine_average, sin(2 * k * center) * sinc, abs_tol=2e-14)


def verify_cone_bounds():
    start, deadline = Fraction(3), Fraction(8)
    for first in (Fraction(31, 10), Fraction(7, 2), Fraction(5), Fraction(79, 10)):
        for second in (Fraction(16, 5), Fraction(4), Fraction(11, 2), Fraction(31, 4)):
            for fraction in (Fraction(0), Fraction(1, 2), Fraction(99, 100)):
                radius = fraction * (2 * deadline - first - second)
                minus, plus = (first - second) / 2, (first + second) / 2
                assert abs(minus) + radius / 2 < deadline - start
                assert 2 * start - deadline < plus - radius / 2
                assert plus + radius / 2 < deadline

    for point in (Fraction(-199, 100), Fraction(-1), Fraction(0), Fraction(3), Fraction(799, 100)):
        time = (max(start, point) + (deadline + point) / 2) / 2
        separation = time - point
        assert start < time < deadline and 0 < separation < deadline - time
        assert time - separation == point


def positive_part(x):
    return max(Fraction(0), x)


def verify_equal_time_recovery():
    # A fourth difference of truncated cubics is compact. Subtracting a
    # translate gives it zero integral while preserving its visible right lobe.
    knots = (Fraction(-11, 4), Fraction(-21, 8), Fraction(-5, 2), Fraction(-19, 8), Fraction(-9, 4))
    weights = (1, -4, 6, -4, 1)

    def profile(q):
        return sum(weight * (positive_part(q - knot)**3 - positive_part(q - knot + 1)**3) for knot, weight in zip(knots, weights, strict=True))

    def primitive(q):
        return sum(weight * (positive_part(q - knot)**4 - positive_part(q - knot + 1)**4) / 4 for knot, weight in zip(knots, weights, strict=True))

    def numerator(time, delta, coefficient):
        return 2 * coefficient * delta**3 / 3 + primitive(time + delta) - primitive(time - delta)

    # At deadline 8 the earliest endpoint is −2. The pairing fixture stays unseen.
    for time, delta in ((Fraction(25, 8), Fraction(19, 4)), (Fraction(5), Fraction(2)), (Fraction(7), Fraction(1, 2))):
        assert 3 < time < 8 - delta
        assert numerator(time, delta, 0) == 0

    # At deadline 9 the lower endpoint can be inside the pairing profile.
    time, delta = Fraction(25, 8), Fraction(45, 8)
    assert 3 < time < 9 - delta and time - delta == Fraction(-5, 2)
    assert profile(time + delta) == 0 and profile(time - delta) != 0
    assert numerator(time, delta, 0) != 0

    # Exact five-point first differentiation on the local quartic intervals.
    time += Fraction(1, 48)
    eps = Fraction(1, 1000)
    for coefficient in (Fraction(0), Fraction(7, 10)):
        def derivative(vary):
            return (vary(-2 * eps) - 8 * vary(-eps) + 8 * vary(eps) - vary(2 * eps)) / (12 * eps)

        observed_g = -derivative(lambda step: numerator(time + step, delta, coefficient))
        observed_f = (derivative(lambda step: numerator(time, delta + step, coefficient)) - observed_g) / 2
        assert observed_g == profile(time - delta)
        assert observed_f == coefficient * delta**2


def main():
    source = Path(sys.argv[1]) if len(sys.argv) == 2 else (
        Path(__file__).resolve().parent.parent / "radiation-covariance-reconstruction" / "README.md"
    )
    assert sha256(source.read_bytes()).hexdigest() == "3a286e7fa5fff2895fd2b242a769631c9426fcf718a4b67772630c96ca9f8d90"
    verify_angular_average()
    verify_cone_bounds()
    verify_equal_time_recovery()
    print("Angular average, cone bounds and exact equal-time profile recovery passed")


if __name__ == "__main__":
    main()
