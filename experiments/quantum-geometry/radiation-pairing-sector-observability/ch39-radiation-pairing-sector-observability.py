"""Replay the covariance decomposition and delayed quadratic distinction."""

from fractions import Fraction
from hashlib import sha256
import math
from pathlib import Path
import sys


def verify_primitive():
    for time, source in ((1.7, 0.2), (2.8, 1.2), (3.5, 3.1)):
        for momentum in (0.03, 0.6, 2.9):
            first, second, cross, vacuum = 1.4, 2.1, -0.6, 1.2
            excess = first + second - 2 * vacuum
            difference = first - second
            lag = time - source
            covariance = (
                excess * math.cos(momentum * lag) / 2
                + difference * math.cos(momentum * (time + source)) / 2
                + cross * math.sin(momentum * (time + source))
            )
            direct = math.sin(momentum * lag) / momentum * covariance

            def primitive(at):
                return (
                    excess * at / 2
                    + difference * math.sin(2 * momentum * at) / (4 * momentum)
                    + cross * (1 - math.cos(2 * momentum * at)) / (2 * momentum)
                )

            stationary = excess * (lag / 2 - math.sin(2 * momentum * lag) / (4 * momentum))
            assert math.isclose(primitive(time) - primitive(source) - stationary, direct, abs_tol=2e-14)


def verify_positivity():
    for vacuum, excess in ((Fraction(3, 2), Fraction(1, 8)),
                           (Fraction(1, 2), Fraction(8)), (Fraction(1), Fraction(1))):
        radius = min(vacuum, excess) / 2
        for delta in (-radius, Fraction(0), radius):
            position, velocity = vacuum + delta, vacuum + excess - delta
            assert position > 0 and velocity > 0
            assert position + velocity - 2 * vacuum == excess
            assert position * velocity - vacuum**2 >= vacuum * excess / 4


def verify_propagation():
    measure = ((2.1, 1), (1.8, -0.3), (1.4, 0.2))
    for momentum in (0.12, 0.9, 4.7):
        cosine = sum(weight * math.cos(momentum * time) for time, weight in measure)
        sine = sum(weight * math.sin(momentum * time) for time, weight in measure)
        propagated = sum(
            weight * other_weight * math.cos(momentum * (time + other))
            for time, weight in measure for other, other_weight in measure
        )
        assert math.isclose(cosine**2 - sine**2, propagated, abs_tol=2e-14)

    start = Fraction(3)
    right = Fraction(3, 4)
    first_visible = 2 * start - right

    def profile(point):
        # A positive right tail and an earlier lobe of opposite sign.
        if Fraction(2, 3) < point < right:
            return (point - Fraction(2, 3)) * (right - point)
        if Fraction(1, 4) < point < Fraction(1, 3):
            return -(point - Fraction(1, 4)) * (Fraction(1, 3) - point)
        return Fraction(0)

    for time in (first_visible - Fraction(1, 60), first_visible,
                 first_visible + Fraction(1, 60)):
        left = 2 * start - time
        spacing = (time - left) / 512
        points = [left + (index + Fraction(1, 2)) * spacing for index in range(512)]
        assert all(profile((time + point) / 2) == 0 for point in points)
        # Only nodes in the positive tail can contribute. At first order their
        # weights are proportional to the length of the reachable source interval.
        active = [point for point in points if point < 2 * right - left]
        quadratic = sum(
            (point - left) * (other - left) * profile((point + other) / 2)
            for point in active for other in active
        )
        assert (quadratic > 0) == (time > first_visible)


def main():
    root = Path(__file__).resolve().parent.parent
    slugs = (
        "radiation-exact-background-growth",
        "radiation-infrared-anomaly-cancellation",
        "radiation-nonlinear-observation-delay",
        "radiation-nonlinear-causal-constraint",
    )
    paths = [Path(name) for name in sys.argv[1:]] if len(sys.argv) == 5 else [
        root / slug / "README.md" for slug in slugs
    ]
    expected = (
        "163912c7f5b1b8ddd033d305b35f3304f002613c64a0681315af12799d23c51c",
        "88ba9aa8a06d0501f0456188ce3a2eb782edfc58817ad754180c10dfa8f47d62",
        "b241b1bfba63db3be5faf6108ab56a29cee7c2affa9fc12db7875447539333e0",
        "88b3e96a10232573a78ce2a4e5a96674acfd00f2f7dec4d2c5330db15d2d1641",
    )
    for path, digest in zip(paths, expected, strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    verify_primitive()
    verify_positivity()
    verify_propagation()
    print("Energy and pairing decomposition, positive covariance and delayed quadratic checks passed")


if __name__ == "__main__":
    main()
