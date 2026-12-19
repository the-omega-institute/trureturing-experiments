"""Replay the stationary split, the control inverse, and the delayed readout."""

from fractions import Fraction
from hashlib import sha256
from math import cos, exp, isclose, pi, sin, sqrt
from pathlib import Path
import sys


def verify_mode_split():
    measure = ((-2.1, 0.2), (-0.5, -0.3), (0.9, 0.05), (2.1, 1.0))
    delta_position, delta_velocity, delta_cross = 0.3, -0.7, 0.4
    delta_sum = delta_position + delta_velocity
    for momentum in (0.013, 0.38, 7.1):
        c = sum(weight * cos(momentum * at) for at, weight in measure)
        s = sum(weight * sin(momentum * at) for at, weight in measure)
        direct = delta_position * c * c + delta_velocity * s * s + 2 * delta_cross * c * s

        def stationary(q):
            return delta_sum * (cos(2 * momentum * q) - 1) / 2

        def pairing(q):
            return delta_position * cos(2 * momentum * q) + delta_cross * sin(2 * momentum * q) - stationary(q)

        grouped = sum(
            weight * other_weight * (stationary((at - other) / 2) + pairing((at + other) / 2))
            for at, weight in measure for other, other_weight in measure
        )
        assert isclose(grouped, direct, abs_tol=2e-14)


def verify_probe_density():
    start, deadline = Fraction(3), Fraction(8)
    left = 2 * start - deadline

    def target(r):
        return (r - left) ** 2 * (deadline - r) ** 2

    def potential(time):
        r = 2 * time - deadline
        return 8 * (r - left) * (deadline - r) * (deadline + left - 2 * r)

    for r in (left, left + Fraction(1, 8), Fraction(0), Fraction(3, 2), deadline):
        upper = (r + deadline) / 2
        # Simpson's formula integrates this cubic exactly.
        density = (upper - start) * (potential(start) + 4 * potential((start + upper) / 2) + potential(upper)) / 12
        assert density == target(r)


def compact_profile(q):
    center = Fraction(-5, 2)
    half_width = Fraction(1, 4)

    def bump(at):
        return max(Fraction(0), half_width**2 - at**2) ** 3

    return bump(q - center) - bump(q - center + 1)


def verify_quadratic_window():
    onset = Fraction(3)
    center = Fraction(-5, 2)

    def read(points):
        return sum(compact_profile((point + other) / 2) for point in points for other in points) / len(points) ** 2

    early, late = Fraction(8), Fraction(9)
    early_left, late_left = 2 * onset - early, 2 * onset - late
    assert early_left > center + Fraction(1, 4)
    assert read([early_left + (early - early_left) * i / 32 for i in range(33)]) == 0
    assert late_left < center < late
    errors = []
    for width in (Fraction(1, 8), Fraction(1, 16), Fraction(1, 64)):
        points = [center + width * Fraction(i, 8) for i in range(-8, 9)]
        actual = read(points)
        assert 0 < actual < compact_profile(center)
        errors.append(compact_profile(center) - actual)
    assert errors[0] > errors[1] > errors[2]
    assert errors[-1] < compact_profile(center) / 100
    assert all(compact_profile((late + r) / 2) == 0 for r in (late_left, center, late))


def verify_inverse_fixture():
    # A translated Gaussian derivative supplies an analytic signed spectrum.
    center = -2.5

    def transform(momentum):
        factor = 4 * momentum * exp(-momentum**2) / sqrt(pi)
        return factor * sin(2 * momentum * center), -factor * cos(2 * momentum * center)

    assert transform(0) == (0.0, 0.0)
    dk = 1 / 1024
    spectrum = [(k * dk, *transform(k * dk)) for k in range(1, 9 * 1024)]
    for time in (center - 0.4, center, center + 0.4, -0.3, 2.5):
        expected = -2 * (time - center) * exp(-(time - center) ** 2)
        profile = dk * sum(a * cos(2 * k * time) + u * sin(2 * k * time) for k, a, u in spectrum)
        assert isclose(profile, expected, abs_tol=2e-12)

    for k, a, u in spectrum:
        vacuum, velocity_excess = k, exp(-sqrt(k)) / k**2
        perturb_position, perturb_cross = a / 100, u / 100
        assert abs(perturb_position) <= min(vacuum, velocity_excess) / 2
        assert perturb_cross**2 <= vacuum * velocity_excess / 8
        first, second = vacuum + perturb_position, vacuum + velocity_excess - perturb_position
        assert first * second - perturb_cross**2 - vacuum**2 >= vacuum * velocity_excess / 8


def main():
    sources = {
        "radiation-pairing-sector-observability": "3e57070e62f910624fc18414ec6af7734575ad358b8100763b42782eaf2be5c2",
        "radiation-infrared-anomaly-cancellation": "88ba9aa8a06d0501f0456188ce3a2eb782edfc58817ad754180c10dfa8f47d62",
        "radiation-nonlinear-causal-constraint": "88b3e96a10232573a78ce2a4e5a96674acfd00f2f7dec4d2c5330db15d2d1641",
        "radiation-exact-background-growth": "163912c7f5b1b8ddd033d305b35f3304f002613c64a0681315af12799d23c51c",
        "radiation-nonlinear-observation-delay": "b241b1bfba63db3be5faf6108ab56a29cee7c2affa9fc12db7875447539333e0",
    }
    root = Path(__file__).resolve().parent.parent
    paths = [Path(arg) for arg in sys.argv[1:]] or [root / slug / "README.md" for slug in sources]
    for path, expected in zip(paths, sources.values(), strict=True):
        assert sha256(path.read_bytes()).hexdigest() == expected
    verify_mode_split()
    verify_probe_density()
    verify_quadratic_window()
    verify_inverse_fixture()
    print("Stationary split, control inverse, delayed quadratic readout and transform fixture passed")


if __name__ == "__main__":
    main()
