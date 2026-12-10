"""Replay the radial mask and squeezed Gaussian factors."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import exp, isclose, pi, sqrt
from pathlib import Path


SOURCES = {
    "tangent": (
        "radiation-four-standing-exponential-tangent",
        "08dab437aaf6afea0df71f8dd438334c393edcb860c4c7d694312aefaea6af5a",
    ),
    "crossing": (
        "radiation-four-standing-coherent-crossing",
        "aeec3a750a632308071677318dad1043591c9f721f11a699814bdb6686763f37",
    ),
}


def reference_mask(radius_ratio):
    # This piecewise linear profile is used only for exact mask arithmetic.
    # The operator argument allows any smooth profile with the stated plateaus.
    return max(F(0), min(F(1), 2 - radius_ratio))


def check_masks():
    cases = 0
    direction_length = F(5, 4)
    for amplitude, relative_radius, offset in product(
        (F(32), F(64), F(128)),
        (F(1, 4), F(5, 8), F(5, 6), F(1), F(5, 4), F(2)),
        (F(-2, 3), F(0), F(1, 5)),
    ):
        cutoff_radius = amplitude * relative_radius
        assert amplitude * direction_length + offset > 0
        centered = reference_mask(amplitude * direction_length / cutoff_radius)
        displaced = reference_mask((amplitude * direction_length + offset) / cutoff_radius)
        assert centered == reference_mask(direction_length / relative_radius)
        assert abs(displaced - centered) <= abs(offset) / cutoff_radius
        if relative_radius <= direction_length / 2:
            assert centered == 0
        if relative_radius >= direction_length:
            assert centered == 1
        cases += 1
    assert reference_mask(F(3, 2)) == F(1, 2)
    return cases


def check_squeeze():
    cases = 0
    for scale, slope, point, center in product(
        (F(1, 7), F(3, 8), F(1), F(9, 4)),
        (F(1, 2), F(4, 5), F(3, 2)),
        (F(-4, 5), F(2, 7)),
        (F(-1, 3), F(0), F(2, 3)),
    ):
        # The squeezed position variance is scale²/2. The coherent
        # measurement adds the original vacuum variance 1/2.
        variance = (1 + scale**2) / 2
        combined = -(point - center)**2 / (2 * variance) + slope * point
        shifted = -(point - center - slope * variance)**2 / (2 * variance)
        shifted += slope * center + slope**2 * variance / 2
        assert combined == shifted
        assert slope**2 * variance / 2 == slope**2 / 4 + (scale * slope)**2 / 4
        cases += 1

    for beta, gamma in ((F(0), F(1, 4)), (F(1, 4), F(3, 4)), (F(2, 5), F(9, 10))):
        assert 2 * beta < gamma < 1
        assert 2 * gamma - 2 * beta > gamma
        cases += 1
    return cases


def check_gaussian():
    cases = 0
    left, right, steps = -20, 20, 4096
    step = (right - left) / steps
    for scale, slope in product((0.125, 0.5, 1.0, 2.0), (0.25, 0.75, 1.25)):
        variance = (1 + scale**2) / 2
        normalization = 1 / sqrt(2 * pi * variance)
        value = step * normalization * sum(
            exp(-point**2 / (2 * variance) + slope * point)
            for index in range(steps)
            for point in (left + (index + 0.5) * step,)
        )
        assert isclose(value, exp((slope**2 + (scale * slope)**2) / 4), rel_tol=1e-12)
        cases += 1
    return cases


def main():
    parser = ArgumentParser(description=__doc__)
    root = Path(__file__).resolve().parent.parent
    for name, (directory, _) in SOURCES.items():
        parser.add_argument(f"--{name}", type=Path, default=root / directory / "README.md")
    args = parser.parse_args()
    for name, (_, digest) in SOURCES.items():
        assert sha256(getattr(args, name).read_bytes()).hexdigest() == digest, name

    print(f"PASS {check_masks()} exact radial mask checks")
    print(f"PASS {check_squeeze()} exact covariance and exterior scale checks")
    print(f"PASS {check_gaussian()} squeezed Gaussian quadrature checks")


if __name__ == "__main__":
    main()
