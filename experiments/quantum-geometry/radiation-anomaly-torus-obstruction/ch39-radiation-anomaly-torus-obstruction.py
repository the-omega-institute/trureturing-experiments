"""Compare the cubic reciprocal sum and the finite Green-function shell formula."""

from collections import Counter
from hashlib import sha256
import math
from pathlib import Path
import sys


def shell_counts(cube_radius):
    return Counter(
        first**2 + second**2 + third**2
        for first in range(-cube_radius, cube_radius + 1)
        for second in range(-cube_radius, cube_radius + 1)
        for third in range(-cube_radius, cube_radius + 1)
        if first or second or third
    )


def green_constant():
    # Integrate the heat kernel minus its free-space singular kernel. Poisson
    # summation gives the image expansion before the split and Fourier after it.
    split = 1 / (4 * math.pi)
    early = math.fsum(
        count * math.erfc(math.sqrt(square) / (2 * math.sqrt(split))) / (4 * math.pi * math.sqrt(square))
        for square, count in shell_counts(4).items()
    )
    late = math.fsum(
        count * math.exp(-4 * math.pi**2 * square * split) / (4 * math.pi**2 * square)
        for square, count in shell_counts(4).items()
    )
    return early + late - split - 1 / (4 * math.pi**1.5 * math.sqrt(split))


def fourier_value(time, counts):
    return math.fsum(
        count * math.sin(2 * math.pi * time * math.sqrt(square))**2 / ((2 * math.pi)**4 * square**2)
        for square, count in counts.items()
    )


def shell_value(time, constant):
    arrivals = shell_counts(math.ceil(2 * time))
    correction = math.fsum(
        count * (time - math.sqrt(square) / 2)**2 / (4 * math.pi * math.sqrt(square))
        for square, count in arrivals.items()
        if square < 4 * time**2
    )
    return time / (4 * math.pi) + constant * time**2 + time**4 / 3 - correction


def verify_profiles():
    constant = green_constant()
    assert math.isclose(constant, -0.225784959440758, abs_tol=3e-15)
    radius = 53
    counts = shell_counts(radius)
    # The omitted max-norm shells contain 24j²+2 points at norm at least j.
    tail_bound = (24 / radius + 2 / (3 * radius**3)) / (2 * math.pi)**4
    for time in (0.18, 0.37, 0.49, 0.5, 0.51, 0.68, math.sqrt(2) / 2, 0.83, 1.19, 1.73):
        direct = fourier_value(time, counts)
        difference = shell_value(time, constant) - direct
        assert -1e-12 <= difference <= tail_bound

    epsilon = 1e-4
    for arrival, multiplicity in ((0.5, 6), (math.sqrt(2) / 2, 12), (math.sqrt(3) / 2, 8)):
        def second_difference(center):
            return (
                shell_value(center + epsilon, constant) - 2 * shell_value(center, constant)
                + shell_value(center - epsilon, constant)
            ) / epsilon**2

        jump = second_difference(arrival + 2 * epsilon) - second_difference(arrival - 2 * epsilon)
        expected = -multiplicity / (4 * math.pi * arrival)
        assert math.isclose(jump, expected, abs_tol=0.004)

    unit = 1e-6
    assert math.isclose(2 * math.pi**2 * shell_value(unit, constant) / unit, math.pi / 2, rel_tol=4e-6)
    for side, time in ((150, 40), (275, 61), (920, 183)):
        spacing = 2 * math.pi / side
        raw = spacing**3 / (4 * math.pi) * math.fsum(
            count * math.sin(spacing * math.sqrt(square) * time)**2 / (spacing**4 * square**2)
            for square, count in counts.items()
        )
        assert math.isclose(raw / side, 2 * math.pi**2 * fourier_value(time / side, counts), rel_tol=1e-14)

    for time in (0.27, 0.4, 0.6, 0.9, 1.3, 1.7):
        step = 2e-4
        center = shell_value(time, constant)
        left = shell_value(time - step, constant)
        right = shell_value(time + step, constant)
        differential_trace = (right - 2 * center + left) / step**2
        differential_trace -= (right - left) / (step * time)
        differential_trace += 2 * center / time**2
        arrivals = shell_counts(math.ceil(2 * time))
        shell_trace = 2 * time**2 - math.fsum(
            count * math.sqrt(square) / (8 * math.pi * time**2)
            for square, count in arrivals.items() if square < 4 * time**2
        )
        assert math.isclose(differential_trace, shell_trace, abs_tol=3e-7)

    horizon = 32
    integration = math.fsum(
        count * (0.5 - math.sin(4 * math.pi * horizon * math.sqrt(square))
                 / (8 * math.pi * horizon * math.sqrt(square))) / ((2 * math.pi)**4 * square**2)
        for square, count in counts.items()
    )
    predicted_mean = 0.5 * math.fsum(
        count / ((2 * math.pi)**4 * square**2) for square, count in counts.items()
    )
    assert math.isclose(integration, predicted_mean, abs_tol=5e-6)


def main():
    source = Path(sys.argv[1]) if len(sys.argv) == 2 else (
        Path(__file__).resolve().parent.parent / "radiation-infrared-anomaly-cancellation" / "README.md"
    )
    assert sha256(source.read_bytes()).hexdigest() == "88ba9aa8a06d0501f0456188ce3a2eb782edfc58817ad754180c10dfa8f47d62"
    verify_profiles()
    print("25 reciprocal-lattice, Green-function shell, normalization, trace and mean checks passed")


if __name__ == "__main__":
    main()
