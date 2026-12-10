"""Replay the affine, coherent Gaussian, and scalar time-average estimates."""

import argparse
import cmath
from fractions import Fraction as Q
from hashlib import sha256
from math import exp, isclose, pi, sqrt
from pathlib import Path


SOURCES = {
    "cook": (
        "radiation-four-standing-incoming-loss",
        "809b28578733c56d4c39222c152383e6119d828561e538b746036fce536b253d",
    ),
    "tangent": (
        "radiation-four-standing-exponential-tangent",
        "08dab437aaf6afea0df71f8dd438334c393edcb860c4c7d694312aefaea6af5a",
    ),
    "crossing": (
        "radiation-four-standing-coherent-crossing",
        "aeec3a750a632308071677318dad1043591c9f721f11a699814bdb6686763f37",
    ),
}


def source_arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    siblings = Path(__file__).resolve().parent.parent
    for name, (directory, _) in SOURCES.items():
        parser.add_argument(
            "--" + name, type=Path, default=siblings / directory / "README.md"
        )
    return parser.parse_args()


def check_sources(args):
    for name, (_, expected) in SOURCES.items():
        path = getattr(args, name)
        actual = sha256(path.read_bytes()).hexdigest()
        assert actual == expected, f"{path} has SHA-256 {actual}, expected {expected}"


def check_affine_scale():
    # Two pairs in canonical order (x, eta, q, p), with a fixed symplectic shear.
    shear = Q(1, 3)
    nu, momentum, transverse_position, transverse_momentum = (
        Q(3, 2), Q(-2, 5), Q(7, 3), Q(1, 7)
    )

    def raw_shape(x, eta, q, p):
        return nu * (x + shear * q) + momentum * eta + (
            transverse_position * q + transverse_momentum * (p - shear * eta)
        )

    count = 0
    for t in (2, 3, 5, 9, 17):
        h = Q(1, t**16)
        width = Q(t**4)
        mollifier = Q(1, t**3)
        ray_center = Q(1, 100) / h
        assert h * width**4 == 1
        assert (width * mollifier) ** 2 / width == Q(1, t**2)
        assert width**2 / ray_center == Q(100, t**8)
        for boost in (Q(-3050), Q(0), Q(9, 5)):
            for center_q, center_p in ((Q(0), Q(0)), (Q(3, 7), Q(-2, 3))):
                center = raw_shape(ray_center, boost, center_q, center_p)
                x, eta, q, p = Q(-4, 5), Q(3, 4), Q(2, 9), Q(-5, 7)
                pushed = raw_shape(
                    ray_center + width * x,
                    boost + eta / width,
                    center_q + q,
                    center_p + p,
                )
                offset = (pushed - center) / width
                assert offset == (
                    nu * x
                    + (momentum - shear * transverse_momentum) * eta / width**2
                    + ((transverse_position + shear * nu) * q
                       + transverse_momentum * p) / width
                )
                assert center - ray_center * nu == raw_shape(
                    Q(0), boost, center_q, center_p
                )
                count += 1
    return count


def check_log_budget():
    # For exp(-x^2/d^2) amplitudes the position variance is d^2/4,
    # and raw coherent convolution adds 1/2 in each quadrature.
    count = 0
    for t in (6, 8, 13, 21, 34):
        width = Q(t**4)
        regularized_variance = Q(t*t, 4) + Q(1, 2)
        fixed_state_variance = width**2 / 4 + Q(1, 2)
        center = Q(1, 100) * width**4
        for nu in (Q(1, 3), Q(3, 2), Q(7, 2)):
            for gap in (Q(1, 10), Q(1)):
                log_budget = -gap * width + nu**2 * regularized_variance / 2
                assert log_budget < -gap * width / 2
                # At the same time the original sharp raw coherent smoothing
                # cost is dominated by the shorter physical clock.
                time_budget = -nu * center + nu**2 * fixed_state_variance / 2
                assert time_budget < -nu * center / 2
                count += 1
    return count


def check_gaussian_moment():
    count = 0
    for physical_width in (2.0, 4.0, 8.0):
        variance_x = physical_width**2 / 4.0 + 0.5
        variance_p = physical_width**-2 + 0.5
        for variance in (variance_x, variance_p):
            deviation = sqrt(variance)
            for coefficient in (-1.5, 0.75, 2.0):
                # Integrate the tilted centered Gaussian and compare with
                # completing the square. The interval surrounds its tilted mean.
                def integrand(x):
                    return exp(coefficient * x - x*x / (2.0 * variance))

                tilted_mean = coefficient * variance
                start = tilted_mean - 12 * deviation
                steps = 4096
                spacing = 24 * deviation / steps
                values = sum(
                    (4 if k % 2 else 2) * integrand(start + k * spacing)
                    for k in range(1, steps)
                )
                integral = spacing / 3 * (
                    integrand(start) + values + integrand(start + steps * spacing)
                )
                result = integral / sqrt(2 * pi * variance)
                expected = exp(coefficient**2 * variance / 2)
                assert isclose(result, expected, rel_tol=3e-13)
                count += 1
    return count


def check_time_average():
    # For b = 1 on [0,2*pi], integrate low and high energies separately.
    duration = 2 * pi
    count = 0
    for power in (4, 8, 12, 16):
        low = 2.0**-power
        high = 2.0**power
        for energy in (low, high, high + 0.5):
            oscillation = cmath.exp(-1j * duration * energy)
            average = (1 - oscillation) / (1j * duration * energy)
            if energy < 1:
                assert abs(average - 1) <= duration * energy / 2
            else:
                assert abs(average) <= 2 / (duration * energy) + 1e-15
        # Diverging integer energies have no pointwise cancellation at 2*pi.
        assert abs(cmath.exp(-1j * duration * high) - 1) < 1e-10
        count += 1
    return count


def check_spectral_windows():
    count = 0
    for size in (8, 16, 32, 64):
        # The logarithmic readouts of these energies are a uniform grid in
        # (1,2], whereas the minimum spacing of the energies grows as 2**size.
        powers = range(size + 1, 2 * size + 1)
        energies = [2**power for power in powers]
        grid = [Q(power, size) for power in powers]
        weight = Q(1, size)
        for index, reading in enumerate(grid, 1):
            assert index * weight == reading - 1
            assert (index - 1) * weight == reading - 1 - weight
        for radius in (1, 7, 31):
            assert min(right - left for left, right in zip(energies, energies[1:])) > 2 * radius
            assert sum(weight for energy in energies if abs(energy - energies[0]) <= radius) == weight
            count += 1
        # Integer frequency differences integrate to zero off the diagonal
        # over a period. The normalized time mean square is exactly 1/size.
        mean_square = sum(
            weight**2 for energy in energies for other in energies if energy == other
        )
        assert mean_square == weight
        count += 1
    return count


def main():
    check_sources(source_arguments())
    print(f"{len(SOURCES)} source digests verified")
    print(f"{check_affine_scale()} exact affine and scale checks passed")
    print(f"{check_log_budget()} exact log energy and clock comparisons passed")
    print(f"{check_gaussian_moment()} coherent Gaussian moment checks passed")
    print(f"{check_time_average()} scalar time-average fixtures passed")
    print(f"{check_spectral_windows()} exact spectral-window and mean-square fixtures passed")


if __name__ == "__main__":
    main()
