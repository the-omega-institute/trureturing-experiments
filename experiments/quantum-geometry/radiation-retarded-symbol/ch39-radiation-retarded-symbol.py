#!/usr/bin/env python3
"""Check the frozen causal symbol, its three poles and the spectral tail."""

import argparse
from cmath import exp as complex_exp, log as complex_log
from fractions import Fraction
from hashlib import sha256
from math import cos, exp, isclose, log, pi, sin
from pathlib import Path


def increasing_root(function, lower, upper):
    for _ in range(80):
        middle = (lower + upper) / 2
        if function(middle) < 0:
            lower = middle
        else:
            upper = middle
    return (lower + upper) / 2


def poles(scale, coefficient):
    reduced = coefficient / scale**2
    upper = max(2 * scale, 2 * coefficient**.5)
    while upper**2 * log(upper / scale) < coefficient:
        upper *= 2
    positive = increasing_root(lambda p: p**2 * log(p / scale) - coefficient, scale, upper)

    def angular_equation(angle):
        doubled = 2 * angle
        return log(-angle / sin(doubled)) - 2 * angle * cos(doubled) / sin(doubled) - log(reduced)

    angle = increasing_root(angular_equation, pi / 2, pi)
    radius = scale * exp(-angle * cos(2 * angle) / sin(2 * angle))
    upper_left = radius * complex_exp(1j * angle)
    assert upper_left.real < 0 < upper_left.imag
    return (positive, upper_left, upper_left.conjugate())


def spectral_integral(function, scale):
    # Integrate in log(s/scale). The Laplace and resolvent weights
    # both make the tails outside this interval negligible here.
    left, right, cells = -32., 32., 16384
    step = (right - left) / cells
    samples = []
    for index in range(cells + 1):
        logarithm = left + index * step
        radius = scale * exp(logarithm)
        samples.append(radius * function(radius))
    return step / 3 * (
        samples[0] + samples[-1] + 4 * sum(samples[1:-1:2]) + 2 * sum(samples[2:-1:2])
    )


def check_response(scale, coefficient):
    roots = poles(scale, coefficient)
    residues = []
    for pole in roots:
        assert abs(pole**2 * complex_log(pole / scale) - coefficient) <= 1e-12 * coefficient
        residues.append(1 / (pole * (1 + 2 * complex_log(pole / scale))))

    def density(radius):
        return radius**2 / ((radius**2 * log(radius / scale) - coefficient)**2 + pi**2 * radius**4)

    for point in (2 * roots[0], .4j * roots[0], roots[0] * (-.5 + 1j)):
        direct = 1 / (point**2 * complex_log(point / scale) - coefficient)
        pole_sum = sum(residue / (point - pole) for residue, pole in zip(residues, roots))
        cut_integral = spectral_integral(lambda s: density(s) / (point + s), scale)
        assert abs(pole_sum + cut_integral - direct) < 1e-10 * abs(direct)
    for time in (128., 512., 1024.):
        stable_poles = 2 * (residues[1] * complex_exp(roots[1] * time)).real
        stable = stable_poles + spectral_integral(lambda s: density(s) * exp(-s * time), scale)
        scaled = stable * coefficient**2 * time**3
        assert isclose(scaled, 2., rel_tol=.08)
    print(f"scale={scale:g}, C={coefficient:g}, positive pole={roots[0]:.9g}, "
          f"upper-left pole={roots[1]:.9g}, scaled tail={scaled:.9g}")



def check_proper_time_kernels():
    # Choose a scale and conformal time ratios whose square roots are
    # rational. Compute directly from the conformal measure and from (4).
    scale = Fraction(7, 3)
    coefficient = Fraction(9, 5)
    for end_time, source_time in ((4, 1), (9, 4), (25, 16)):
        eta, sigma = Fraction(end_time), Fraction(source_time)
        proper_end, proper_source = scale * eta**2 / 2, scale * sigma**2 / 2
        lag = proper_end - proper_source
        ratio = Fraction(int((end_time * source_time) ** .5), end_time)
        conformal_log_kernel = ratio / (scale * sigma * (eta - sigma))
        conformal_main_kernel = (
            coefficient * scale**2 * eta**2 * (sigma - sigma**2 / eta)
            * ratio / (scale * sigma)
        )
        conformal_subtraction = (
            eta * sigma**2 / 60 * (sigma**-4 - eta**-4) * ratio / (scale * sigma)
        )
        symmetric_ratio = (ratio + 1 / ratio) / 2
        assert isclose(conformal_log_kernel, symmetric_ratio / lag)
        assert isclose(conformal_main_kernel, coefficient * lag / symmetric_ratio)
        assert isclose(conformal_subtraction,
                       (1 - (proper_source / proper_end)**2) / (120 * proper_source * ratio))
    print("Nine proper-time kernel comparisons passed")

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    source = root / "radiation-retarded-counterterms" / "README.md"
    assert sha256(source.read_bytes()).hexdigest() == (
        "1d422f4b0d5932db2e14146aaed233b4facf9d1dcc611e4dd53736121eba4e49"
    )
    for scale, coefficient in ((1., .5), (1.5, 2.), (.7, 8.)):
        check_response(scale, coefficient)
    print("Twenty-seven pole, resolvent and tail checks passed")
    check_proper_time_kernels()


if __name__ == "__main__":
    main()
