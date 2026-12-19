#!/usr/bin/env python3
"""Numerically match the charged test mode at two different endpoint scales."""

import argparse
from hashlib import sha256
from math import ceil, cos, exp, hypot, log, pi, sin, sqrt
from pathlib import Path


GAMMA = 0.5772156649015329


def rotate(angle, pair):
    x, y = pair
    return cos(angle) * x - sin(angle) * y, sin(angle) * x + cos(angle) * y


def integrate(rhs, start, end, values, max_step):
    steps = max(1, ceil(abs(end - start) / max_step))
    step = (end - start) / steps
    for index in range(steps):
        point = start + index * step
        a = rhs(point, values)
        b = rhs(point + step / 2, tuple(x + step * y / 2 for x, y in zip(values, a)))
        c = rhs(point + step / 2, tuple(x + step * y / 2 for x, y in zip(values, b)))
        d = rhs(point + step, tuple(x + step * y for x, y in zip(values, c)))
        values = tuple(x + step * (y + 2 * z + 2 * w + v) / 6
                       for x, y, z, w, v in zip(values, a, b, c, d))
    return values


def bessel_at_one():
    term = 1.0
    j, jp = 1.0, 0.0
    harmonic = 0.0
    regular_part, regular_derivative = 0.0, 0.0
    for index in range(1, 24):
        term *= -1 / (4 * index**2)
        harmonic += 1 / index
        j += term
        jp += 2 * index * term
        regular_part -= harmonic * term
        regular_derivative -= 2 * index * harmonic * term
    constant = log(0.5) + GAMMA
    y = (2 / pi) * (constant * j + regular_part)
    yp = (2 / pi) * (j + constant * jp + regular_derivative)
    assert abs(j * yp - jp * y - 2 / pi) < 1e-13
    return j, jp, y, yp


def geometric_coefficients(delta, s):
    # Units S=kappa=m_*=V_*=a_*=1, so alpha=3.
    length = 1 / (1 - 3 * delta)
    speed = sqrt(length**2 + 3 * exp(2 * (log(length) + s) / 3))
    speed_ref = hypot(length, sqrt(3))
    radius_coefficient = exp(delta * log(length)) * (2 * length / (speed_ref + length))**(1 - 3 * delta)
    radius_factor = ((speed + length) / (2 * length))**(1 - 3 * delta)
    return length, speed, radius_coefficient, radius_factor


def outer_rhs(delta, longitudinal, transverse, mass, omega_zero):
    def rhs(s, values):
        length, speed, a0, factor = geometric_coefficients(delta, s)
        b0 = length / a0**2
        spatial = (longitudinal / b0)**2 * exp(4 * delta * s) * factor**4
        spatial += (transverse / a0)**2 * exp((2 - 2 * delta) * s) / factor**2
        spatial += mass**2 * exp(2*s)
        x, y = values
        return length / speed * omega_zero * y, -length / speed * spatial / omega_zero * x
    return rhs


def transfer(delta, longitudinal, transverse, mass, guess):
    length, _, a0, _ = geometric_coefficients(delta, 0.0)
    _, _, az, _ = geometric_coefficients(0.0, 0.0)
    b0 = length / a0**2
    omega = abs(longitudinal) / b0
    omega_zero = abs(longitudinal) * az**2
    sm = 2 * log(delta)
    zm = omega * exp(2 * delta * sm) / (2 * delta)
    assert zm > 1
    reference = integrate(
        outer_rhs(0, longitudinal, transverse, mass, omega_zero),
        0.0, -36.0, (guess[0], guess[1] / omega_zero), 0.025)
    reference = rotate(-36 * omega_zero, reference)
    charged = integrate(
        outer_rhs(delta, longitudinal, transverse, mass, omega_zero),
        -log(length), sm, (guess[0], guess[1] / (length * omega_zero)), 0.025)

    def inner_rhs(z, values):
        s = log(2 * delta * z / omega) / (2 * delta)
        length, speed, a0, factor = geometric_coefficients(delta, s)
        p = speed / length
        relative_potential = factor**4
        relative_potential += (transverse / (a0 * omega))**2 * exp((2 - 6 * delta) * s) / factor**2
        relative_potential += (mass / omega)**2 * exp((2 - 4 * delta) * s)
        x, y, w, q = values
        return (x / (2*z) + y / p, -relative_potential * x / p - y / (2*z),
                w / (2*z) + q / p, -relative_potential * w / p - q / (2*z))

    j, jp, y, yp = bessel_at_one()
    # The reference basis at z=1 is a convergent initialization as delta tends to zero.
    j, jp, y, yp = integrate(inner_rhs, 1.0, zm, (j, jp, y, yp), 0.025)
    determinant = j * yp - jp * y
    assert abs(determinant - 2/pi) < 2e-6
    x = sqrt(zm) * charged[0]
    q = sqrt(zm) * charged[1] * omega_zero / (omega * exp(2 * delta * sm))
    c1, c2 = (yp*x - y*q) / determinant, (j*q - jp*x) / determinant
    scale = sqrt(4 * delta / (pi * omega))
    predicted = rotate(omega / (2 * delta) - pi / 4, reference)
    error = hypot(scale*c1 - predicted[0], scale*c2 - predicted[1]) / hypot(*reference)
    charge_squared = (2/3) * (length-1) * (length+1)
    assert abs(length**2 * delta / charge_squared - 0.25) < 0.02
    return error


def replay():
    for longitudinal, transverse, mass, guess in (
        (1.2, 0.0, 0.0, (1.0, 0.1)), (2.1, 0.7, 0.4, (0.2, 0.6))
    ):
        errors = [transfer(delta, longitudinal, transverse, mass, guess)
                  for delta in (0.01, 0.002, 0.0004)]
        assert errors[-1] < errors[0] / 4, errors
        assert errors[-1] < 0.08, errors
        print("Normalized matching errors:", ", ".join(f"{error:.4g}" for error in errors))
    print("Six matching fixtures passed")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    sources = {
        "radiation-stiff-horizon-instability":
            "de2c83913726b6e852223482017736eff16402621f970e24009b5512af0edda3",
        "radiation-charged-endpoint-test-field":
            "4cd5e1d4e7b17337e611de889aefba74697e870ebfeb58703b321578f8397876",
    }
    for slug, digest in sources.items():
        assert sha256((root / slug / "README.md").read_bytes()).hexdigest() == digest
    print("Pinned sources verified:", len(sources))
    replay()


if __name__ == "__main__":
    main()
