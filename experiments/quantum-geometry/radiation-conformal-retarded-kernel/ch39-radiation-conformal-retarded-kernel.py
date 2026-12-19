#!/usr/bin/env python3
"""Compare the causal finite part with spatial splitting and curvature variation."""

import argparse
from hashlib import sha256
from math import isclose, log, sqrt
from pathlib import Path


def integrate(function, lower, upper, cells=4096):
    width = (upper - lower) / cells
    samples = [function(lower + width * index) for index in range(cells + 1)]
    return width / 3 * (
        samples[0] + samples[-1] + 4 * sum(samples[1:-1:2]) + 2 * sum(samples[2:-1:2])
    )


def pulse_potential(time):
    if not 1 < time < 2:
        return 0.
    bump = (time - 1) * (2 - time)
    slope = 3 - 2 * time
    return 30 * bump**4 * slope**2 + 12 * bump**5 * (slope / time - 1)


def cutoff_primitive(argument):
    offset = argument - 1
    return (argument + 1) * log(argument + 1) - (offset * log(abs(offset)) if offset else 0.)


def split_integral(time, distance, past):
    # Split within one distance of the integrable logarithmic singularity.
    # On each adjacent half use a squared coordinate and integrate the
    # value at the singularity against the analytic constant primitive.
    edge = distance / 2
    at_edge = pulse_potential(time - edge)
    constant = at_edge * cutoff_primitive(past / edge) / 4

    def difference(tau):
        if tau == edge:
            return 0.
        kernel = log((tau + edge) / abs(tau - edge)) / (2 * distance)
        return (pulse_potential(time - tau) - at_edge) * kernel

    low = integrate(lambda x: 2 * edge * x * difference(edge * (1 - x**2)), 0, 1)
    high = integrate(lambda x: 2 * edge * x * difference(edge * (1 + x**2)), 0, 1)
    # Geometrically spaced cells resolve the narrow transition outside
    # the split interval as the coordinate distance decreases.
    boundary = 2 * edge
    while boundary < past:
        next_boundary = min(past, 2 * boundary)
        high += integrate(difference, boundary, next_boundary, 256)
        boundary = next_boundary
    return constant + low + high


def finite_part(time, subtraction_length):
    past = 4.
    value = pulse_potential(time)
    end = max(past, subtraction_length)

    def difference(tau):
        if tau == 0:
            step = 1e-6
            return (pulse_potential(time - step) - pulse_potential(time + step)) / (2 * step)
        return (pulse_potential(time - tau) - value) / tau

    return integrate(difference, 0., subtraction_length) + integrate(
        lambda tau: pulse_potential(time - tau) / tau, subtraction_length, end
    )


def check_finite_part():
    mass_scale = 1.7
    for time in (1.25, 1.5, 1.8, 2.25):
        value = pulse_potential(time)
        expect = finite_part(time, 1.) + (log(sqrt(2) * mass_scale * time) + 5 / 6) * value
        alternate = finite_part(time, 2.) + (
            log(2 * sqrt(2) * mass_scale * time) + 5 / 6
        ) * value
        assert isclose(expect, alternate, rel_tol=1e-8, abs_tol=1e-11)
        errors = []
        for distance in (.04, .01, .002):
            obtained = 2 * split_integral(time, distance, 4.) - value * (
                1 / 6 - log(mass_scale * time * distance / sqrt(2))
            )
            errors.append(abs(expect - obtained))
        assert errors[-1] < errors[0] / 5
        assert errors[-1] < 6e-6, (time, errors)
        print(f"eta={time:.2f}, finite part {expect:.9g}, split error {errors[-1]:.4g}")


def check_curvature_and_response():
    for time in (1.25, 1.6, 2.):
        # u=eta^3 gives an explicit perturbed scale factor.
        potential = 12 * time
        trial = 1e-7

        def invariant(deformation):
            scale = time * (1 + deformation * time**3)
            conformal_hubble = (1 + 4 * deformation * time**3) / scale
            hubble = conformal_hubble / scale
            curvature = 72 * deformation * time**2 / scale**3
            return 12 * hubble**4 - 2 * hubble**2 * curvature

        observed = (invariant(trial) - invariant(-trial)) / (2 * trial)
        expected = (96 * time**3 - 12 * time**2 * potential) / time**8
        assert isclose(observed, expected, rel_tol=1e-8)
    for order in (0, 3, 4, 8):
        exponent = -order - 3
        assert exponent * (exponent + 1) == (order + 2) * (order + 3)
        time = 2.
        moment = 3.
        energy = (order + 2) * moment / (2 * time**(order + 3))
        correction = -moment / (12 * time**(order + 3))
        assert 6 * (1 + exponent) * correction == energy
    print("Three curvature variations and four metric-response trace and constraint cases passed")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    inputs = {
        "radiation-log-endpoint-trace-correction":
            "c1238041421ed23bff60659cbec537dc84069dfb358fd678ae8922f49b43ae76",
        "radiation-conformal-pulse-memory":
            "33b411d10722268ae91d0cc25b98efa9cae47282e8dc18c9e60920acc5a30820",
    }
    for slug, digest in inputs.items():
        assert sha256((root / slug / "README.md").read_bytes()).hexdigest() == digest

    check_finite_part()
    check_curvature_and_response()


if __name__ == "__main__":
    main()
