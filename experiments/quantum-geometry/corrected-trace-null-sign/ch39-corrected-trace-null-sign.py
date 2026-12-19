#!/usr/bin/env python3
"""Replay the frozen boundary, radiation logarithm, and far-stencil shift."""

from decimal import Decimal, localcontext
from math import asinh, log, sqrt


def frozen_boundary(cutoff, weights, potentials):
    cutoff = Decimal(cutoff)
    return Decimal(2) / 3 * cutoff**3 * sum(
        weight * (cutoff**2 + potential).sqrt()
        for weight, potential in zip(weights, potentials)
    )


def radiation_primitive(cutoff, mass):
    scaled = cutoff / mass
    radius = scaled / sqrt(1 + scaled**2)
    # k=m sinh(y) gives primitives in y and tanh(y) for the four terms.
    return mass**2 * (
        scaled * sqrt(1 + scaled**2) + 2 * asinh(scaled) / 3
        - 5 * radius / 3 + 19 * radius**3 / 36 - radius**5 / 12
    )


def stencil_increment(center, strength_scale):
    center = Decimal(center)
    def function(x):
        return x * x.ln()
    return strength_scale * center / 32 * (
        function(center - 1) - 2 * function(center) + function(center + 1)
    )


def main():
    weights = (1, -2, 1)
    potentials = (1, 2, 3)
    with localcontext() as context:
        context.prec = 46
        expected = -sum(weight * u**2 for weight, u in zip(weights, potentials)) / Decimal(12)
        boundary = frozen_boundary(512, weights, potentials)
        assert abs(boundary - expected) < Decimal("0.000002")
        shifts = [stencil_increment(center, 64) for center in (16, 64, 256)]
        assert shifts[0] > shifts[1] > shifts[2] > 2
        assert shifts[2] - 2 < Decimal("0.00001")
        print(f"Frozen cutoff term {boundary:.9f}, limit {expected:.9f}")
        print(f"Far-stencil shift {shifts[-1]:.9f}, limit 2")
    log_moment = sum(weight * u * log(sqrt(u)) for weight, u in zip(weights, potentials))
    estimate = sum(weight * radiation_primitive(128, sqrt(u))
                   for weight, u in zip(weights, potentials))
    expected_radiation = -2 * log_moment / 3
    assert abs(estimate - expected_radiation) < 0.0001
    assert estimate < 0
    print(f"Radiation diagonal {estimate:.9f}, limit {expected_radiation:.9f}")


if __name__ == "__main__":
    main()
