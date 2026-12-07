"""Exact third-order coefficients in the compact initial-data construction."""

from fractions import Fraction as F
from math import comb, factorial


def multiply(left, right):
    """Terms use (perturbation order, cosine power) as keys."""
    product = {}
    for (order_a, power_a), value_a in left.items():
        for (order_b, power_b), value_b in right.items():
            if order_a + order_b <= 3:
                key = order_a + order_b, power_a + power_b
                product[key] = product.get(key, 0) + value_a * value_b
    return product


def exponential(factor):
    return {(n, n): F(factor**n, factorial(n)) for n in range(4)}


def average(poly, order):
    return sum(
        value * F(comb(power, power // 2), 2**power)
        for (n, power), value in poly.items()
        if n == order and power % 2 == 0
    )


def main():
    c, f, trace = F(3), F(3), F(-9)
    matter_h, matter_l = 3, 2
    correction = c / f
    lapse = {(0, 0): F(1), (1, 1): -correction}
    lapse_squared = multiply(lapse, lapse)
    kinetic = multiply(exponential(1), {(2, 0): 4 * f * correction**2,
                                       (2, 2): -4 * f * correction**2})
    curvature = multiply(exponential(1), {(1, 1): F(4), (2, 0): F(-2), (2, 2): F(2)})
    curvature = multiply(curvature, lapse_squared)
    # sin(x)^2 + 4 sin(2x)^2 = 1 + 15 cos(x)^2 - 16 cos(x)^4.
    gradients = multiply(exponential(1), {(2, 0): F(1), (2, 2): F(15), (2, 4): F(-16)})
    mass = multiply(exponential(3), {(2, 0): F(matter_l**2),
                                     (2, 2): F(matter_h**2 - 4 * matter_l**2),
                                     (2, 4): F(4 * matter_l**2)})
    mixed = multiply(multiply(exponential(-1), {(3, 2): F(8), (3, 4): F(-8)}), lapse_squared)
    scalar_curvature_first = average(curvature, 1)
    rayleigh_quadratic = (average(kinetic, 2) + c * average(curvature, 2)
                          - (average(multiply(gradients, lapse_squared), 2)
                             + average(multiply(mass, lapse_squared), 2)) / 2)
    clock_charge = (4 * c**2 / f - 2 * c) / 2
    matter_charge = F(1 + 4 + matter_h**2 + matter_l**2, 4)
    assert scalar_curvature_first == 0
    assert clock_charge == 3 and matter_charge == F(9, 2)
    assert rayleigh_quadratic == -clock_charge - matter_charge == -F(15, 2)
    assert average(mixed, 3) == 1
    assert average(mixed, 1) == average(mixed, 2) == 0
    trace_momentum_square = 3 * trace * rayleigh_quadratic
    assert trace_momentum_square == F(405, 2)
    assert trace_momentum_square / (3 * trace) + clock_charge + matter_charge == 0

    print("Rayleigh coefficient = -15/2, trace-momentum square coefficient = 405/2.")
    print("The mixed term increases the ground eigenvalue at order epsilon^3 with coefficient lambda.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
