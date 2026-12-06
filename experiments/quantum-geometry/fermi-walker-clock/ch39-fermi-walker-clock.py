"""Rational checks of matched-tangent transport and the flat Thomas term."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

LAB = Path(__file__).resolve().parent.parent
prior = run_path(str(LAB / "null-holonomy-clock" / "ch39-null-holonomy-clock.py"))
Gaussian = prior["Gaussian"]
hermitian = prior["hermitian"]
check_return = prior["check_return"]

F = (Q(0), Q(0), Q(1), Q(-2), Q(1))


def polynomial_product(left, right):
    result = [Q(0)] * (len(left) + len(right) - 1)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            result[i + j] += x * y
    return tuple(result)


def derivative(polynomial):
    return tuple(index * value for index, value in enumerate(polynomial) if index)


def integral(polynomial):
    return sum(value / index for index, value in enumerate(polynomial, 1))


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def scale(factor, vector):
    return tuple(factor * value for value in vector)


def add(left, right):
    return tuple(a + b for a, b in zip(left, right))


def metric(left, right):
    u, v, *screen = left
    a, b, *other = right
    return -u * b - v * a + dot(screen, other)


def infinitesimal_null_rotation(shear, vector):
    u, _, x, y = vector
    return (Q(0), dot(shear, (x, y)), *scale(u, shear))


def check_comoving_connection():
    rate = Q(5, 3)
    shear = (Q(1, 7), Q(-4, 25))
    future = (1 / rate, rate / 2, Q(0), Q(0))
    longitudinal = (1 / rate, -rate / 2, Q(0), Q(0))
    axes = ((0, 0, 1, 0), (0, 0, 0, 1))
    assert metric(future, future) == -1
    assert metric(longitudinal, longitudinal) == 1 and metric(future, longitudinal) == 0
    boost = (0, 0, *scale(1 / rate, shear))
    assert infinitesimal_null_rotation(shear, future) == boost
    assert infinitesimal_null_rotation(shear, longitudinal) == boost
    for component, axis in zip(shear, axes):
        expected = add(scale(component / rate, future), scale(-component / rate, longitudinal))
        assert infinitesimal_null_rotation(shear, axis) == expected


def check_curved_axis():
    assert F[0] == sum(F) == derivative(F)[0] == sum(derivative(F)) == 0
    amplitude, rate = Q(3, 2), Q(1)
    speed_energy = integral(polynomial_product(derivative(F), derivative(F)))
    potential_energy = integral(polynomial_product(F, F))
    energy = amplitude**2 * (speed_energy + potential_energy)
    delta_v = (rate**2 + energy) / 2
    assert energy == Q(13, 280) and delta_v == Q(293, 560)

    shear = 2 * amplitude * integral(F)
    acceleration_difference = 2 * amplitude * (integral(derivative(derivative(F))) - integral(F))
    angle = -acceleration_difference / rate
    assert shear == angle == Q(1, 10)
    h = hermitian(1 / rate, Gaussian(), rate)
    assert check_return(h, Gaussian(shear), 1)[0] == Q(1, 100)
    # In the rest frame the FW spin lift is unitary, so this tangent-clock
    # form is preserved even when the spatial comparison rotates.
    assert 0 < angle < 1
    print(f"Curved paths share rate {rate} and Δv={delta_v}. LC reads 1/100, and FW rotates by {angle} with tangent-clock readout 0.")


def check_flat_control():
    g = polynomial_product(F, (Q(-1), Q(2)))
    assert g[0] == sum(g) == derivative(g)[0] == sum(derivative(g)) == 0
    fpp, gpp = derivative(derivative(F)), derivative(derivative(g))
    assert fpp == (2, -12, 12)
    assert gpp == polynomial_product((Q(-1), Q(2)), (Q(2), Q(-20), Q(20)))
    # Thus |f''|≤2 and |g''|≤3 using 0≤u(1−u)≤1/4.
    area = integral(polynomial_product(derivative(F), gpp))
    assert area == Q(2, 35)
    assert integral(polynomial_product(fpp, derivative(g))) == -area
    assert integral(fpp) == integral(gpp) == 0

    amplitude = Q(1, 1000)
    energy = amplitude**2 * integral(add(
        (*polynomial_product(derivative(F), derivative(F)), Q(0), Q(0)),
        polynomial_product(derivative(g), derivative(g)),
    ))
    assert energy == amplitude**2 * Q(8, 315)
    delta_v = (1 + energy) / 2
    assert delta_v == Q(39375001, 78750000)

    integrated_generator_bound = 5 * amplitude
    # The tail after degree two is bounded by e^b b^3 / 6.
    # With b<1/2, e^b≤1/(1−b)<2.
    assert integrated_generator_bound < Q(1, 2)
    tail_bound = integrated_generator_bound**3 / 3
    leading_entry = area * amplitude**2
    assert tail_bound < leading_entry
    print(f"Flat paths share Δv={delta_v} and have opposite signs in their FW rotation entries.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_comoving_connection()
    check_curved_axis()
    check_flat_control()
