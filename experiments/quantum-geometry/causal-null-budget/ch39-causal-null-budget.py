"""Rational certificates for an endpoint budget with prescribed null transport."""

from fractions import Fraction as Q
from math import factorial
from pathlib import Path
from runpy import run_path

prior = run_path(str(
    Path(__file__).resolve().parent.parent
    / "null-holonomy-clock" / "ch39-null-holonomy-clock.py"
))
Gaussian = prior["Gaussian"]
hermitian = prior["hermitian"]
check_return = prior["check_return"]


def series_enclosure(parity, alternating):
    x = Q(1, 2)
    total = sum((-1 if alternating and j % 2 else 1) * x**(2*j + parity)
                / factorial(2*j + parity) for j in range(7))
    first_tail = x**(14 + parity) / factorial(14 + parity)
    if alternating:
        return total - first_tail, total
    # Each tail term is at most one quarter of the preceding term.
    return total, total + Q(4, 3) * first_tail


def gram_intervals():
    sin_low, sin_high = series_enclosure(1, True)
    cos_low, cos_high = series_enclosure(0, True)
    sinh_low, sinh_high = series_enclosure(1, False)
    cosh_low, cosh_high = series_enclosure(0, False)
    assert 0 < cos_low and 0 < cosh_low
    defocusing = (1 - 2*sinh_high/cosh_low, 1 - 2*sinh_low/cosh_high)
    focusing = (2*sin_low/cos_high - 1, 2*sin_high/cos_low - 1)
    assert 0 < defocusing[0] <= defocusing[1] < focusing[0] <= focusing[1]
    return defocusing, focusing


def budget_interval(shear, gram):
    lower = sum(component**2 / entry[1] for component, entry in zip(shear, gram)) / 8
    upper = sum(component**2 / entry[0] for component, entry in zip(shear, gram)) / 8
    return lower, upper


def integrate_polynomial(coefficients):
    return sum(value / (power + 1) for power, value in enumerate(coefficients))


def quadratic_witness(shear, delta_v):
    zx, zy = shear
    # Choose x1 = 3 u(1-u)(zx,-zy) and x2 = -x1 for K=diag(1,-1).
    shape = (Q(0), Q(1), Q(-1))
    speed_squared = (Q(1), Q(-4), Q(4))
    shape_squared = (Q(0), Q(0), Q(1), Q(-2), Q(1))
    assert sum(shape) == shape[0] == 0
    assert tuple(6*component*integrate_polynomial(shape) for component in shear) == shear
    energy = 9 * ((zx*zx + zy*zy) * integrate_polynomial(speed_squared)
                  + (zx*zx - zy*zy) * integrate_polynomial(shape_squared))
    lapse = 2*delta_v - energy
    assert lapse > 0
    speed_density = tuple(
        9*((zx*zx + zy*zy)*speed + (zx*zx - zy*zy)*potential)
        for speed, potential in zip((*speed_squared, 0, 0), shape_squared)
    )
    v_derivative = tuple((density + (lapse if i == 0 else 0))/2
                         for i, density in enumerate(speed_density))
    assert integrate_polynomial(v_derivative) == delta_v
    assert tuple(2*value - density for value, density in zip(v_derivative, speed_density)) == (
        lapse, 0, 0, 0, 0
    )
    return lapse


def verify():
    gram = gram_intervals()
    shear = (Q(1, 10), Q(1, 10))
    low, high = budget_interval(shear, gram)
    assert Q(29996, 10**6) < low <= high < Q(29997, 10**6)
    delta_v = Q(1, 20)
    lower_proper_squared = 2*delta_v - 2*high
    upper_proper_squared = 2*delta_v - 2*low
    assert Q(1, 25) == quadratic_witness(shear, delta_v) < lower_proper_squared
    assert upper_proper_squared < Q(40008, 10**6)

    # In the marked null tetrad the Pauli upper shear is zx+i*zy, with no factor of two.
    alpha = Q(3, 2)
    mark = hermitian(alpha, Gaussian(), 1 / alpha)
    assert check_return(mark, Gaussian(*shear), 1)[0] == Q(9, 200)
    assert check_return(mark, Gaussian(), 1)[0] == 0

    eta = Q(2, 5)
    odds = (2 - eta) / eta
    threshold_q = odds + 1/odds - 2
    # With alpha=3/2, unit shear along the largest Gram eigenvalue hits q=9/4.
    whitening_shear = (Q(0), Q(1))
    assert check_return(mark, Gaussian(*whitening_shear), 1)[0] == threshold_q == Q(9, 4)
    low, high = budget_interval(whitening_shear, gram)
    assert Q(1349, 1000) < low <= high < Q(1350, 1000)
    assert quadratic_witness(whitening_shear, Q(3, 2)) == Q(3, 10)
    print("The two-component shear budget lies between 0.029996 and 0.029997.")
    print("The whitening threshold budget lies between 1.349 and 1.350 for the marked clock.")
    print("Exact quadratic witnesses attain the requested shears with positive constant lapse.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    verify()
