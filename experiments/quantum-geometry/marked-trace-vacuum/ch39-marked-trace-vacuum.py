"""Check the pure trace root Hessian and Gaussian cutoff exponent."""

from collections import Counter
from fractions import Fraction as F
from math import fsum, isqrt, pi


def root_coefficient(w, ell, expansion, planck_squared, trace_coefficient, d0):
    volume = ell**3
    t0 = -F(9, 2) * planck_squared * volume * trace_coefficient * expansion
    grav = -2 / (9 * planck_squared * volume * trace_coefficient)
    m0 = -grav * t0**2
    h_d = (1 + w) * m0 / d0
    h_dd = w * h_d / d0
    first_grav = 2 * grav * t0
    assert first_grav == 2 * expansion
    d1 = -first_grav / h_d
    d2_local = -(grav + h_dd * d1**2 / 2) / h_d
    d2_gradient = -(F(2, 3) / ell)**2 / (2 * (1 + w) * m0 * h_d)
    kappa = -2 * expansion / h_d
    assert d2_local / kappa == -(1 - w) * expansion / (2 * (1 + w) * m0)
    assert d2_gradient / kappa == 1 / (9 * expansion * (1 + w) * m0 * ell**2)
    if w == F(1, 3):
        assert d2_local / kappa == -expansion / (4 * m0)
        assert d2_gradient / kappa == 1 / (12 * expansion * m0 * ell**2)
    return d2_local / kappa, d2_gradient / kappa


def occupation_control():
    # Remove the common normalized two-creation factor sqrt(2).
    sigma = F(1, 9)
    pp, qq, qp = F(4, 3), F(7, 5), F(-3, 7)
    real = -pp / (4 * sigma**2) + qq * sigma**2
    imag = qp / 2
    assert real < 0 and imag != 0
    norm = 2 * (real**2 + imag**2)
    assert norm > 2 * real**2
    print(f"exact oscillator squared norm={norm}")


def lattice_ratio(radius, sigma_order, mass, gradient):
    shells = Counter(
        x**2 + y**2 + z**2
        for x in range(-radius, radius + 1)
        for y in range(-isqrt(radius**2 - x**2), isqrt(radius**2 - x**2) + 1)
        for z in range(-isqrt(radius**2 - x**2 - y**2), isqrt(radius**2 - x**2 - y**2) + 1)
    )
    length_exponent = 4 * sigma_order + 7
    sum_over_r = fsum(
        count * (mass + gradient * square)**2 * (1 + square)**(2 * sigma_order) / 8
        for square, count in shells.items()
    )
    asymptote = pi * gradient**2 / (2 * length_exponent)
    return sum_over_r / (radius**length_exponent * asymptote)


def main():
    params = (F(2), F(1, 3), F(2), F(4, 3), F(3))
    for w in (F(0), F(1, 3), F(3, 5)):
        mass, gradient = root_coefficient(w, *params)
        print(f"w={w}, mass={mass}, gradient={gradient}")
    mass, gradient = root_coefficient(F(1, 3), *params)
    occupation_control()
    for radius in (20, 40, 80):
        ratio = lattice_ratio(radius, 7, float(mass), float(gradient))
        print(f"R={radius}, normalized momentum-square contribution={ratio:.8f}")
    assert abs(ratio - 1) < 0.02


if __name__ == "__main__":
    main()
