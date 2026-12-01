#!/usr/bin/env python3
"""Exact contractions and radial integrals for the self-dual BPST heat a6."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import factorial


SPATIAL = range(3)
AXES = range(4)
ZERO = (0, 0, 0, 0)
ONE = (1, 0, 0, 0)
UNITS = tuple(tuple(int(i == j) for j in AXES) for i in range(1, 4))


def add(*terms):
    return tuple(sum(values) for values in zip(*terms))


def scale(factor, value):
    return tuple(factor * component for component in value)


def multiply(left, right):
    # Quaternion units are the anti-Hermitian matrices -i sigma_a.
    w, x, y, z = left
    a, b, c, d = right
    return (w*a - x*b - y*c - z*d,
            w*b + x*a + y*d - z*c,
            w*c - x*d + y*a + z*b,
            w*d + x*c - y*b + z*a)


def bracket(left, right):
    return add(multiply(left, right), scale(-1, multiply(right, left)))


def trace(value):
    return 2 * value[0]


def eta(i, j):
    if i == j:
        return ZERO
    if j == 3:
        return UNITS[i]
    if i == 3:
        return scale(-1, UNITS[j])
    return multiply(UNITS[i], UNITS[j])


def clifford_pair(i, j, chirality):
    if i == j:
        return scale(-1, ONE)
    if j == 3:
        return scale(chirality, UNITS[i])
    if i == 3:
        return scale(-chirality, UNITS[j])
    return multiply(UNITS[i], UNITS[j])


def check_clifford():
    assert eta(0, 1) == eta(2, 3)
    assert eta(0, 2) == eta(3, 1)
    assert eta(0, 3) == eta(1, 2)
    for chirality in (-1, 1):
        volume = multiply(clifford_pair(0, 1, chirality),
                          clifford_pair(2, 3, chirality))
        assert scale(-1, volume) == scale(chirality, ONE)
        for a in SPATIAL:
            curvature = add(*(scale(eta(i, j)[a + 1],
                                    clifford_pair(i, j, chirality))
                              for i, j in product(AXES, repeat=2)))
            assert curvature == scale(2 * (1 + chirality), UNITS[a])
    return trace(ONE)


def contractions():
    pairs = tuple(product(AXES, repeat=2))
    triples = tuple(product(AXES, repeat=3))
    square = sum(trace(multiply(eta(i, j), eta(i, j))) for i, j in pairs)
    cubic = sum(trace(multiply(multiply(eta(i, j), eta(j, k)), eta(k, i)))
                for i, j, k in triples)
    commutator = sum(trace(multiply(eta(i, j), bracket(eta(k, i), eta(k, j))))
                     for i, j, k in triples)
    angular = 0
    for i, j in pairs:
        double = add(*(bracket(t, bracket(t, eta(i, j))) for t in UNITS))
        assert double == scale(-8, eta(i, j))
        for unit in UNITS:
            derivative = bracket(unit, eta(i, j))
            angular += trace(multiply(derivative, derivative))
    assert (square, cubic, commutator, angular) == (-24, -48, -96, -192)
    return square, cubic, angular


def check_connection():
    # Set B_j = sum_m eta(j,m)*x_m and A_j = B_j/q. The numerator of
    # F_ij is -2*q*eta(i,j) - 2*x_i*B_j + 2*x_j*B_i + [B_i,B_j].
    # Its x-quadratic part vanishes; the rho^2 coefficient is -2*eta(i,j).
    def ordered_coefficient(i, j, m, n):
        return add(scale(-2 * int(m == n), eta(i, j)),
                   scale(-2 * int(i == m), eta(j, n)),
                   scale(2 * int(j == m), eta(i, n)),
                   bracket(eta(i, m), eta(j, n)))

    # Direct radial D^2 f uses 32*rho^2/q^3 and
    # (-48 + 16)*rho^2*r^2/q^4 from the radial and commutator terms.
    assert 32 - 48 + (-8) * (-2) == 0
    for i, j in product(AXES, repeat=2):
        for m, n in combinations_with_replacement(AXES, 2):
            coefficient = ordered_coefficient(i, j, m, n)
            if m != n:
                coefficient = add(coefficient, ordered_coefficient(i, j, n, m))
            assert coefficient == ZERO

        # Coefficient of rho^2*x_i/q^3 in the divergence D_k F_kj.
        mixed = add(*(bracket(eta(k, i), eta(k, j)) for k in AXES))
        assert add(scale(8, eta(i, j)), scale(-2, mixed)) == ZERO
        assert scale(32, eta(i, j)) == scale(2 * (-2)**2, mixed)


def radial_moment(power):
    # In u = r^2/rho^2, the integral of u^power/(1+u)^6.
    return Q(factorial(power) * factorial(4 - power), factorial(5))


def main():
    spin_rank = check_clifford()
    square, cubic, angular = contractions()
    check_connection()

    # Integrate in units pi^2/rho^2.  d^4x = 2*pi^2*r^3 dr.
    # D_4 F = f' eta and D_a F = (r/q)*f*[t_a,eta] for a=1,2,3.
    derivative_square = (64 * square + 4 * angular) * radial_moment(2)
    second_derivative = -64 * square * radial_moment(1)
    curvature_cubic = -8 * cubic * radial_moment(1)
    assert derivative_square == -second_derivative == -4 * curvature_cubic
    assert (derivative_square, second_derivative, curvature_cubic) == (
        Q(-384, 5), Q(384, 5), Q(96, 5)
    )

    heat_scalar = (8 * derivative_square + 12 * second_derivative -
                   12 * curvature_cubic) / (360 * 16)
    heat_weyl = spin_rank * heat_scalar
    assert heat_scalar == -derivative_square / (360 * 16) == Q(1, 75)
    assert heat_weyl == Q(2, 75)
    print(f"BPST I, L, T [pi^2/rho^2] = "
          f"{derivative_square}, {second_derivative}, {curvature_cubic}")
    print(f"BPST scalar and S^- a6 [1/rho^2] = {heat_scalar}, {heat_weyl}")
    print("Self-dual Clifford coupling on S^- = 0, complex rank = 2")


if __name__ == "__main__":
    main()
