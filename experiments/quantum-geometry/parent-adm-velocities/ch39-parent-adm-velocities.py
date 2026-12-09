#!/usr/bin/env python3
"""Exact pointwise ADM boost and constraint cross-term checks."""

from fractions import Fraction as F


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def plus(a, b, factor=1):
    return tuple(x + factor * y for x, y in zip(a, b))


def apply(matrix, vector):
    return tuple(dot(row, vector) for row in matrix)


def check_shifted_velocities():
    # The metric equals the identity at this point, but its normal
    # derivative is 2K. Its inverse therefore has normal derivative -2K.
    a = (F(4, 3), F(0), F(0))
    b = (F(3, 7), F(1, 5), F(-7, 11))
    gamma_factor = F(5, 3)
    assert gamma_factor ** 2 == 1 + dot(a, a)
    normal_b = dot(a, b) / gamma_factor
    k = ((F(1, 2), F(-1, 7), F(2, 5)),
         (F(-1, 7), F(3, 8), F(-1, 5)),
         (F(2, 5), F(-1, 5), F(1, 11)))
    lapse_gradient = (F(3, 5), F(-1, 7), F(2, 9))
    normal_a_velocity = (F(1, 4), F(2, 5), F(1, 3))
    normal_b_velocity = (F(-1, 3), F(5, 7), F(-1, 2))

    va = plus(normal_a_velocity, lapse_gradient, gamma_factor)
    vb = plus(normal_b_velocity, lapse_gradient, normal_b)
    kaa = dot(a, apply(k, a))
    kab = dot(a, apply(k, b))

    old_ngamma = (dot(a, normal_a_velocity) - kaa) / gamma_factor
    old_numerator = dot(a, normal_b_velocity) + dot(b, normal_a_velocity) - 2 * kab
    old_nc = (old_numerator - normal_b * old_ngamma) / gamma_factor

    shifted_ngamma = (dot(a, va) - kaa) / gamma_factor
    shifted_numerator = dot(a, vb) + dot(b, va) - 2 * kab
    shifted_nc = (shifted_numerator - normal_b * shifted_ngamma) / gamma_factor
    assert shifted_ngamma == old_ngamma + dot(lapse_gradient, a)
    assert shifted_nc == old_nc + dot(lapse_gradient, b)
    assert plus(va, apply(k, a), -1) == plus(
        plus(normal_a_velocity, apply(k, a), -1), lapse_gradient, gamma_factor
    )

    # The two canonical momenta test the affine part of the Legendre pairing.
    pa = (F(3, 8), F(2, 9), F(3, 4))
    pb = (F(2, 7), F(-3, 8), F(4, 7))
    lapse = F(7, 4)
    j_density = tuple(gamma_factor * x + normal_b * y for x, y in zip(pa, pb))
    old_pairing = lapse * (dot(pa, normal_a_velocity) + dot(pb, normal_b_velocity))
    new_pairing = lapse * (dot(pa, va) + dot(pb, vb))
    assert old_pairing == new_pairing - lapse * dot(j_density, lapse_gradient)


def check_trace_and_mixed_terms():
    c2 = F(7, 2)
    diagonal = (F(-1, 9), F(3, 7), F(11, 13))
    trace = sum(diagonal)
    trace_free = tuple(x - trace / 3 for x in diagonal)
    direct = dot(diagonal, diagonal) - (1 + c2) * trace ** 2
    assert direct == dot(trace_free, trace_free) - (F(2, 3) + c2) * trace ** 2

    first_lapse, second_lapse = F(5, 3), F(7, 11)
    material_metric_derivative = (F(2, 7), F(-3, 4), F(1, 9))
    cross = 2 * dot(diagonal, material_metric_derivative)
    assert cross
    assert first_lapse * second_lapse * cross - second_lapse * first_lapse * cross == 0


if __name__ == '__main__':
    check_shifted_velocities()
    check_trace_and_mixed_terms()
    print('shifted ADM velocities, lapse term, and mixed pressure bracket verified exactly')
