#!/usr/bin/env python3
"""Exact marked-radiation radicand and Hardy form controls."""

from fractions import Fraction


def check_classical_radical():
    aether_trace = Fraction(25, 6)
    planck_squared = Fraction(5, 3)
    torus_volume = Fraction(7, 2)
    scale = Fraction(4, 5)
    eos_coefficient = Fraction(3, 4)
    lapse = Fraction(9, 8)
    scale_velocity, shape_velocity = Fraction(2, 3), Fraction(1, 7)
    p_scale = -9 * aether_trace * planck_squared * torus_volume * scale * scale_velocity / lapse
    p_shape = planck_squared * torus_volume * scale ** 3 * shape_velocity / lapse
    lagrangian = planck_squared * torus_volume * scale ** 3 / (2 * lapse) * (
        shape_velocity ** 2 - 9 * aether_trace * (scale_velocity / scale) ** 2
    )
    hamiltonian = (p_scale * scale_velocity + p_shape * shape_velocity - lagrangian) / lapse
    radicand = (p_scale ** 2 - 9 * aether_trace * p_shape ** 2 / scale ** 2) / (
        18 * aether_trace * planck_squared * eos_coefficient * torus_volume ** 2
    )
    assert radicand > 0
    assert hamiltonian + torus_volume * eos_coefficient * radicand / scale == 0


def check_rayleigh_form():
    aether_trace = Fraction(25, 6)
    threshold_squared = Fraction(1, 36) / aether_trace
    assert threshold_squared == Fraction(1, 150)
    width = Fraction(5)
    g_norm_squared = 2 * width / 3
    derivative_norm_squared = 2 / width
    hardy_ratio = Fraction(1, 4) + derivative_norm_squared / g_norm_squared
    assert hardy_ratio == Fraction(37, 100)

    for shape_squared, expected_below in (
        (Fraction(0), True),
        (threshold_squared, True),
        (Fraction(1, 75), False),
    ):
        direct_coupling = 9 * aether_trace * shape_squared
        assert (direct_coupling <= Fraction(1, 4)) == expected_below
        affine_coupling = Fraction(1, 4) + direct_coupling
        assert (affine_coupling <= Fraction(1, 4)) == (shape_squared == 0)
        if not expected_below:
            expectation = (hardy_ratio - direct_coupling) * g_norm_squared
            assert expectation == Fraction(-13, 30)
            for dilation in (2, 4, 8):
                assert dilation ** 2 * expectation < expectation


def check_logarithmic_ordering():
    # Conjugating the symmetric logarithmic ordering shifts the
    # exponent twice through ell^(-1), and replaces d/dx by r+1/2.
    for exponent in (Fraction(-3, 2), Fraction(0), Fraction(1, 2), Fraction(2)):
        symmetrized = -(exponent - Fraction(1, 2)) ** 2
        direct = -exponent * (exponent - 1)
        assert symmetrized - direct == -Fraction(1, 4)


if __name__ == '__main__':
    check_classical_radical()
    check_rayleigh_form()
    check_logarithmic_ordering()
    print('marked density, Hardy threshold, and logarithmic-ordering shift verified')
