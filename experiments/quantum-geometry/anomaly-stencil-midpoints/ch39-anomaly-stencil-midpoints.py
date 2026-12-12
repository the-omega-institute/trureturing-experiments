"""Check the Abel identities and the weighted curvature moment of translated pairs."""

from fractions import Fraction as Q
from math import isclose, sqrt


def tent_difference(center, width, function):
    return function(center-width) - 2*function(center) + function(center+width)


def abel_step(observation, threshold):
    return sqrt(max(observation-threshold, 0.0))


def cut_difference(observation, center, width, strength, shift):
    def value(x):
        root = abel_step(observation, x)/sqrt(observation)
        return root**3 - shift*root

    return strength*observation**2 * tent_difference(center, width, value)


def abel_tent(observation, center, width):
    # Integrate the derivative of the tent on its rising and falling intervals.
    def primitive(x):
        return abel_step(observation, x)**3

    return (4/3)*tent_difference(center, width, primitive)


def abel_tent_derivative(observation, center, width):
    return 2*tent_difference(center, width, lambda x: abel_step(observation, x))


def verify_abel_identity():
    # Two overlapping tents, plus one separated tent, with unequal widths.
    tents = ((1.2, 0.3, 3.0, 1.0), (1.35, 0.2, 5.0, -2.3),
             (2.8, 0.44, 2.0, 0.7))
    for s in (0.5, 0.9, 1.0, 1.15, 1.2, 1.35, 1.5, 1.55, 2.4, 2.8, 3.24, 4.0, 9.0):
        numerator = sum(cut_difference(s, *tent) for tent in tents)
        mu = sum(strength*abel_tent(s, center, width)
                 for center, width, strength, _ in tents)
        nu_derivative = sum(shift*strength*abel_tent_derivative(s, center, width)
                            for center, width, strength, shift in tents)
        assert isclose(numerator/s**1.5, 3*mu/(4*s)-nu_derivative/2,
                       rel_tol=1e-11, abs_tol=1e-11)
    print("Abel representation matches direct cuts at 13 observations.")


def verify_weighted_reserve():
    inverse_mass = Q(4, 3)
    base_coupling = Q(23, 100)
    pair_moment = (Q(211, 882) - base_coupling)*inverse_mass
    assert pair_moment == Q(407, 33075)
    base_cut = (Q(2, 7) - Q(12, 25)*Q(2, 5) + Q(6, 25)**2*Q(2, 3))/3
    assert base_cut == Q(578, 13125)
    coefficient = 231*base_coupling**2 - Q(7457, 80)*base_coupling + Q(1527, 160)
    reference_curvature = inverse_mass*coefficient + Q(1783, 80)*pair_moment
    target = reference_curvature/Q(77, 2)
    assert target == Q(212669, 11576250)
    reference_cut = base_cut + Q(12, 5)*pair_moment
    assert reference_cut - 4*target == Q(4, 46305)
    assert reference_cut/4 - target == Q(1, 46305)
    print(f"Target curvature moment {target}, ideal Abel moment {reference_cut/4}, "
          f"reserve {reference_cut/4-target}.")


if __name__ == "__main__":
    verify_abel_identity()
    verify_weighted_reserve()
