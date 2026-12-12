"""Check the three-threshold addition and its first changed local heat term."""

from fractions import Fraction
from math import sqrt


AUX_START = Fraction(1, 4)
SPACING = Fraction(1, 4)
STRENGTH = Fraction(80)


def auxiliary_species():
    for index, weight in enumerate((1, -2, 1)):
        threshold = AUX_START + index * SPACING
        shift = STRENGTH * weight / 4
        yield threshold, 1, -1 - shift
        yield threshold, -1, -1 + shift


def moment(species, mass_order, curvature_order):
    return sum(weight * threshold**mass_order * coupling**curvature_order
               for threshold, weight, coupling in species)


def scalar_numerator(s, species):
    return sum(weight * (threshold + coupling*s)**2 * sqrt(max(0, 1-threshold/s))
               for threshold, weight, coupling in species)


def main():
    auxiliary = tuple(auxiliary_species())
    for mass_order, curvature_order in ((0, 1), (1, 1), (0, 2), (1, 2)):
        assert moment(auxiliary, mass_order, curvature_order) == 0
    for mass_order in range(5):
        assert moment(auxiliary, mass_order, 0) == 0
    for curvature in (Fraction(-7, 3), Fraction(), Fraction(19, 7)):
        actual = sum(weight * (-threshold/4 - curvature/6 + coupling*curvature/12)**3 / 6
                     for threshold, weight, coupling in auxiliary)
        expected = (-STRENGTH*SPACING**2*curvature/384
                    + STRENGTH**3*curvature**3/55296)
        assert actual == expected
    print("Pure and mixed moment cancellations and cubic heat term checked exactly")

    original = ((0, 1, 0), (1, -2, 0), (2, 1, 0))
    minimum = float(3*STRENGTH*SPACING**2/4)
    for sample in (0.1, 0.25, 0.3, 0.5, 0.9, 1, 2, 4, 16, 64):
        separate = scalar_numerator(sample, auxiliary)
        positive_difference = float(STRENGTH) * sample**2 * sum(
            weight * max(0, 1-float(AUX_START + index*SPACING)/sample)**1.5
            for index, weight in enumerate((1, -2, 1)))
        assert abs(separate - positive_difference) < 1e-7
        assert (positive_difference > 0 if sample > AUX_START else positive_difference == 0)
        if sample >= 1:
            assert positive_difference >= minimum
            assert scalar_numerator(sample, original) + positive_difference > 0
    print("Auxiliary scalar cut and its sharp high-energy lower bound passed")


if __name__ == "__main__":
    main()
