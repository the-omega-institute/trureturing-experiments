"""Rational checks of the mixed acoustic logarithmic coefficient."""

from fractions import Fraction


def normalized_euclidean_residue(c: Fraction, d: Fraction) -> Fraction:
    # The output is the angular residue multiplied by pi².
    return 1 / (4 * c * d * (c + d))


def check_partial_fractions(c: Fraction, d: Fraction) -> None:
    a = c**2 / (c**2 - d**2)
    b = -d**2 / (c**2 - d**2)
    assert a + b == 1
    assert a * d**2 + b * c**2 == 0
    assert a / c + b / d == 1 / (c + d)


def main() -> None:
    unit = Fraction(1)
    assert normalized_euclidean_residue(unit, unit) == Fraction(1, 8)
    for c, d in ((Fraction(1, 2), Fraction(2, 3)), (Fraction(3, 4), Fraction(9, 10))):
        check_partial_fractions(c, d)
        residue = normalized_euclidean_residue(c, d)
        equal_c = normalized_euclidean_residue(c, c)
        equal_d = normalized_euclidean_residue(d, d)
        assert equal_d < residue < equal_c
        assert residue == normalized_euclidean_residue(d, c)
        assert equal_c == 1 / (8 * c**3)
        print(f"c={c}, d={d}: Euclidean coefficient {residue}/pi²")

    assert normalized_euclidean_residue(Fraction(1, 2), Fraction(2, 3)) == Fraction(9, 14)


if __name__ == "__main__":
    main()
