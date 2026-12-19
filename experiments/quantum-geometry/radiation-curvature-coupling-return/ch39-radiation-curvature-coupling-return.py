#!/usr/bin/env python3
"""Replay the infrared subtraction and late stress multipliers over Q."""

from fractions import Fraction


# The compact even profile is 15(1-y²)²/16 on [-1, 1].
# Use S and C divided by pi.
def sine_primitive(y):
    if y < 0:
        return -sine_primitive(-y)
    boundary = min(y, Fraction(1))
    return Fraction(15, 16) * (
        boundary - 2 * boundary**3 / 3 + boundary**5 / 5
    )


def cosine_primitive(y):
    y = abs(y)
    boundary = min(y, Fraction(1))
    moment = Fraction(15, 16) * (
        boundary**2 / 2 - boundary**4 / 2 + boundary**6 / 6
    )
    return y * sine_primitive(boundary) - moment


def affine_stress(beta, time, constant, slope):
    wick = constant + slope * time
    energy = beta * (wick - time * slope) / (2 * time**2)
    trace = beta * (2 * wick - 2 * time * slope) / 2
    return energy, trace


def main():
    assert sine_primitive(Fraction(1)) == Fraction(1, 2)
    assert cosine_primitive(Fraction(1)) == Fraction(11, 32)
    for y in (Fraction(3, 2), Fraction(2), Fraction(7)):
        assert sine_primitive(y) == Fraction(1, 2)
        assert cosine_primitive(y) == y / 2 - Fraction(5, 32)
        assert sine_primitive(-y) == -sine_primitive(y)
        assert cosine_primitive(-y) == cosine_primitive(y)

    b = Fraction(3, 2)
    for time in (Fraction(4), Fraction(5), Fraction(7, 2)):
        delay = 2 * time - b
        sine = sine_primitive(delay) + sine_primitive(b)
        cosine = cosine_primitive(delay) - cosine_primitive(b)
        assert sine == 1 and cosine == time - b

        for beta in (Fraction(1), Fraction(7, 5), Fraction(-2, 3), Fraction(0)):
            const = sine - b
            assert affine_stress(beta, time, const, Fraction(1)) == (
                beta * const / (2 * time**2), beta * const
            )
    print("Compact infrared subtraction gives an exact affine Wick term.")
    print("Both late stress operators cancel its linear part for each coupling.")


if __name__ == "__main__":
    main()
