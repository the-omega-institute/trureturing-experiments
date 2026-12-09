"""Exact fixtures for the mixed quadratic readout on the circle."""

from fractions import Fraction


def square_terms():
    # Normal order the cutoff expressions. Each operator is indexed here
    # by its numbers of creation, annihilation and scalar factors.
    a_square = {(2, 0): Fraction(1, 2), (0, 2): Fraction(1, 2), (1, 1): 1}
    v_square = {(2, 0): Fraction(-1, 2), (0, 2): Fraction(-1, 2), (1, 1): 1}
    total = {monomial: a_square[monomial] + v_square[monomial] for monomial in a_square}
    assert total == {(2, 0): 0, (0, 2): 0, (1, 1): 2}


def normalized_variance(cutoff):
    # Take f=1+cos(3x), b=3/2, and use normalized Haar measure.
    modes = {0: Fraction(1), -3: Fraction(1, 2), 3: Fraction(1, 2)}
    bracket_scale = Fraction(3, 2)
    result = Fraction(0)
    for total, coefficient in modes.items():
        weight = sum(
            left**2 * (total - left)**2
            for left in range(-cutoff, cutoff + 1)
            if abs(total - left) <= cutoff
        )
        result += weight * coefficient**2
    return bracket_scale**2 * result / (2 * cutoff**5)


def local_commutator():
    # The displayed coefficients act on h, h' and h'' in
    # f*(-g*h)'' - g*(-f*h)''. Jets here are (value, first, second).
    def coefficients(f, g):
        f0, f1, f2 = f
        g0, g1, g2 = g
        return (g0 * f2 - f0 * g2, 2 * (g0 * f1 - f0 * g1), 0)

    first = (1, Fraction(2, 3), -2)
    assert coefficients(first, (0, 0, 0)) == (0, 0, 0)
    assert coefficients((0, 0, 0), first) == (0, 0, 0)
    assert coefficients(first, (1, 0, 0)) == (-2, Fraction(4, 3), 0)


if __name__ == "__main__":
    square_terms()
    local_commutator()
    target = Fraction(27, 40)
    for cutoff in (128, 512, 2048, 8192):
        ratio = normalized_variance(cutoff)
        print(f"N={cutoff:4d}  scaled marginal square norm²={float(ratio):.9f}")
    assert abs(ratio - target) < Fraction(1, 1000)
    print("Expected sharp coefficient:", target)
