"""Replay the finite-envelope Gram calculation with exact rational arithmetic."""

from fractions import Fraction
from math import comb, factorial


def gram_entry(left, right, moments):
    # The measure is even. Terms of even combined degree contribute real signs.
    return sum(
        a * b * (-1)**(j + (i + j) // 2) * moments[(i + j) // 2]
        for i, a in enumerate(left)
        for j, b in enumerate(right)
        if (i + j) % 2 == 0
    )


def main():
    # Expand each inverse power of a_r = 1 + r²/3 + r⁴/36 + r⁶/1080.
    profile = ((3, Fraction(-47, 1050)), (4, Fraction(9, 175)), (5, Fraction(2, 75)))
    even_series = [Fraction(0)] * 4
    x, y, z = Fraction(1, 3), Fraction(1, 36), Fraction(1, 1080)
    for power, weight in profile:
        coefficients = (1, -power*x, -power*y + comb(power+1, 2)*x*x,
                        -power*z + 2*comb(power+1, 2)*x*y - comb(power+2, 3)*x**3)
        even_series = [a + weight*b for a, b in zip(even_series, coefficients)]
    derivatives = [factorial(2*j) * coefficient for j, coefficient in enumerate(even_series)]
    # k=(16-d²/dr²)f, and k^(2j)(0)=(-1)^j times the corresponding spectral moment.
    moments = tuple((-1)**j * (16*derivatives[j] - derivatives[j+1]) for j in range(3))

    # Falling factorials of iω-4, in ascending powers of iω.
    polynomials = ((1,), (-4, 1), (20, -9, 1))
    matrix = [[gram_entry(a, b, moments) for b in polynomials] for a in polynomials]
    a, b, c = matrix[0]
    _, d, e = matrix[1]
    _, _, f = matrix[2]
    principal_minors = (a, a*d-b*b, a*(d*f-e*e)-b*(b*f-c*e)+c*(b*e-c*d))
    assert principal_minors == (
        Fraction(211, 315), Fraction(417569, 165375),
        Fraction(13175833696, 144703125),
    )
    assert all(minor > 0 for minor in principal_minors)

    print(f"Positive leading principal minors: {', '.join(map(str, principal_minors))}")


if __name__ == "__main__":
    main()
