"""Exact Jacobi counterexample and a nonlocal periodic Lie bracket."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations


HALF = Fraction(1, 2)
CENTERED = {(0, 1): HALF, (0, -1): -HALF, (1, 0): -HALF, (-1, 0): HALF}


def basis_site(length, site):
    return tuple(Fraction(index == site) for index in range(length))


def apply_bracket(stencil, left, right):
    length = len(left)
    return tuple(
        sum(weight * left[(site + i) % length] * right[(site + j) % length]
            for (i, j), weight in stencil.items())
        for site in range(length)
    )


def jacobi(stencil, first, second, third):
    parts = []
    for left, right, outer in ((first, second, third), (second, third, first), (third, first, second)):
        parts.append(apply_bracket(stencil, apply_bracket(stencil, left, right), outer))
    return tuple(map(sum, zip(*parts)))


def jacobi_symbol(stencil):
    result = defaultdict(Fraction)
    for (i, j), inner in stencil.items():
        for (k, l), outer in stencil.items():
            first, second, third = i + k, j + k, l
            for exponents in ((first, second, third), (third, first, second), (second, third, first)):
                result[exponents] += inner * outer
    return {exponents: value for exponents, value in result.items() if value}


def verify_extremal_coefficient(stencil):
    offsets = {coordinate for pair in stencil for coordinate in pair}
    extremum = max if max(offsets) > 0 else min
    outside = extremum(offsets)
    inside = extremum(left for left, right in stencil if right == outside)
    index = (inside + outside, inside, 2 * outside)
    assert jacobi_symbol(stencil)[index] == stencil[inside, outside]**2


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable the exact checks.")

    length = 8
    expected = (Fraction(-1, 4), 0, Fraction(1, 4), 0, 0, 0, 0, 0)
    inputs = tuple(basis_site(length, site) for site in (0, 1, 2))
    assert jacobi(CENTERED, *inputs) == expected

    symbol = jacobi_symbol(CENTERED)
    assert symbol
    assert all(all(abs(exponent) <= 2 for exponent in indices) for indices in symbol)
    for site, value in enumerate(expected):
        reproduced = sum(
            coefficient for indices, coefficient in symbol.items()
            if tuple((site + exponent) % length for exponent in indices) == (0, 1, 2)
        )
        assert reproduced == value
    print("The centered cycle bracket has Jacobiator (-e_0 + e_2)/4.")
    verify_extremal_coefficient(CENTERED)
    verify_extremal_coefficient({(-1, -2): Fraction(2, 3), (-2, -1): Fraction(-2, 3)})
    print("The extremal Jacobi coefficient is the square of the selected stencil coefficient.")


    checked = 0
    for length in (4, 8, 10):
        half_period = length // 2
        antipodal = {(0, half_period): 1, (half_period, 0): -1}
        impulses = tuple(basis_site(length, site) for site in range(length))
        assert any(apply_bracket(antipodal, impulses[0], impulses[half_period]))
        for triple in combinations(impulses, 3):
            assert not any(jacobi(antipodal, *triple))
            checked += 1
    assert checked == 180
    print(f"The antipodal Lie bracket passes all {checked} basis triples on three cycles.")


if __name__ == "__main__":
    main()
