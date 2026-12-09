"""Check the algebra and constants for the two S-arc clock inverses."""

from fractions import Fraction

import sympy as sp


C, H, midpoint, difference, offset, displacement = sp.symbols(
    'C H midpoint difference offset displacement', real=True
)
B = 1 - C**2
center = -C * B / (2 * (2 + C**2))
collision_radius_squared = B * (4 - C**2) / (4 * (2 + C**2)**2)


def readings(rate, side):
    return H + 3 * rate**2, H + rate**2 + 2 * (C * rate + side * B / 2)**2


for side in (1, -1):
    middle = side * center
    first, second = midpoint + difference / 2, midpoint - difference / 2
    first_u, first_v = readings(first, side)
    second_u, second_v = readings(second, side)
    direct = (first_v - second_v) - (1 + 2 * C**2) * (first_u - second_u) / 3
    assert sp.expand(direct - 2 * side * C * B * difference) == 0
    sums = first_u + first_v - second_u - second_v
    assert sp.cancel(sums - 2 * (4 + 2 * C**2) * difference * (midpoint - middle)) == 0
    gaps = first_u - first_v + second_u - second_v
    gap_identity = 4 * B * (
        displacement**2 + (2 * middle - side * C) * displacement
        + difference**2 / 4 - collision_radius_squared
    )
    assert sp.cancel(gaps.subs(midpoint, middle + displacement) - gap_identity) == 0

    # The example picks both rates about the center where its tent is nonzero.
    left_u, left_v = readings(middle + offset, side)
    right_u, right_v = readings(middle - offset, side)
    assert sp.cancel(left_u + left_v - right_u - right_v) == 0
    assert sp.cancel(left_u - right_u - 12 * middle * offset) == 0
    assert sp.cancel(left_u - right_v - 2 * B * (offset**2 - collision_radius_squared)) == 0

# On the trimmed intervals B >= 4r^2 and the two-label collision
# radius is at least sqrt(B/12). The direct branch therefore loses at
# least r^3/sqrt(3) at its barrier. For the exchanged branch use sqrt(3)<2.
max_trim = Fraction(1, 32)
assert max_trim / 4 < Fraction(1, 2)
assert Fraction(3, 8) * max_trim + Fraction(1, 32) < Fraction(1, 4)
assert Fraction(3, 4) * max_trim + Fraction(1, 32) < Fraction(1, 4)
assert Fraction(3, 4) / (Fraction(1, 16) - Fraction(1, 128)) < 14
assert (Fraction(7, 32))**2 < Fraction(1, 12)

# Integrate the signed tent on one side. The signed lift phase uses dx*pi.
width, t = sp.symbols('width t', positive=True)
tent_half_area = sp.integrate(t / 4, (t, 0, width / 2)) + sp.integrate(
    (width - t) / 4, (t, width / 2, width)
)
assert sp.simplify(2 * tent_half_area - width**2 / 8) == 0
assert sp.cancel(8 * tent_half_area / (2 * width) - width / 4) == 0
print('PASS. Both clock identities, exchanged-pair barrier constants and phase separation.')
