"""Replay the rational null-kernel coefficients at zero mass-log moment."""

from fractions import Fraction
from math import comb, factorial


def integrate_product(left, right):
    return sum(
        Fraction(c * d, i + j + 1)
        for i, c in enumerate(left)
        for j, d in enumerate(right)
    )


def mixed_operator_terms():
    coefficients = (-1, 1, -1)
    for a, left in enumerate(coefficients):
        for b, right in enumerate(coefficients):
            yield a, b, left * right


def differentiated_compression(y_power):
    """Apply the mixed operator to (z-w)^y_power (1+(z+w)/2)^(-6-y_power)."""
    result = Fraction(0)
    for a, b, weight in mixed_operator_terms():
        degree = a + b - y_power
        if degree < 0:
            continue
        # Extract z^a w^b from the two binomial factors.
        symmetric = Fraction((-1)**degree * comb(y_power + degree + 5, degree), 2**degree)
        for j in range(y_power + 1):
            if 0 <= a - j <= degree:
                antisymmetric = (-1)**(y_power - j) * comb(y_power, j)
                result += (
                    weight * factorial(a) * factorial(b)
                    * symmetric * antisymmetric * comb(degree, a - j)
                )
    return result


def main():
    constant = (Fraction(1),)
    centered = (Fraction(-1, 2), Fraction(1))
    # Solve -y'' = B with y(0) = y(1) = 0 for the two affine basis terms.
    bridge_constant = (0, Fraction(1, 2), Fraction(-1, 2))
    bridge_centered = (0, Fraction(-1, 12), Fraction(1, 4), Fraction(-1, 6))
    a_slope = integrate_product(centered, centered)
    f_constant = integrate_product(constant, bridge_constant)
    f_slope = integrate_product(centered, bridge_centered)
    g_constant = integrate_product(bridge_constant, bridge_constant)
    g_slope = integrate_product(bridge_centered, bridge_centered)
    assert (a_slope, f_constant, f_slope, g_constant, g_slope) == (
        Fraction(1, 12), Fraction(1, 12), Fraction(1, 720),
        Fraction(1, 120), Fraction(1, 30240),
    )
    assert integrate_product(constant, bridge_centered) == 0
    assert integrate_product(bridge_constant, bridge_centered) == 0

    # For v >= u, C(v,u) = u(1-v). Integrate C(v,v) and C(v,u)^2.
    trace = integrate_product((0, Fraction(1), Fraction(-1)), constant)
    trace_square = (
        2 * integrate_product((0, 0, 0, Fraction(1, 3)), (1, -2, 1))
    )
    wick = (
        (2 * (trace**2 + 2 * trace_square), 0, 0),
        (-8 * (trace * f_constant + 2 * g_constant),
         -8 * (trace * f_slope + 2 * g_slope), 0),
        (8 * f_constant**2, 16 * f_constant * f_slope, 8 * f_slope**2),
    )
    assert tuple(term[0] for term in wick) == (
        Fraction(1, 10), Fraction(-11, 45), Fraction(1, 18),
    )

    # At B_0 = 1, expand each A^(-power+1) in y^2.
    heat = [Fraction(0) for _ in range(3)]
    for power, polynomial in enumerate(wick, start=4):
        gamma = Fraction(factorial(power - 2), 2)
        for degree, coefficient in enumerate(polynomial):
            for order in range(len(heat) - degree):
                binomial = (-1)**order * comb(power + order - 2, order)
                heat[degree + order] += gamma * coefficient * binomial * a_slope**order
    assert heat == [Fraction(1, 30), Fraction(-109, 2520), Fraction(403, 25200)]
    heat_constant, heat_slope, _ = heat

    scale = 3
    a = scale**2
    f = f_constant * scale**2
    g = g_constant * scale**2
    scaled_heat = Fraction(1, 10 * a**3) - (48 * g + 4 * f) / a**4 + 96 * f**2 / a**5
    assert scaled_heat == heat_constant / scale**6

    # Compression is 1/4 d_x^2 - d_r^2 - h d_x + h^2 at the center.
    mass_factor = (Fraction(42, 4) + 6 + 1) * heat_constant - 2 * heat_slope
    curvature_factor = -2 * (Fraction(42, 6) + 6 + 1)
    cut_strength = Fraction(407, 33075)
    cut_midpoint = Fraction(212669, 11576250)
    inverse_moment = Fraction(361, 1875) + 6 * (cut_strength - cut_midpoint)
    assert mass_factor == Fraction(211, 315)
    assert curvature_factor == -28
    assert inverse_moment == Fraction(482, 3087)
    assert mass_factor * inverse_moment == Fraction(101702, 972405)

    # Apply (-d^2 + d - 1) in both z and w to the leading profiles.
    bridge_mixed = sum(
        coefficient * differentiated_compression(y_power)
        for y_power, coefficient in zip((0, 2, 4), heat)
    )
    curvature_mixed = sum(
        weight * (-1)**(a + b) * Fraction(
            factorial(5 + a + b) * factorial(a) * factorial(b),
            120 * factorial(a + b + 1),
        )
        for a, b, weight in mixed_operator_terms()
    )
    tuned_mixed = bridge_mixed - 2 * curvature_mixed * mass_factor / (-curvature_factor)
    assert bridge_mixed == Fraction(22817, 1575)
    assert curvature_mixed == Fraction(994, 5)
    assert tuned_mixed == Fraction(2612, 525)

    print(f"Fourth bridge heat coefficients: {heat_constant}, {heat_slope}")
    print(f"Diagonal coefficients: {mass_factor} * I, {curvature_factor} * beta * J")
    print(f"Repaired inverse moment: {inverse_moment}")
    print(f"Doubly tuned mixed derivative: {tuned_mixed} * I")


if __name__ == "__main__":
    main()
