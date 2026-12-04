"""Certify the common degree-48 field for the eight algebraic returns."""

from fractions import Fraction
from math import gcd, lcm
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, nmod_poly


PROJECTIONS = ((29, 16), (61, 46), (19, 2), (67, 32),
               (31, 13), (31, 8), (43, 35), (61, 33))


def univariate_coefficients(poly, axis):
    coefficients = [0]*(int(poly.degrees()[axis])+1)
    for powers, coefficient in poly.to_dict().items():
        assert powers[1-axis] == 0
        coefficients[int(powers[axis])] = coefficient
    return coefficients


def primitive_bits(coefficients):
    denominators = [int(coefficient.denominator) for coefficient in coefficients]
    multiplier = lcm(*denominators)
    integers = [int(coefficient.numerator)*(multiplier//denominator)
                for coefficient, denominator in zip(coefficients, denominators)]
    factor = gcd(*integers)
    return max(abs(integer//factor).bit_length() for integer in integers)


def factor_at_box(reset, phase, variable, value, axis):
    resultant = reset.resultant(phase, variable)
    content, factors = resultant.factor()
    possible = []
    reconstructed = content
    for factor, exponent in factors:
        reconstructed *= factor**exponent
        coefficients = univariate_coefficients(factor, axis)
        image = arb(0)
        for coefficient in reversed(coefficients):
            image = image*value+arb(coefficient)
        if image.contains(0):
            possible.append(coefficients)
    assert reconstructed == resultant
    assert len(possible) == 1 and len(possible[0]) == 49
    return possible[0]


def certify(case, projection, inputs):
    first, mounting, original_three, centers = case
    equations, remove_factors = inputs
    x, y = ((arb(center+" +/- 0.000000011")/2).tan() for center in centers)

    def evaluate(poly):
        return sum(arb(c)*x**int(i)*y**int(j) for (i,j),c in poly.to_dict().items())

    signed_values = []

    def absolute(poly):
        value = evaluate(poly)
        assert not value.contains(0)
        signed_values.append(abs(value))
        return poly if value > 0 else -poly

    reset, phase, nonzero = equations(first, mounting, original_three, absolute)
    abs_t, abs_s, abs_k, abs_m, abs_n, _, abs_middle_cosine, abs_middle_sine = signed_values
    h3, h4 = 1+x*x, 1+y*y
    if original_three:
        chi, nu = arb(735)/11849, arb(201696)/296225
    elif first == Fraction(3, 14):
        chi, nu = mounting*arb(3)/5, arb(336)/1025
    else:
        chi, nu = mounting*arb(84)/205, arb(561)/1025
    overlap = arb(748)/1025
    x3 = overlap*(1-x*x)+2*chi*x
    a3_real = (1-x*x)*x3 - 2*abs_t*nu*h3
    a3_imag = 2*abs_t*x3 + (1-x*x)*nu*h3
    a4_real = (1-y*y)*h4*abs_middle_cosine - 2*abs_s*abs_middle_sine
    a4_imag = 2*abs_s*h4*abs_middle_cosine + (1-y*y)*abs_middle_sine
    assert not (a3_imag*a4_real-a3_real*a4_imag).contains(0)
    assert not (abs_m*h3*abs_k-abs_n).contains(0)
    reset, phase = (remove_factors(poly, nonzero) for poly in (reset, phase))
    t_minimal = factor_at_box(reset, phase, "s", x, 0)
    s_minimal = factor_at_box(reset, phase, "t", y, 1)

    prime, root = projection

    def residue(value):
        return int(value.numerator)*pow(int(value.denominator),-1,prime) % prime

    reduced_minimal = nmod_poly([residue(c) for c in t_minimal], prime)
    assert reduced_minimal.degree() == 48
    assert reduced_minimal(root) == 0 and reduced_minimal.derivative()(root) != 0

    def specialise(poly):
        degree = int(poly.degrees()[1])
        coefficients = [0]*(degree+1)
        for (i,j),c in poly.to_dict().items():
            coefficients[int(j)] += residue(c)*pow(root,int(i),prime)
        specialised = nmod_poly([c % prime for c in coefficients],prime)
        assert specialised.degree() == degree
        return specialised

    assert specialise(reset).gcd(specialise(phase)).degree() == 1
    bounds = primitive_bits(t_minimal), primitive_bits(s_minimal)
    assert max(bounds) <= 691
    print(f"{first}, {mounting:+d}, original three-leg arm={original_three}: "
          f"degree 48, prime/root {prime}/{root}, coefficient bits {bounds}", flush=True)


if __name__ == "__main__":
    ctx.prec = 256
    here = Path(__file__).parent
    cases = run_path(str(here/"waist-four-three-real.py"))["CASES"]
    elimination = run_path(str(here/"waist-four-three-elimination.py"))
    helpers = elimination["equations"], elimination["remove_nonzero_factors"]
    for case, projection in zip(cases, PROJECTIONS, strict=True):
        certify(case, projection, helpers)
