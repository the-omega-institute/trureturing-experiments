"""An exact fourth-order kinetic obstruction on the ten (3,2) center circles."""

from itertools import combinations, permutations, product

import sympy as sp
from sympy.polys.matrices import DomainMatrix


def mass_polynomial(central, plus, minus, q):
    u, v = plus-central, minus-central
    A, B, C = 170+85*q, 111+72*q, 34+21*q
    D, E, F, G = 275+210*q, 72+79*q, 46+25*q, 50+13*q
    return (central**2 * (A*(u*u+v*v)-D*u*v)
            + central * (B*(u**3+v**3)-E*u*v*(u+v))
            + C*(u**4+v**4)-F*u*v*(u*u+v*v)+G*u*u*v*v)


def verify():
    field = sp.QQ.cyclotomic_field(5)
    zeta = field.convert(field.ext)
    q = zeta+zeta**4
    # The entries are affine in each outer mass, affecting only its four rows.
    # Five samples on each axis prove the polynomial identity.
    for plus, minus in product(range(5), repeat=2):
        rows = [[field.convert(j**d)*(zeta**((3*s*(j-1)) % 5)-field.convert(m)) for j in range(8)]
                for s, m in ((1, plus), (-1, minus)) for d in range(4)]
        det = DomainMatrix(rows, (8, 8), field).det()
        constant = mass_polynomial(1, plus, minus, 0)
        slope = mass_polynomial(1, plus, minus, 1) - constant
        assert det == field.convert(90000*constant) + field.convert(90000*slope)*q

    a, b, c = sp.symbols("a b c")
    least = 13-21*(sp.sqrt(5)-1)/2
    for masses in permutations((a, a+b, a+b+c)):
        poly = sp.Poly(mass_polynomial(*masses, (sp.sqrt(5)-1)/2), a, b, c)
        assert len(poly.terms()) == 12
        assert all(sp.sign(coeff-least) >= 0 for coeff in poly.coeffs())
        assert least.is_positive
        assert poly.coeff_monomial(a**2*b**2).is_positive
        assert poly.coeff_monomial(a**2*c**2).is_positive

    for pair in combinations(range(5), 2):
        w = [-3 if i in pair else 2 for i in range(5)]
        first = {0, *w, *(-n for n in w)}
        assert {i+j for i in first for j in first} == set(range(-6, 7))
        assert all((3*n-1) % 5 == 0 for n in w)
    print("25 exact cyclotomic determinants; 6 positive mass sectors; 10 center circles")


if __name__ == "__main__":
    verify()
