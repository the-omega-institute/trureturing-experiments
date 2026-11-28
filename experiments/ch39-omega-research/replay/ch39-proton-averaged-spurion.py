"""Fourier coefficients of the charged derivative of the finite contact integral."""
from fractions import Fraction

import sympy as sp


def main():
    x, y, h, hb, r, z, q = sp.symbols("x y h hb r z q", nonzero=True)
    p = 1 + 24*q + 90*q**2 + 80*q**3 + 15*q**4
    # x and y are independent sources K21,K12 until the insertion is taken.
    partition = (p.subs(q, x*y) + 120*(h*y**3 + hb*x**3)*(4+3*x*y)
                 + 2880*h*hb*(1+3*x*y))
    phase = {x: r*z, y: r/z}
    derivative = sp.diff(partition, x).subs(phase).expand()
    coeff = {
        -1: r*(sp.diff(p, q).subs(q, r**2) + 8640*h*hb),
        2: 1440*hb*r**2*(1+r**2),
        -4: 360*h*r**4,
    }
    assert (derivative - sum(a*z**j for j, a in coeff.items())).expand() == 0
    lower = ((1+3*q)*p - 5*q**3*(4+3*q)**2).expand()
    assert lower == 1+27*q+162*q**2+270*q**3+135*q**4
    strength = sp.Rational(1, 24)
    example = {r: 1, h: strength, hb: strength}
    for n in (4, 6):
        # Only Laurent monomials of degree divisible by n survive.
        def root_average(expr):
            return sp.Add(*(term.subs(z, 1) for term in expr.expand().as_ordered_terms()
                            if int(term.as_powers_dict().get(z, 0)) % n == 0))
        mass = root_average(partition.subs(phase)).subs(example)
        insertion = root_average(derivative).subs(example)
        assert mass == 230
        assert Fraction(insertion/mass) == (Fraction(3, 46) if n == 4 else 0)
        print(f"{n} roots: averaged partition {mass}, charged response {insertion/mass}")


if __name__ == "__main__":
    main()
