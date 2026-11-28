"""Ten individually gapped circle matches with no transverse fourth-order completion."""

import sympy as sp
from sympy.polys.matrices import DomainMatrix


def main():
    root = sp.sqrt(5)
    field = sp.QQ.algebraic_field(root)
    variable = sp.symbols("x")
    x = sp.Poly(variable, variable, extension=root)
    a, d = -(1+root)/4, (root-1)/4

    def exact(value):
        return sp.radsimp(sp.expand(value)).expand()

    def value(poly, point):
        return exact(poly.eval(point))

    def odd_derivative(poly):
        # d/dt {sin(t) poly(cos t)} as an even polynomial in cos t.
        return x*poly-(1-x**2)*poly.diff()

    coefficient = exact(3*a/(2*(1-a**2))-1/(a-d))
    quadratic = 1+coefficient*(x-a)+10*(x-a)**2
    assert (40-coefficient**2).is_positive
    kinetic = (x-a)*(x-d)*quadratic
    kinetic = kinetic.mul_ground(exact(1/kinetic.eval(1)))
    first = odd_derivative(kinetic)
    second = -first.diff()  # coefficient of sin(t)
    third = odd_derivative(second)
    fourth = -third.diff()
    mass = value(first, a)
    assert value(first, 1) == 1 and value(second, a) == 0
    assert mass == (15*root-29)/426 and 0 < mass < 1

    def constraints(poly):
        b1 = -poly.diff()
        b2 = odd_derivative(b1)
        b3 = -b2.diff()
        return [value(poly, 1), value(poly, a), value(poly, d),
                value(b1, a), value(b1, d), exact(value(b2, a)-mass*value(b2, 1)),
                value(b3, a)]

    columns = [constraints(x**j) for j in range(7)]
    inputs = [1, mass, -2, 0, 0, exact((value(third, a)-mass*value(third, 1))/3),
              exact(value(fourth, a)/4)]
    matrix = DomainMatrix.from_Matrix(sp.Matrix(columns).T, extension=True).convert_to(field)
    rhs = DomainMatrix.from_Matrix(sp.Matrix(inputs), extension=True).convert_to(field)
    coefficients = (matrix.inv()*rhs).to_Matrix()
    scalar = sum((s*x**j for j, s in enumerate(coefficients)), x*0)
    assert constraints(scalar) == inputs
    remote = value(scalar, -1)
    assert remote == (510363*root-1159885)/2573750 and remote.is_negative
    print("outer light mass:", mass, "remote scalar at pi:", remote)
    print("seven scalar equations, positive kinetic quadratic and remote signs verified")


if __name__ == "__main__":
    main()
