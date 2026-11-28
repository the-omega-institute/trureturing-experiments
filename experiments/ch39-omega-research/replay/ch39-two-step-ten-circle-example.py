"""Ten individually gapped circle matches with no transverse fourth-order completion."""

import sympy as sp
from sympy.polys.matrices import DomainMatrix


def verify_perturbations(kinetic, scalar, prime, root):
    """Rank of the six missing matching equations after fixing all five first jets."""
    from math import comb

    x, y = sp.symbols("x y")
    field = sp.GF(prime)
    imaginary = next(k for k in range(1, prime) if k*k % prime == prime-1)
    half = pow(2, -1, prime)
    cosine = (pow(root, 2, prime)+pow(root, -2, prime))*half % prime
    sine = (pow(root, 2, prime)-pow(root, -2, prime))*pow(2*imaginary, -1, prime) % prime
    root5 = (-4*cosine-1) % prime  # cos h=-(1+sqrt(5))/4
    assert root5**2 % prime == 5

    def as_poly(expr):
        poly = sp.Poly(expr.expand(), x, y)
        reduced = {}
        for monomial, coeff in poly.terms():
            num, den = sp.fraction(coeff.subs(sp.sqrt(5), root5))
            reduced[monomial] = int(num)*pow(int(den), -1, prime) % prime
        return sp.Poly.from_dict(reduced, (x, y), modulus=prime)

    xp, yp = as_poly(x), as_poly(y)

    def jets(expr):
        poly = as_poly(expr)
        readings = []
        for degree in range(5):
            readings.append({site: int(poly.eval({x: c, y: s})) % prime
                             for site, c, s in [(0, 1, 0), (1, cosine, sine), (-1, cosine, -sine)]})
            poly = poly.diff(y)*xp-poly.diff(x)*yp
        return readings

    base_y = jets(y*kinetic.as_expr())
    base_b = jets(scalar.as_expr())
    double = 1-sp.chebyshevt(5, x)
    variations = [jets(double*f) for f in [1, x, y]]
    rows = []
    for site in [1, -1]:
        for degree in [2, 3, 4]:
            y_cols = [sum(comb(degree, j)*(base_b[j][0]*f[degree-j][site]
                          -base_b[j][site]*f[degree-j][0]) for j in range(degree+1))
                      for f in variations]
            b_cols = [sum(comb(degree, j)*(f[j][0]*base_y[degree-j][site]
                          -f[j][site]*base_y[degree-j][0]) for j in range(degree+1))
                      for f in variations]
            rows.append([field(value) for value in y_cols+b_cols])
    determinant = DomainMatrix(rows, (6, 6), field).det()
    assert determinant != field.zero
    print(prime, "six-variable implicit determinant:", determinant)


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
    verify_perturbations(kinetic, scalar, 101, 95)
    verify_perturbations(kinetic, scalar, 181, 59)


if __name__ == "__main__":
    main()
