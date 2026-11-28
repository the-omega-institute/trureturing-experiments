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


def equivariant_coefficients(kinetic, scalar):
    """Extend the symmetric base profiles from the pair to the singleton orbit."""
    x = kinetic.gens[0]
    root = sp.sqrt(5)
    field = sp.QQ.algebraic_field(root)

    def basis(size):
        high, low = 5-size, size

        def cosine(n):
            return sp.chebyshevt(abs(n), x)

        def sine(n):
            return sp.sign(n)*sp.chebyshevu(abs(n)-1, x) if n else 0

        # Re p, Re sum(z_i^2), Re(p^2), |p|^2 with p=sum z_i.
        scalars = [1, high*cosine(size)+low*cosine(size-5),
                   high*cosine(2*size)+low*cosine(2*size-10),
                   high**2*cosine(2*size)+2*high*low*cosine(2*size-5)+low**2*cosine(2*size-10),
                   high**2+low**2+2*high*low*cosine(5)]
        # Difference between the two component levels, divided by 5 sin(t).
        vectors = [(sine(size)-sine(size-5))/5, (sine(2*size)-sine(2*size-10))/5,
                   (high*sine(2*size)+(low-high)*sine(2*size-5)-low*sine(2*size-10))/5, sine(5)]
        return [[sp.Poly(f, x, extension=root) for f in group] for group in (scalars, vectors)]

    pair, single = basis(2), basis(1)
    determined = []
    for target, pairs in zip([scalar, kinetic], pair):
        inputs = sp.Matrix([[poly.nth(i) for poly in pairs] for i in range(7)])
        rhs = sp.Matrix([target.nth(i) for i in range(7)])
        matrix = DomainMatrix.from_Matrix(inputs).convert_to(field)
        values = DomainMatrix.from_Matrix(rhs, extension=True).convert_to(field)
        pivots = matrix.transpose().rref()[1]
        chosen = matrix.extract(pivots, range(len(pairs)))
        coefficients = chosen.inv()*values.extract(pivots, [0])
        assert matrix*coefficients == values
        determined.append(list(coefficients.to_Matrix()))
    return determined, single


def singleton_profiles(kinetic, scalar):
    coefficients, basis = equivariant_coefficients(kinetic, scalar)
    return [sum((poly*c for poly, c in zip(polys, group)), scalar*0)
            for polys, group in zip(basis, coefficients)]


def verify_singleton_circles(kinetic, scalar):
    x = kinetic.gens[0]
    b, f = singleton_profiles(kinetic, scalar)
    assert (b.degree(), f.degree()) == (8, 7)
    assert b.gcd(f*(1-x*x)).degree() == 0
    for left, right in [(sp.Rational(259,1000), sp.Rational(261,1000)),
                        (sp.Rational(354,1000), sp.Rational(356,1000))]:
        assert (f.eval(left)*f.eval(right)).is_negative
        # The power coefficients after x=(a+b*t)/(1+t) certify positivity for t >= 0.
        coeffs = [sum(b.nth(j)*sp.binomial(j,i)*left**(j-i)*right**i*sp.binomial(8-j,k-i)
                      for j in range(9) for i in range(max(0,k+j-8), min(k,j)+1))
                  for k in range(9)]
        assert all(c.expand().is_positive for c in coeffs)
    print("singleton scalar and kinetic polynomials are coprime, with two extra positive-scalar root intervals")


def circle_profiles(quadratic_weight, cubic_weight, heavy):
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
    multiplier = 1+coefficient*(x-a)+quadratic_weight*(x-a)**2+cubic_weight*(x-a)**3
    kinetic = (x-a)*(x-d)*multiplier
    kinetic = kinetic.mul_ground(exact(1/kinetic.eval(1)))
    first = odd_derivative(kinetic)
    second = -first.diff()  # coefficient of sin(t)
    third = odd_derivative(second)
    fourth = -third.diff()
    mass = value(first, a)
    assert value(first, 1) == 1 and value(second, a) == 0

    def constraints(poly):
        b1 = -poly.diff()
        b2 = odd_derivative(b1)
        b3 = -b2.diff()
        return [value(poly, 1), value(poly, a), value(poly, d),
                value(b1, a), value(b1, d), exact(value(b2, a)-mass*value(b2, 1)),
                value(b3, a)]

    columns = [constraints(x**j) for j in range(7)]
    inputs = [1, mass, heavy, 0, 0, exact((value(third, a)-mass*value(third, 1))/3),
              exact(value(fourth, a)/4)]
    matrix = DomainMatrix.from_Matrix(sp.Matrix(columns).T, extension=True).convert_to(field)
    rhs = DomainMatrix.from_Matrix(sp.Matrix(inputs), extension=True).convert_to(field)
    coefficients = (matrix.inv()*rhs).to_Matrix()
    scalar = sum((s*x**j for j, s in enumerate(coefficients)), x*0)
    assert constraints(scalar) == inputs
    return kinetic, scalar, mass


def signed_root_query(remote, weight):
    field = sp.QQ.algebraic_field(sp.sqrt(5))
    remote = remote.set_domain(field)
    weight = sp.Poly(weight, *remote.gens, domain=field)

    def sign(value):
        coeffs = field.from_sympy(value).to_list()
        b, a = ([0, 0]+coeffs)[-2:]
        if a*b >= 0:
            return 1 if a+b > 0 else -1 if a+b < 0 else 0
        # Opposite signs: compare the two absolute values by exact squaring.
        return 1 if (a > 0) == (a*a > 5*b*b) else -1

    chain = [remote, (remote.diff()*weight).rem(remote)]
    while chain[-1].degree() > 0:
        remainder = -chain[-2].rem(chain[-1])
        chain.append(remainder.monic()*sign(remainder.LC()))

    def count(point):
        signs = [sign(f.eval(point)) for f in chain]
        signs = [v for v in signs if v]
        return sum(a != b for a,b in zip(signs, signs[1:]))
    return count(-1)-count(1)


def check_heavy_roots(kinetic, scalar, light, expected):
    """Count interior roots and sum the scalar signs there by Sturm queries."""
    remote = kinetic.exquo(sp.Poly(kinetic.gens[0]-light, *kinetic.gens, extension=sp.sqrt(5)))
    assert remote.gcd(remote.diff()).degree() == 0
    assert remote.gcd(scalar).degree() == 0
    assert remote.eval(-1) != 0 and remote.eval(1) != 0
    assert scalar.eval(-1).is_negative

    assert signed_root_query(remote, 1) == expected
    assert signed_root_query(remote, scalar) == -expected


def verify_offcircle_zeros(kinetic, scalar):
    """Exclude kinetic zeros with three or four distinct coordinate phases."""
    (_, weights), _ = equivariant_coefficients(kinetic, scalar)
    a, d, e, f = weights
    x = sp.Poly(kinetic.gens[0], *kinetic.gens, extension=sp.sqrt(5))
    def reciprocal(k):
        return sp.radsimp(1/k).expand()
    assert d != 0 and d+e-f != 0
    total = sp.radsimp(-(a+d)/(d+e+f)).expand()
    assert ((total+1)/2-1).is_positive

    # p is the sum of the five phases. For unit z with Re(z)=x we write
    # p=pr+i Im(z) pi. u+i Im(z) v is the sum of the two unknown unit roots.
    for partition in [(3, 1, 1), (2, 2, 1)]:
        if partition == (3, 1, 1):
            pr = (d*(2*x+2*x**2-1)-a).mul_ground(reciprocal(d+e+f))
            pi = (d*(2+2*x)).mul_ground(reciprocal(d+e-f))
            u, v = pr-3*x, pi-3
            equation = (1+2*x)*u+(1+x)*(2*x-1)*v
        else:
            pr = (d*(2*x-2*x**2+1)-2*a).mul_ground(reciprocal(d+2*e+2*f))
            pi = (d*(2+2*x)).mul_ground(reciprocal(d+2*e-2*f))
            u, v = (pr-2*x**2+1).mul_ground(sp.Rational(1,2)), (pi+2*x).mul_ground(sp.Rational(1,2))
            equation = (1+x)*v-u
        excess = u**2+(1-x**2)*v**2-4
        assert excess.eval(1).is_positive
        assert u.eval(-1) != 0
        assert equation.gcd(equation.diff()).degree() == 0
        assert equation.gcd(excess).degree() == 0
        assert equation.eval(1) != 0 and equation.eval(-1) != 0
        assert signed_root_query(equation, 1) == 1
        assert signed_root_query(equation, excess) == 1
    print("four phases require cos(t)>1; both three-phase partitions require a pair sum of modulus >2")


def main():
    root = sp.sqrt(5)
    assert (40-((3+root)/2)**2).is_positive
    kinetic, scalar, mass = circle_profiles(10, 0, -2)
    assert mass == (15*root-29)/426 and 0 < mass < 1
    remote = sp.radsimp(scalar.eval(-1)).expand()
    assert remote == (510363*root-1159885)/2573750 and remote.is_negative
    print("outer light mass:", mass, "remote scalar at pi:", remote)
    print("seven scalar equations, positive kinetic quadratic and remote signs verified")
    verify_perturbations(kinetic, scalar, 101, 95)
    verify_perturbations(kinetic, scalar, 181, 59)
    verify_singleton_circles(kinetic, scalar)
    kinetic, scalar, mass = circle_profiles(3, -1, -3)
    assert mass > 1
    single_scalar, single_kinetic = singleton_profiles(kinetic, scalar)
    check_heavy_roots(kinetic, scalar, -(1+root)/4, 1)
    check_heavy_roots(single_kinetic, single_scalar, (root-1)/4, 3)
    print("second mass:", mass, "all fifteen circles have exactly three light zeros")
    verify_offcircle_zeros(kinetic, scalar)
    verify_perturbations(kinetic, scalar, 101, 95)
    verify_perturbations(kinetic, scalar, 181, 59)


if __name__ == "__main__":
    main()
