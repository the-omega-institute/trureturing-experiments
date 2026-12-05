"""Symbolic Cayley identities and Taylor norm multipliers."""
from fractions import Fraction as Q
from math import factorial

import sympy as sp

from certification import Records, ball


I = sp.eye(3)
Z = sp.zeros(3)


def xyz(prefix):
    return sp.Matrix(sp.symbols(f"{prefix}_1:4", real=True))


def cross_matrix(s):
    a, b, c = s
    return sp.Matrix([[0, -c, b], [c, 0, -a], [-b, a, 0]])


def numerator(d, v):
    return (d*d - v.dot(v))*I + 2*d*cross_matrix(v) + 2*v*v.T


def cayley(s):
    return numerator(1, s)/(1+s.dot(s))


def expand(matrix):
    return matrix.applyfunc(sp.expand)


def cancel(matrix):
    return matrix.applyfunc(sp.cancel)


def matrix_record(matrix):
    return [[str(entry) for entry in row] for row in matrix.tolist()]


def composition(records):
    a, b = xyz("a"), xyz("b")
    x = cross_matrix(a)
    N = numerator(1, a)
    norm = 1 + a.dot(a)
    assert expand((I-x)*N - norm*(I+x)) == Z
    assert sp.expand((I-x).det() - norm) == 0
    assert expand(N.T*N - norm**2*I) == Z
    assert sp.expand(N.det() - norm**3) == 0

    scalar = 1 - a.dot(b)
    product = numerator(1, a)*numerator(1, b)
    matches = []
    for sign in (1, -1):
        vector = a+b+sign*a.cross(b)
        assert sp.expand(scalar**2 + vector.dot(vector) - norm*(1+b.dot(b))) == 0
        if expand(product - numerator(scalar, vector)) == Z:
            matches.append(sign)
    assert matches == [1]
    records.exact("symbolic/composition", {
        "inverse_formula": True, "orthogonal": True, "determinant": 1,
        "cross_sign": matches[0], "opposite_sign_polynomial_identity": False,
    })

    r = sp.Rational
    pairs = (
        ([r(1, 2), 0, 0], [0, r(1, 3), 0]),
        ([r(1, 3), r(1, 2), 0], [r(1, 4), 0, r(-1, 2)]),
        ([2, 0, 0], [1, r(1, 3), r(-1, 4)]),
    )
    for index, (left, right) in enumerate(pairs, 1):
        a, b = map(sp.Matrix, (left, right))
        d = 1-a.dot(b)
        assert d != 0 and a.cross(b) != sp.zeros(3, 1)
        parameter = (a+b+a.cross(b))/d
        actual = cayley(a)*cayley(b)
        assert actual == cayley(parameter)
        assert actual != cayley((a+b-a.cross(b))/d)
        assert actual != cayley(b)*cayley(a)
        records.exact(f"composition/{index}", {
            "a": list(map(str, a)), "b": list(map(str, b)), "scalar": str(d),
            "parameter": list(map(str, parameter)), "matrix": matrix_record(actual),
        })


def half_turns(records):
    n = xyz("n")
    norm = n.dot(n)
    h = 2*n*n.T/norm - I
    # The second factor has homogeneous quaternion coordinates (norm, n).
    assert cancel(numerator(1, n)*numerator(norm, n) -
                  (1+norm)*(norm**2+norm)*h) == Z
    assert h.T == h and cancel(h*h-I) == Z
    assert sp.cancel(h.det()) == 1 and sp.cancel(sp.trace(h)) == -1
    assert sp.cancel((h+I).det()) == 0
    records.exact("symbolic/half_turn", {
        "factorization": True, "symmetric": True, "square_identity": True,
        "determinant": 1, "trace": -1, "determinant_plus_identity": 0,
    })
    for axis in ((1, 0, 0), (1, 1, 0), (1, 2, 2), (1, 2, 0)):
        parameter = sp.Matrix(axis)
        squared_norm = parameter.dot(parameter)
        reverse = parameter/squared_norm
        actual = cayley(parameter)*cayley(reverse)
        assert actual == 2*parameter*parameter.T/squared_norm-I
        assert actual.T == actual and actual*actual == I
        assert actual.det() == 1 and sp.trace(actual) == -1
        assert (actual+I).det() == 0
        records.exact("half_turn/" + ",".join(map(str, axis)), {
            "axis": axis, "second_parameter": list(map(str, reverse)),
            "matrix": matrix_record(actual),
        })


def taylor(records):
    u = sp.symbols("u", real=True)
    s, v = xyz("sigma"), xyz("v")
    sigma2, x = s.dot(s), cross_matrix(s)
    positive_roots = (
        (), (), (sp.Integer(3),), (sp.Integer(8),),
        ((15-sp.sqrt(65))/2, (15+sp.sqrt(65))/2), (),
    )
    negative_intervals = (
        sp.S.EmptySet, sp.S.EmptySet, sp.Interval.open(0, 3), sp.Interval.open(0, 8),
        sp.Interval.open(*positive_roots[4]), sp.S.EmptySet,
    )
    expected_at_half = (Q(3, 2), Q(17, 16), Q(283, 288), Q(9201, 9216))
    sigma = sp.Matrix([sp.Rational(1, 2), sp.Rational(1, 2), 0])
    assert sigma.dot(sigma) == sp.Rational(1, 2)
    for order in range(1, 7):
        real = sum((-u)**j / factorial(2*j) for j in range(order//2+1))
        imag_over_sqrt = sum((-u)**j / factorial(2*j+1) for j in range((order+1)//2))
        magnification = sp.expand(real**2 + u*imag_over_sqrt**2)
        delta = sp.factor(magnification - 1)
        roots = tuple(root for root in sp.Poly(delta, u).real_roots() if root > 0)
        negative_set = sp.solve_univariate_inequality(delta < 0, u, relational=False)
        positive_set = sp.solve_univariate_inequality(delta > 0, u, relational=False)
        domain = sp.Interval.open(0, sp.oo)
        assert roots == positive_roots[order-1]
        assert negative_set.intersect(domain) == negative_intervals[order-1]
        assert positive_set.intersect(domain) == domain - negative_intervals[order-1] - sp.FiniteSet(*roots)
        if order <= 4:
            T = sum((x**j / factorial(j) for j in range(order+1)), Z)
            axial = sp.cancel((1-magnification)/u).subs(u, sigma2)
            norm_matrix = expand(T.T*T - magnification.subs(u, sigma2)*I)
            assert norm_matrix == expand(axial*s*s.T)
            assert sp.expand(v.dot(norm_matrix*v) - axial*s.dot(v)**2) == 0

        at_half = Q(str(magnification.subs(u, sp.Rational(1, 2))))
        if order <= 4:
            assert at_half == expected_at_half[order-1]
        for power, value in ((1, at_half), (12, at_half**12)):
            key = f"taylor/{order}/u_half_power_{power}"
            records.exact(key, str(value))
            records.interval(key, ball(value), value)
        records.exact(f"taylor/{order}/polynomial", {
            "M_coefficients_descending": list(map(str, sp.Poly(magnification, u).all_coeffs())),
            "M_minus_one": str(delta), "positive_roots": list(map(str, roots)),
            "negative_set_u_positive": str(negative_set.intersect(domain)),
            "positive_set_u_positive": str(positive_set.intersect(domain)),
            "symbolic_matrix_check": order <= 4,
        })


if __name__ == "__main__":
    records = Records("suite2")
    composition(records)
    half_turns(records)
    taylor(records)
    records.write()
