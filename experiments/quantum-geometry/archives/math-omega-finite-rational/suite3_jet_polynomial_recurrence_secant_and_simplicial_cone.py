"""Exact reciprocal jets, secant errors and simplicial cone identities."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb

import sympy as sp

from certification import Records, ball


def jet_and_secant(records):
    x, h = sp.symbols("x h", real=True)
    x_poly = 1+x*x
    polynomials = [sp.Integer(1), -2*x]
    for _ in range(2, 11):
        polynomials.append(sp.expand(-2*x*polynomials[-1] - x_poly*polynomials[-2]))
    coefficients = [p/x_poly**(m+1) for m, p in enumerate(polynomials)]
    for m, c in enumerate(coefficients):
        product = x_poly*c
        if m >= 1:
            product += 2*x*coefficients[m-1]
        if m >= 2:
            product += coefficients[m-2]
        assert sp.cancel(product) == (1 if m == 0 else 0)
        assert sp.Poly(polynomials[m], x).domain.is_ZZ
        records.exact(f"jet/{m:02d}", {
            "P": str(polynomials[m]), "at_1_P": int(polynomials[m].subs(x, 1)),
            "at_1_c": str(c.subs(x, 1)),
            "at_half_c": str(c.subs(x, sp.Rational(1, 2))) if m <= 8 else None,
        })

    t = sp.symbols("t")
    assert sp.rem(t**4 + 4, t*t + 2*t + 2, t) == 0
    assert [p.subs(x, 1) for p in polynomials[:9]] == [1, -2, 2, 0, -4, 8, -8, 0, 16]
    for m in range(7):
        assert polynomials[m+4].subs(x, 1) == -4*polynomials[m].subs(x, 1)
    gaussian = -1 + sp.I
    for m, p in enumerate(polynomials):
        explicit = (gaussian**(m+1) - sp.conjugate(gaussian)**(m+1))/(2*sp.I)
        assert sp.expand(explicit) == p.subs(x, 1)
    records.exact("symbolic/jet_period", {
        "period_multiplier_P": -4, "period_multiplier_c": "-1/4",
        "zero_index_mod_4": 3, "checked_inverse_order": 10,
    })

    kappa = 1/x_poly
    predicted = h*(3*x*x+2*x*h-1)/(x_poly**2*(1+(x+h)**2))
    observed = (kappa.subs(x, x+h)-kappa)/h - sp.diff(kappa, x)
    assert sp.cancel(predicted - observed) == 0
    root = (1-3*x*x)/(2*x)
    sign_factor = 3*x*x+2*x*h-1
    assert sp.cancel(sign_factor - 2*x*(h-root)) == 0
    assert sign_factor.subs(x, 0) == -1
    assert sp.solve_univariate_inequality(3*x*x >= 1, x, relational=False) == sp.Union(
        sp.Interval(-sp.oo, -sp.sqrt(3)/3), sp.Interval(sp.sqrt(3)/3, sp.oo))
    # For x>0 with 3*x*x>=1, the numerator factor is A+2*x*h, A>=0.
    A = sp.symbols("A", nonnegative=True)
    X, H = sp.symbols("X H", positive=True)
    assert sp.sign(A + 2*X*H) == 1
    assert sp.sign(-1 + 2*(-X)*H) == -1
    records.exact("symbolic/secant", {"identity": True, "threshold_for_x_nonzero": str(root)})

    for a, b, expected in (
        (Q(1), Q(1, 4), Q(5, 82)),
        (Q(1, 2), Q(1, 4), Q(0)), (Q(1, 3), Q(1), Q(0)),
        (Q(1, 4), Q(13, 8), Q(0)), (Q(2, 5), Q(13, 20), Q(0)),
        (Q(-1), Q(2), Q(-1, 2)), (Q(-1), Q(1), Q(0)),
    ):
        inputs = {x: sp.Rational(str(a)), h: sp.Rational(str(b))}
        assert observed.subs(inputs) == predicted.subs(inputs) == sp.Rational(str(expected))
        key = f"secant/{a},{b}"
        records.exact(key, str(expected))
        records.interval(key, ball(expected), expected)


def coboundary(faces, simplices):
    index = {face: col for col, face in enumerate(faces)}
    matrix = sp.zeros(len(simplices), len(faces))
    for row, simplex in enumerate(simplices):
        for j in range(len(simplex)):
            matrix[row, index[simplex[:j]+simplex[j+1:]]] = (-1)**j
    return matrix


def cone(faces, simplices):
    index = {simplex: col for col, simplex in enumerate(simplices)}
    matrix = sp.zeros(len(faces), len(simplices))
    for row, face in enumerate(faces):
        if face[0] != 0:
            matrix[row, index[(0, *face)]] = 1
    return matrix


def vector_record(vector):
    return list(map(str, vector))


def simplicial(records):
    for n in (4, 5, 6):
        edges, triangles, tetrahedra = (list(combinations(range(n), size)) for size in (2, 3, 4))
        d1, d2 = coboundary(edges, triangles), coboundary(triangles, tetrahedra)
        h2, h3 = cone(edges, triangles), cone(triangles, tetrahedra)
        exact, curvature = d1*h2, h3*d2
        assert d2*d1 == sp.zeros(len(tetrahedra), len(edges))
        assert exact + curvature == sp.eye(len(triangles))
        assert exact**2 == exact and curvature**2 == curvature
        r1, r2 = d1.rank(), d2.rank()
        assert (r1, r2) == (comb(n-1, 2), comb(n-1, 3))
        beta2 = len(triangles)-r1-r2
        assert beta2 == 0
        records.exact(f"cone/K{n}", {
            "edges": edges, "triangles": triangles, "tetrahedra": tetrahedra,
            "D1": d1.tolist(), "D2": d2.tolist(), "H2": h2.tolist(), "H3": h3.tolist(),
            "ranks": [r1, r2], "beta2": beta2,
        })
        if n in (4, 5):
            starting_potential = sp.Matrix([sp.Rational((-1)**j, j+2) for j in range(len(edges))])
            closed = d1*starting_potential
            mutated = closed.copy()
            mutated[triangles.index((1, 2, 3))] += sp.Rational(2, 3)
            assert closed != sp.zeros(len(triangles), 1)
            for name, field in (("closed", closed), ("non_closed", mutated)):
                potential, defect = h2*field, d2*field
                exact_part, curvature_part = d1*potential, h3*defect
                assert exact_part + curvature_part == field
                assert (defect == sp.zeros(len(tetrahedra), 1)) == (name == "closed")
                assert d2*curvature_part == defect
                assert h2*curvature_part == sp.zeros(len(edges), 1)
                records.exact(f"cone/K{n}/{name}", {
                    "field": vector_record(field), "potential": vector_record(potential),
                    "curvature": vector_record(defect), "exact_part": vector_record(exact_part),
                    "curvature_cone": vector_record(curvature_part),
                })


if __name__ == "__main__":
    records = Records("suite3")
    jet_and_secant(records)
    simplicial(records)
    records.write()
