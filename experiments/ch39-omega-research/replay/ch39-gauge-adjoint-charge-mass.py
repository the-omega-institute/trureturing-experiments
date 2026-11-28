"""Exact signed hypercharge sectors and adjoint polynomial mass factors."""
from collections import Counter
from itertools import combinations

from sympy import I, Matrix, Poly, Rational, diag, expand, eye, interpolate, simplify, symbols


def verify():
    charges = (-2, -2, -2, 3, 3)
    ten = Counter(charges[i]+charges[j] for i,j in combinations(range(5), 2))
    five_bar = Counter(-q for q in charges)
    assert ten == {-4: 3, 1: 6, 6: 1} and five_bar == {2: 3, -3: 2}

    x, t = symbols("x t", real=True)
    selector = (x+3)*(x-1)*(x-2)*(7*x-32)/1800
    moment = interpolate([(q, int(q in (-4,6))) for q in (*ten,*five_bar)], x)
    assert expand(moment-selector) == 0
    assert Poly(moment,x).degree() == 4
    assert {q: (selector.subs(x,q)) for q in ten} == {-4: 1, 1: 0, 6: 1}
    assert all(selector.subs(x,q)==0 for q in five_bar)

    # Chiral multiplier on the ten; its squared singular value is a real polynomial.
    chiral = 1+I*t*(x-1)/5
    squared = expand(chiral.conjugate()*chiral)
    assert expand(squared-1-t**2*(x-1)**2/25) == 0
    assert squared.subs(x,1) == 1
    assert all(simplify(squared.subs(x,q)-1-t**2)==0 for q in (-4,6))
    a, b = symbols("a b", real=True)
    assert expand((a-5*b)**2-(a+5*b)**2) == -20*a*b

    # A change of basis mixing unequal fundamental weights checks covariance.
    U = eye(5)
    U[0,0] = U[3,3] = Rational(3,5)
    U[3,0], U[0,3] = Rational(4,5), -Rational(4,5)
    T = diag(*charges)
    assert U.det() == 1 and U.H*U == eye(5) and U*T*U.H != T
    def evaluate(matrix):
        one = eye(matrix.rows)
        return (matrix+3*one)*(matrix-one)*(matrix-2*one)*(7*matrix-32*one)/1800
    assert evaluate(-U*T*U.H) == U*evaluate(-T)*U.H
    pairs = tuple(combinations(range(5), 2))
    wedge_u = Matrix([[U.extract(first, second).det() for second in pairs] for first in pairs])
    def induced_generator(matrix):
        return Matrix([[
            matrix[i,k]*int(j==l) - matrix[i,l]*int(j==k)
            + int(i==k)*matrix[j,l] - int(i==l)*matrix[j,k]
            for k,l in pairs] for i,j in pairs])
    original = evaluate(induced_generator(T))
    rotated = evaluate(induced_generator(U*T*U.H))
    assert original.rank() == 4 and rotated != original
    assert rotated == wedge_u*original*wedge_u.H
    print("10 and conjugate 5 weights", dict(ten), dict(five_bar))
    print("universal interpolation degree", Poly(moment,x).degree(), "and complex mass identity verified")


if __name__ == "__main__":
    verify()
