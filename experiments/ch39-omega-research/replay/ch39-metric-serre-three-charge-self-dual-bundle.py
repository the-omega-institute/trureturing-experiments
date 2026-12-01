#!/usr/bin/env python3
"""Exact arithmetic for the marked torus in the Serre construction."""

from fractions import Fraction
from itertools import combinations, permutations
from math import prod


AXES = range(4)
PAIRS = tuple(combinations(AXES, 2))
F = (1, 0, 0, 0, 0, -1)
H = (0, 1, 0, 0, -1, 0)


def permutation_sign(order):
    return (-1) ** sum(a > b for a, b in combinations(order, 2))


def determinant(matrix):
    return sum(
        permutation_sign(order) * prod(matrix[i][j] for i, j in enumerate(order))
        for order in permutations(range(len(matrix)))
    )


def multiply(left, right):
    return tuple(
        tuple(sum(a * b for a, b in zip(row, col)) for col in zip(*right))
        for row in left
    )


def bilinear(left, matrix, right):
    return sum(
        a * sum(m * b for m, b in zip(row, right))
        for a, row in zip(left, matrix)
    )


def exterior_square(matrix):
    return tuple(
        tuple(matrix[i][k] * matrix[j][l] - matrix[i][l] * matrix[j][k]
              for k, l in PAIRS)
        for i, j in PAIRS
    )


def pfaffian(form):
    a12, a13, a14, a23, a24, a34 = form
    return a12 * a34 - a13 * a24 + a14 * a23


def check():
    gram = tuple(tuple((i == j) - Fraction(1, 5) for j in AXES) for i in AXES)
    inverse = tuple(tuple(int(i == j) + 1 for j in AXES) for i in AXES)
    identity = tuple(tuple(int(i == j) for j in AXES) for i in AXES)
    assert multiply(gram, inverse) == identity
    assert determinant(gram) == Fraction(1, 5)
    assert tuple(sum(row) for row in gram) == (Fraction(1, 5),) * 4
    # G^-1 has eigenvalues 5 on (1,1,1,1) and 1 on its orthogonal complement.
    inverse_eigenvalues = (5, 1, 1, 1)
    exterior_eigenvalues = sorted(a * b for a, b in combinations(inverse_eigenvalues, 2))
    assert exterior_eigenvalues == [1, 1, 1, 5, 5, 5]
    assert multiply(inverse, ((1,), (1,), (1,), (1,))) == ((5,),) * 4
    for axis in AXES[1:]:
        difference = tuple((int(i == axis) - int(i == 0),) for i in AXES)
        assert multiply(inverse, difference) == difference

    wedge = tuple(
        tuple(permutation_sign(ab + cd) if len(set(ab + cd)) == 4 else 0 for cd in PAIRS)
        for ab in PAIRS
    )
    exterior_gram = exterior_square(inverse)
    star_numerator = multiply(wedge, exterior_gram)
    assert multiply(star_numerator, star_numerator) == tuple(
        tuple(5 * int(i == j) for j in range(6)) for i in range(6)
    )
    star_f = tuple(sum(a * b for a, b in zip(row, F)) for row in star_numerator)
    assert star_f == tuple(-3 * f + 2 * h for f, h in zip(F, H))
    assert (F[0], H[0], F[1], H[1]) == (1, 0, 0, 1)  # Integral Hodge-plane basis.
    assert pfaffian(F) == -1 and pfaffian(H) == 1
    assert bilinear(F, wedge, F) == 2 * pfaffian(F)
    assert bilinear(F, wedge, H) == 0
    assert bilinear(H, wedge, H) == 2 * pfaffian(H)

    norm_sq = bilinear(F, exterior_gram, F)
    f_square_reversed = -2 * pfaffian(F)
    assert (norm_sq, f_square_reversed) == (6, 2)
    # Record a+b*sqrt(5) as (a,b). The reversed self-dual component
    # has squared norm (|F|^2 + sqrt(5)*F^2_reversed)/2.
    positive_sq = (Fraction(norm_sq, 2), Fraction(f_square_reversed, 2))
    assert positive_sq == (3, 1)
    # A^2/vol^2 = 2*|F_+|^2. The Hodge ratio is A^2/omega^2.
    area_sq_over_vol_sq = tuple(2 * coefficient for coefficient in positive_sq)
    assert area_sq_over_vol_sq == (6, 2)
    low, high = Fraction(2), Fraction(5, 2)
    assert low * low < 5 < high * high
    assert 0 < (3 - high) / 2 < (3 - low) / 2 < 1  # Both isotropic rays have positive degree.
    area_sq_lower, area_sq_upper = (6 + 2 * bound for bound in (low, high))
    assert area_sq_upper / (2 * low) < 4  # Hodge bound on D^2.
    assert area_sq_upper < 4**2  # At most 3 fibers using the integral norm bound.

    # Degree comparison for the two primitive isotropic rays F +/- H.
    # For a positive semidefinite rank-one form, degree/vol = its norm.
    fiber_norms = []
    for sign in (-1, 1):
        form = tuple(f + sign * h for f, h in zip(F, H))
        left = (1, 0, 0, sign)
        right = (0, 1, sign, 0)
        assert form == tuple(left[i] * right[j] - left[j] * right[i] for i, j in PAIRS)
        assert form[0] == 1 and pfaffian(form) == 0
        fiber_norms.append(bilinear(form, exterior_gram, form))
    assert fiber_norms == [4, 20]
    assert fiber_norms[0] < area_sq_lower and area_sq_upper < fiber_norms[1]
    assert area_sq_upper < 2**2 * fiber_norms[0]
    # The square-two case a^2-b^2=1 has only a=+/-1, b=0.
    # Its positive-degree class is F. Each principal class is a 2D family.
    principal_family_dim = 2
    coarse_fiber_family_dim = 3
    exact_fiber_family_dim = 1
    point_count = 5
    tuple_dim = 2 * point_count
    incidence_dims = tuple(
        dim + point_count
        for dim in (principal_family_dim, coarse_fiber_family_dim, exact_fiber_family_dim)
    )
    assert max(incidence_dims) < tuple_dim
    doubled_polarization_square = 2**2 * f_square_reversed
    assert Fraction(doubled_polarization_square, 2) == 4 == point_count - 1
    assert point_count - f_square_reversed == 3

    print("G0 inverse = I+J; det(G0) = 1/5; (sqrt(5)*star_phys)^2 = 5I")
    print("Pfaffian_phys(F) = -1; F^2_reversed = 2; |F|_G0^2 = 6")
    print("S F = -3F+2H; NS pairing on (F,H) = diag(2,-2)")
    print("|F_+|^2 = 3+sqrt(5); (L.omega)^2 = (6+2sqrt(5))/5")
    print("(L.omega)^2/omega^2 < 4; coarse max fiber multiplicity = 3")
    print("Isotropic norm squares (F-H,F+H) = (4,20); exact area bound leaves only F-H")
    print(f"Point-incidence dimensions (principal, coarse fiber, exact fiber) = {incidence_dims} < {tuple_dim}")
    print("chi(2L) = 4; |Z| = 5; c2_reversed = 3; ch2_phys = 3")


if __name__ == "__main__":
    check()
