#!/usr/bin/env python3
"""Exact C3 character, CKM determinant and one-scalar vacuum checks (SymPy)."""

import json
from itertools import product
from math import prod

from sympy import I, Matrix, Poly, QQ, Rational, discriminant, expand, hessian, sqrt, symbols


def verify_character_support():
    """Allow arbitrary right-hand character multiplicities and all three charges."""
    left = (0, 2, 1)
    cases = 0
    for right in product(range(3), repeat=3):
        for charge in range(3):
            support = Matrix(3, 3, lambda i, j: int((left[i] - right[j]) % 3 == charge))
            gram = support * support.T
            assert all(gram[i, j] == 0 for i in range(3) for j in range(3) if i != j)
            cases += 1
    return cases


def verify():
    x, y, t = symbols("x y t", real=True)
    a = symbols("a1:4", real=True)
    b = symbols("b1:4", real=True)
    h = symbols("h1:4", real=True)
    z = x + I * y
    cycle = Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
    omega = (-1 + I * sqrt(3)) / 2
    rotation = Matrix.diag(1, omega**2, omega)
    assert (rotation * cycle * rotation.H - omega * cycle).applyfunc(expand).is_zero_matrix

    # Compute the determinant independently of the cyclic-product formula.
    yukawa = Matrix.diag(*a) + z * Matrix.diag(*b) * cycle
    down = (yukawa * yukawa.H).applyfunc(expand)
    up = Matrix.diag(*h)
    delta = (h[1] - h[0]) * (h[2] - h[0]) * (h[2] - h[1])
    imaginary_cube = 3 * x**2 * y - y**3
    expected = 2 * I * delta * prod(a) * prod(b) * imaginary_cube
    determinant = (up * down - down * up).det()
    assert expand(determinant - expected) == 0
    assert expand(yukawa.det() - prod(a) - z**3 * prod(b)) == 0

    # Monomial classification under z -> omega z and z -> conjugate(z).
    monomials = [
        (p, degree - p)
        for degree in range(7)
        for p in range(degree + 1)
        if p >= degree - p and (2 * p - degree) % 3 == 0
    ]
    assert monomials == [(0, 0), (1, 1), (3, 0), (2, 2), (4, 1), (3, 3), (6, 0)]
    real_cube = x**3 - 3 * x * y**2
    real_sixth = (z**6 + z.conjugate()**6) / 2
    assert expand(real_sixth - 2 * real_cube**2 + (x**2 + y**2)**3) == 0

    # All parameters are fixed integers. No CKM measurement or zero height is used.
    radius_squared = 2
    cubic_real = -2
    radius_residual = x**2 + y**2 - radius_squared
    phase_residual = real_cube - cubic_real
    potential = 1 + radius_residual**2 + phase_residual**2
    rotated = {x: (-x - sqrt(3) * y) / 2, y: (sqrt(3) * x - y) / 2}
    assert expand(potential.subs(rotated, simultaneous=True) - potential) == 0
    assert expand(potential.subs(y, -y) - potential) == 0
    assert radius_squared**3 - cubic_real**2 == 4

    # Two C3 orbits, related by CP. The two residuals must vanish at every
    # global minimizer, which forces z^3 = -2 +/- 2i and exhausts the roots.
    vacuum = 1 + I
    vacua = [expand(omega**k * (1 + sign * I)) for sign in (1, -1) for k in range(3)]
    assert len(set(vacua)) == 6
    parameters = dict(zip(a + b + h, (1, 2, 3, 1, 1, 1, 1, 4, 9)))
    up_values = up.subs(parameters)
    assert list(up_values.diagonal()) == [1, 4, 9]
    phase_branches = []
    commutator_determinants = []
    intervals = [(0, 1), (6, 7), (13, 14)]
    potential_hessian = hessian(potential, (x, y))

    for value in vacua:
        real, imag = value.as_real_imag()
        point = {x: real, y: imag}
        assert expand(radius_residual.subs(point)) == 0
        assert expand(phase_residual.subs(point)) == 0
        assert expand(potential.subs(point)) == 1
        cube = expand(value**3)
        assert cube in (-2 + 2*I, -2 - 2*I)
        cube_imag = cube.as_real_imag()[1]
        curvature = potential_hessian.subs(point).applyfunc(expand)
        assert curvature[0, 0] > 0 and expand(curvature.det()) == 576

        mass = yukawa.subs(parameters).subs(point).applyfunc(expand)
        gram = (mass * mass.H).applyfunc(expand)
        polynomial = Poly.from_list(gram.charpoly().all_coeffs(), t, domain=QQ)
        assert polynomial.as_expr() == t**3 - 20*t**2 + 89*t - 20
        # Sign changes in three disjoint positive intervals isolate all roots.
        assert all(polynomial.eval(lo) * polynomial.eval(hi) < 0 for lo, hi in intervals)
        down_discriminant = discriminant(polynomial)
        assert down_discriminant == 338524
        assert gram.det() == 20
        commutator_det = expand((up_values * gram - gram * up_values).det())
        assert commutator_det == 1440 * I * cube_imag
        cyclic_imag = expand(gram[0, 1] * gram[1, 2] * gram[2, 0]).as_real_imag()[1]
        assert cyclic_imag == 6 * cube_imag
        j_squared = cyclic_imag**2 / down_discriminant
        assert j_squared == Rational(36, 84631) > 0
        phase_branches.append(int(cube_imag))
        commutator_determinants.append(str(commutator_det))

    assert phase_branches == [2] * 3 + [-2] * 3
    sample_curvature = potential_hessian.subs({x: 1, y: 1})
    assert sample_curvature == Matrix([[8, 8], [8, 80]])
    # Two points on the flat circle with different values of Im(z**3).
    flat_potential = 1 + radius_residual**2
    assert flat_potential.subs({x: sqrt(2), y: 0}) == flat_potential.subs({x: 1, y: 1}) == 1
    assert imaginary_cube.subs({x: sqrt(2), y: 0}) == 0
    assert imaginary_cube.subs({x: 1, y: 1}) == 2

    return {
        "single_character_support_cases": verify_character_support(),
        "general_commutator_identity": str(expected),
        "invariant_monomial_representatives_degree_at_most_6": monomials,
        "scalar_potential": str(potential),
        "global_minimum": 1,
        "isolated_minima": len(vacua),
        "representative_z": str(vacuum),
        "representative_hessian": [list(map(int, row)) for row in sample_curvature.tolist()],
        "up_mass_squared": list(map(int, up_values.diagonal())),
        "down_characteristic_polynomial": str(polynomial.as_expr()),
        "down_root_intervals": intervals,
        "down_discriminant": int(down_discriminant),
        "commutator_determinants": list(dict.fromkeys(commutator_determinants)),
        "J_squared": str(j_squared),
    }


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
