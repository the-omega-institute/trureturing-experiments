#!/usr/bin/env python3
"""Exact local and flux checks for the three-mode Einstein–Maxwell replay."""

import json
from fractions import Fraction
from itertools import combinations


AXES = range(4)
PAIRS = tuple(combinations(AXES, 2))
VOLUME_PAIRS = ((0, 5, 1), (1, 4, -1), (2, 3, 1))
ZERO = tuple((0, 0, 0, 0) for _ in AXES)
COMPLEX_STRUCTURE = (
    (0, -1, 0, 0),
    (1, 0, 0, 0),
    (0, 0, 0, -1),
    (0, 0, 1, 0),
)


def diagonal(entries):
    return tuple(tuple(entries[i] if i == j else 0 for j in AXES) for i in AXES)


def transpose(matrix):
    return tuple(zip(*matrix))


def multiply(left, right):
    columns = transpose(right)
    return tuple(
        tuple(sum(x * y for x, y in zip(row, col)) for col in columns)
        for row in left
    )


def wedge_volume(left, right):
    """Coefficient of the volume form for the wedge of two 2-forms."""
    return sum(
        sign * (left[i] * right[j] + left[j] * right[i])
        for i, j, sign in VOLUME_PAIRS
    )


def hodge(form, orientation=1):
    f12, f13, f14, f23, f24, f34 = form
    return tuple(orientation * entry for entry in (f34, -f24, f23, f14, -f13, f12))


def curvature_matrix(form):
    matrix = [[0] * 4 for _ in AXES]
    for (i, j), value in zip(PAIRS, form):
        matrix[i][j], matrix[j][i] = value, -value
    return tuple(map(tuple, matrix))


def stress(form):
    curvature = curvature_matrix(form)
    square = multiply(curvature, transpose(curvature))
    trace_quarter = Fraction(sum(square[i][i] for i in AXES)) / 4
    return tuple(
        tuple(square[i][j] - (trace_quarter if i == j else 0) for j in AXES)
        for i in AXES
    )


def check_forms():
    kahler_form = (1, 0, 0, 0, 0, 1)
    mixed_basis = ((0, 1, 0, 0, 1, 0), (0, 0, 1, -1, 0, 0))
    for form in mixed_basis:
        matrix = curvature_matrix(form)
        rotated = multiply(transpose(COMPLEX_STRUCTURE), multiply(matrix, COMPLEX_STRUCTURE))
        assert rotated == matrix
        assert wedge_volume(kahler_form, form) == 0
        assert hodge(form) == tuple(-entry for entry in form)
        assert hodge(form, -1) == form

    # Homogeneous quadratic identities in (a, b, p, q) are determined by
    # the four coordinate vectors and the six sums of distinct pairs.
    basis = diagonal((1, 1, 1, 1))
    pair_sums = tuple(tuple(x + y for x, y in zip(u, v)) for u, v in combinations(basis, 2))
    probes = basis + pair_sums
    for a, b, p, q in probes:
        form = (a, p, q, -q, p, b)
        diagonal_entry = Fraction(a * a - b * b, 2)
        sum_flux = a + b
        expected = (
            (diagonal_entry, 0, sum_flux * q, -sum_flux * p),
            (0, diagonal_entry, sum_flux * p, sum_flux * q),
            (sum_flux * q, sum_flux * p, -diagonal_entry, 0),
            (-sum_flux * p, sum_flux * q, 0, -diagonal_entry),
        )
        assert stress(form) == expected, (a, b, p, q)

    combined = (2, 3, -5, 5, 3, -2)
    assert stress(combined) == ZERO and hodge(combined) == tuple(-x for x in combined)
    anisotropic = (0, 0, Fraction(1, 2), -1, 0, 0)
    assert hodge(anisotropic) not in (anisotropic, tuple(-x for x in anisotropic))
    assert stress(anisotropic) == diagonal(tuple(Fraction(x, 8) for x in (-3, 3, 3, -3)))
    return len(probes)


def check_chern_square(cover_degree):
    # dx, dy, du, dv are integral coordinates on E x its polarized dual.
    poincare = (0, 0, 1, -1, 0, 0)
    base_square = wedge_volume(poincare, poincare)
    assert base_square == -2
    result = [cover_degree * base_square, -cover_degree * base_square]
    assert result == [-6, 6]
    assert wedge_volume(poincare, hodge(poincare)) == abs(base_square)
    # The unit surface class is represented by the pullback of dx^dy / degree.
    surface_unit = (Fraction(1, cover_degree), 0, 0, 0, 0, 0)
    torus_unit = (0, 0, 0, 0, 0, 1)
    assert cover_degree * wedge_volume(surface_unit, torus_unit) == 1
    for face in (surface_unit, torus_unit):
        assert wedge_volume(face, face) == wedge_volume(poincare, face) == 0
    return result


def check_product_balance(genus):
    # Areas are divided by 2*pi. Curvatures, field densities, and kappa are unscaled.
    kappa = Fraction(1)
    torus_area = Fraction(2)
    flux_magnitude = 3
    density_magnitude = flux_magnitude / torus_area
    surface_area = 2 * (genus - 1) / (kappa * density_magnitude**2)
    curvature = (2 - 2 * genus) / surface_area
    cosmological = curvature / 2
    assert surface_area == Fraction(16, 9)
    assert cosmological == Fraction(-9, 8)

    mixed = (0, 2, -1, 1, 2, 0)
    assert stress(mixed) == ZERO
    samples = []
    for flux in (flux_magnitude, -flux_magnitude):
        b = flux / torus_area
        assert b * torus_area == flux
        assert 2 * (genus - 1) * torus_area**2 == kappa * flux**2 * surface_area

        vertical = (0, 0, 0, 0, 0, b)
        assert wedge_volume(vertical, vertical) == wedge_volume(mixed, vertical) == 0
        ricci = diagonal((curvature, curvature, 0, 0))
        vertical_stress = stress(vertical)
        vertical_pressure = b**2 / 2
        assert vertical_stress == diagonal(
            (-vertical_pressure, -vertical_pressure, vertical_pressure, vertical_pressure)
        )
        equation_rhs = tuple(
            tuple(kappa * vertical_stress[i][j] + (cosmological if i == j else 0) for j in AXES)
            for i in AXES
        )
        assert ricci == equation_rhs
        samples.append({"flux": flux, "vertical_density": str(b)})
    return {
        "kappa": str(kappa),
        "surface_area_over_2pi": str(surface_area),
        "torus_area_over_2pi": str(torus_area),
        "surface_curvature": str(curvature),
        "lambda": str(cosmological),
        "samples": samples,
    }


def main():
    if not __debug__:
        raise SystemExit("Run without -O so the exact checks are enabled.")
    genus, cover_degree = 3, 3
    stress_probes = check_forms()
    chern_squares = check_chern_square(cover_degree)
    balance = check_product_balance(genus)
    print(json.dumps({
        "genus": genus,
        "cover_degree": cover_degree,
        "stress_polynomial_probes": stress_probes,
        "chern_square_complex_and_reverse": chern_squares,
        "independent_vertical_balance": balance,
    }, indent=2))


if __name__ == "__main__":
    main()
