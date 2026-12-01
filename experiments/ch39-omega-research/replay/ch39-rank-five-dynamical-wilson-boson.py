#!/usr/bin/env python3
"""Exact-input and Arb replay for the two opposite-short-flux flavor roots."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
STATIONARY = "ch39-casimir-stationary-short-line-resonance"
EXTENSION = "ch39-three-chiral-vectorlike-resonance-extension"
WILSON = "ch39-native-plaquette-finite-wilson-flavor-kinetic"
SOURCE_HASHES = {
    f"{STATIONARY}.md": "7551eaebd2d20bc52abc8b92d3072049142361d562fe7ebd59287c9cf04dd2cb",
    f"{STATIONARY}.py": "b4fb99c73afeb98ab0caee3c2bd94c30e3a0a94ae75f4a552f883e1966af8ed7",
    f"{EXTENSION}.md": "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    f"{EXTENSION}.py": "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    f"{WILSON}.md": "4b36faf1819f3062e8b7aeafd340b926ab29ef10ebe75c08a9661181cc36de03",
    f"{WILSON}.py": "3cc48a317e085117412dc2f7b4e14677fdc3d8c959f162a70048426c8d707131",
    "ch39-source-clock-gauge-mismatch-light-mode.md":
        "fd48411db8575694a570fb729b3a492b999ee8cc05b743fbdb6fd7e6d2cd27af",
    "ch39-native-three-flavor-flux-orbits-kinetic-gap.md":
        "1d2b0f6714736cecfcf13d2033e0a7d112d16e0c95bdfe4b669190597c712302",
    "ch39-real-zero-clock-flat-twists-three-chiral-modes.md":
        "499b80d3b275da55e1aaf3f72841c330f3a749621ace9034221feef36b76ea3c",
}
# Integer coefficients in the orthogonal magnetic planes (u, v).
LINE_FLUXES = ((1, 0), (0, 1), (-1, -1), (1, 0), (-1, 0))
OPPOSITE_SHORT_PAIRS = ((1, 5), (4, 5))


def load_sources():
    for name, expected in SOURCE_HASHES.items():
        actual = sha256((HERE / name).read_bytes()).hexdigest()
        assert actual == expected, (name, expected, actual)
    stationary = run_path(str(HERE / f"{STATIONARY}.py"))
    stationary["check_source"]()
    extension = run_path(str(HERE / f"{EXTENSION}.py"))
    wilson = run_path(str(HERE / f"{WILSON}.py"))
    return stationary, extension, wilson


def check_root_geometry(wilson):
    u = (1, 0, 0, 0, 0, 0)
    v = (0, 1, -1, 1, -1, 3)
    pairs = wilson["PAIRS4"]
    inverse_metric = tuple(tuple(1 + (i == j) for j in range(4)) for i in range(4))

    def inner(left, right):
        return sum(
            a * b * (inverse_metric[i][k] * inverse_metric[j][l]
                     - inverse_metric[i][l] * inverse_metric[j][k])
            for (i, j), a in zip(pairs, left)
            for (k, l), b in zip(pairs, right)
        )

    assert (inner(u, u), inner(u, v), inner(v, v)) == (3, 0, 15)
    gram = ((F(4, 5), F(-1, 5)), (F(-1, 5), F(4, 5)))
    inverse_gram = ((F(4, 3), F(1, 3)), (F(1, 3), F(4, 3)))
    for i, j in combinations(range(4), 2):
        assert wilson["evaluate_face"](u, wilson["STEPS"][i], wilson["STEPS"][j]) == (
            int((i, j) == (0, 1))
        )
    for i in range(2):
        for j in range(2):
            assert gram[i][j] == int(i == j) - F(1, 5)
            assert sum(gram[i][k] * inverse_gram[k][j] for k in range(2)) == int(i == j)

    roots = {}
    for i, j in combinations(range(len(LINE_FLUXES)), 2):
        a, b = (left - right for left, right in zip(LINE_FLUXES[i], LINE_FLUXES[j]))
        form = tuple(a * x + b * y for x, y in zip(u, v))
        pfaffian = form[0] * form[5] - form[1] * form[4] + form[2] * form[3]
        assert pfaffian == 3 * a * b
        rank = 2 * (int(a != 0) + int(b != 0))
        degree = abs(pfaffian) if rank == 4 else abs(a or b) if rank == 2 else 1
        roots[i + 1, j + 1] = (a, b, rank, degree)
    expected = {
        (1, 2): (1, -1, 4, 3), (1, 3): (2, 1, 4, 6), (1, 4): (0, 0, 0, 1),
        (1, 5): (2, 0, 2, 2), (2, 3): (1, 2, 4, 6), (2, 4): (-1, 1, 4, 3),
        (2, 5): (1, 1, 4, 3), (3, 4): (-2, -1, 4, 6), (3, 5): (0, -1, 2, 1),
        (4, 5): (2, 0, 2, 2),
    }
    assert roots == expected
    assert 4 + 2 * len(roots) == 24
    return u, inverse_gram, roots


def check_wilson_jets(wilson, u):
    n = wilson["N"]
    assert wilson["L"] == 13 and n == 169
    face_exponents = tuple(
        wilson["evaluate_face"](u, wilson["STEPS"][i], wilson["STEPS"][j])
        for i, j in wilson["FACES"]
    )
    assert sorted(face_exponents) == [-1] + [0] * 7 + [1] * 2
    for (i, j), exponent in zip(wilson["FACES"], face_exponents):
        left, right = wilson["STEPS"][i][:2], wilson["STEPS"][j][:2]
        # The short magnetic quotient is the first two coordinates.
        # Exactly the seven peak faces project to retraced paths.
        assert left[0] * right[1] - left[1] * right[0] == exponent
    for exponent in set(face_exponents):
        assert wilson["filter_value"](exponent) == wilson["filter_value"](-exponent) == (
            int(exponent == 0)
        )
        assert not wilson["filter_tangent"](exponent, -exponent)
        if exponent:
            assert 2 * exponent % n != 0
            # Both amplitudes vanish. Their first divided difference is zero
            # on the distinct roots, which forces P_N = O(epsilon**4).
            for sign in (-1, 1):
                amplitude = wilson["cyclic_polynomial"]((k * sign * exponent, 1)
                                                        for k in range(n))
                assert not any(wilson["reduced_at_root"](amplitude))

    mean = F(sum(range(n)), n)
    variance = F(sum(k * k for k in range(n)), n) - mean**2
    assert variance == F(n * n - 1, 12) == 2380
    peaks = face_exponents.count(0)
    weight = 17 + peaks**2
    assert weight == 66
    # Delta B is -2 C gamma sum Y^2. The minus sign survives division by
    # the positive complex-mode kinetic coefficient 2 B in the action.
    # F_mn F^mn = 2 b^2 on each of the two lines. Include the
    # factor 1/2 in S and the trace over both diagonal entries.
    quadratic_action_coefficient = F(1, 2) * 2 * (2 * peaks * variance) * 2
    external_kinetic_coefficient = 2 * weight
    normalized_jet_coefficient = quadratic_action_coefficient / external_kinetic_coefficient
    assert normalized_jet_coefficient == F(16660, 33)
    return face_exponents, normalized_jet_coefficient


def check_determinant_count():
    # For [D1,D2] = -i B, the polarization (1,i) has zero divergence
    # on (D1+iD2) f = 0. Check the spin term 2i F/B independently.
    polarization = (1, 1j)
    spin_matrix = ((0, 2j), (-2j, 0))
    assert tuple(sum(coefficient * component
                     for coefficient, component in zip(row, polarization))
                 for row in spin_matrix) == tuple(-2 * value for value in polarization)
    # Offsets in units of the 2u Landau step, relative to the first ghost.
    external, internal_neutral, ghosts = 4, 2, 2
    spin_shifts = {-1: 1, 0: external + internal_neutral - ghosts, 1: 1}
    assert spin_shifts == {-1: 1, 0: 4, 1: 1}
    assert sum(spin_shifts.values()) == 6
    assert spin_shifts[-1] == 1  # the ghost tower starts one step above it


def check_phase_bounds(stationary, extension, gram):
    def square(pair):
        return sum(pair[i] * gram[i][j] * pair[j] for i in range(2) for j in range(2))

    half = (F(1, 2), F(1, 2))
    z = extension["CENTER"]
    kappa = extension["SHIFT"]
    assert tuple(a + b for a, b in zip(z, kappa)) == half
    assert tuple(2 * a % 1 for a in half) == (0, 0)  # root 45: 2h
    near_center_15 = tuple(a + b - 1 for a, b in zip(z, half))
    assert near_center_15 == (F(-1, 6), F(-1, 3))  # root 15: z+h
    assert square(near_center_15) == F(2, 9)

    # The reflected triangle has the same circumradius in this Gram matrix.
    vertices = ((0, 0), (0, 1), (1, 0))
    circumcenter = (F(2, 5), F(2, 5))
    radius_squared = square(circumcenter)
    assert radius_squared == F(8, 15)
    assert sum(circumcenter) < 1
    assert all(square(tuple(x - y for x, y in zip(vertex, circumcenter))) == radius_squared
               for vertex in vertices)
    # All entries of the Gram matrix are positive, so the closed box bound
    # is attained when both residual components have the same maximal sign.
    angle_radius = stationary["ANGLE_RADIUS"]
    box_bound = square((2 * angle_radius, 2 * angle_radius))
    assert box_bound == F(40, 3) * angle_radius**2 == F(2, 93750000)
    assert extension["DX_HIGH"] < angle_radius
    return radius_squared, box_bound


def arb_fraction(value):
    return arb(value.numerator) / value.denominator


def main():
    ctx.threads, ctx.prec = 1, 128
    stationary, extension, wilson = load_sources()
    u, gram, roots = check_root_geometry(wilson)
    faces, correction = check_wilson_jets(wilson, u)
    check_determinant_count()
    radius_squared, box_bound = check_phase_bounds(stationary, extension, gram)

    pi = arb.pi()
    beta = arb(3).sqrt() / pi
    global_bound = arb_fraction(radius_squared) - beta
    near_half_bound = arb_fraction(box_bound) - beta
    assert arb("0.55132889") < beta < arb("0.55132890")
    assert arb("-0.01800") < global_bound < arb("-0.01799")
    assert near_half_bound < arb("-0.55132887")

    global_count = sum(roots[pair][3] for pair in OPPOSITE_SHORT_PAIRS)
    half_count = roots[4, 5][3]
    assert (global_count, half_count) == (4, 2)
    global_imaginary_bound = global_count * global_bound**2 / (32 * pi)
    half_imaginary_bound = half_count * beta**2 / (32 * pi)
    assert global_imaginary_bound > arb("1.28e-5")
    assert half_imaginary_bound > arb("0.00604")

    print("Adjoint pairs: coefficients of (u,v), rank, Landau multiplicity:", roots)
    print("Short-line face exponents:", faces)
    print("Wilson peak variance and subtractive coefficient in the mass operator:",
          (wilson["N"]**2 - 1)//12, correction)
    print("Root 45 at half-period: at least", half_count,
          "complex masses squared / M_KK^2 <=", (-beta).str(15))
    print("Root 45 over the Casimir angle box: upper bound <", "-0.55132887")
    print("All angles, roots 15 and 45: at least", global_count,
          "complex masses squared / M_KK^2 <=", global_bound.str(15))
    print("Lower bounds for +i0 Im(V) / M_KK^4, all angles and half-period:",
          global_imaginary_bound.str(15), half_imaginary_bound.str(15))


if __name__ == "__main__":
    main()
