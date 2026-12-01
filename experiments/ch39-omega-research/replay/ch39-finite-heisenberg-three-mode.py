"""Exact arithmetic replay for the three-torsion action and the sheared saddle."""

import json
from fractions import Fraction
from itertools import product


TORSION = tuple(product(range(3), repeat=2))
BASIS = ((1, 0), (0, 1))
TORSION_SLICE_RESIDUES = tuple(product(range(9), repeat=2))


def cup(left, right):
    """Intersection form in the complex orientation, in order alpha, beta, c."""
    m, n, k = left
    other_m, other_n, other_k = right
    return m * other_n + n * other_m - 6 * k * other_k


def determinant(left, right):
    return left[0] * right[1] - left[1] * right[0]


def residue_checks():
    projective = []
    ordinary = []
    primitive = []
    for k, n in TORSION_SLICE_RESIDUES:
        lifts = [
            a for a in TORSION
            if all((k * coordinate) % 3 == 0 for coordinate in a)
            and all(Fraction(n * determinant(a, b), 3).denominator == 1 for b in BASIS)
        ]
        assert len(lifts) == (9 if k % 3 == n % 3 == 0 else 1)
        if len(lifts) == 9:
            projective.append((k, n))
            radical = [
                a for a in TORSION
                if all(Fraction(n * determinant(a, b), 9).denominator == 1 for b in TORSION)
            ]
            assert len(radical) == (9 if n == 0 else 1)
            (ordinary if len(radical) == 9 else primitive).append((k, n))

    assert projective == [(k, n) for k in (0, 3, 6) for n in (0, 3, 6)]
    assert ordinary == [(k, 0) for k in (0, 3, 6)]
    assert primitive == [(k, n) for k in (0, 3, 6) for n in (3, 6)]

    for k, m, n in product(range(-9, 10), repeat=3):
        flux = (m, n, k)
        index = -cup(flux, flux) // 2
        assert index == 3 * k**2 - m * n
        if k % 3 == n % 3 == 0:
            assert index % 3 == 0
            assert (index == 3) == (m * (n // 3) == 9 * (k // 3)**2 - 1)
            if index == 3:
                assert n % 9 != 0
            if n % 9 == 0:
                quotient_flux = (m, n // 9, k // 3)
                assert cup(flux, flux) == 9 * cup(quotient_flux, quotient_flux)

    return {
        "pairs_mod_9": len(TORSION_SLICE_RESIDUES),
        "projective": projective,
        "ordinary": ordinary,
        "primitive": primitive,
        "signed_index_triples_checked": 19**3,
    }


def compose(left, right):
    """Each column records (row, exponent of zeta_3) of its nonzero entry."""
    columns = []
    for middle_row, right_phase in right:
        row, left_phase = left[middle_row]
        columns.append((row, (left_phase + right_phase) % 3))
    return tuple(columns)


def weyl_matrix(a, b, central_phase, charge):
    return tuple(((j + b) % 3, (central_phase + charge * a * j) % 3) for j in range(3))


def group_checks(charge):
    elements = tuple(product(range(3), repeat=3))
    matrices = {element: weyl_matrix(*element, charge) for element in elements}
    identity = matrices[(0, 0, 0)]
    clock = matrices[(1, 0, 0)]
    shift = matrices[(0, 1, 0)]
    center = matrices[(0, 0, charge)]
    assert compose(compose(clock, clock), clock) == identity
    assert compose(compose(shift, shift), shift) == identity
    assert compose(clock, shift) == compose(center, compose(shift, clock))

    distinct_matrices = set(matrices.values())
    for matrix in distinct_matrices:
        assert compose(compose(matrix, matrix), matrix) == identity
    central_matrices = {
        matrix for matrix in distinct_matrices
        if compose(matrix, clock) == compose(clock, matrix)
        and compose(matrix, shift) == compose(shift, matrix)
    }
    assert len(central_matrices) == (3 if charge else 9)

    for left, right in product(elements, repeat=2):
        a, b, z = left
        other_a, other_b, other_z = right
        cocycle = charge * a * other_b
        expected = ((a + other_a) % 3, (b + other_b) % 3, (z + other_z + cocycle) % 3)
        assert compose(matrices[left], matrices[right]) == matrices[expected]
        signed_flux_phase = Fraction(3 * charge * determinant((a, b), (other_a, other_b)), 9)
        commutator_phase = Fraction(cocycle - charge * other_a * b, 3)
        assert (signed_flux_phase - commutator_phase).denominator == 1

    # A commuting matrix unit must have equal clock weights. Shift permutes those units.
    unseen = {(row, col) for row, col in product(range(3), repeat=2)
              if clock[row][1] == clock[col][1]}
    commutant_dimension = 0
    while unseen:
        row, col = next(iter(unseen))
        orbit = {((row + j) % 3, (col + j) % 3) for j in range(3)}
        assert orbit <= unseen
        unseen.difference_update(orbit)
        commutant_dimension += 1

    assert len(distinct_matrices) == (27 if charge else 9)
    assert commutant_dimension == (1 if charge else 3)
    return {
        "central_exponent_mod_3": charge,
        "group_products_checked": len(elements)**2,
        "distinct_matrices": len(distinct_matrices),
        "central_matrices": len(central_matrices),
        "commutant_dimension": commutant_dimension,
    }


def witness_checks():
    # Pull beta back by T. The longitudinal contribution is the degree of h.
    alpha = (1, 0, 0)
    sheared_beta = (3, 1, 1)
    assert (cup(alpha, alpha), cup(sheared_beta, sheared_beta), cup(alpha, sheared_beta)) == (0, 0, 1)
    flux = tuple(-longitudinal + 3 * transverse for longitudinal, transverse in zip(alpha, sheared_beta))
    assert flux == (8, 3, 3)
    assert cup(flux, flux) == -6

    # Norm sends h* of a character to its third power. On the singleton ramified
    # fiber every point divisor of degree one is the same point divisor.
    flat_choices = [a for a in TORSION if a != (0, 0)]
    assert len(flat_choices) == 8
    assert all(tuple(3 * coordinate % 3 for coordinate in a) == (0, 0) for a in flat_choices)
    spin_degree, longitudinal_degree, genus = 2, -1, 3
    degree = spin_degree + longitudinal_degree
    euler = degree + 1 - genus
    assert degree == 1 and euler == -1
    physical_kernels = [(3 * (h0 - euler), 3 * h0) for h0 in (0, 1)]
    assert physical_kernels == [(3, 0), (6, 3)]

    # Normalize areas by 2*pi and the action by 4*pi**2/e**2.
    u = v = Fraction(2)
    kappa = Fraction(1)
    s, t = -1 / u, 3 / v
    cosmological_constant = -2 / u
    ricci = (-4 / u, Fraction(0))
    stress = (s**2 - t**2) / 2
    assert ricci == (cosmological_constant + kappa * stress, cosmological_constant - kappa * stress)
    assert sum(ricci) * 2 == 4 * cosmological_constant
    assert 9 / v**2 == 1 / u**2 + 4 / (kappa * u)
    original_slice_area = u + 3 * v
    energy_integral = u * v * (s**2 + t**2)
    action = -cosmological_constant * u * v / kappa + energy_integral / 2
    assert (original_slice_area, energy_integral, action) == (8, 10, 9)
    return {
        "k_m_n": (flux[2], flux[0], flux[1]),
        "complex_chern_square": cup(flux, flux),
        "physical_index": -cup(flux, flux) // 2,
        "split_degrees": (-1, 3),
        "nonzero_three_torsion_twists_for_ramified_witness": len(flat_choices),
        "physical_kernels": {"ineffective": physical_kernels[0], "effective": physical_kernels[1]},
        "areas_over_2pi": [str(u), str(v)],
        "original_slice_area_over_2pi": str(original_slice_area),
        "field_densities": [str(s), str(t)],
        "lambda": str(cosmological_constant),
        "maxwell_integral_over_4pi_squared": str(energy_integral),
        "action_over_4pi_squared_per_e_squared": str(action),
    }


if __name__ == "__main__":
    print(json.dumps({
        "torsion_and_index": residue_checks(),
        "weyl": [group_checks(charge) for charge in range(3)],
        "witness": witness_checks(),
    }, ensure_ascii=False, indent=2))
