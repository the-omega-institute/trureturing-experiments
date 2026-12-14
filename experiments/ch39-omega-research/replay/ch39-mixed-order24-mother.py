"""Replay the finite mixed order-24 mother model from R5345 and R5355."""

import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys
from types import ModuleType

from sympy import I, Matrix, QQ, Rational, diag, expand, eye, kronecker_product
from sympy import symbols, trace, zeros
from sympy.polys.matrices import DomainMatrix


TOOLS_COMMIT = "7d2e7c1aafd31ef435ab4659e364d598f7115eca"
TOOLS_SHA256 = "25ea2d28f47edb54951f9bd44ac53266df9d0b311098ed5c093e9a7a4b7ba54b"
TOOLS_NAME = "ch39-nondiagonal-order24.py"
PERIOD = 24


def load_matrix_tools(path):
    source = sys.stdin.buffer.read() if path == "-" else Path(path).read_bytes()
    if sha256(source).hexdigest() != TOOLS_SHA256:
        raise SystemExit(f"Expected the #3796 matrix tools at commit {TOOLS_COMMIT}")
    module = ModuleType("order24_matrix_tools")
    exec(compile(source, TOOLS_NAME, "exec"), module.__dict__)
    return module


def powers(matrix, count, tools):
    values = [tools.diagonal(*([0] * len(matrix)))]
    for _ in range(1, count):
        values.append(tools.multiply(values[-1], matrix))
    return values


def gate_experiment(tools, field, roots):
    diagonal, multiply, tensor = tools.diagonal, tools.multiply, tools.tensor
    projective, restrict = tools.projective, tools.restrict
    identity_a = diagonal(0, 0)
    identity_b = diagonal(0, 0, 0, 0)
    identity = tensor(identity_a, identity_b)
    minus_identity = diagonal(*([12] * 8))

    # Product basis A × (F+, F−, E+, E−).
    a_gates = (identity_a, diagonal(3, 21), ((1, 0), (0, 0)))
    b_gates = (
        diagonal(8, 16, 0, 0),
        ((1, 0), (0, 12), (2, 0), (3, 0)),
        diagonal(0, 12, 0, 12),
    )
    base = tuple(tensor(a, b) for a, b in zip(a_gates, b_gates))
    untwist = diagonal(0, 0, 0, 0, 0, 0, 0, 12)
    assert multiply(untwist, untwist) == identity

    # The projective normal forms are k^a r^b s^c. The ordinary forms
    # use the same ranges and an independent sign, supplied by r^4.
    exponents = tuple(product(range(3), range(4), range(2)))
    b_k, b_r, b_s = b_gates
    b_k_powers = powers(b_k, 3, tools)
    b_r_powers = powers(b_r, 4, tools)
    b_s_powers = powers(b_s, 2, tools)
    b_forms = [
        multiply(multiply(b_k_powers[a], b_r_powers[b]), b_s_powers[c])
        for a, b, c in exponents
    ]
    lift_receipts = {}
    projective_labeling = None
    for u, v in product(range(2), repeat=2):
        a_k, a_r, a_s = a_gates
        a_r = multiply(diagonal(6 * u, 6 * u), a_r)
        a_s = multiply(diagonal(6 * v, 6 * v), a_s)
        k, r, s = gates = tuple(tensor(a, b) for a, b in zip((a_k, a_r, a_s), b_gates))
        a_r_powers = powers(a_r, 4, tools)
        a_s_powers = powers(a_s, 2, tools)
        a_forms = [
            multiply(a_r_powers[b], a_s_powers[c]) for _, b, c in exponents
        ]

        k_square = multiply(k, k)
        r_powers = powers(r, 9, tools)
        assert multiply(k_square, k) == identity
        assert projective(k) != identity
        assert r_powers[4] == minus_identity and r_powers[8] == identity
        assert multiply(s, s) == (minus_identity if v else identity)
        assert multiply(r, k) == multiply(k_square, r)
        assert multiply(s, k) == multiply(k, s)
        inverse_r = multiply(minus_identity, r_powers[7]) if u else r_powers[7]
        assert multiply(s, r) == multiply(inverse_r, s)

        forms = [tensor(a, b) for a, b in zip(a_forms, b_forms)]
        ordinary = set(forms) | {multiply(minus_identity, gate) for gate in forms}
        labels = [projective(gate) for gate in forms]
        if projective_labeling is None:
            projective_labeling = labels
        assert labels == projective_labeling and len(set(labels)) == 24
        assert len(ordinary) == 48
        assert {gate for gate in ordinary if projective(gate) == identity} == {
            identity, minus_identity,
        }
        assert len({projective(a) for a in a_forms}) == 8
        assert len({projective(b) for b in b_forms}) == 24
        assert [word for word, a in zip(exponents, a_forms) if projective(a) == identity_a] == [
            (0, 0, 0), (1, 0, 0), (2, 0, 0),
        ]
        assert [word for word, b in zip(exponents, b_forms) if projective(b) == identity_b] == [
            (0, 0, 0),
        ]
        for gate, a, b in zip(gates, (a_k, a_r, a_s), b_gates):
            localized_b = (*restrict(b, (0, 1)), (2, 0), (3, 0))
            assert multiply(multiply(untwist, gate), untwist) == tensor(a, localized_b)

        r_trace = sum((roots[p] for col, (row, p) in enumerate(r) if row == col), field.zero)
        assert r_trace == roots[6 * u] * 2 * (roots[3] + roots[21])
        trace_square = 8 * (-1)**u
        assert r_trace**2 == trace_square * field.one
        lift_receipts[f"{u}{v}"] = {
            "ordinary_order": len(ordinary),
            "projective_order": len(set(labels)),
            "scalar_exponents_mod_24": [0, 12],
            "projective_coordinate_orders": [8, 24],
            "projective_coordinate_kernel_orders": [3, 1],
            "localized_generator_equalities": len(gates),
            "rotation_trace_squared": trace_square,
        }

    k_trace = sum(
        (roots[p] for col, (row, p) in enumerate(base[0]) if row == col), field.zero
    )
    assert k_trace == 2 * field.one
    return base, untwist, lift_receipts, int(field.to_sympy(k_trace)**2)


def commutant_certificate(gates, field, roots):
    """Stack the matrices of X ↦ g X g⁻¹ − X in row-major matrix units."""
    size = len(gates[0])
    width = size**2
    entries = {}
    for g, gate in enumerate(gates):
        for i, (row_i, phase_i) in enumerate(gate):
            for j, (row_j, phase_j) in enumerate(gate):
                column = size * i + j
                target = g * width + size * row_i + row_j
                source = g * width + column
                entries[target, column] = roots[(phase_i - phase_j) % PERIOD]
                entries[source, column] = entries.get((source, column), field.zero) - field.one

    shape = (len(gates) * width, width)
    action = DomainMatrix.from_dok(entries, shape, field)
    _, columns = action.rref()
    _, rows = action.extract(range(shape[0]), columns).transpose().rref()
    determinant = action.extract(rows, columns).det()
    assert determinant != field.zero
    return {
        "shape": list(shape),
        "rank": len(columns),
        "commutant_dimension": width - len(columns),
        "minor": {
            "rows_zero_based": list(rows),
            "columns_zero_based": list(columns),
            "determinant_coefficients_descending_in_zeta": [
                str(coefficient) for coefficient in determinant.to_list()
            ],
        },
    }


def mother_experiment(untwist):
    t = zeros(8)
    for column, (row, phase) in enumerate(untwist):
        assert phase in (0, 12)
        t[row, column] = (-1)**(phase // 12)

    basis = (eye(2), diag(I, -I), Matrix([[0, 1], [-1, 0]]), Matrix([[0, I], [I, 0]]))
    table = ((1, 2, 3, 4), (2, -1, 4, -3), (3, -4, -1, 2), (4, 3, -2, -1))
    for j, l in product(range(4), repeat=2):
        index = table[j][l]
        assert basis[j] * basis[l] == (1 if index > 0 else -1) * basis[abs(index) - 1]

    f_direction = t * kronecker_product(eye(2), diag(eye(2), zeros(2))) * t
    e_directions = tuple(
        t * kronecker_product(eye(2), diag(zeros(2), q)) * t for q in basis
    )
    directions = (f_direction, *e_directions)
    def h(left, right):
        return expand(trace(left.H * right) / 8)

    direction_gram = Matrix([[h(a, b) for b in directions] for a in directions])
    assert direction_gram == eye(5) / 2
    assert f_direction + e_directions[0] == eye(8)

    # Both the signed-axis span and the continuous pairing use this basis.
    axis_points = [(f_direction + d, f_direction - d) for d in e_directions]
    for (positive, negative), direction in zip(axis_points, e_directions):
        assert (positive + negative) / 2 == f_direction
        assert (positive - negative) / 2 == direction
    points = (*axis_points[0], *(positive for positive, _ in axis_points[1:]))
    gram = Matrix([[h(a, b) for b in points] for a in points])
    assert gram.det() == Rational(1, 8)

    x = symbols("x0:4", real=True)
    y = symbols("y0:4", real=True)
    beta = symbols("beta0:4")
    alpha = symbols("alpha")
    point = f_direction + sum((c * d for c, d in zip(x, e_directions)), zeros(8))
    other = f_direction + sum((c * d for c, d in zip(y, e_directions)), zeros(8))
    candidate = alpha * f_direction + sum((c * d for c, d in zip(beta, e_directions)), zeros(8))
    old_pair = (1 + Matrix(x).dot(Matrix(y))) / 2
    mixed_pair = (alpha + Matrix(x).dot(Matrix(beta))) / 2
    candidate_norm = sum(c * c.conjugate() for c in (alpha, *beta)) / 2
    assert h(point, other) == expand(old_pair)
    assert h(point, candidate) == expand(mixed_pair)
    assert h(candidate, candidate) == expand(candidate_norm)
    norm_x_squared = sum(c**2 for c in x)
    assert (point.H * point).applyfunc(expand) == f_direction + norm_x_squared * e_directions[0]

    quaternion = sum((c * q for c, q in zip(x, basis)), zeros(2))
    expected = kronecker_product(eye(2), diag(eye(2), quaternion))
    assert t * point * t == expected
    diagonal_b = diag(1, 1, quaternion[0, 0], quaternion[1, 1])
    off_diagonal_b = diag(zeros(2), quaternion) - diag(0, 0, quaternion[0, 0], quaternion[1, 1])
    z_a = diag(1, -1)
    assert point == kronecker_product(eye(2), diagonal_b) + kronecker_product(z_a, off_diagonal_b)
    realigned = Matrix(4, 16, lambda a, b: point[4 * (a // 2) + b // 4, 4 * (a % 2) + b % 4])
    schmidt_minor = realigned.extract([0, 3], [0, 11]).det()
    assert schmidt_minor == -2*x[2] - 2*I*x[3]

    # Encode the five 8×8 directions in the cyclotomic basis for the
    # independent nullspace check. All their coefficients are Gaussian integers.
    return directions, {
        "quaternion_basis_products": 16,
        "axis_points": 2 * len(axis_points),
        "direction_gram_is_half_identity": True,
        "five_point_gram": [[str(value) for value in row] for row in gram.tolist()],
        "five_point_gram_determinant": str(gram.det()),
        "feature_rank": len(directions),
        "symbolic_old_pair": str(old_pair),
        "symbolic_candidate_pair": str(mixed_pair),
        "symbolic_candidate_squared_norm": str(candidate_norm),
        "operator_schmidt_minor": str(schmidt_minor),
        "private_factor_dimension": 2,
    }


def replay(tools):
    field = QQ.cyclotomic_field(PERIOD, alias="zeta")
    zeta = field.unit
    roots = [zeta**exponent for exponent in range(PERIOD)]
    assert zeta**24 == field.one and zeta**8 - zeta**4 + field.one == field.zero
    gates, untwist, lifts, k_conjugation_trace = gate_experiment(tools, field, roots)
    directions, mother = mother_experiment(untwist)
    certificate = commutant_certificate(gates, field, roots)
    assert certificate["commutant_dimension"] == len(directions) == 5

    exact_gates = [
        DomainMatrix.from_dok({
            (row, column): roots[phase] for column, (row, phase) in enumerate(gate)
        }, (8, 8), field)
        for gate in gates
    ]
    for direction in directions:
        # Each column coefficient is a Gaussian integer and i = zeta^6.
        exact_direction = DomainMatrix.from_dok({
            (i, j): field.convert(int(real)) + roots[6] * field.convert(int(imaginary))
            for i, j in product(range(8), repeat=2)
            for real, imaginary in [direction[i, j].as_real_imag()]
        }, (8, 8), field)
        for exact_gate in exact_gates:
            assert (exact_gate * exact_direction - exact_direction * exact_gate).is_zero_matrix

    f_indices = (0, 1, 4, 5)
    e_indices = (2, 3, 6, 7)
    plus_indices = (2, 6)
    sector_dimensions = [
        commutant_certificate(
            [tools.restrict(gate, indices) for gate in gates], field, roots
        )["commutant_dimension"]
        for indices in (f_indices, e_indices, plus_indices)
    ]
    assert sector_dimensions == [1, 4, 1]
    layer_cube_traces = sorted((4 - 3 * conjugate_pairs)**3 for conjugate_pairs in range(3))
    assert k_conjugation_trace not in layer_cube_traces
    return {
        "matrix_tools": {"commit": TOOLS_COMMIT, "sha256": TOOLS_SHA256},
        "cyclotomic_field": "Q[zeta]/(zeta^8 - zeta^4 + 1)",
        "lifts": lifts,
        "commutant": certificate,
        "sector_commutant_dimensions": dict(zip(("A_tensor_F", "A_tensor_E", "A_tensor_E_plus"), sector_dimensions)),
        "mother": mother,
        "three_two_level_obstruction": {
            "k_projective_order": 3,
            "r_inverts_k": True,
            "required_product_rotation_trace": "0",
            "actual_rotation_trace": "i^u * 2 * sqrt(2)",
        },
        "book_input_3_scope": {
            "k_real_conjugation_trace": k_conjugation_trace,
            "identical_real_layer_cube_trace_values": layer_cube_traces,
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--matrix-tools", default=str(Path(__file__).with_name(TOOLS_NAME)),
        help="Path to the pinned #3796 replay, or - to read it on stdin",
    )
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled")
    print(json.dumps(replay(load_matrix_tools(args.matrix_tools)), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
