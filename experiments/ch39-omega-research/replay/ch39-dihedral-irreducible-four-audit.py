"""Independent character and exact matrix checks for the dihedral audit."""
from collections import Counter
import json
import platform

import sympy as sp
from sympy.polys.matrices import DomainMatrix

I = sp.I
X = sp.Matrix([[0, 1], [1, 0]])
Y = sp.Matrix([[0, -I], [I, 0]])
Z = sp.diag(1, -1)
E = sp.eye(2)
Kron = sp.kronecker_product


def character_sweep():
    """Sum root-of-unity powers by Fourier orthogonality on C_(2m)."""
    cases = Counter()
    for m in range(2, 33):
        for k in range(1, m):
            weights = Counter((a + b) % (2 * m) for a in (1, -1) for b in (k, -k))
            doublets = []
            for j in range(1, m):
                multiplicity, remainder = divmod(weights[j] + weights[-j % (2 * m)], 2)
                assert remainder == 0
                doublets.append(multiplicity)
            # Both line signs at a fixed axial weight have the same multiplicity
            # because the tensor character vanishes on every reversing element.
            line_multiplicities = []
            for j in (0, m):
                multiplicity, remainder = divmod(weights[j], 2)
                assert remainder == 0
                line_multiplicities.extend([multiplicity] * 2)

            multiplicities = line_multiplicities + doublets
            assert max(multiplicities) == 1
            constituents = tuple(sorted(
                [1] * sum(line_multiplicities) + [2] * sum(doublets)
            ))
            expected = (1, 1, 1, 1) if m == 2 else (
                (1, 1, 2) if k in (1, m - 1) else (2, 2)
            )
            assert constituents == expected, (m, k)
            cases[constituents] += 1
    return {"axial_orders": [2, 32], "total": sum(cases.values()),
            "local_ranks_counts": {str(k): v for k, v in sorted(cases.items())}}


def nullspace(equations, field):
    exact = DomainMatrix.from_Matrix(equations).convert_to(field)
    return exact.nullspace().to_Matrix()


def commutant(gates, field):
    """Solve U M = M U by exact Gaussian elimination, using row vectorization."""
    size = gates[0].rows
    unit = sp.eye(size)
    equations = sp.Matrix.vstack(*(
        Kron(gate, unit) - Kron(unit, gate.T) for gate in gates
    )).applyfunc(sp.expand)
    return [sp.Matrix(size, size, list(row)) for row in nullspace(equations, field).tolist()]


def is_zero(matrix):
    return all(sp.expand(value) == 0 for value in matrix)


def tensor_gates(pairs):
    return [Kron(a, b) for a, b in pairs]


def center_dimension(basis, field):
    size = basis[0].rows
    columns = [
        sp.Matrix.vstack(*((a * b - b * a).reshape(size ** 2, 1) for b in basis))
        for a in basis
    ]
    return nullspace(sp.Matrix.hstack(*columns).applyfunc(sp.expand), field).rows


def verify_case(pairs, field, expected_bc, projectors, expected_ranks, expected_corners):
    assert len(projectors) == len(expected_ranks) == len(expected_corners)
    assert all(is_zero(a.H * a - sp.eye(a.rows)) and
               is_zero(b.H * b - sp.eye(b.rows)) for a, b in pairs)
    b_dimension = len(commutant([b for _, b in pairs], field))
    assert b_dimension == expected_bc
    joint_gates = tensor_gates(pairs)
    basis = commutant(joint_gates, field)
    assert len(basis) == sum(expected_corners)
    assert center_dimension(basis, field) == len(projectors)
    size = basis[0].rows
    assert is_zero(sum(projectors, sp.zeros(size)) - sp.eye(size))
    for index, (p, rank, corner) in enumerate(zip(projectors, expected_ranks, expected_corners)):
        assert is_zero(p.H - p) and is_zero(p * p - p)
        assert sp.expand(p.trace()) == rank
        assert all(is_zero(p * q) for q in projectors[:index])
        assert all(is_zero(p * gate - gate * p) for gate in joint_gates)
        assert all(is_zero(p * a - a * p) for a in basis)
        vectors = [(p * a * p).reshape(size ** 2, 1) for a in basis]
        corner_matrix = sp.Matrix.hstack(*vectors).applyfunc(sp.expand)
        assert DomainMatrix.from_Matrix(corner_matrix).convert_to(field).rank() == corner
    return {"four_cell_fixed_dimension": b_dimension, "tensor_fixed_dimension": len(basis),
            "central_support_ranks": expected_ranks, "corner_dimensions": expected_corners}


def split(unit, involution):
    return [(unit + involution) / 2, (unit - involution) / 2]


def axial_projectors(split_even, split_odd):
    identity = sp.eye(8)
    parity = Kron(Z, E, Z)
    reversal = Kron(X, E, X)
    even, odd = split(identity, parity)
    return (([even * p for p in split(identity, reversal)] if split_even else [even])
            + ([odd * p for p in split(identity, reversal)] if split_odd else [odd]))


def axial_root(n):
    return {2: I, 3: (1 + I * sp.sqrt(3)) / 2, 4: (1 + I) / sp.sqrt(2)}[n]


def axial_lift(n, k=1):
    value = sp.expand(axial_root(n) ** k)
    return sp.diag(value, sp.conjugate(value))


def sharp_examples():
    b_id = sp.eye(4)
    q_field = sp.QQ
    results = {}
    results["scalar_noncyclic"] = verify_case(
        [(Z, b_id), (X, b_id), (E, Kron(X, E)), (E, Kron(Z, E)),
         (E, Kron(E, X)), (E, Kron(E, Z))],
        q_field, 1, [sp.eye(8)], [8], [1])
    results["scalar_cyclic"] = verify_case(
        [(Z, b_id), (X, Kron(X, E)), (E, Kron(Z, E)),
         (E, Kron(E, X)), (E, Kron(E, Z))],
        q_field, 1, split(sp.eye(8), Kron(Z, Z, E)), [4, 4], [1, 1])
    results["regular_D2"] = verify_case(
        [(Z, Kron(X, E)), (X, Kron(E, X)), (E, Kron(Z, E)), (E, Kron(E, Z))],
        q_field, 1, [sp.eye(8)], [8], [4])

    for n, k, name, splitting, ranks in (
        (2, 1, "D2_dimension_four", (True, True), [2, 2, 2, 2]),
        (3, 1, "D3_dimension_three", (False, True), [4, 2, 2]),
        (4, 2, "D4_nonfaithful_even_multiplier", (False, False), [4, 4]),
    ):
        pairs = [(axial_lift(n), Kron(E, axial_lift(n, k))), (X, Kron(E, X)),
                 (E, Kron(X, E)), (E, Kron(Z, E))]
        results[name] = verify_case(
            pairs, sp.QQ.algebraic_field(I, sp.sqrt(3 if n == 3 else 2)), 1,
            axial_projectors(*splitting), ranks, [1] * len(ranks))

    b_rotation = sp.BlockMatrix([[sp.zeros(2), Z], [E, sp.zeros(2)]]).as_explicit()
    pairs = [(axial_lift(4), b_rotation), (X, sp.diag(X, Z * X)), (E, Kron(Z, E))]
    joint_rotation = Kron(*pairs[0])
    label_zero = Kron(E, sp.diag(1, 0), E)
    local = [label_zero * p for p in axial_projectors(True, True)]
    transported = [p + joint_rotation * p * joint_rotation.H for p in local]
    results["D4_index_two_dimension_four"] = verify_case(
        pairs, sp.QQ.algebraic_field(I, sp.sqrt(2)), 1, transported, [2, 2, 2, 2], [1] * 4)
    return results


def balanced_two_gate():
    unitary = (-E + I * (X + Y + Z)) / 2
    assert is_zero(unitary ** 3 - E)
    assert unitary.det() == 1 and X.det() == -1
    assert all(any(is_zero(unitary * p * unitary.H - sign * q)
                   for sign in (1, -1) for q in (X, Y, Z)) for p in (X, Y, Z))
    assert not is_zero(unitary * X * unitary * X - X * unitary * X * unitary)
    pairs = [(Z, sp.diag(unitary, E)), (X, sp.diag(X, E))]
    return verify_case(
        pairs, sp.QQ.algebraic_field(I), 5,
        [Kron(E, sp.diag(1, 1, 0, 0)), Kron(E, sp.diag(0, 0, 1, 1))],
        [4, 4], [1, 4])


def main():
    print(json.dumps({
        "python": platform.python_version(), "sympy": sp.__version__,
        "characters": character_sweep(), "irreducible_witnesses": sharp_examples(),
        "reducible_counterexample": balanced_two_gate(),
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
