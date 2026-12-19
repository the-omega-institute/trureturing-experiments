#!/usr/bin/env python3
"""Exact monomial commutants for all dihedral stabilizer parameters through D_32."""

from collections import Counter
from itertools import product
import json


IDENTITY = (0, 0)
ROTATION = (1, 0)
REVERSAL = (0, 1)

# A monomial matrix is a tuple of (target index, root exponent) columns.
# A rotation group element is (axial exponent, reversal bit).


def multiply_group(left, right, n):
    axial, reversal = left
    other_axial, other_reversal = right
    return (axial + (-1) ** reversal * other_axial) % n, reversal ^ other_reversal


def multiply_matrix(left, right, modulus):
    return tuple(
        (left[middle][0], (phase + left[middle][1]) % modulus)
        for middle, phase in right
    )


def projective_key(matrix, modulus):
    origin = matrix[0][1]
    return tuple((target, (phase - origin) % modulus) for target, phase in matrix)


def tensor(left, right, modulus):
    return tuple(
        (i * len(right) + j, (p + q) % modulus)
        for (i, p), (j, q) in product(left, right)
    )


def doublet(axial_phase, reversal, modulus):
    return tuple(
        (source ^ reversal, ((-1) ** (source ^ reversal) * axial_phase) % modulus)
        for source in range(2)
    )


def subgroups(n):
    """Yield (rotation step, first reflection), including every cyclic subgroup."""
    for step in range(1, n + 1):
        if n % step == 0:
            yield step, None
            for reflection in range(step):
                yield step, reflection


def subgroup_elements(n, step, reflection):
    axial = range(0, n, step)
    elements = [(a, 0) for a in axial]
    if reflection is not None:
        elements.extend((a + reflection, 1) for a in axial)
    return elements


def coset_sections(n, group, subgroup):
    representatives = []
    sections = {}
    for g in group:
        if g in sections:
            continue
        index = len(representatives)
        representatives.append(g)
        for h in subgroup:
            element = multiply_group(g, h, n)
            assert element not in sections
            sections[element] = index, h
    assert len(sections) == len(group)
    return representatives, sections


def kernel_generators(n, block_count, degree, multiplicity):
    for block in range(block_count):
        for kind, bit in [("sign", 0)] + [
            (kind, bit)
            for bit in range(multiplicity.bit_length() - 1)
            for kind in ("flip", "phase")
        ]:
            columns = []
            for current, copy, local in product(
                range(block_count), range(multiplicity), range(degree)
            ):
                target = copy
                phase = 0
                if current == block:
                    if kind == "flip":
                        target ^= 1 << bit
                    elif kind == "sign" or copy & (1 << bit):
                        phase = n
                columns.append(((current * multiplicity + target) * degree + local, phase))
            yield tuple(columns)


def four_cell_section(n, group, step, reflection, subgroup, degree, exponent):
    representatives, sections = coset_sections(n, group, subgroup)
    block_count = len(representatives)
    multiplicity = 4 // (block_count * degree)
    lifts = {}
    for g in group:
        columns = []
        for representative in representatives:
            target, (axial, reversal) = sections[multiply_group(g, representative, n)]
            local_lift = ((0, 0),)
            if degree == 2:
                axial -= reflection if reversal else 0
                assert axial % step == 0
                local_lift = doublet(exponent * axial, reversal, 2 * n)
            for copy, (local_target, phase) in product(range(multiplicity), local_lift):
                columns.append(((target * multiplicity + copy) * degree + local_target, phase))
        lifts[g] = tuple(columns)
    return block_count, multiplicity, lifts


def fixed_matrix_units(gates, size, modulus):
    """Return the coefficient phases for each surviving orbit of matrix units."""
    remaining = set(product(range(size), repeat=2))
    basis = []
    while remaining:
        initial = min(remaining)
        phases = {initial: 0}
        queue = [initial]
        consistent = True
        for row, col in queue:
            for gate in gates:
                new_row, row_phase = gate[row]
                new_col, col_phase = gate[col]
                image = new_row, new_col
                exponent = (phases[row, col] + row_phase - col_phase) % modulus
                if image not in phases:
                    phases[image] = exponent
                    queue.append(image)
                elif phases[image] != exponent:
                    consistent = False
        remaining.difference_update(phases)
        if consistent:
            basis.append(phases)
    return basis


def central_supports(basis, modulus):
    """Read the algebra and its central ranks from the full joint fixed basis."""
    coordinates = [
        {row for row, _ in component}
        for component in basis
        if all(row == col for row, col in component)
    ]
    ranks = []
    internal_dimension = 0
    for coordinate_orbit in coordinates:
        internal = [
            component for component in basis
            if all(row in coordinate_orbit and col in coordinate_orbit for row, col in component)
        ]
        internal_dimension += len(internal)
        size = len(coordinate_orbit)
        if len(internal) == 1:
            ranks.append(size)
            continue
        assert len(internal) == 2
        off_diagonal, = [orbit for orbit in internal if all(i != j for i, j in orbit)]
        assert len(off_diagonal) == size
        assert {row for row, _ in off_diagonal} == coordinate_orbit
        assert {col for _, col in off_diagonal} == coordinate_orbit
        # This invariant matrix is traceless and squares to a nonzero scalar.
        # Its two opposite eigenvalues have equal multiplicity.
        squares = {
            (phase + off_diagonal[col, row]) % modulus
            for (row, col), phase in off_diagonal.items()
        }
        assert size % 2 == 0 and len(squares) == 1
        ranks.extend([size // 2] * 2)

    if internal_dimension == len(basis):
        return "C^" + str(len(ranks)), tuple(sorted(ranks))

    # Both coordinate orbits are irreducible. A surviving cross intertwiner
    # makes them equivalent and yields a single degree-two central block.
    assert len(coordinates) == internal_dimension == 2 and len(basis) == 4
    assert ranks[0] == ranks[1]
    return "M2(C)", (sum(ranks),)


def expected_case(degree, subgroup, reflections, m, exponent):
    if degree == 1:
        if len(subgroup) == 1:
            return "trivial_stabilizer", "M2(C)", (8,)
        if reflections and m > 1:
            return "scalar_noncyclic", "C^1", (8,)
        return "scalar_cyclic", "C^2", (4, 4)
    if m == 2:
        return "both_axial_planes_split", "C^4", (2, 2, 2, 2)
    if exponent in (1, m - 1):
        return "one_axial_plane_splits", "C^3", (2, 2, 4)
    return "neither_axial_plane_splits", "C^2", (4, 4)


def check_order(n, counts, witnesses):
    modulus = 2 * n
    group = list(product(range(n), range(2)))
    generators = ROTATION, REVERSAL
    qubit = {g: doublet(*g, modulus) for g in group}
    assert len({projective_key(matrix, modulus) for matrix in qubit.values()}) == 2 * n
    for g, h in product(group, generators):
        gh = multiply_group(g, h, n)
        assert projective_key(multiply_matrix(qubit[g], qubit[h], modulus), modulus) == (
            projective_key(qubit[gh], modulus)
        )

    largest_dimension = 0
    for step, reflection in subgroups(n):
        subgroup = subgroup_elements(n, step, reflection)
        e = len(group) // len(subgroup)
        m = n // step
        if e not in (1, 2, 4):
            continue
        parameters = [(1, 0)]
        if e in (1, 2) and reflection is not None and m >= 2:
            parameters.extend((2, k) for k in range(1, m))
        for degree, exponent in parameters:
            blocks, multiplicity, four_cell = four_cell_section(
                n, group, step, reflection, subgroup, degree, exponent
            )
            assert blocks == e and blocks * degree * multiplicity == 4
            width = degree * multiplicity
            for g, h in product(group, generators):
                gh = multiply_group(g, h, n)
                combined = multiply_matrix(four_cell[g], four_cell[h], modulus)
                for block in range(e):
                    signs = set()
                    for (i, p), (j, q) in zip(
                        combined[block * width:(block + 1) * width],
                        four_cell[gh][block * width:(block + 1) * width],
                    ):
                        assert i == j
                        signs.add((p - q) % modulus)
                    assert signs in ({0}, {n})

            kernel = tuple(kernel_generators(n, e, degree, multiplicity))
            four_cell_gates = kernel + tuple(four_cell[g] for g in generators)
            tensor_gates = tuple(tensor(qubit[IDENTITY], gate, modulus) for gate in kernel)
            tensor_gates += tuple(tensor(qubit[g], four_cell[g], modulus) for g in generators)
            assert len(fixed_matrix_units(kernel, 4, modulus)) == e * degree ** 2
            assert len(fixed_matrix_units(four_cell_gates, 4, modulus)) == 1
            basis = fixed_matrix_units(tensor_gates, 8, modulus)
            algebra, ranks = central_supports(basis, modulus)
            case, expected_algebra, expected_ranks = expected_case(
                degree, subgroup, reflection is not None, m, exponent
            )
            assert (algebra, ranks) == (expected_algebra, expected_ranks), (
                n, step, reflection, degree, exponent, algebra, ranks
            )
            assert sum(ranks) == 8
            largest_dimension = max(largest_dimension, len(basis))
            counts[case] += 1
            witnesses.setdefault(case, {
                "axial_exponent": exponent if degree == 2 else None,
                "central_support_ranks": ranks,
                "commutant": algebra,
                "four_cell_fixed_dimension": 1,
                "kernel_fixed_dimension": e * degree ** 2,
                "matrix_degree": degree,
                "n": n,
                "reflection_offset": reflection,
                "rotation_step": step,
                "stabilizer_index": e,
                "tensor_fixed_dimension": len(basis),
            })
    assert largest_dimension == (4 if n in (2, 4) else 3)
    return largest_dimension


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    counts = Counter()
    witnesses = {}
    maxima = {n: check_order(n, counts, witnesses) for n in range(2, 33)}
    assert len(witnesses) == 6
    print(json.dumps({
        "checks_by_case": counts,
        "orders_n": [2, 32],
        "sharp_dimensions_by_n": maxima,
        "total_parameter_checks": sum(counts.values()),
        "witnesses": witnesses,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
