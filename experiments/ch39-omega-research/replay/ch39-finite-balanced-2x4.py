#!/usr/bin/env python3
"""Replay the finite balanced 2x4 fixtures with Python's standard library."""

from collections import Counter
import json
from pathlib import Path
import runpy
import subprocess
import sys


SOURCE_DIR = Path(__file__).resolve().parent
ORBIT_SOURCE = "ch39-dihedral-irreducible-four.py"


def replay_json(filename):
    output = subprocess.check_output(
        [sys.executable, "-EBS", filename], cwd=SOURCE_DIR, stdin=subprocess.DEVNULL
    )
    return json.loads(output)


def platonic_cases():
    rows = replay_json("ch39-platonic-reducible-four.py")
    expected_counts = {"A4": 19, "S4": 19, "A5": 21}
    expected_balanced = {
        ("A4", "211 independent doublet with equal lines"),
        ("S4", "211 independent doublet with equal lines"),
        ("A5", "211 independent doublet with equal lines"),
        ("A5", "211 opposite-angle icosahedral doublet with equal lines"),
        ("S4", "31 matched triplet"),
        ("A5", "31 matched triplet"),
    }
    assert Counter(row["qubit"] for row in rows) == expected_counts
    assert len({(row["qubit"], row["witness"]) for row in rows}) == len(rows)
    balanced = {
        (row["qubit"], row["witness"])
        for row in rows
        if row["matrix_size_and_support_rank"] == [[1, 4], [2, 4]]
    }
    assert balanced == expected_balanced, balanced
    return {"fixtures_by_projection": expected_counts, "balanced": sorted(balanced)}


def identity(size):
    return tuple((index, 0) for index in range(size))


def cell_doublet(gate):
    return gate + ((2, 0), (3, 0))


def joint_fixed(pairs, orbit, modulus):
    joint_gates = [orbit["tensor"](qubit, cell, modulus) for qubit, cell in pairs]
    return orbit["fixed_matrix_units"](joint_gates, 8, modulus)


def paired_quaternion_control(orbit):
    modulus = 8
    qubit = (((1, 2), (0, 2)), ((0, 2), (1, 6)))
    cell = tuple(map(cell_doublet, qubit))
    independent = [(gate, identity(4)) for gate in qubit]
    independent += [(identity(2), gate) for gate in cell]
    correlated = list(zip(qubit, cell))
    for factor in (0, 1):
        marginal = {pair[factor] for pair in independent} - {identity(2 + 2 * factor)}
        assert marginal == {pair[factor] for pair in correlated}

    basis = joint_fixed(independent, orbit, modulus)
    doublet = {0, 1, 4, 5}
    first_line = {2, 6}
    second_line = {3, 7}
    slots = (doublet, first_line, second_line)
    # Each diagonal entry is a self-Hom dimension. The two surviving
    # off-diagonal intertwiners identify the line twists as equivalent.
    hom_dimensions = [
        [
            sum(all(i in target and j in source for i, j in item) for item in basis)
            for source in slots
        ]
        for target in slots
    ]
    assert hom_dimensions == [[1, 0, 0], [0, 1, 1], [0, 1, 1]]
    assert len(basis) == 5
    correlated_dimension = len(joint_fixed(correlated, orbit, modulus))
    assert correlated_dimension == 8
    return {
        "independent_commutant_dimension": len(basis),
        "independent_matrix_size_and_support_rank": [[1, 4], [2, 4]],
        "correlated_commutant_dimension": correlated_dimension,
        "same_projective_marginals": True,
    }


def unmatched_dihedral_control(orbit):
    modulus = 20
    rotate = orbit["doublet"](2, 0, modulus)
    other_rotate = orbit["doublet"](4, 0, modulus)
    reverse = orbit["doublet"](0, 1, modulus)

    def eigenvalue_ratio_exponents(gate):
        gap = gate[0][1] - gate[1][1]
        return {gap % modulus, -gap % modulus}

    assert eigenvalue_ratio_exponents(rotate).isdisjoint(eigenvalue_ratio_exponents(other_rotate))
    block = [orbit["tensor"](rotate, other_rotate, modulus),
             orbit["tensor"](reverse, reverse, modulus)]
    dimension = len(orbit["fixed_matrix_units"](block, 4, modulus))
    assert dimension == 2
    pairs = [(rotate, cell_doublet(other_rotate)), (reverse, cell_doublet(reverse))]
    full_dimension = len(joint_fixed(pairs, orbit, modulus))
    assert full_dimension == 10
    return {
        "projection": "D5",
        "projective_doublets_match": False,
        "doublet_tensor_commutant_dimension": dimension,
        "full_commutant_dimension": full_dimension,
    }


def cyclic_controls(orbit):
    modulus = 8
    clock = tuple((index, 2 * index) for index in range(4))
    cycle = tuple(((index + 1) % 4, 0) for index in range(4))
    irreducible = (clock, cycle)
    split = (cell_doublet(((1, 2), (0, 2))), cell_doublet(((0, 2), (1, 6))))
    fixed = orbit["fixed_matrix_units"]
    assert len(fixed(irreducible, 4, modulus)) == 1
    assert len(fixed(split, 4, modulus)) == 5
    outcomes = {}
    for projection, qubit in (("trivial", identity(2)), ("C2", ((0, 2), (1, 6)))):
        dimensions = {}
        for partition, cell in (("4", irreducible), ("2+1+1", split)):
            pairs = [(qubit, identity(4))] + [(identity(2), gate) for gate in cell]
            dimensions[partition] = len(joint_fixed(pairs, orbit, modulus))
        outcomes[projection] = dimensions
    assert outcomes == {"trivial": {"4": 4, "2+1+1": 20}, "C2": {"4": 2, "2+1+1": 10}}
    return outcomes


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    dihedral = replay_json("ch39-dihedral-balanced-reducible.py")
    assert dihedral == {
        "dihedral_n": [2, 32],
        "balanced_equal_lines": 31,
        "balanced_distinct_lines": 33,
        "three_scalar_blocks": 30,
    }
    orbit = runpy.run_path(str(SOURCE_DIR / ORBIT_SOURCE))
    print(json.dumps({
        "dihedral": dihedral,
        "platonic": platonic_cases(),
        "same_marginals_control": paired_quaternion_control(orbit),
        "unmatched_dihedral_control": unmatched_dihedral_control(orbit),
        "cyclic_controls": cyclic_controls(orbit),
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
