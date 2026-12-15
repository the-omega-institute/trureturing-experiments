#!/usr/bin/env python3
"""Check finite dihedral witnesses and line-twist controls exactly."""

from collections import Counter
import json
from pathlib import Path
import runpy
import sys


def witnesses(n, orbit):
    modulus = 4 * n
    qubit_identity = ((0, 0), (1, 0))
    cell_identity = ((0, 0), (1, 0), (2, 0), (3, 0))
    rotate = ((0, 2), (1, modulus - 2))
    reverse = ((1, 0), (0, 0))
    private_z = ((0, n), (1, 3 * n), (2, 0), (3, 0))
    private_x = ((1, n), (0, n), (2, 0), (3, 0))
    outcomes = Counter()
    axial_signs = (0, 1) if n % 2 == 0 else (0,)
    for axial_sign in axial_signs:
        for reversing_sign in (0, 1):
            cell_rotate = cell_identity[:3] + ((3, 2 * n * axial_sign),)
            cell_reverse = cell_identity[:3] + ((3, 2 * n * reversing_sign),)
            pairs = [
                (rotate, cell_rotate),
                (reverse, cell_reverse),
                (qubit_identity, private_z),
                (qubit_identity, private_x),
            ]
            qubit_gates = [left for left, _ in pairs]
            cell_gates = [right for _, right in pairs]
            joint_gates = [orbit["tensor"](left, right, modulus) for left, right in pairs]
            fixed = orbit["fixed_matrix_units"]
            assert len(fixed(qubit_gates, 2, modulus)) == 1
            allowed = n == 2 or axial_sign == 0
            expected_dimension = 5 if allowed else 3
            assert len(fixed(cell_gates, 4, modulus)) == (5 if not any((axial_sign, reversing_sign)) else 3)
            basis = fixed(joint_gates, 8, modulus)
            assert len(basis) == expected_dimension
            doublet_slots = {0, 1, 4, 5}
            line_slots = {2, 3, 6, 7}
            doublet_corner = [element for element in basis
                              if all(i in doublet_slots and j in doublet_slots for i, j in element)]
            line_corner = [element for element in basis
                           if all(i in line_slots and j in line_slots for i, j in element)]
            assert len(doublet_corner) == 1
            assert len(line_corner) == expected_dimension - 1
            assert len(doublet_corner) + len(line_corner) == len(basis)
            if allowed:
                cross = [element for element in line_corner if all(i % 4 != j % 4 for i, j in element)]
                assert len(cross) == 2
                assert all(len(element) == 2 for element in cross)
                outcomes["balanced_equal_lines" if not any((axial_sign, reversing_sign))
                         else "balanced_distinct_lines"] += 1
            else:
                outcomes["three_scalar_blocks"] += 1
    return outcomes


def main():
    shared = Path(sys.argv[1]) if len(sys.argv) == 2 else Path(__file__).with_name(
        "ch39-dihedral-irreducible-four.py")
    orbit = runpy.run_path(str(shared))
    counts = Counter()
    for n in range(2, 33):
        counts.update(witnesses(n, orbit))
    assert counts == {
        "balanced_equal_lines": 31,
        "balanced_distinct_lines": 33,
        "three_scalar_blocks": 30,
    }
    print(json.dumps({"dihedral_n": [2, 32], **counts}, sort_keys=True))


if __name__ == "__main__":
    main()
