"""Compute outer Kummer squareclasses compatible with the full dyadic invariants."""

from collections import defaultdict
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
REPLAY = run_path(str(HERE / "waist-three-six-dyadic-phase-positions.py"))
MODULUS, TURN, IDENTITY_JOINT = (
    REPLAY[name] for name in ("MODULUS", "TURN", "IDENTITY_JOINT")
)
matrix_product, phase_product, joint_product, joint_factor = (
    REPLAY[name] for name in ("matrix_product", "phase_product", "joint_product", "joint_factor")
)


def outer_squareclass(cosine, sine):
    assert cosine % 2 and sine % 4 == 0
    # Reversing a half-angle makes the quotient its inverse, in the same class.
    return -cosine * pow(1 + sine, -1, 8) % 8


def half_words(left):
    edges = []
    for cosine, sine in REPLAY["circle_residues"]():
        if cosine % 2 or cosine % 8 == 4:
            rotation = (cosine, -sine, 0, sine, cosine, 0, 0, 0, 1)
            edges.append((rotation, matrix_product(rotation, TURN), cosine, sine))
    table = defaultdict(lambda: defaultdict(set))
    for first, second, third in product(edges, repeat=3):
        word = (first, second, third)
        even_positions = tuple(index for index, edge in enumerate(word, 1 if left else 4)
                               if edge[2] % 2 == 0)
        if even_positions not in ((), (3,) if left else (5,)):
            continue
        prefix = matrix_product(first[1], second[1])
        frame = matrix_product(prefix, third[1] if left else third[0])
        normals = ((0, 0, 1), (first[1][2], first[1][5], first[1][8]),
                   (prefix[2], prefix[5], prefix[8]))
        reset = prod(edge[2] for edge in word) % MODULUS
        squareclass = outer_squareclass(*(first if left else third)[2:])
        for signs in product((-1, 1), repeat=3):
            phase, joint = (1, 0), IDENTITY_JOINT
            for edge, normal, sign in zip(word, normals, signs, strict=True):
                cosine, sine = edge[2:]
                phase = phase_product(phase, (cosine, sign * sine))
                joint = joint_product(joint_factor(cosine, sine, normal, sign), joint)
            table[frame][phase].add((even_positions, reset, joint, squareclass))
    return table


def main():
    source = HERE / "waist-three-six-all-clock-sectors.py"
    geometry = run_path(str(source))["target_geometry"]
    left, right = half_words(True), half_words(False)
    transpose, transform_joint = (REPLAY[name] for name in ("transpose", "transform_joint"))
    for target in (4, 6):
        frame, phase, reset, joint = REPLAY["target_data"](geometry, target)
        classes = defaultdict(set)
        for prefix_frame, phases in left.items():
            complements = right.get(matrix_product(transpose(prefix_frame), frame), {})
            for (real, imag), readings in phases.items():
                needed = phase_product((real, -imag), phase)
                for first, second in product(readings, complements.get(needed, ())):
                    prefix, left_reset, left_joint, first_class = first
                    suffix, right_reset, right_joint, last_class = second
                    positions = prefix + suffix
                    if len(positions) != 1 or left_reset * right_reset % MODULUS != reset:
                        continue
                    if joint_product(transform_joint(prefix_frame, right_joint), left_joint) == joint:
                        classes[positions[0]].add((first_class, last_class))
        units = (1, 3, 5, 7)
        assert classes == {3: set(product(units, repeat=2)), 5: set(product(units, (1, 7)))}
        print(f"Target {target}: {dict((pos, sorted(values)) for pos, values in sorted(classes.items()))}")


if __name__ == "__main__":
    main()
