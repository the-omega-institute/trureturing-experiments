"""Determine the exceptional dyadic edge positions with the full phase and frame."""

from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import isqrt, prod
from pathlib import Path
from runpy import run_path


MODULUS = 16
JOINT_MODULUS = MODULUS // 2
TURN = (1, 0, 0, 0, 0, -1, 0, 1, 0)
IDENTITY_JOINT = ((1, 0, 0, 0), (0, 0, 0, 0))


def circle_residues():
    circle = set()
    pairs = [(n, 1) for n in range(2*MODULUS)]
    pairs.extend((1, d) for d in range(0, 2*MODULUS, 2))
    for n, d in pairs:
        divisor = 2 if n % 2 and d % 2 else 1
        inverse = pow((n*n+d*d)//divisor, -1, MODULUS)
        cosine = ((d*d-n*n)//divisor)*inverse % MODULUS
        sine = ((2*n*d)//divisor)*inverse % MODULUS
        circle.add((cosine, sine))
    assert len(circle) == MODULUS
    return sorted(circle)


def matrix_product(left, right):
    return tuple(sum(left[row+k]*right[3*k+col] for k in range(3)) % MODULUS
                 for row in (0, 3, 6) for col in range(3))


def transpose(frame):
    return tuple(frame[row+3*col] for row in range(3) for col in range(3))


def phase_product(left, right):
    a, b = left
    c, d = right
    return (a*c-b*d) % MODULUS, (a*d+b*c) % MODULUS


def quaternion_product(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


@lru_cache(maxsize=8192)
def joint_product(left, right):
    rr = quaternion_product(left[0], right[0])
    ii = quaternion_product(left[1], right[1])
    ri = quaternion_product(left[0], right[1])
    ir = quaternion_product(left[1], right[0])
    return (tuple((a-b) % JOINT_MODULUS for a, b in zip(rr, ii)),
            tuple((a+b) % JOINT_MODULUS for a, b in zip(ri, ir)))


@lru_cache(maxsize=8192)
def joint_factor(cosine, sine, normal, sign):
    divisor = 2 if cosine % 2 else 1
    real = ((1+cosine)//divisor, *(sine*x//divisor for x in normal))
    imag = (-sign*sine//divisor, *(sign*(cosine-1)*x//divisor for x in normal))
    return tuple(x % JOINT_MODULUS for x in real), tuple(x % JOINT_MODULUS for x in imag)


def transform_joint(frame, joint):
    return tuple((q[0], *(sum(frame[row+k]*q[k+1] for k in range(3)) % JOINT_MODULUS
                         for row in (0, 3, 6))) for q in joint)


def half_words(left):
    edges = []
    for cosine, sine in circle_residues():
        if not cosine % 2 and cosine % 8 != 4:
            continue
        rotation = (cosine, -sine, 0, sine, cosine, 0, 0, 0, 1)
        edges.append((rotation, matrix_product(rotation, TURN), cosine, sine))
    table = defaultdict(lambda: defaultdict(set))
    first_index = 1 if left else 4
    for first, second, third in product(edges, repeat=3):
        word = first, second, third
        even_positions = tuple(index for index, edge in enumerate(word, first_index) if not edge[2] % 2)
        if len(even_positions) > 1 or any(not position % 2 for position in even_positions):
            continue
        prefix = matrix_product(first[1], second[1])
        frame = matrix_product(prefix, third[1] if left else third[0])
        normals = (0, 0, 1), (first[1][2], first[1][5], first[1][8]), (prefix[2], prefix[5], prefix[8])
        reset = prod(edge[2] for edge in word) % MODULUS
        for signs in product((-1, 1), repeat=3):
            phase, joint = (1, 0), IDENTITY_JOINT
            for edge, normal, sign in zip(word, normals, signs, strict=True):
                cosine, sine = edge[2:]
                phase = phase_product(phase, (cosine, sign*sine))
                joint = joint_product(joint_factor(cosine, sine, normal, sign), joint)
            table[frame][phase].add((even_positions, reset, joint))
    return table


def reduce(value):
    return value.numerator * pow(value.denominator, -1, MODULUS) % MODULUS


def target_data(geometry, index):
    model, path, cosines, incoming, outgoing, _, _ = geometry(index)
    dot, cross = model["dot"], model["cross"]
    start, finish = path[0], path[-1]
    initial = start, cross(start, incoming), tuple(-x for x in incoming)
    terminal_tangent = tuple(-x for x in outgoing)
    final = finish, terminal_tangent, cross(finish, terminal_tangent)
    frame = tuple(reduce(dot(x, y)) for x in initial for y in final)
    phase, joint = (1, 0), IDENTITY_JOINT
    assert sum(not reduce(cosine) % 2 for cosine in cosines) == 1
    for x, y, cosine in zip(path[:-1], path[1:], cosines, strict=True):
        square = 1-cosine*cosine
        sine = Fraction(isqrt(square.numerator), isqrt(square.denominator))
        assert sine*sine == square
        normal = tuple(reduce(dot(cross(x, y), column)/sine) for column in initial)
        cosine, sine = reduce(cosine), reduce(sine)
        phase = phase_product(phase, (cosine, sine))
        joint = joint_product(joint_factor(cosine, sine, normal, 1), joint)
    return frame, phase, reduce(prod(cosines)), joint


def main():
    root = Path(__file__).resolve().parent
    geometry = run_path(str(root / "waist-three-six-all-clock-sectors.py"))["target_geometry"]
    left, right = half_words(True), half_words(False)
    for target in (4, 6):
        frame, phase, reset, joint = target_data(geometry, target)
        compatible, matches_joint = set(), set()
        for prefix_frame, phases in left.items():
            complements = right.get(matrix_product(transpose(prefix_frame), frame), {})
            for (real, imag), readings in phases.items():
                needed = phase_product((real, -imag), phase)
                for first, second in product(readings, complements.get(needed, ())):
                    prefix, left_reset, left_joint = first
                    suffix, right_reset, right_joint = second
                    positions = prefix + suffix
                    if len(positions) != 1 or left_reset * right_reset % MODULUS != reset:
                        continue
                    compatible.add(positions[0])
                    if joint_product(transform_joint(prefix_frame, right_joint), left_joint) == joint:
                        matches_joint.add(positions[0])
        assert compatible == matches_joint == {3, 5}
        print(f"Target {target}: positions 3 and 5 survive phase, reset and transport mod 16 and 2J mod 8.")


if __name__ == "__main__":
    main()
