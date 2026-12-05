"""Filter small-prime valuations by the exact frame and length phase."""

from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import isqrt, prod
from pathlib import Path
from runpy import run_path


MODULUS = 27
TURN = (1, 0, 0, 0, 0, -1, 0, 1, 0)
IDENTITY_JOINT = ((1, 0, 0, 0), (0, 0, 0, 0))
EXCLUDED = {
    4: {((1, 2, 3), 2), ((1, 4, 5), 5), ((2, 3, 4), 3), ((2, 3, 6), 2),
        ((3, 4, 5), 4), ((4, 5, 6), 5)},
    6: {((1, 2, 3), 1), ((1, 2, 3), 3), ((1, 4, 5), 5), ((2, 3, 4), 2),
        ((2, 3, 4), 4), ((2, 3, 6), 2), ((3, 4, 5), 3), ((3, 4, 5), 5),
        ((4, 5, 6), 4), ((4, 5, 6), 6)},
}
UNRESOLVED_LIFTS = {
    4: set(),
    6: {((1, 2, 3), 2), ((2, 3, 4), 3), ((3, 4, 5), 4), ((4, 5, 6), 5)},
}


def matrix_product(left, right):
    return tuple(sum(left[row + k] * right[3*k + col] for k in range(3)) % MODULUS
                 for row in (0, 3, 6) for col in range(3))


def transpose(matrix):
    return tuple(matrix[row + 3*col] for row in range(3) for col in range(3))


def normal_axis(matrix):
    return tuple(matrix[3*row + 2] % 3 for row in range(3))


def transform_axis(matrix, axis):
    return tuple(sum(matrix[row + k] * axis[k] for k in range(3)) % 3 for row in (0, 3, 6))


def phase_product(left, right):
    a, b = left
    c, d = right
    return (a*c - b*d) % MODULUS, (a*d + b*c) % MODULUS


def quaternion_product(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


@lru_cache(maxsize=16384)
def joint_product(left, right):
    rr = quaternion_product(left[0], right[0])
    ii = quaternion_product(left[1], right[1])
    ri = quaternion_product(left[0], right[1])
    ir = quaternion_product(left[1], right[0])
    return tuple((a-b) % 3 for a, b in zip(rr, ii)), tuple((a+b) % 3 for a, b in zip(ri, ir))


@lru_cache(maxsize=128)
def joint_factor(cosine, sine, normal, sign):
    return ((2*(1+cosine) % 3, *(2*sine*entry % 3 for entry in normal)),
            (-2*sign*sine % 3, *(2*sign*(cosine-1)*entry % 3 for entry in normal)))


@lru_cache(maxsize=16384)
def transform_joint(frame, joint):
    return tuple((quaternion[0], *transform_axis(frame, quaternion[1:])) for quaternion in joint)


def circle_residues():
    projective_pairs = [(n, 1) for n in range(MODULUS)]
    projective_pairs.extend((1, d) for d in range(0, MODULUS, 3))
    circle = []
    for numerator, denominator in projective_pairs:
        inverse = pow(numerator**2 + denominator**2, -1, MODULUS)
        cosine = (denominator**2 - numerator**2) * inverse % MODULUS
        sine = 2 * numerator * denominator * inverse % MODULUS
        circle.append((cosine, sine))
    assert len(set(circle)) == 36
    return circle


def half_words(circle, with_final_turn):
    edges = []
    for cosine, sine in circle:
        if cosine == 0:
            continue
        valuation = 0 if cosine % 3 else 1 if cosine % 9 else 2
        rotation = (cosine, -sine % MODULUS, 0, sine, cosine, 0, 0, 0, 1)
        edges.append((rotation, matrix_product(rotation, TURN), cosine, sine, valuation))

    table = defaultdict(lambda: defaultdict(set))
    for first, second, third in product(edges, repeat=3):
        valuations = tuple(edge[4] for edge in (first, second, third))
        if valuations.count(2) > 1 or sum(valuations) > 4:
            continue
        reset_unit = prod(edge[2] // 3**edge[4] for edge in (first, second, third)) % 3
        final_rotation = third[1] if with_final_turn else third[0]
        prefix = matrix_product(first[1], second[1])
        frame = matrix_product(prefix, final_rotation)
        normals = ((0, 0, 1), normal_axis(first[1]), normal_axis(prefix))
        for signs in product((-1, 1), repeat=3):
            phase = (1, 0)
            joint = IDENTITY_JOINT
            for edge, normal, sign in zip((first, second, third), normals, signs, strict=True):
                phase = phase_product(phase, (edge[2], sign*edge[3]))
                factor = joint_factor(edge[2] % 3, edge[3] % 3, normal, sign)
                joint = joint_product(factor, joint)
            table[frame][phase].add((valuations, reset_unit, normals, signs, joint))
    return table


def reduce(value):
    return value.numerator * pow(value.denominator, -1, MODULUS) % MODULUS


def target_readings(geometry, target):
    model, vertices, cosines, incoming, outgoing, _, _ = geometry(target)
    start, end = vertices[0], vertices[-1]
    dot, cross = model["dot"], model["cross"]
    initial_frame = start, cross(start, incoming), tuple(-value for value in incoming)
    final_tangent = tuple(-value for value in outgoing)
    final_frame = end, final_tangent, cross(end, final_tangent)
    frame = tuple(reduce(dot(x, y)) for x in initial_frame for y in final_frame)
    phase = (1, 0)
    joint = IDENTITY_JOINT
    for start, finish, cosine in zip(vertices[:-1], vertices[1:], cosines, strict=True):
        square = 1 - cosine*cosine
        sine = Fraction(isqrt(square.numerator), isqrt(square.denominator))
        assert sine*sine == square
        phase = phase_product(phase, (reduce(cosine), reduce(sine)))
        normal = tuple(reduce(dot(cross(start, finish), column)/sine) % 3 for column in initial_frame)
        joint = joint_product(joint_factor(reduce(cosine) % 3, reduce(sine) % 3, normal, 1), joint)
    reset = prod(cosines)
    assert reset.numerator % 81 == 0 and reset.numerator % 243 != 0
    reset_unit = (reset.numerator // 81) * pow(reset.denominator, -1, 3) % 3
    return frame, phase, reset_unit, joint


def full_rank(normals, signs, reset_position):
    phase_signs = [set() for _ in range(3)]
    for index, (normal, sign) in enumerate(zip(normals, signs, strict=True)):
        if index == reset_position:
            continue
        axis = next(axis for axis, value in enumerate(normal) if value)
        phase_signs[axis].add(normal[axis]*sign % 3)
    return all(phase_signs) and any(len(values) == 2 for values in phase_signs)


def compatible_allocations(left, right, target_frame, target_phase, target_reset_unit, target_joint):
    allocations = set()
    matching_reset = set()
    matching_joint = set()
    lifts = set()
    for frame, phases in left.items():
        complement = matrix_product(transpose(frame), target_frame)
        if complement not in right:
            continue
        reduced_frame = tuple(value % 3 for value in frame)
        for (real, imag), left_allocations in phases.items():
            needed_phase = phase_product(target_phase, (real, -imag))
            pairs = product(left_allocations, right[complement].get(needed_phase, ()))
            for first, second in pairs:
                left_values, left_unit, left_normals, left_signs, left_joint = first
                right_values, right_unit, right_normals, right_signs, right_joint = second
                valuations = left_values + right_values
                if sorted(valuations) != [0, 0, 0, 1, 1, 2]:
                    continue
                moved = tuple(index for index, value in enumerate(valuations, 1) if value)
                reset_position = valuations.index(2)
                allocation = moved, reset_position + 1
                allocations.add(allocation)
                if left_unit * right_unit % 3 != target_reset_unit:
                    continue
                matching_reset.add(allocation)
                joint = joint_product(transform_joint(reduced_frame, right_joint), left_joint)
                if joint != target_joint:
                    continue
                matching_joint.add(allocation)
                if allocation not in lifts:
                    normals = left_normals + tuple(transform_axis(reduced_frame, normal) for normal in right_normals)
                    if full_rank(normals, left_signs + right_signs, reset_position):
                        lifts.add(allocation)
    return allocations, matching_reset, matching_joint, lifts


def main():
    directory = Path(__file__).resolve().parent
    geometry = run_path(str(directory / "waist-three-six-all-clock-sectors.py"))["target_geometry"]
    placements = run_path(str(directory / "waist-three-six-mod3-placements.py"))["placements"]
    candidates = {(moved, position) for moved in placements(3, 1) for position in moved}
    assert len(candidates) == 24
    circle = circle_residues()
    left, right = half_words(circle, True), half_words(circle, False)
    for target, excluded in EXCLUDED.items():
        compatible, matching_reset, matching_joint, lifts = compatible_allocations(
            left, right, *target_readings(geometry, target)
        )
        assert compatible == candidates - excluded
        assert matching_reset == compatible
        assert matching_joint == matching_reset
        assert lifts == matching_reset - UNRESOLVED_LIFTS[target]
        print(f"Target {target}: {len(compatible)} of {len(candidates)} allocations survive phase and transport mod 27.")
        print(f"Target {target}: {len(matching_reset)} also survive reset mod 243.")
        print(f"Target {target}: all {len(matching_joint)} survive the signed joint invariant mod 3.")
        print(f"Target {target}: {len(lifts)} have a full-rank three-adic lift with the signed joint invariant.")


if __name__ == "__main__":
    main()
