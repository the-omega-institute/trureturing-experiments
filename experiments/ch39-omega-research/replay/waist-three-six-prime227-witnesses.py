"""Find and verify a signed local witness at each possible 227-divisible edge."""

from fractions import Fraction
from itertools import product
from math import isqrt, prod
from pathlib import Path
from runpy import run_path


PRIME = 227
TURN = (1, 0, 0, 0, 0, -1, 0, 1, 0)
IDENTITY = (1, 0, 0, 0, 1, 0, 0, 0, 1)


def reduce(value):
    return value.numerator * pow(value.denominator, -1, PRIME) % PRIME


def multiply(left, right):
    return tuple(sum(left[row+k] * right[3*k+col] for k in range(3)) % PRIME
                 for row in (0, 3, 6) for col in range(3))


def transpose(matrix):
    return tuple(matrix[row + 3*col] for row in range(3) for col in range(3))


def rotation(edge):
    c, s = edge
    return c, -s % PRIME, 0, s, c, 0, 0, 0, 1


def half_frame(word):
    first, second, third = (rotation(edge) for edge in word)
    return multiply(multiply(multiply(first, TURN), multiply(second, TURN)), third)


def phase_product(left, right):
    a, b = left
    c, d = right
    return (a*c-b*d) % PRIME, (a*d+b*c) % PRIME


def phase_options(word):
    for signs in product((-1, 1), repeat=len(word)):
        phase = (1, 0)
        for (c, s), sign in zip(word, signs, strict=True):
            phase = phase_product(phase, (c, sign*s))
        yield phase, signs


def decompose(frame, circle):
    rotated = multiply(frame, transpose(multiply(TURN, TURN)))
    c = rotated[8]
    square = (1 - c*c) % PRIME
    s = pow(square, (PRIME+1)//4, PRIME)
    if not c or s*s % PRIME != square:
        return
    if s:
        for sine in (s, -s % PRIME):
            inverse = pow(sine, -1, PRIME)
            word = ((-rotated[2]*inverse % PRIME, -rotated[5]*inverse % PRIME),
                    (c, sine), (rotated[6]*inverse % PRIME, rotated[7]*inverse % PRIME))
            if all(edge[0] and edge in circle for edge in word) and half_frame(word) == frame:
                yield word
    else:
        for first in circle:
            if first[0]:
                prefix = multiply(multiply(rotation(first), TURN), multiply(rotation((c, 0)), TURN))
                last = multiply(transpose(prefix), frame)
                word = first, (c, 0), (last[0], last[3])
                if word[2][0] and word[2] in circle and half_frame(word) == frame:
                    yield word


def quaternion_product(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def joint_product(left, right):
    rr = quaternion_product(left[0], right[0])
    ii = quaternion_product(left[1], right[1])
    ri = quaternion_product(left[0], right[1])
    ir = quaternion_product(left[1], right[0])
    return tuple((a-b) % PRIME for a, b in zip(rr, ii)), tuple((a+b) % PRIME for a, b in zip(ri, ir))


def joint_factor(edge, normal, sign):
    c, s = edge
    half = pow(2, -1, PRIME)
    return ((half*(1+c) % PRIME, *(half*s*x % PRIME for x in normal)),
            (-half*sign*s % PRIME, *(half*sign*(c-1)*x % PRIME for x in normal)))


def rank(vectors):
    basis = {}
    for column in vectors:
        for pivot, vector in sorted(basis.items()):
            multiplier = column[pivot]
            column = tuple((a-multiplier*b) % PRIME for a, b in zip(column, vector))
        pivot = next((i for i, value in enumerate(column) if value % PRIME), None)
        if pivot is not None:
            inverse = pow(column[pivot], -1, PRIME)
            basis[pivot] = tuple(value*inverse % PRIME for value in column)
    return len(basis)


def verify_frame_phase(word, signs, exceptional_edge, target_joint):
    if any(not sine for _, sine in word):
        return False
    normal_columns = []
    joint = ((1, 0, 0, 0), (0, 0, 0, 0))
    frame = IDENTITY
    for index, (edge, sign) in enumerate(zip(word, signs, strict=True)):
        normal = frame[2], frame[5], frame[8]
        if index != exceptional_edge:
            normal_columns.append(normal + (sign,))
        joint = joint_product(joint_factor(edge, normal, sign), joint)
        frame = multiply(multiply(frame, rotation(edge)), TURN)
    return joint == target_joint and rank(normal_columns) == 4


def witness(position, frame, phase, joint, circle):
    units = tuple(sorted(edge for edge in circle if all(edge)))
    for first, second in product(units, repeat=2):
        for sine in (1, PRIME-1):
            selected = [first, second]
            selected.insert(position % 3, (0, sine))
            if position < 3:
                prefix = multiply(half_frame(selected), TURN)
                complement = multiply(transpose(prefix), frame)
            else:
                complement = multiply(multiply(frame, transpose(half_frame(selected))), transpose(TURN))
            for other in decompose(complement, circle):
                left, right = (tuple(selected), other) if position < 3 else (other, tuple(selected))
                right_phases = {}
                for phase_right, signs_right in phase_options(right):
                    right_phases.setdefault(phase_right, []).append(signs_right)
                for (a, b), signs_left in phase_options(left):
                    for signs_right in right_phases.get(phase_product((a, -b), phase), ()):
                        word, signs = left+right, signs_left+signs_right
                        if verify_frame_phase(word, signs, position, joint):
                            return word, signs
    raise AssertionError(f"No witness at edge {position+1}")


def target_data(geometry, index):
    model, path, cosines, incoming, outgoing, _, _ = geometry(index)
    start, finish = path[0], path[-1]
    dot, cross = model["dot"], model["cross"]
    initial = start, cross(start, incoming), tuple(-x for x in incoming)
    last_tangent = tuple(-x for x in outgoing)
    final = finish, last_tangent, cross(finish, last_tangent)
    frame = tuple(reduce(dot(x, y)) for x in initial for y in final)
    phase, joint = (1, 0), ((1, 0, 0, 0), (0, 0, 0, 0))
    reset = prod(cosines)
    assert reset.denominator % PRIME and reset.numerator % PRIME == 0 and reset.numerator % PRIME**2
    for x, y, cosine in zip(path[:-1], path[1:], cosines, strict=True):
        square = 1-cosine*cosine
        sine = Fraction(isqrt(square.numerator), isqrt(square.denominator))
        assert sine*sine == square
        axis = tuple(reduce(dot(cross(x, y), column)/sine) for column in initial)
        edge = reduce(cosine), reduce(sine)
        phase = phase_product(phase, edge)
        joint = joint_product(joint_factor(edge, axis, 1), joint)
    return frame, phase, joint


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    geometry = run_path(str(root / "waist-three-six-all-clock-sectors.py"))["target_geometry"]
    circle = {((1-n*n)*pow(1+n*n, -1, PRIME) % PRIME,
               2*n*pow(1+n*n, -1, PRIME) % PRIME) for n in range(PRIME)} | {(PRIME-1, 0)}
    for target in (4, 6):
        frame, phase, joint = target_data(geometry, target)
        for position in range(6):
            word, signs = witness(position, frame, phase, joint, circle)
            print(f"Target {target}, edge {position+1}: {word}, signs {signs}", flush=True)
