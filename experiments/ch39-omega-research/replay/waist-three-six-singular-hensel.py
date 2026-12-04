"""Verify the four remaining local certificates for fixed target 6."""

from math import isqrt, prod
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import fmpz_mat


MODULUS = 3**16
IDENTITY = (1, 0, 0, 0, 1, 0, 0, 0, 1)
WITNESSES = (
    ((1, 2, 1, 0, 0, 0), ((111917, 1), (2031056, 1), (1809679, 1), (1, 59049), (1658493, 1), (1, 1761429)),
     (-1, 1, 1, 1, -1, 1), (1, 2, 3, 5, 6)),
    ((0, 1, 2, 1, 0, 0), ((1, 1868319), (1273720, 1), (4602223, 1), (4, 1), (1, 1233999), (1, 528078)),
     (-1, 1, -1, -1, -1, 1), (1, 2, 3, 5, 6)),
    ((0, 0, 1, 2, 1, 0), ((1310976, 1), (7533, 1), (2085251, 1), (989533, 1), (2, 1), (1, 2024508)),
     (-1, -1, 1, 1, 1, 1), (1, 2, 3, 4, 6)),
    ((0, 0, 0, 1, 2, 1), ((3910653, 1), (4543458, 1), (3233763, 1), (14, 1), (3629953, 1), (57949, 1)),
     (-1, -1, -1, -1, 1, -1), (1, 2, 3, 5, 6)),
)


def valuation(residue):
    power = 0
    while power < 16 and residue % 3 == 0:
        residue //= 3
        power += 1
    return power


def reduce(value):
    return value.numerator * pow(value.denominator, -1, MODULUS) % MODULUS


def matrix_product(left, right):
    return tuple(sum(left[row+k]*right[3*k+col] for k in range(3)) % MODULUS
                 for row in (0, 3, 6) for col in range(3))


def phase_product(left, right):
    a, b = left
    c, d = right
    return (a*c-b*d) % MODULUS, (a*d+b*c) % MODULUS


def target_data(geometry, core):
    model, path, cosines, incoming, outgoing, _, _ = geometry(6)
    dot, cross = model["dot"], model["cross"]
    start, finish = path[0], path[-1]
    first = start, cross(start, incoming), tuple(-x for x in incoming)
    last_tangent = tuple(-x for x in outgoing)
    last = finish, last_tangent, cross(finish, last_tangent)
    frame = tuple(reduce(dot(a, b)) for a in first for b in last)
    phase, joint = (1, 0), core["IDENTITY_JOINT"]
    for previous, vertex, cosine in zip(path[:-1], path[1:], cosines, strict=True):
        square = 1-cosine*cosine
        sine = Fraction(isqrt(square.numerator), isqrt(square.denominator))
        assert sine*sine == square
        phase = phase_product(phase, (reduce(cosine), reduce(sine)))
        axis = tuple(reduce(dot(cross(previous, vertex), column)/sine) % 3 for column in first)
        factor = core["joint_factor"](reduce(cosine) % 3, reduce(sine) % 3, axis, 1)
        joint = core["joint_product"](factor, joint)
    return core["transpose"](frame), (phase[0], -phase[1]), reduce(prod(cosines)), joint


def frame_product(rotations, turn):
    result = IDENTITY
    for index, rotation in enumerate(rotations):
        result = matrix_product(result, rotation)
        if index < len(rotations) - 1:
            result = matrix_product(result, turn)
    return result


def verify_witness(witness, target, core):
    valuations, parameters, signs, columns = witness
    frame_inverse, phase_inverse, target_reset, target_joint = target
    turn = core["TURN"]
    edges = []
    for a, b in parameters:
        denominator = a*a+b*b
        cosine = reduce(Fraction(b*b-a*a, denominator))
        sine = reduce(Fraction(2*a*b, denominator))
        edges.append((cosine, sine))
    assert tuple(valuation(cosine) for cosine, _ in edges) == valuations
    rotations = [(c, -s, 0, s, c, 0, 0, 0, 1) for c, s in edges]
    frame = matrix_product(frame_product(rotations, turn), frame_inverse)
    phase, joint, prefix = (1, 0), core["IDENTITY_JOINT"], IDENTITY
    for (cosine, sine), sign, rotation in zip(edges, signs, rotations, strict=True):
        normal = core["normal_axis"](prefix)
        factor = core["joint_factor"](cosine % 3, sine % 3, normal, sign)
        joint = core["joint_product"](factor, joint)
        prefix = matrix_product(matrix_product(prefix, rotation), turn)
        phase = phase_product(phase, (cosine, sign*sine))
    assert joint == target_joint
    phase = phase_product(phase, phase_inverse)
    assert tuple(entry % 3 for entry in frame) == IDENTITY
    assert tuple(entry % 3 for entry in phase) == (1, 0)
    reset = prod(cosine for cosine, _ in edges)
    residual = (frame[7], frame[2], frame[3], phase[1], (reset-target_reset) % MODULUS)

    derivatives = []
    for index in columns:
        position = index - 1
        cosine, sine = edges[position]
        differentiated = list(rotations)
        differentiated[position] = (-2*sine, -2*cosine, 0, 2*cosine, -2*sine, 0, 0, 0, 0)
        derivative = matrix_product(frame_product(differentiated, turn), frame_inverse)
        reset_derivative = -2*sine*prod(c for i, (c, _) in enumerate(edges) if i != position)
        derivatives.append((derivative[7], derivative[2], derivative[3],
                            2*signs[position]*phase[0], reset_derivative % MODULUS))
    determinant = int(fmpz_mat([list(row) for row in zip(*derivatives, strict=True)]).det()) % MODULUS
    residual_order = min(valuation(entry) for entry in residual)
    determinant_order = valuation(determinant)
    assert determinant_order == 3 and residual_order >= 10
    assert residual_order > 2*determinant_order
    assert all(sine != 0 for _, sine in edges)
    for index in columns:
        assert valuation(edges[index-1][1]) < residual_order - determinant_order
    print(f"{valuations}: determinant order {determinant_order}, residual order {residual_order}, signed residue verified.")


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    geometry = run_path(str(root / "waist-three-six-all-clock-sectors.py"))["target_geometry"]
    core = run_path(str(root / "waist-three-six-mod27-allocations.py"))
    target = target_data(geometry, core)
    for witness in WITNESSES:
        verify_witness(witness, target, core)
