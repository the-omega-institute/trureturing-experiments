"""Verify dyadic lifts of all four surviving target and edge combinations."""

from fractions import Fraction
from math import isqrt, prod
from pathlib import Path
from runpy import run_path

from flint import fmpz_mat


MODULUS = 2**40
IDENTITY = (1, 0, 0, 0, 1, 0, 0, 0, 1)
WITNESSES = (
    (4, 3, ((1, 352325155196), (1, 108408212102), (153196498197, 1),
            (1, 57603543016), (194369403548, 1), (501626388880, 1)), (-1, 1, -1, -1, -1, -1), 7, 17),
    (4, 5, ((1, 158417526808), (514126673024, 1), (1, 489657810968),
            (1, 180602213062), (368113052989, 1), (1, 185164564344)), (-1, -1, 1, 1, 1, -1), 14, 32),
    (6, 3, ((1, 353756122460), (1, 133747728714), (537551282133, 1),
            (1, 252674989802), (295524377468, 1), (30, 1)), (1, 1, -1, 1, -1, 1), 6, 21),
    (6, 5, ((1, 314595706520), (189842732640, 1), (1, 101499240472),
            (1, 383896128634), (230459819325, 1), (1, 533106453544)), (-1, 1, 1, -1, 1, 1), 12, 34),
)


def valuation(number):
    residue = number % MODULUS
    return (residue & -residue).bit_length() - 1 if residue else 40


def reduce(value):
    return value.numerator * pow(value.denominator, -1, MODULUS) % MODULUS


def matrix_product(left, right):
    return tuple(sum(left[row+k]*right[3*k+col] for k in range(3)) % MODULUS
                 for row in (0, 3, 6) for col in range(3))


def phase_product(left, right):
    a, b = left
    c, d = right
    return (a*c-b*d) % MODULUS, (a*d+b*c) % MODULUS


def frame_product(rotations, turn):
    frame = IDENTITY
    for index, rotation in enumerate(rotations):
        frame = matrix_product(frame, rotation)
        if index < len(rotations) - 1:
            frame = matrix_product(frame, turn)
    return frame


def target_data(geometry, index, core):
    model, path, cosines, incoming, outgoing, _, _ = geometry(index)
    dot, cross = model["dot"], model["cross"]
    initial = path[0], cross(path[0], incoming), tuple(-value for value in incoming)
    last_tangent = tuple(-value for value in outgoing)
    final = path[-1], last_tangent, cross(path[-1], last_tangent)
    frame = tuple(reduce(dot(x, y)) for x in initial for y in final)
    phase = (1, 0)
    for cosine in cosines:
        square = 1-cosine*cosine
        sine = Fraction(isqrt(square.numerator), isqrt(square.denominator))
        assert sine*sine == square
        phase = phase_product(phase, (reduce(cosine), reduce(sine)))
    joint = core["target_data"](geometry, index)[-1]
    assert any(component % 2 for quaternion in joint for component in quaternion)
    return core["transpose"](frame), (phase[0], -phase[1]), reduce(prod(cosines)), joint


def verify(witness, target, core):
    index, position, controls, signs, expected_minor, minimum_residual = witness
    frame_inverse, phase_inverse, target_reset, target_joint = target
    turn = core["TURN"]
    edges = []
    for numerator, denominator in controls:
        square = numerator**2 + denominator**2
        edges.append((reduce(Fraction(denominator**2 - numerator**2, square)),
                      reduce(Fraction(2*numerator*denominator, square))))
    assert tuple(valuation(c) for c, _ in edges) == tuple(2 if edge == position else 0 for edge in range(1, 7))
    rotations = [(c, -s, 0, s, c, 0, 0, 0, 1) for c, s in edges]
    frame = matrix_product(frame_product(rotations, turn), frame_inverse)
    phase, joint, prefix = (1, 0), core["IDENTITY_JOINT"], IDENTITY
    for (c, s), sign, rotation in zip(edges, signs, rotations, strict=True):
        normal = tuple(prefix[i] % 16 for i in (2, 5, 8))
        factor = core["joint_factor"](c % 16, s % 16, normal, sign)
        joint = core["joint_product"](factor, joint)
        prefix = matrix_product(matrix_product(prefix, rotation), turn)
        phase = phase_product(phase, (c, sign*s))
    assert joint == target_joint
    phase = phase_product(phase, phase_inverse)
    assert tuple(x % 16 for x in frame) == IDENTITY
    assert tuple(x % 16 for x in phase) == (1, 0)
    reset = prod(c for c, _ in edges)
    residual = (frame[7], frame[2], frame[3], phase[1], (reset-target_reset) % MODULUS)

    columns = []
    for edge, (cosine, sine) in enumerate(edges[:5]):
        variation = list(rotations)
        variation[edge] = (-2*sine, -2*cosine, 0, 2*cosine, -2*sine, 0, 0, 0, 0)
        derivative = matrix_product(frame_product(variation, turn), frame_inverse)
        reset_derivative = -2*sine*prod(c for j, (c, _) in enumerate(edges) if j != edge)
        columns.append((derivative[7], derivative[2], derivative[3],
                        2*signs[edge]*phase[0] % MODULUS, reset_derivative % MODULUS))
    determinant = int(fmpz_mat([list(row) for row in zip(*columns, strict=True)]).det())
    minor_order = valuation(determinant)
    residual_order = min(valuation(value) for value in residual)
    assert minor_order == expected_minor and residual_order >= minimum_residual > 2*minor_order
    assert all(valuation(sine) < residual_order - minor_order for _, sine in edges)
    print(f"Target {index}, even edge {position}: residual order {residual_order}, determinant order {minor_order}.")


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    geometry = run_path(str(root / "waist-three-six-all-clock-sectors.py"))["target_geometry"]
    core = run_path(str(root / "waist-three-six-dyadic-phase-positions.py"))
    for witness in WITNESSES:
        verify(witness, target_data(geometry, witness[0], core), core)
