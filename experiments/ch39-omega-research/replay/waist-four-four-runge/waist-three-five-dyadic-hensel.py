"""Certify both dyadic five-edge positions at each pinned one-turn target."""

from fractions import Fraction as Q
from math import prod
from pathlib import Path
from runpy import run_path

from flint import fmpz_mat


ROOT = Path(__file__).resolve().parent
POSITIONS = run_path(str(ROOT / "waist-three-five-dyadic-positions.py"))
ARITHMETIC = run_path(str(ROOT / "waist-three-six-dyadic-hensel.py"))
EXACT, FIXED = POSITIONS["EXACT"], POSITIONS["FIXED"]
TURN, IDENTITY = POSITIONS["TURN"], POSITIONS["IDENTITY"]
transpose = POSITIONS["GAUSS"]["transpose"]
multiply, phase_product = ARITHMETIC["matrix_product"], ARITHMETIC["phase_product"]
reduce, valuation = ARITHMETIC["reduce"], ARITHMETIC["valuation"]
WITNESSES = (
    (1, 3, ((-1205776, 1), (8753954, 1), (-25890045, 1), (1, 17898312), (15398244, 1)),
     (-1, -1, -1, -1, -1), 6, 23),
    (1, 5, ((1, 22082146), (1, 10493286), (1, 31418610), (9760836, 1), (-7411261, 1)),
     (-1, -1, 1, -1, -1), 8, 19),
    (2, 3, ((-14633504, 1), (1, -9996122), (-20618587, 1), (-11476392, 1), (6323464, 1)),
     (-1, -1, -1, -1, -1), 6, 19),
    (2, 5, ((1, 7568170), (1, -13397490), (-18026766, 1), (-29075828, 1), (730349, 1)),
     (-1, -1, 1, 1, 1), 8, 24),
    (3, 3, ((21588032, 1), (1, -30549062), (-13302077, 1), (1, 13217672), (9007040, 1)),
     (-1, -1, -1, 1, -1), 7, 19),
    (3, 5, ((1, 560842), (1, 10986842), (1, -2594650), (1, -13966708), (24238083, 1)),
     (-1, 1, -1, -1, -1), 8, 19),
    (4, 3, ((-18188080, 1), (1, -21859994), (4242115, 1), (1, 32235288), (-12743376, 1)),
     (-1, 1, -1, -1, -1), 7, 17),
    (4, 5, ((1, 33206922), (1, -12142370), (1, -14914074), (1, 26500668), (-19133181, 1)),
     (1, 1, -1, 1, -1), 8, 21),
)


def target_geometry(case):
    order, mounting, angle, orientation, last_cosine = case
    dot, cross = EXACT["dot"], EXACT["cross"]
    start, end, (reply, target) = FIXED["direct"]["geometry"](order, mounting, EXACT["core"])
    path, cosines = EXACT["return_path"](start, end, target, angle, orientation, last_cosine)
    transported = EXACT["transport"](path, reply)
    initial = start, cross(start, reply), tuple(-x for x in reply)
    final = end, cross(end, transported), tuple(-x for x in transported)
    frame = tuple(dot(a, b) for a in initial for b in final)
    h, w, nu = (dot(end, x) for x in (start, cross(start, target), target))
    c, s = EXACT["cosine_sine"](orientation * angle)
    sines = s, -nu/last_cosine, h*s-w*c
    edges = tuple(zip(cosines, sines, strict=True))
    assert all(c*c+s*s == 1 for c, s in edges)
    normals = tuple(tuple(dot(x, cross(a, b))/s for x in initial)
                    for a, b, s in zip(path[:-1], path[1:], sines, strict=True))
    signs = tuple(1 if s > 0 else -1 for s in sines)
    return frame, edges, normals, signs


def target_data(case):
    frame, edges, normals, signs = target_geometry(case)
    phase = 1, 0
    for c, s in edges:
        phase = phase_product(phase, (reduce(c), reduce(abs(s))))
    reset = reduce(prod(c for c, _ in edges))
    reduced_edges = tuple(tuple(reduce(x)%32 for x in edge) for edge in edges)
    reduced_normals = tuple(tuple(reduce(x)%32 for x in normal) for normal in normals)
    _, joint = POSITIONS["phase_and_joint"](reduced_edges, reduced_normals, signs)
    assert any(x % 2 for part in joint for x in part)
    return transpose(tuple(map(reduce, frame))), (phase[0], -phase[1]), reset, joint


def verify(witness, target):
    index, position, controls, signs, expected_determinant, minimum_residual = witness
    frame_inverse, phase_inverse, target_reset, target_joint = target
    edges = tuple(tuple(reduce(x) for x in EXACT["cosine_sine"](Q(n,d))) for n, d in controls)
    assert tuple(valuation(c) for c, _ in edges) == tuple(2 if i == position else 0 for i in range(1,6))
    rotations = [(c, -s, 0, s, c, 0, 0, 0, 1) for c, s in edges]
    frame = multiply(ARITHMETIC["frame_product"](rotations, TURN), frame_inverse)
    phase = 1, 0
    for (c, s), sign in zip(edges, signs, strict=True):
        phase = phase_product(phase, (c, sign*s))
    phase = phase_product(phase, phase_inverse)
    reset = prod(c for c, _ in edges)
    residual = frame[7], frame[2], frame[3], phase[1], reset-target_reset
    assert tuple(x % 32 for x in frame) == IDENTITY
    assert tuple(x % 32 for x in phase) == (1, 0)
    reduced = tuple((c % 32, s % 32) for c, s in edges)
    _, normals = POSITIONS["frames"](reduced, terminal_turn=False)
    _, joint = POSITIONS["phase_and_joint"](reduced, normals, signs)
    assert joint == target_joint

    columns = []
    for edge, (c, s) in enumerate(edges):
        variation = rotations.copy()
        variation[edge] = (-2*s, -2*c, 0, 2*c, -2*s, 0, 0, 0, 0)
        derivative = multiply(ARITHMETIC["frame_product"](variation, TURN), frame_inverse)
        reset_derivative = -2*s*prod(c for j, (c, _) in enumerate(edges) if j != edge)
        columns.append((derivative[7], derivative[2], derivative[3],
                        2*signs[edge]*phase[0], reset_derivative))
    determinant = int(fmpz_mat([list(row) for row in zip(*columns, strict=True)]).det())
    det_order, error_order = valuation(determinant), min(map(valuation, residual))
    assert det_order == expected_determinant and error_order >= minimum_residual > 2*det_order
    assert error_order-det_order >= 5
    assert all(valuation(s) < error_order-det_order for _, s in edges)
    print(f"Target {index}, edge {position}: determinant valuation {det_order}, "
          f"residual valuation {error_order}.")


if __name__ == "__main__":
    for witness in WITNESSES:
        verify(witness, target_data(FIXED["CASES"][witness[0]-1]))
