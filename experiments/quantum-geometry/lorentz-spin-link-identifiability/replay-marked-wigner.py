"""Replay the oriented and metric rest readouts using exact Hermitian congruence."""

import json
from fractions import Fraction as F
from itertools import pairwise
from math import prod


def transpose(matrix):
    return tuple(zip(*matrix, strict=True))


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def multiply(left, right):
    return tuple(tuple(dot(row, column) for column in transpose(right)) for row in left)


def determinant(matrix):
    (a, b), (c, d) = matrix
    return a * d - b * c


def inverse(matrix):
    (a, b), (c, d) = matrix
    assert determinant(matrix) == 1
    return ((d, -b), (-c, a))


def spin(a, b):
    return ((a, b), (-b, a))


def density(vector):
    # A Hermitian matrix is represented as M - i*h*J with M real symmetric.
    x, y, z = map(F, vector)
    return (((1 + z) / 2, x / 2), (x / 2, (1 - z) / 2)), y / 2


def congruence(lift, state):
    real, h = state
    return multiply(multiply(lift, real), transpose(lift)), determinant(lift) * h


def physical_filter(lift, state):
    real, h = congruence(lift, state)
    trace = real[0][0] + real[1][1]
    assert real[0][0] > 0 and determinant(real) > h * h and trace > 0
    return (tuple(tuple(F(entry) / trace for entry in row) for row in real), F(h) / trace), trace


def bloch(state):
    ((a, b), (lower, d)), h = state
    assert a + d == 1 and lower == b
    return 2 * b, 2 * h, a - d


def cross(u, v):
    x, y, z = u
    a, b, c = v
    return y * c - z * b, z * a - x * c, x * b - y * a


def scale(factor, vector):
    return tuple(factor * entry for entry in vector)


def follow(path, edges, state):
    factors = []
    for edge in pairwise(path):
        state, trace = physical_filter(edges[edge], state)
        factors.append(trace)
    return state, factors


def path_lift(path, edges):
    lift = I
    for edge in pairwise(path):
        lift = multiply(edges[edge], lift)
    return lift


I, J = spin(1, 0), spin(0, 1)
EX, EY, EZ = (1, 0, 0), (0, 1, 0), (0, 0, 1)
CYCLE = (0, 2, 1, 3)
AMPLITUDE = F(1, 3)
BOOSTS = (
    I, ((2, 0), (0, F(1, 2))),
    ((F(5, 4), F(3, 4)), (F(3, 4), F(5, 4))), ((F(1, 2), 0), (0, 2)),
)
MARKS = {
    "transverse": (EX, EZ),
    "axis_containing": ((1, 1, 0), EY),
    "collinear": (EX, (2, 0, 0)),
    "same_sign_cross_readouts": ((1, 1, 0), (0, 1, 1)),
}


def replay(rotors, expected_lift, expected_slopes):
    loop = (*CYCLE, CYCLE[0])
    edges = {}
    for (a, b), rotor in zip(pairwise(loop), rotors, strict=True):
        assert inverse(rotor) == transpose(rotor)
        edge = multiply(multiply(BOOSTS[b], rotor), inverse(BOOSTS[a]))
        edges[a, b], edges[b, a] = edge, inverse(edge)

    base = density((0, 0, 0))
    references = [physical_filter(boost, base)[0] for boost in BOOSTS]
    for (a, b), edge in edges.items():
        assert physical_filter(edge, references[a])[0] == references[b]
    lifts = []
    base_factors = []
    rotations = []
    for path in (loop, loop[::-1]):
        lift = path_lift(path, edges)
        lifts.append(lift)
        rotations.append(transpose(tuple(bloch(congruence(lift, density(v))) for v in (EX, EY, EZ))))
        returned, factors = follow(path, edges, base)
        assert returned == base and factors == [F(17, 8), 1, 1, F(8, 17)]
        base_factors.append(factors)
    assert lifts == [expected_lift, inverse(expected_lift)]
    assert rotations[1] == transpose(rotations[0])

    readings = {}
    for index, vertex in enumerate(CYCLE):
        prefix = CYCLE[:index + 1]
        path = (*CYCLE[index:], *CYCLE[:index], vertex)
        to_rest = inverse(BOOSTS[vertex])
        for direction in (path, path[::-1]):
            returned, factors = follow(direction, edges, references[vertex])
            assert returned == references[vertex] and prod(factors) == 1

        def carry(vector):
            prepared = density(scale(AMPLITUDE, vector))
            rebased, _ = follow(prefix, edges, prepared)
            chart, _ = physical_filter(to_rest, rebased)
            return scale(1 / AMPLITUDE, bloch(chart)), rebased

        def readout(direction, probe, mark):
            output, _ = follow(direction, edges, probe)
            whitened, _ = physical_filter(to_rest, output)
            return dot(mark, bloch(whitened))

        readings[vertex] = {}
        for label, (u, v) in MARKS.items():
            carried_u, probe_u = carry(u)
            carried_v, probe_v = carry(v)
            triples = []
            for direction in (path, path[::-1]):
                a = readout(direction, probe_u, carried_v)
                b = readout(direction, probe_v, carried_u)
                triples.append((a, b, (a - b) / 2))
            a, b = expected_slopes[label]
            assert triples == [
                scale(AMPLITUDE, (a, b, (a - b) / 2)),
                scale(AMPLITUDE, (b, a, (b - a) / 2)),
            ]
            readings[vertex][label] = triples

        if vertex == 1:
            _, probe_x = carry(EX)
            raw = congruence(path_lift(path, edges), probe_x)[0]
            raw_trace = raw[0][0] + raw[1][1]
            _, factors = follow(path, edges, probe_x)
            assert raw_trace == prod(factors)
            # Reusing numerical e_x in the x/y-swapped chart prepares along
            # e_y in the original chart. The measurement e_z is fixed by the swap.
            stale_probe, _ = physical_filter(BOOSTS[vertex], density(scale(AMPLITUDE, EY)))
            vertex_one = {
                "raw_forward_trace_on_transported_ex_probe": raw_trace,
                "forward_readout_with_stale_xy_chart_marks": readout(path, stale_probe, EZ),
            }
    return {
        "lifts": lifts, "rotations": rotations, "base_trace_factors": base_factors,
        "readings": readings, "vertex_one": vertex_one,
    }


def main():
    assert cross(EZ, EX) == EY and cross(EX, EY) == EZ and cross(EY, EZ) == EX
    probe_determinants = []
    for mark in (EX, EZ):
        real, h = density(scale(AMPLITUDE, mark))
        probe_determinants.append(determinant(real) - h * h)
    assert probe_determinants == [F(2, 9), F(2, 9)]

    c, s = F(-239, 28561), F(28560, 28561)
    coupled = replay(
        (I, spin(F(5, 13), F(12, 13)), spin(F(-5, 13), F(-12, 13)), I),
        spin(F(119, 169), F(-120, 169)),
        {
            "transverse": (-s, s),
            "axis_containing": (F(1), F(1)),
            "collinear": (2 * c, 2 * c),
            "same_sign_cross_readouts": (1 - s, 1 + s),
        },
    )
    half_turn = replay(
        (I, J, I, I), J,
        {
            "transverse": (F(0), F(0)),
            "axis_containing": (F(1), F(1)),
            "collinear": (F(-2), F(-2)),
            "same_sign_cross_readouts": (F(1), F(1)),
        },
    )
    assert coupled["rotations"][0] == ((c, 0, s), (0, 1, 0), (-s, 0, c))
    assert half_turn["rotations"][0] == half_turn["rotations"][1] == ((-1, 0, 0), EY, (0, 0, -1))
    assert coupled["vertex_one"] == {
        "raw_forward_trace_on_transported_ex_probe": F(98905553, 99192353),
        "forward_readout_with_stale_xy_chart_marks": 0,
    }
    rotation_trace = sum(coupled["rotations"][0][i][i] for i in range(3))
    face_cost = 1 - coupled["lifts"][0][0][0] ** 2
    assert rotation_trace == F(28083, 28561)
    assert 1 + rotation_trace == F(56644, 28561)
    assert face_cost == F(14400, 28561)
    coupled.update({
        "probe_determinants": probe_determinants,
        "rotation_trace": rotation_trace,
        "lorentz_trace": 1 + rotation_trace,
        "face_cost": face_cost,
    })

    # Compare the coordinate determinant, calibrated volume ratio, and metric scalar.
    oriented = {}
    for label, rotation in zip(("forward", "inverse"), coupled["rotations"], strict=True):
        h_out = tuple(dot(row, EX) for row in rotation)
        raw = dot(cross(EX, EY), h_out)
        reflected = dot(cross(scale(-1, EX), scale(-1, EY)), scale(-1, h_out))
        volume = dot(cross(scale(-1, EX), scale(-1, EY)), scale(-1, EZ))
        metric = dot(scale(-1, EZ), scale(-1, h_out))
        assert raw == -reflected == reflected / volume == metric
        # This single oriented slope has a symmetric component and is equal in both directions.
        diagonal_slope = dot(cross(EY, EZ), h_out)
        assert diagonal_slope == c
        oriented[label] = {
            "raw_slope": raw,
            "reflected_coordinate_slope": reflected,
            "reflected_reference_volume": volume,
            "reflected_calibrated_slope": reflected / volume,
            "unexchanged_diagonal_slope": diagonal_slope,
        }
    print(json.dumps({"coupled": coupled, "half_turn": half_turn, "oriented": oriented}, indent=2, default=str))


if __name__ == "__main__":
    main()
