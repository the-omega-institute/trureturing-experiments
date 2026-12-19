"""Replay the rational Chapter 39 spin-link witness."""

from fractions import Fraction as Q
from itertools import pairwise
import json


def matrix(a, b, c, d):
    return ((Q(a), Q(b)), (Q(c), Q(d)))


def transpose(a):
    return tuple(zip(*a))


def multiply(a, b):
    columns = transpose(b)
    return tuple(
        tuple(sum(x * y for x, y in zip(row, column)) for column in columns)
        for row in a
    )


def scale(a, factor):
    return tuple(tuple(factor * x for x in row) for row in a)


def trace(a):
    return a[0][0] + a[1][1]


def determinant(a):
    return a[0][0] * a[1][1] - a[0][1] * a[1][0]


def inverse_sl2(a):
    assert determinant(a) == 1
    (x, y), (z, w) = a
    return matrix(w, -y, -z, x)


def congruence(g, a):
    return multiply(multiply(g, a), transpose(g))


def encode_matrix(a):
    return [[str(x) for x in row] for row in a]


def pauli_coefficients(a):
    """Use I, X, Y/i, Z, with Y/i the real antisymmetric representative."""
    (x, y), (z, w) = a
    return ((x + w) / 2, (y + z) / 2, (z - y) / 2, (x - w) / 2)


def main():
    identity = matrix(1, 0, 0, 1)
    x = matrix(0, 1, 1, 0)
    y_div_i = matrix(0, -1, 1, 0)
    z = matrix(1, 0, 0, -1)
    pauli_basis = (identity, x, y_div_i, z)
    a = matrix(2, 0, 0, Q(1, 2))
    b = scale(matrix(5, 3, 3, 5), Q(1, 4))
    lifts = tuple(multiply(frame, frame) for frame in (identity, a, b))
    assert all(determinant(p) == 1 and p[0][0] > 0 for p in lifts)
    states = tuple(scale(p, 1 / trace(p)) for p in lifts)
    route = (0, 1, 2, 0)
    cases = {}
    for name, rotor in (
        ("flat", identity),
        ("rotating", scale(matrix(3, 4, -4, 3), Q(1, 5))),
    ):
        assert determinant(rotor) == 1
        assert congruence(rotor, identity) == identity
        links = (a, multiply(b, inverse_sl2(a)), multiply(rotor, inverse_sl2(b)))
        forward_traces = []
        reverse_traces = []
        loop = identity
        for (source, target), link in zip(pairwise(route), links):
            lift_at_target = congruence(link, lifts[source])
            assert lift_at_target == lifts[target]
            forward = congruence(link, states[source])
            backward = congruence(inverse_sl2(link), states[target])
            assert scale(forward, 1 / trace(forward)) == states[target]
            assert scale(backward, 1 / trace(backward)) == states[source]
            assert trace(forward) * trace(backward) == 1
            forward_traces.append(trace(forward))
            reverse_traces.append(trace(backward))
            loop = multiply(link, loop)
        assert forward_traces == [Q(17, 8), Q(1), Q(8, 17)]
        assert loop == rotor
        assert congruence(loop, states[0]) == states[0]
        columns = tuple(pauli_coefficients(congruence(loop, p)) for p in pauli_basis)
        physical_trace = sum(column[j] for j, column in enumerate(columns))
        assert physical_trace == (Q(4) if name == "flat" else Q(36, 25))
        if name == "rotating":
            assert columns[3] == (0, Q(-24, 25), 0, Q(-7, 25))
            assert columns[0] == (1, 0, 0, 0)
            assert columns[2] == (0, 0, 1, 0)
        cases[name] = {
            "forward_normalization": list(map(str, forward_traces)),
            "reverse_normalization": list(map(str, reverse_traces)),
            "spin_loop": encode_matrix(loop),
            "physical_lorentz_trace": str(physical_trace),
            "pauli_Z_image_coefficients": list(map(str, columns[3])),
        }
    print(json.dumps({
        "route": route,
        "state_matrices": [encode_matrix(state) for state in states],
        "cases": cases,
    }, indent=2))


if __name__ == "__main__":
    main()
