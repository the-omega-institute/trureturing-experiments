"""Replay the face-action examples using the pinned rational triangle inputs."""
from fractions import Fraction as Q
from itertools import pairwise
import json
from pathlib import Path
import runpy

SOURCE = Path(__file__).resolve().parent
source = runpy.run_path(str(SOURCE / "replay.py"))
matrix, multiply, scale, trace, inverse, congruence, encode = (
    source[key] for key in (
        "matrix", "multiply", "scale", "trace", "inverse_sl2",
        "congruence", "encode_matrix",
    )
)
pauli_coefficients = source["pauli_coefficients"]
I = matrix(1, 0, 0, 1)
J = matrix(0, 1, -1, 0)
X = matrix(0, 1, 1, 0)
Z = matrix(1, 0, 0, -1)
ZERO = scale(I, 0)
record = json.loads((SOURCE / "replay.json").read_text())
K = matrix(*(entry for row in record["cases"]["rotating"]["spin_loop"] for entry in row))
frames = (I, matrix(2, 0, 0, "1/2"), scale(matrix(5, 3, 3, 5), Q(1, 4)),
          matrix("1/2", 0, 0, 2))
lifts = tuple(multiply(frame, frame) for frame in frames)
states = tuple(scale(lift, 1 / trace(lift)) for lift in lifts)
assert [encode(state) for state in states[:3]] == record["state_matrices"]


def add(left, right):
    return tuple(tuple(x + y for x, y in zip(row, other))
                 for row, other in zip(left, right))


def spin_links(rotors):
    result = {}
    for (v, w), rotor in rotors.items():
        assert congruence(rotor, I) == I
        link = multiply(multiply(frames[w], rotor), inverse(frames[v]))
        assert congruence(link, lifts[v]) == lifts[w]
        assert congruence(inverse(link), lifts[w]) == lifts[v]
        result[v, w] = link
    return result


def product(links, path, varied_edge=None, generator=ZERO):
    loop, tangent = I, ZERO
    for v, w in pairwise(path):
        edge = (v, w)
        if edge in links:
            link = links[edge]
            delta = multiply(generator, link) if edge == varied_edge else ZERO
        else:
            edge = (w, v)
            link = inverse(links[edge])
            delta = scale(multiply(link, generator), -1) if edge == varied_edge else ZERO
        tangent = add(multiply(delta, loop), multiply(link, tangent))
        loop = multiply(link, loop)
    return loop, tangent


def energy(loop):
    return 1 - trace(loop)**2 / 4


def physical_trace(loop):
    basis = (I, X, scale(J, -1), Z)
    return sum(pauli_coefficients(congruence(loop, value))[i]
               for i, value in enumerate(basis))


def derivatives(links, path, edges):
    rows = []
    for edge in edges:
        loop, tangent = product(links, path, edge, J)
        # X and Z represent the coefficients of iX and iZ.
        for coefficient in (X, Z):
            assert trace(product(links, path, edge, coefficient)[1]) == 0
        rows.append(-trace(loop) * trace(tangent) / 2)
    return tuple(rows)


def check_gauge(links, path):
    gauges = (matrix(1, 1, 0, 1), J, matrix(1, 0, 2, 1), K)
    moved_lifts = [congruence(gauge, lift) for gauge, lift in zip(gauges, lifts)]
    moved = {(v, w): multiply(multiply(gauges[w], link), inverse(gauges[v]))
             for (v, w), link in links.items()}
    signed = dict(links)
    signed[path[:2]] = scale(signed[path[:2]], -1)
    loop = product(links, path)[0]
    gauge = gauges[path[0]]
    assert product(moved, path)[0] == multiply(multiply(gauge, loop), inverse(gauge))
    assert all(congruence(link, moved_lifts[v]) == moved_lifts[w]
               for (v, w), link in moved.items())
    assert energy(product(moved, path)[0]) == energy(loop)
    assert energy(product(signed, path)[0]) == energy(loop)
    assert energy(product(links, tuple(reversed(path)))[0]) == energy(loop)
    assert energy(product(links, path[1:] + path[1:2])[0]) == energy(loop)


def main():
    path = tuple(record["route"])
    triangle = {}
    for name, rotor in (("flat", I), ("rotating", K), ("half_turn", J), ("minus_I", scale(I, -1))):
        rotors = {(0, 1): I, (1, 2): I, (2, 0): rotor}
        links = spin_links(rotors)
        forward_traces = [str(trace(congruence(links[v, w], states[v]))) for v, w in pairwise(path)]
        assert forward_traces == record["cases"]["flat"]["forward_normalization"]
        loop = product(links, path)[0]
        assert loop == rotor
        lorentz_trace = physical_trace(loop)
        assert lorentz_trace == trace(loop)**2
        if name in record["cases"]:
            assert str(lorentz_trace) == record["cases"][name]["physical_lorentz_trace"]
        variation = derivatives(rotors, path, rotors)
        assert variation == ((Q(24, 25),) * 3 if name == "rotating" else (0, 0, 0))
        check_gauge(links, path)
        triangle[name] = dict(energy=energy(loop), lorentz_trace=lorentz_trace, axial_derivatives=variation)

    faces = ((0, 1, 2, 0), (0, 1, 3, 0), (0, 2, 1, 3, 0))
    rotors = {(0, 1): J, (0, 2): I, (2, 1): K, (0, 3): I, (3, 1): inverse(K)}
    pinned_loops = [product(spin_links(rotors), face)[0] for face in faces[:2]]
    pinned_variations = [derivatives(rotors, face, ((0, 1),))[0] for face in faces[:2]]
    assert pinned_variations == [Q(24, 25), Q(-24, 25)]
    assert [energy(loop) for loop in pinned_loops] == [Q(9, 25)] * 2
    assert [physical_trace(loop) for loop in pinned_loops] == [Q(64, 25)] * 2
    pinned = dict(axial_derivatives=pinned_variations, total_energy=Q(18, 25),
                  lorentz_traces=[physical_trace(loop) for loop in pinned_loops])

    rotors[0, 1] = I
    links = spin_links(rotors)
    loops = [product(links, face)[0] for face in faces]
    assert loops == [inverse(K), K, multiply(K, K)]
    lorentz_traces = [physical_trace(loop) for loop in loops]
    assert lorentz_traces == [Q(36, 25), Q(36, 25), Q(196, 625)]
    weights = (14, 14, 25)
    face_rows = [derivatives(rotors, face, rotors) for face in faces]
    weighted = [tuple(weight * entry for entry in row) for weight, row in zip(weights, face_rows)]
    assert all(any(row) for row in weighted)
    assert all(sum(column) == 0 for column in zip(*weighted))
    for face in faces:
        check_gauge(links, face)
    free = dict(weights=weights, edges=list(rotors), weighted_axial_derivatives=weighted,
                lorentz_traces=lorentz_traces,
                total_energy=sum(weight * energy(loop) for weight, loop in zip(weights, loops)))
    print(json.dumps(dict(triangle=triangle, pinned=pinned, all_free=free), indent=2, default=str))


if __name__ == "__main__":
    main()
