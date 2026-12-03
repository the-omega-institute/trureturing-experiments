"""Exact finite AF-GUT state sums and an Arb check of the common actual zero."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import json

from flint import acb, arb, ctx


SQUARED_RADIUS = 867
CUTOFF = 804
ZERO_INDEX = 11431
SOURCE_COMMIT = "2d48dbdf42b65b85a2349181e2fc4b24c6b4be4f"
BOOK_COMMIT = "544460107002790d42b65a2ec64fbfea8485be33"
# (multiplicity, weak dimension, 6Y) in the all-left Weyl convention
WEYL = ((3, 2, 1), (3, 1, -4), (3, 1, 2), (1, 2, -3), (1, 1, 6))
SIGNS = (-1, 1)
STATES = tuple(product(SIGNS, repeat=2))
POLE, A, B, C, D = 11, 0, 9, 2, 4
LEFT_LOOP = (POLE, A, C, POLE)
RIGHT_LOOP = (POLE, B, D, POLE)
WINDING_LOOP = LEFT_LOOP + RIGHT_LOOP[1:]


def chord_squared(v, w):
    return sum((a - b)**2 for a, b in zip(v, w))


def determinant(a, b, c, d):
    u, v, w = (tuple(x - y for x, y in zip(point, a)) for point in (b, c, d))
    return sum(u[i] * (v[(i+1) % 3] * w[(i+2) % 3] -
                      v[(i+2) % 3] * w[(i+1) % 3]) for i in range(3))


def directed_edges(loop):
    return zip(loop, loop[1:])


def weak_exponent(x, u, v):
    """Exponent of the unit quaternion i. Reversing a link conjugates it."""
    edge = tuple(sorted((u, v)))
    exponent = {(A, C): 1, (D, B): x}.get(edge, 0)
    return exponent if u < v else -exponent


def weak_trace(x, loop):
    exponent = sum(weak_exponent(x, u, v) for u, v in directed_edges(loop))
    return (1, 0, -1, 0)[exponent % 4]


def clock_address(loop, vertices):
    first = second = 0
    for u, v in directed_edges(loop):
        length = chord_squared(vertices[u], vertices[v])
        if length in (724, 804):
            # The outer orbit is the permutation orbit of (1, 5, 29).
            direction = 1 if sorted(vertices[u]) == [1, 5, 29] else -1
            assert (sorted(vertices[u]) == [1, 5, 29]) != (
                sorted(vertices[v]) == [1, 5, 29])
            first += direction * (length == 724)
            second += direction * (length == 804)
    return first, second


def action_fourier_terms(x, faces, vertices):
    """Coefficients of the real Weyl trace, with cosines indexed by (p,q)."""
    terms = Counter()
    for face in faces:
        loop = face + (face[0],)
        weak = weak_trace(x, loop)
        p, q = clock_address(loop, vertices)
        for copies, dimension, charge in WEYL:
            terms[charge*p, charge*q] += copies * dimension * (weak if dimension == 2 else 1)
    return +terms


def certify_geometry():
    vertices = tuple(v for v in product(range(30), repeat=3)
                     if sum(x*x for x in v) == SQUARED_RADIUS)
    edges = {edge for edge in combinations(range(len(vertices)), 2)
             if chord_squared(*(vertices[i] for i in edge)) <= CUTOFF}
    triangles = [t for t in combinations(range(len(vertices)), 3)
                 if all(e in edges for e in combinations(t, 2))]
    tetrahedra = ((POLE, A, B, C), (POLE, A, B, D))
    six_volumes = [determinant(*(vertices[i] for i in t)) for t in tetrahedra]
    assert six_volumes == [352, -624]
    faces = sorted({f for t in tetrahedra for f in combinations(sorted(t), 3)})
    assert (len(vertices), len(edges), len(triangles)) == (19, 135, 529)
    assert set(faces) <= set(triangles) and len(faces) == 7
    all_marks = [[weak_trace(x, t + (t[0],)) for t in triangles] for x in SIGNS]
    assert all_marks[0] == all_marks[1]
    assert all(weak_trace(x, WINDING_LOOP) == x for x in SIGNS)
    assert all(weak_trace(x, LEFT_LOOP) == 0 for x in SIGNS)

    spatial_edges = {e for t in tetrahedra for e in combinations(sorted(t), 2)}
    scalar_action = []
    for y in SIGNS:
        h = {v: int(v == (C if y == 1 else D)) for v in (POLE, A, B, C, D)}
        assert h[C] - h[D] == y
        # At most one end of each link has nonzero H. Unitary transport
        # gives the squared covariant difference h[u]+h[v] in this case.
        kinetic = sum(h[u] + h[v] for u, v in spatial_edges)
        scalar_action.append(kinetic + sum((norm - 1)**2 for norm in h.values()))
    assert scalar_action == [7, 7]

    assert sum(n*d for n, d, _ in WEYL) == 15
    hypercharge_trace = sum(n*d*Fraction(q, 6)**2 for n, d, q in WEYL)
    weak_generator_trace = sum(n*Fraction(1, 2) for n, d, _ in WEYL if d == 2)
    color_generator_trace = sum(d*Fraction(1, 2) for n, d, _ in WEYL if n == 3)
    angle = weak_generator_trace / (weak_generator_trace + hypercharge_trace)
    assert (hypercharge_trace, weak_generator_trace, color_generator_trace, angle) == (
        Fraction(10, 3), 2, 2, Fraction(3, 8))

    terms = [action_fourier_terms(x, faces, vertices) for x in SIGNS]
    assert terms[0] == terms[1]
    # There is an identity weak triangle with exactly one clock edge of length 724.
    clock_loop = (POLE, A, B, POLE)
    assert clock_address(clock_loop, vertices) == (1, 0)
    assert all(weak_trace(x, clock_loop) == 1 for x in SIGNS)
    assert terms[0][1, 0] >= 6

    return {
        "shell_counts": [len(vertices), len(edges), len(triangles)],
        "tetrahedra": [[list(vertices[i]) for i in t] for t in tetrahedra],
        "oriented_six_volumes": six_volumes,
        "identical_triangle_conjugacy_classes": len(triangles),
        "weyl_traces_Y_weak_color": list(map(str, (hypercharge_trace, weak_generator_trace,
                                                    color_generator_trace))),
        "ultraviolet_weak_angle": str(angle),
        "positive_clock_cosine_coefficient": terms[0][1, 0],
        "common_on_support_Higgs_phase": scalar_action[0],
    }


def certify_zero():
    ctx.prec = 160
    rho = acb.zeta_zero(ZERO_INDEX)
    assert rho.real == arb(1)/2
    assert arb("11089.73646463452975") < rho.imag < arb("11089.73646463452977")

    def angle(chord):
        return (1 - arb(chord)/(2*SQUARED_RADIUS)).acos()

    cosine = ((angle(724) - angle(244))*rho.imag).cos()
    assert arb("-0.661275") < cosine < arb("-0.661274")
    return {
        "positive_zero_index": ZERO_INDEX,
        "ordinate_interval": ["11089.73646463452975", "11089.73646463452977"],
        "cosine_of_common_724_clock_interval": ["-0.661275", "-0.661274"],
    }


def certify_partitions():
    real_results = []
    phase_results = []
    for sign in SIGNS[::-1]:
        multiplicities = {(x, y): 2 + sign*x*y for x, y in STATES}
        state_sum = sum(multiplicities.values())
        assert state_sum == 8 and set(multiplicities.values()) == {1, 3}
        weights = {s: Fraction(m, state_sum) for s, m in multiplicities.items()}
        for axis in (0, 1):
            assert {a: sum(w for s, w in weights.items() if s[axis] == a)
                    for a in SIGNS} == dict.fromkeys(SIGNS, Fraction(1, 2))
        mixed = sum(x*y*weights[x, y] for x, y in STATES)
        assert mixed == Fraction(sign, 2)
        real_results.append({"multiplicities_lexicographic": list(multiplicities.values()),
                             "mixed_connected_response": str(mixed)})

        # Divide out the common 1/sqrt(2) in exp(i*sign*pi*x*y/4)
        # and represent Gaussian integers by (real, imaginary).
        phases = {(x, y): (1, sign*x*y) for x, y in STATES}
        state_sum = tuple(map(sum, zip(*phases.values())))
        assert state_sum == (4, 0)
        for axis in (0, 1):
            for value in SIGNS:
                assert tuple(map(sum, zip(*(phase for s, phase in phases.items()
                                            if s[axis] == value)))) == (2, 0)
        mixed = tuple(sum(x*y*phases[x, y][part] for x, y in STATES) for part in (0, 1))
        assert mixed == (0, 4*sign)
        phase_results.append({"mixed_connected_response": "i" if sign == 1 else "-i"})
    return {"same_action_positive_measures": real_results,
            "same_counting_measure_distinct_actions": phase_results}


def main():
    results = {"evidence": "exact integer and rational enumeration and an Arb enclosure",
               "source_commit": SOURCE_COMMIT, "book_commit": BOOK_COMMIT,
               **certify_geometry(), **certify_zero(), **certify_partitions()}
    print(json.dumps(results, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
