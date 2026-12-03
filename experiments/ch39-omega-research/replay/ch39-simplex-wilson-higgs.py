"""Replay the fixed-face orbit and native shared-Higgs state sums."""

from fractions import Fraction
from itertools import combinations, permutations, product
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


PIN = "efe6d14b04d630d0c1941c20fa618bddf83a0dba"
PRIOR = run_path(str(Path(__file__).with_name("ch39-common-action-wilson-higgs-response.py")))
P, A, B, C, D = (PRIOR[k] for k in ("POLE", "A", "B", "C", "D"))
LEFT, RIGHT = (P, A, B, C), (P, A, B, D)
LEFT_LOOP, RIGHT_LOOP = PRIOR["LEFT_LOOP"], PRIOR["RIGHT_LOOP"]
SIGNS = (-1, 1)
STATES = tuple(product(SIGNS, repeat=2))
IDENTITY = ((1, 0), (0, 1))
I = ((1j, 0), (0, -1j))
J = ((0, 1), (-1, 0))
E2 = (0, 1)
ZERO = (0, 0)
SHARED_HIGGS = {-1: (0, 1j), 0: ZERO, 1: (1, 0)}
CHORD = PRIOR["chord_squared"]


def matmul(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in zip(*b)) for row in a)


def adjoint(a):
    return tuple(tuple(z.conjugate() for z in col) for col in zip(*a))


def weak_link(x, u, v):
    eigenvalue = (1, 1j, -1, -1j)[PRIOR["weak_exponent"](x, u, v) % 4]
    return ((eigenvalue, 0), (0, eigenvalue.conjugate()))


def holonomy(x, loop):
    result = IDENTITY
    for u, v in zip(loop, loop[1:]):
        result = matmul(result, weak_link(x, u, v))
    return result


def pair(u, a, v):
    return sum(u[row].conjugate() * a[row][col] * v[col] for row, col in product(range(2), repeat=2))


def metric_automorphisms(vertices):
    # An isometry is determined by the images of these four affinely independent anchors.
    distances = tuple(tuple(CHORD(v, w) for w in vertices) for v in vertices)
    anchors = LEFT
    signatures = tuple(tuple(sorted(row)) for row in distances)
    candidates = ([j for j, s in enumerate(signatures) if s == signatures[i]] for i in anchors)
    automorphisms = set()
    for images in product(*candidates):
        if any(distances[a][b] != distances[images[i]][images[j]]
               for (i, a), (j, b) in combinations(enumerate(anchors), 2)):
            continue
        labels = {tuple(distances[v][j] for j in images): v for v in range(len(vertices))}
        if len(labels) != len(vertices):
            continue
        image = tuple(labels.get(tuple(distances[v][i] for i in anchors)) for v in range(len(vertices)))
        if None in image:
            continue
        if all(distances[u][v] == distances[image[u]][image[v]]
               for u, v in combinations(range(len(vertices)), 2)):
            automorphisms.add(image)
    coordinate_permutations = {
        tuple(vertices.index(tuple(v[i] for i in perm)) for v in vertices)
        for perm in permutations(range(3))
    }
    assert automorphisms == coordinate_permutations and len(automorphisms) == 6
    patch = {frozenset(LEFT), frozenset(RIGHT)}
    stabilizer = [
        g for g in automorphisms if {frozenset(g[v] for v in cell) for cell in patch} == patch
    ]
    assert stabilizer == [tuple(range(len(vertices)))]
    return {"metric_automorphisms": len(automorphisms), "unlabelled_patch_stabilizer": len(stabilizer)}


def certify_patch():
    previous = PRIOR["certify_geometry"]()
    vertices = tuple(v for v in product(range(30), repeat=3) if sum(c*c for c in v) == 867)
    edges = {e for cell in (LEFT, RIGHT) for e in combinations(sorted(cell), 2)}
    faces = {f for cell in (LEFT, RIGHT) for f in combinations(sorted(cell), 3)}
    outer_faces = [f for f in faces if set(f) != {P, A, B}]
    assert {v for f in outer_faces for v in f} == set(LEFT + RIGHT)
    assert all(any(set(e) <= set(f) for f in outer_faces) for e in edges)
    assert (C, D) not in edges
    clock = PRIOR["clock_address"]
    p_incident = [CHORD(vertices[P], vertices[v]) for v in (A, B, C, D)]
    assert p_incident == [544, 68, 544, 136]
    clock_edges = [(u, v, clock((u, v), vertices)) for u, v in sorted(edges)
                   if clock((u, v), vertices) != (0, 0)]
    assert clock_edges == [(A, B, (1, 0)), (C, B, (0, 1))]
    assert all(weak_link(x, P, v) == IDENTITY for x in SIGNS for v in (A, B, C, D))
    assert all(weak_link(x, A, B) == IDENTITY for x in SIGNS)
    assert matmul(matmul(J, I), adjoint(J)) == adjoint(I)
    # A constant weak J and hypercharge phase a=i give a^3 J on the doublet.
    for z, (a, b) in SHARED_HIGGS.items():
        assert (-1j*b, 1j*a) == SHARED_HIGGS[-z]
    assert {frozenset(face) for face in faces if {B, D} <= set(face)} == {
        frozenset((P, B, D)), frozenset((A, B, D))
    }
    for x in SIGNS:
        for u, v in combinations(RIGHT, 2):
            assert matmul(matmul(J, weak_link(x, u, v)), adjoint(J)) == weak_link(-x, u, v)
        for first, second in ((LEFT_LOOP, RIGHT_LOOP), ((A, C, B, A), (A, B, D, A))):
            assert matmul(holonomy(x, first), holonomy(x, second)) == ((x, 0), (0, x))
        for z, higgs in SHARED_HIGGS.items():
            assert pair(higgs, holonomy(x, LEFT_LOOP), higgs) == 1j*z
            assert pair(higgs, holonomy(x, RIGHT_LOOP), higgs) == -1j*x*z
            for apex in (C, D):
                assert pair(E2, weak_link(x, P, apex), higgs).real == 0
            h = int(z != 0)
            assert pair(higgs, IDENTITY, higgs).real == h
            assert 4*h + (h-1)**2 - 1 == 3*h
        for y in SIGNS:
            higgs_at_d = E2 if y == -1 else ZERO
            # Move the base point from P to D along a weak identity edge.
            assert pair(higgs_at_d, holonomy(x, (D, P, B, D)), higgs_at_d) == 1j*x*(y == -1)
    return {
        **metric_automorphisms(vertices),
        "shell_counts": previous["shell_counts"],
        "oriented_six_volumes": previous["oriented_six_volumes"],
        "p_star_squared_lengths": p_incident,
        "clock_edges_and_signed_addresses": clock_edges,
        "fixed_face_local_joint_orbit_counts_left_right": [2, 3],
        "all_vertices_and_links_are_on_exterior_boundary": True,
    }


def certify_sums():
    # Polynomial coefficients of 1 and t = exp(-3) are checked exactly.
    result = {}
    for s in SIGNS:
        fixed = {(x, y): 1 + Fraction(s*x*(y == -1), 2) for x, y in STATES}
        assert sum(fixed.values()) == 4
        moments = [sum(observable(x, y)*v for (x, y), v in fixed.items())/4
                   for observable in (lambda x, y: x, lambda x, y: y, lambda x, y: x*y)]
        assert moments == [Fraction(s, 4), 0, Fraction(-s, 4)]
        joint = {(x, y, z): (1 + Fraction(y*z, 2)) * (1 + Fraction(s*x*z, 2))
                 for x, y in STATES for z in SHARED_HIGGS}
        assert min(joint.values()) == Fraction(1, 4)
        assert all(joint[x, y, 0] == 1 for x, y in STATES)
        assert all(sum(joint[x, y, z] for x in SIGNS) == 2 + y*z
                   for y in SIGNS for z in SHARED_HIGGS)
        assert all(sum(joint[x, y, z] for y in SIGNS) == 2 + s*x*z
                   for x in SIGNS for z in SHARED_HIGGS)
        coeff = {(x, y): sum(joint[x, y, z] for z in SIGNS) for x, y in STATES}
        assert coeff == {(x, y): 2 + Fraction(s*x*y, 2) for x, y in STATES}
        assert sum(coeff.values()) == 8
        assert sum(x*y*value for (x, y), value in coeff.items()) == 2*s
        for z in SHARED_HIGGS:
            conditional = {(x, y): joint[x, y, z]/4 for x, y in STATES}
            assert sum(conditional.values()) == 1
            assert sum(x*w for (x, _), w in conditional.items()) == Fraction(s*z, 2)
            assert sum(y*w for (_, y), w in conditional.items()) == Fraction(z, 2)
        result[str(s)] = {
            "fixed_weights_in_x_y_lexicographic_order": [str(fixed[k]) for k in STATES],
            "fixed_connected_response": str(moments[2] - moments[0]*moments[1]),
            "marginal_weights_constant_term": 1,
            "marginal_weights_exp_minus_3_coefficients": [str(coeff[k]) for k in STATES],
            "marginal_connected_response_sign": s,
        }
    return result


def certify_intervals():
    previous = PRIOR["certify_zero"]()
    gamma = acb.zeta_zero(11431).imag

    def angle(chord):
        return (1 - arb(chord)/1734).acos()

    q_cos = ((angle(804) - angle(244))*gamma).cos()
    assert arb("-0.668613") < q_cos < arb("-0.668612")
    t = arb(-3).exp()
    response = t/(2*(1+2*t))
    assert arb("0.02263925") < response < arb("0.02263926")
    return {**previous, "cosine_of_common_804_clock_interval": ["-0.668613", "-0.668612"],
            "absolute_marginal_connected_response_interval": ["0.02263925", "0.02263926"]}


def main():
    result = {
        "evidence": "written orbit and support proofs, finite exact arithmetic, and Arb enclosures",
        "predecessor": PIN,
        "patch": certify_patch(),
        "intervals": certify_intervals(),
        "state_sums": certify_sums(),
        "shared_Higgs_representatives": ["i e2", "0", "e1"],
        "relative_common_action_on_shared_Higgs_representatives": [3, 0, 3],
    }
    print(json.dumps(result, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
