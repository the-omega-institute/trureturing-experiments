"""Exact finite calculations for native weak-leg limits on the arc body."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

from sympy import Matrix, Rational, expand, eye, simplify, sqrt, symbols


jet = run_path(str(Path(__file__).with_name("native-qian-transverse-axes-replay.py")))
identity = eye(3)
cycle = Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
half_turn = Matrix.diag(1, -1, -1)
group = tuple(Matrix.diag(a, b, a*b)*rotation
              for a, b, rotation in product((1, -1), (1, -1), (identity, cycle, cycle.T)))
n = Matrix([1, 1, 1])
tetrahedron = tuple(Matrix([a, b, a*b]) for a, b in product((1, -1), repeat=2))
octahedron = tuple(sign*identity[:, index] for sign, index in product((1, -1), range(3)))
root_six = sqrt(6)
angular_factor = (5-2*root_six)/6
metric_matrix = angular_factor*identity + (Rational(1, 2)-angular_factor)*n*n.T/3


def finite_stabilizer(vertex):
    return [g for g in group if g != identity and g*vertex == vertex]


def scalar(parts):
    rational, radical = parts
    return expand(rational + root_six*radical)


def inner(left, right):
    return expand(left.dot(metric_matrix*right))


def check_consecutive_collapse():
    pairings = Counter()
    for vertex, target in product(tetrahedron, repeat=2):
        if vertex == target:
            continue
        direction = vertex.cross(metric_matrix*(target-vertex)).applyfunc(expand)
        assert not direction.is_zero_matrix
        for turn in finite_stabilizer(vertex):
            pairings[inner(turn.T*direction, direction)] += 1
    assert pairings == {
        -Rational(485, 54) + 11*root_six/3: 12,
        -Rational(29, 486) + root_six/81: 6,
        -Rational(103, 162) + 7*root_six/27: 6,
    }
    assert all(value != 0 for value in pairings)
    print("Excluded consecutive collapsed tetrahedral legs in all 24 limits.")


def check_separated_collapse():
    opposite_pair_counts = []
    for vertices in (octahedron, tetrahedron):
        count = 0
        for vertex, target in product(vertices, repeat=2):
            if vertex == target:
                continue
            direction = vertex.cross(metric_matrix*(target-vertex)).applyfunc(expand)
            assert not direction.is_zero_matrix
            if expand(direction.dot(target)) != 0:
                continue
            turns = finite_stabilizer(vertex)
            for first, last, bridge in product(turns, turns, [g for g in group if g*vertex == target]):
                offset = (identity-first+vertex*vertex.T).inv()*direction
                last_direction = (bridge*(last-identity)*offset).applyfunc(expand)
                assert expand(last_direction.dot(last_direction)-direction.dot(direction)) == 0
                if last_direction != -direction:
                    continue
                assert last == first.T and (bridge*first.T).trace() == -1
                assert last_direction == -direction
                count += 1
        opposite_pair_counts.append(count)
    assert opposite_pair_counts == [0, 24]
    print("No octahedral opposite weak legs and 24 tetrahedral forms (H X, X, P H X, P X).")


def angle_coefficients(start, middle, end):
    incoming, outgoing = middle-start, end-middle
    cubic = (scalar(jet["derivative"](middle, incoming, outgoing))
             + (scalar(jet["connection"](outgoing, incoming))-scalar(jet["connection"](incoming, outgoing)))/2)
    return inner(incoming, outgoing), expand(cubic)


def check_tetrahedral_pairing_branches():
    weak_scale, azimuth = symbols("b x")
    for vertex in (n, Matrix([1, 1, -1])):
        conjugator = Matrix.diag(*vertex)
        weak = vertex.cross(half_turn*vertex)
        for turn in (conjugator*cycle*conjugator, conjugator*cycle.T*conjugator):
            offset = (identity-turn+vertex*vertex.T).inv()*(weak+azimuth*vertex.cross(weak))
            seed = vertex+weak_scale*offset
            path = (turn*seed, seed, half_turn*turn*seed, half_turn*seed)
            coeffs = [angle_coefficients(*path[index:index+3]) for index in (0, 1)]
            flat = [expand(a/weak_scale) for a, _ in coeffs]
            linear = [expand(a/weak_scale) for _, a in coeffs]
            assert all(q.subs(azimuth, 0) == 0 for q in flat)
            assert all(q.diff(azimuth).subs({azimuth: 0, weak_scale: 0}) != 0 for q in flat)
            slopes = [(-c/q.diff(azimuth)).subs(azimuth, 0) for q, c in zip(flat, linear)]
            gap = slopes[1]-slopes[0]
            if vertex == n:
                assert simplify(gap.subs(weak_scale, 0)) == 0
                assert simplify(gap.diff(weak_scale).subs(weak_scale, 0)) == (256-16*root_six)/75
            else:
                assert simplify(gap.subs(weak_scale, 0)) == -(8+4*root_six)/3
    print("Verified both nonzero analytic right-join branch gaps for antiparallel collapse.")


if __name__ == "__main__":
    check_consecutive_collapse()
    check_separated_collapse()
    check_tetrahedral_pairing_branches()
