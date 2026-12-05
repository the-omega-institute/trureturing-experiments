"""Enumerate nondegenerate angular-chord Qian limits with a native comparison leg."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

from fractions import Fraction

from sympy import Matrix, Poly, QQ, Rational, expand, eye, linear_eq_to_matrix, linsolve, simplify, sqrt, symbols


REPLAY = Path(__file__).with_name("native-bridge-comparison-leg-replay.py")
GUARDS = Path(__file__).with_name("native-short-guard-register-replay.py")
CERT = run_path(str(REPLAY))
GATE = run_path(str(GUARDS))
G = CERT["G"]
N = CERT["N"]
FIELD = QQ.algebraic_field(CERT["SQRT_6"])
X, Y = symbols("x y")


def gate_rotations():
    axes = [tuple(int(i == j) for i in range(3)) for j in range(3)]
    for trigram in GATE["TRIGRAMS"]:
        columns = [Matrix(e) + Matrix(GATE["displacement"](trigram, e)) for e in axes]
        yield GATE["gate_address"](trigram), Matrix.hstack(*columns)


def metric(left, right):
    return expand(left.dot(G * right))


def candidate_lines(first, last, plane):
    vertex = plane[0] * X + plane[1] * Y
    a = (first - eye(3)) * vertex
    c = (last * first - first) * vertex
    chord = a + c
    right = metric(a, c)
    assert right != 0
    chord_squared = metric(chord, chord)
    length_difference = metric(a, a) - metric(c, c)
    nonzero = [metric(a, a), metric(c, c), length_difference, sum(a), N.dot(a.cross(c))]

    def admissible(x, y):
        return all(simplify(term.subs({X: x, Y: y})) != 0 for term in nonzero)

    for slot, native in product(("first", "last"), CERT["tetrahedral_actions"]()):
        waypoint = native * vertex if slot == "first" else native.T * last * first * vertex
        conditions = (first * vertex - waypoint) * chord_squared - length_difference * chord
        common = Poly(right.subs(Y, 1), X, domain=FIELD)
        for term in conditions:
            common = common.gcd(Poly(expand(term).subs(Y, 1), X, domain=FIELD))
        for x in common.sqf_part().all_roots(radicals=True):
            if x.is_real and admissible(x, 1):
                yield slot, native, vertex.subs({X: x, Y: 1}).applyfunc(simplify)
        at_infinity = {X: 1, Y: 0}
        if (right.subs(at_infinity) == 0 and admissible(1, 0)
                and all(simplify(term.subs(at_infinity)) == 0 for term in conditions)):
            yield slot, native, vertex.subs(at_infinity).applyfunc(simplify)


def scan():
    counts = Counter()
    candidates = []
    for (h, first), (k, last) in product(gate_rotations(), repeat=2):
        plane = (N.T * (last * first - eye(3))).nullspace()
        if len(plane) == 3:
            counts["automatically angular"] += 1
            continue
        counts["nonautomatic plane"] += 1
        for slot, native, vertex in candidate_lines(first, last, plane):
            candidates.append((h, k, slot, native, vertex))
    assert counts == {"automatically angular": 16, "nonautomatic plane": 48}
    assert len(candidates) == 24
    pairs = {(h, k) for h, k, *_ in candidates}
    assert len(pairs) == 12
    for pair in pairs:
        records = [(slot, tuple(vertex)) for h, k, slot, _, vertex in candidates if (h, k) == pair]
        assert sorted(slot for slot, _ in records) == ["first", "last"]
        assert len({line for _, line in records}) == 1
    return counts, candidates


def address_classes(candidates):
    gates = dict(gate_rotations())
    cycle = Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
    remaining = {(h, k) for h, k, *_ in candidates}
    classes = []

    def address(rotation):
        return next(key for key, gate in gates.items() if gate == rotation)

    while remaining:
        initial = min(remaining)
        orbit = {initial}
        visits = [initial]
        for h, k in visits:
            first, last = gates[h], gates[k]
            moves = ((address(cycle * first * cycle.T), address(cycle * last * cycle.T)),
                     (address(last.T), address(first.T)))
            for move in moves:
                if move not in orbit:
                    orbit.add(move)
                    visits.append(move)
        assert orbit <= remaining
        remaining.difference_update(orbit)
        classes.append(orbit)
    return classes


def length_residual(first, last, slot, native, vertex):
    derivative = CERT["metric_derivative"]
    connection = CERT["connection"]
    physical = CERT["physical"]
    length = CERT["length_correction"]
    first_end = first * vertex
    endpoint = last * first_end
    waypoint = native * vertex if slot == "first" else native.T * endpoint
    a, c = first_end - vertex, endpoint - first_end
    p, q = waypoint - vertex, endpoint - waypoint
    length_a, length_c = sqrt(physical(a, a)), sqrt(physical(c, c))
    assert physical(p, p) == physical(c, c) and physical(q, q) == physical(a, a)

    m = (G * a).cross(G * c).applyfunc(simplify)
    meridian = -sqrt(Rational(2, 3)) * N
    f = (CERT["SQRT_6"] - 2) / 4
    factor = (1 / sqrt(2 * CERT["D"]) - 1) * (-1 / (2 * f))
    projection = physical(m, meridian) / physical(m, m)
    delta = (simplify((physical(a, a) - physical(c, c)) * factor * projection / 3)
             * m).applyfunc(simplify)
    middle_length = sqrt(physical(delta, delta))

    pivot = next(i for i in range(3) if vertex[i] != 0)
    variables = iter((X, Y))
    seed = Matrix([0 if i == pivot else next(variables) for i in range(3)])
    first_end1 = first * seed
    endpoint1 = last * (first_end1 + delta)
    waypoint1 = native * seed if slot == "first" else native.T * endpoint1
    a1, c1 = first_end1 - seed, endpoint1 - first_end1 - delta
    p1, q1 = waypoint1 - seed, endpoint1 - waypoint1
    right = p.dot(G * q1) + q.dot(G * p1) + derivative(waypoint, p, q)
    right += (connection(q, p) - connection(p, q)) / 2
    clock = a.dot(a1) + c.dot(c1) - p.dot(p1) - q.dot(q1)
    matrix, target = linear_eq_to_matrix([expand(right), expand(clock)], X, Y)
    matrix, target = matrix.applyfunc(simplify), target.applyfunc(simplify)
    solution, = linsolve((matrix, target), X, Y)
    coefficients = dict(zip((X, Y), solution))
    residual = (length(a, a1, vertex, first_end, length_a) + length(c, c1, first_end, endpoint, length_c)
                - length(p, p1, vertex, waypoint, length_c) - length(q, q1, waypoint, endpoint, length_a))
    residual = simplify(residual.subs(coefficients, simultaneous=True))
    assert not residual.free_symbols
    return residual, middle_length


def check_representatives(candidates):
    classes = address_classes(candidates)
    assert sorted(map(len, classes)) == [6, 6]
    representatives = ((55, 1155), (1155, 55))
    assert all(sum(rep in group for rep in representatives) == 1 for group in classes)
    gates = dict(gate_rotations())
    for h, k, slot, native, vertex in candidates:
        if (h, k) not in representatives:
            continue
        outer, middle = length_residual(gates[h], gates[k], slot, native, vertex)
        for seed_sign in (1, -1):
            lo, hi = CERT["enclose"](seed_sign * outer + middle)
            lower = Fraction(lo * 100 // 1, 100)
            upper = Fraction(hi * 100 // 1 + 1, 100)
            assert lower * upper > 0
            print(h, k, slot, seed_sign, lower, upper)


if __name__ == "__main__":
    counts, candidates = scan()
    print(dict(counts))
    check_representatives(candidates)
