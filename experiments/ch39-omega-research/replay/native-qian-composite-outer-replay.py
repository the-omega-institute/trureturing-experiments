"""Check the added Qian cases with a half-turn on an outer segment."""

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from sympy import Matrix, Poly, expand, gcd, eye, simplify


DIRECT = run_path(str(Path(__file__).with_name("native-qian-no-jet-replay.py")))
AUTO, SCAN, CERT = (DIRECT[key] for key in ("AUTO", "SCAN", "CERT"))
X, Y, N, G = (SCAN[key] for key in ("X", "Y", "N", "G"))
Z, D = AUTO["Z"], AUTO["D"]
FIELD = SCAN["FIELD"]
I = eye(3)
ROTATIONS = list(CERT["tetrahedral_actions"]())
ORIGINAL = list(AUTO["GATES"].values())
MIXED = [(h, k) for h, k in product(range(1, 12), repeat=2)
         if ROTATIONS[h] not in ORIGINAL or ROTATIONS[k] not in ORIGINAL]


def affine(value):
    return Poly(value.subs(Y, 1), X, domain=FIELD)


def plane_candidates(first, product_action, effective, plane, offset):
    vertex = plane[0] * X + plane[1] * Y
    a, c = (first - I) * vertex, (product_action - first) * vertex
    d = a + c
    aa, cc, dd = a.dot(G * a), c.dot(G * c), d.dot(G * d)
    condition = (first - effective) * vertex * dd - (aa - cc) * d
    equations = [expand(a.dot(G * c)), *(expand(x) for x in condition)]
    common = Poly(0, X, domain=FIELD)
    for equation in equations:
        common = common.gcd(affine(equation))
    assert not common.is_zero
    forbidden = [aa, cc, aa - cc]
    if offset:
        forbidden.append(sum(d))
    exceptional = Poly(1, X, domain=FIELD)
    for f in forbidden:
        exceptional *= affine(f)
    common = common.sqf_part()
    admissible = common.exquo(common.gcd(exceptional))
    if offset:
        assert admissible.degree() == 0
    parameters = [(root, 1) for root in admissible.all_roots(radicals=True) if root.is_real]
    infinity = {X: 1, Y: 0}
    if all(f.subs(infinity) == 0 for f in equations) and all(f.subs(infinity) != 0 for f in forbidden):
        parameters.append((1, 0))
    for x, y in parameters:
        yield vertex.subs({X: x, Y: y}).applyfunc(simplify)


def check_nonautomatic():
    count = 0
    for h, k in MIXED:
        first, last = ROTATIONS[h], ROTATIONS[k]
        product_action = last * first
        chord_height = N.T * (product_action - I)
        if chord_height == N.T * 0:
            continue
        for index, effective in enumerate(ROTATIONS):
            offset_height = N.T * (first + effective - I - product_action)
            if offset_height == N.T * 0:
                assert N.T * (first - I) == N.T * 0 or N.T * (product_action - first) == N.T * 0
            else:
                assert not list(plane_candidates(first, product_action, effective, offset_height.nullspace(), True))
            for seed in plane_candidates(first, product_action, effective, chord_height.nullspace(), False):
                a, c = (first - I) * seed, (product_action - first) * seed
                assert simplify(N.dot(a.cross(c))) != 0
                assert DIRECT["exact_rows"](first, last, effective, seed).rank() == 2
                for slot, action in (("first", effective), ("last", product_action * effective.T)):
                    outer, middle = SCAN["length_residual"](first, last, slot, action, seed)
                    assert simplify(outer) == 0 and CERT["enclose"](middle)[0] > 0
                print("Nonautomatic half-turn candidate:", h, k, index, tuple(seed))
                count += 1
    assert count == 12


def verify_pencil(first, last, expected):
    product_action = last * first
    edge_factor = (93 - 36 * AUTO["S"]) / 194
    assert 0 < edge_factor < 1
    solutions = {}
    for index, effective in enumerate(ROTATIONS):
        pencil = first - effective - Z * (product_action - I)
        determinant = expand(pencil.det())
        if determinant:
            assert Poly(Z * (Z - 1) * (Z + 1), Z).rem(Poly(determinant, Z).sqf_part()).is_zero
            continue
        crosses = [pencil.row(i).cross(pencil.row(j)).T for i, j in combinations(range(3), 2)]
        drop = Poly(gcd([entry for cross in crosses for entry in cross]), Z).sqf_part()
        assert Poly(Z * (Z - 1), Z).rem(drop).is_zero
        seed = next(cross for cross in crosses if any(cross))
        divisor = Poly(gcd(list(seed)), Z)
        seed = seed.applyfunc(lambda x: Poly(x, Z).exquo(divisor).as_expr())
        assert (pencil * seed).applyfunc(expand) == Matrix.zeros(3, 1)
        a, c = (first - I) * seed, (product_action - first) * seed
        right = Poly(a.dot(G * c), Z, domain=FIELD).monic()
        if index == expected[0]:
            assert right == Poly((Z + 1) * (Z + D), Z, domain=FIELD).monic()
            solutions[index] = (seed, -AUTO["RATIO"])
        elif index == expected[1]:
            assert right == Poly((Z - 1) * (Z**3 + D*Z**2 - D*Z - D), Z, domain=FIELD).monic()
            solutions[index] = (seed, -AUTO["cubic_root"]())
        else:
            # The displayed quadratic has negative discriminant, e(e−4).
            assert right.degree() == 0 or right == Poly(Z**2 - edge_factor*Z + edge_factor, Z, domain=FIELD)
    assert set(solutions) == set(expected)
    return solutions


def check_automatic():
    cases = {(h, k) for h, k in MIXED if N.T * (ROTATIONS[k] * ROTATIONS[h] - I) == N.T * 0}
    inverse = {(h, k) for h, k in cases if ROTATIONS[k] * ROTATIONS[h] == I}
    assert len(cases) == 15 and inverse == {(1, 1), (2, 2), (3, 3)}
    action_index = {tuple(rotation): index for index, rotation in enumerate(ROTATIONS)}
    cycle = Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
    covered = set(inverse)
    for h, k, indices in ((1, 6, (6, 11)), (1, 11, (11, 6))):
        first, last = ROTATIONS[h], ROTATIONS[k]
        orbit = set()
        for turn in (I, cycle, cycle.T):
            a, c = turn * first * turn.T, turn * last * turn.T
            orbit.add((action_index[tuple(a)], action_index[tuple(c)]))
            orbit.add((action_index[tuple(c.T)], action_index[tuple(a.T)]))
        assert len(orbit) == 6 and covered.isdisjoint(orbit)
        covered.update(orbit)
        for index, (seed, parameter) in verify_pencil(first, last, indices).items():
            vertex = tuple(AUTO["point"](coordinate, parameter) for coordinate in seed)
            for slot in ("first", "last"):
                # A nonzero interval denominator in residual also certifies
                # projective rank two for the leading right and clock rows.
                for sign, bound in zip((1, -1), AUTO["residual"](vertex, ROTATIONS[index], slot, first, last)):
                    lo = Fraction(bound.lo * 1000 // 1, 1000)
                    hi = Fraction(-((-bound.hi * 1000) // 1), 1000)
                    assert lo * hi > 0
                    print("Automatic half-turn candidate:", h, k, index, slot, sign, lo, hi)
    assert covered == cases


if __name__ == "__main__":
    check_automatic()
    check_nonautomatic()
