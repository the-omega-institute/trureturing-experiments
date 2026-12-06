"""Exact algebra for the short native triple with a collapsing middle leg."""

from collections import Counter
from itertools import combinations, permutations, product

from sympy import Matrix, Poly, QQ, cancel, expand, fraction, gcd, groebner, hessian, limit
from sympy import rem, resultant, simplify, solve, sqrt, symbols, together


def check_orbit_chords():
    coordinate = list(map(Matrix, [(1, 0, 0), (-1, 0, 0), (0, 1, 0),
                                   (0, -1, 0), (0, 0, 1), (0, 0, -1)]))
    diagonal = list(map(Matrix, [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]))
    for orbit, expected in [(coordinate, 2), (diagonal, 0)]:
        vertex, *neighbors = orbit
        perpendicular = [(first, second) for first, second in combinations(neighbors, 2)
                         if (first - vertex).dot(second - vertex) == 0]
        assert len(perpendicular) == expected
        for first, second in perpendicular:
            assert first == -second
            assert (first - vertex).dot(first - vertex) == 2


def check_overlap_and_jacobian():
    x, y, z = symbols("x y z")
    scaled_y, scaled_z = symbols("Y Z")
    initial = Matrix([x, y, z])
    after_middle = Matrix([x, -y, -z])
    transverse_square = y**2 + z**2
    scale = {y: x**5 * scaled_y, z: x**3 * scaled_z}

    def overlap(first, second):
        return 1 - initial.dot(initial) + first.dot(second)

    for first_sign, last_sign in product((-1, 1), repeat=2):
        departure = Matrix([first_sign * z, x, first_sign * y])
        arrival = Matrix([last_sign * z, -x, -last_sign * y])
        c1 = overlap(departure, initial)
        c2 = overlap(initial, after_middle)
        c3 = overlap(after_middle, arrival)
        first = y * (x + first_sign * z) - transverse_square * c1
        last = y * (x + last_sign * z) - transverse_square * c3
        assert expand(overlap(departure, after_middle) - c1 * c2 + 2 * first) == 0
        assert expand(overlap(initial, arrival) - c2 * c3 + 2 * last) == 0
        if first_sign != last_sign:
            continue
        assert expand(overlap(departure, arrival) - (1 - 2 * (x**2 + y**2))) == 0
        u = (x**2 - first_sign * x * z) / (1 - transverse_square)
        endpoint = 1 - 2 * (x**2 + y**2) - (1 - 2 * transverse_square) * (1 - u)**2
        assert simplify(endpoint + 2 * first_sign * x * z - 2 * z**2
                        + 2 * transverse_square * u + (1 - 2 * transverse_square) * u**2) == 0
        first_limit = limit((first / x**6).subs(scale), x, 0)
        endpoint_limit = limit((-endpoint / x**4).subs(scale), x, 0)
        assert first_limit == scaled_y - scaled_z**2
        assert endpoint_limit == 2 * first_sign * scaled_z + 1
        jacobian = Matrix([first_limit, endpoint_limit]).jacobian([scaled_y, scaled_z])
        assert jacobian.det() == 2 * first_sign


def check_rational_slope_curve():
    slope_y, slope_z, homogenizer = symbols("s w h")
    square = slope_y**2 + slope_z**2
    overlap = slope_y * (1 + slope_z) / square
    denominator = 1 + square - slope_z - slope_y - slope_y * slope_z
    quartic = (-slope_y**4 + slope_y**2 * slope_z**2 + slope_y**2 * slope_z
               - slope_y * slope_z**2 + slope_y + slope_z**4 - slope_z**3 - slope_z**2)
    eliminated = square * ((1 + overlap) * denominator
                           - 2 * (1 + slope_y**2 - square * overlap**2))
    assert simplify(eliminated - quartic) == 0
    jacobian_ideal = groebner([quartic, quartic.diff(slope_y), quartic.diff(slope_z)],
                             slope_y, slope_z, domain=QQ)
    assert list(jacobian_ideal) == [slope_y - 1, slope_z - 1]
    assert hessian(quartic, (slope_y, slope_z)).subs({slope_y: 1, slope_z: 1}).det() == -48
    projective = Poly(quartic, slope_y, slope_z).homogenize(homogenizer).as_expr()
    infinity_polynomial = projective.subs({slope_z: 1, homogenizer: 0})
    assert gcd(infinity_polynomial, infinity_polynomial.diff(slope_y)) == 1
    assert projective.subs({slope_y: 1, slope_z: 0, homogenizer: 0}) == -1
    offset, direction = symbols("j t")
    quadratic_a = direction**4 + direction**2 - 1
    quadratic_b = 3 * direction**3 + direction**2 + 3 * direction - 4
    quadratic_c = 2 * direction**2 + 4 * direction - 4
    projection = quartic.subs({slope_y: 1 + offset, slope_z: 1 + direction * offset})
    assert expand(projection - offset**2 * (quadratic_a * offset**2
                                            + quadratic_b * offset + quadratic_c)) == 0
    discriminant = direction * (direction**2 - direction + 1) * (
        direction**3 - 9 * direction**2 + 17 * direction - 8)
    assert expand(quadratic_b**2 - 4 * quadratic_a * quadratic_c - discriminant) == 0
    assert gcd(discriminant, discriminant.diff(direction)) == 1
    assert rem(direction**3 - 9 * direction**2 + 17 * direction - 8,
               direction**2 - direction + 1, direction) == 8 * direction


IDENTITY = (1, 2, 3)
ENDPOINT_HALF_TURN = (-1, -2, 3)


def tetrahedral_actions():
    return [
        tuple(sign * entry for sign, entry in zip(signs, indices))
        for indices, signs in product(((1, 2, 3), (3, 1, 2), (2, 3, 1)),
                                      product((-1, 1), repeat=3))
        if signs[0] * signs[1] * signs[2] == 1
    ]


def act(action, vector):
    return Matrix([(1 if entry > 0 else -1) * vector[abs(entry) - 1] for entry in action])


def route_equations(first, second, direction, radius):
    vertices = [act(action, direction) for action in (IDENTITY, first, second, ENDPOINT_HALF_TURN)]
    deficits = {
        (i, j): expand((vertices[j] - vertices[i]).dot(vertices[j] - vertices[i]) / 2)
        for i, j in combinations(range(4), 2)
    }
    a, b, c = (deficits[i, i + 1] for i in range(3))
    equations = Matrix([
        a + b - deficits[0, 2] - radius * a * b,
        b + c - deficits[1, 3] - radius * b * c,
        a + b + c - deficits[0, 3] - radius * (a * b + a * c + b * c) + radius**2 * a * b * c,
    ])
    return deficits, equations


def check_comparable_legs():
    slope, transverse, radius = symbols("t z R", real=True)
    direction = Matrix([1, slope, transverse])
    small_root = (3 - sqrt(5)) / 2
    observed = Counter()
    singular = set()
    actions = set(tetrahedral_actions()) - {IDENTITY, ENDPOINT_HALF_TURN}
    for first, second in permutations(sorted(actions), 2):
        deficits, equations = route_equations(first, second, direction, radius)
        leading = [expand(eq.subs({radius: 0, transverse: 0})) for eq in equations]
        nonzero = next((eq for eq in leading if eq != 0), None)
        assert nonzero is not None
        for root in solve(nonzero, slope):
            if not (root.is_real and 0 < root <= 1):
                continue
            if any(simplify(eq.subs(slope, root)) != 0 for eq in leading):
                continue
            point = {radius: 0, transverse: 0, slope: root}
            assert all(simplify(value.subs(point)) > 0 for value in deficits.values())
            determinant = simplify(equations.jacobian([slope, transverse, radius]).subs(point).det())
            if determinant == 0:
                singular.add((first, second))
            else:
                observed[root, simplify(determinant**2)] += 1
    assert observed == {(1, 16**2): 8, (small_root, expand((200 - 88 * sqrt(5))**2)): 4}

    canonical = ((3, 1, 2), (-3, -1, 2))
    swap = (2, 1, 3)
    reverse_transverse = (1, 2, -3)
    conjugates = {canonical}
    for transform in (swap, reverse_transverse):
        conjugates |= {
            tuple(tuple(act(transform, act(action, transform))) for action in pair)
            for pair in conjugates
        }
    assert singular == conjugates
    deficits, equations = route_equations(*canonical, direction, radius)
    assert expand(equations[0] - equations[1]) == 0
    scale = cancel(solve(equations[0], radius)[0])
    endpoint = fraction(cancel(equations[2].subs(radius, scale)))[0]
    point = {slope: 1, transverse: 0}
    assert endpoint.subs(point) == 0
    slope_derivative = -endpoint.diff(transverse).subs(point) / endpoint.diff(slope).subs(point)
    assert slope_derivative == -QQ(1, 3)
    assert simplify((scale.diff(transverse) + slope_derivative * scale.diff(slope)).subs(point)) == -QQ(2, 3)

    swapped = tuple(tuple(act(swap, act(action, swap))) for action in canonical)
    _, swapped_equations = route_equations(*swapped, direction, radius)
    swapped_scale = solve(swapped_equations[0], radius)[0]
    slope_curve = (-slope**4 + slope**2 * transverse**2 + slope**2 * transverse
                   - slope * transverse**2 + slope + transverse**4 - transverse**3 - transverse**2)
    assert cancel(swapped_equations[2].subs(radius, swapped_scale)
                  - slope_curve / (slope**2 + transverse**2)) == 0


def check_collapsing_legs():
    slope, transverse, radius = symbols("t z R", real=True)
    direction = Matrix([1, slope, transverse])
    origin = {slope: 0, transverse: 0, radius: 0}
    signs = [(1, 2 * second_sign, 3 * third_sign)
             for second_sign, third_sign in product((-1, 1), repeat=2)]

    def representative(first, second):
        pairs = set()
        for sign in signs:
            a = tuple(act(sign, act(first, sign)))
            b = tuple(act(sign, act(second, sign)))
            pairs.add((a, b))
            pairs.add((tuple(act(ENDPOINT_HALF_TURN, b)), tuple(act(ENDPOINT_HALF_TURN, a))))
        return min(pairs)

    representatives = Counter()
    actions = set(tetrahedral_actions()) - {IDENTITY, ENDPOINT_HALF_TURN}
    for first, second in permutations(sorted(actions), 2):
        _, equations = route_equations(first, second, direction, radius)
        if all(eq.subs(origin) == 0 for eq in equations):
            representatives[representative(first, second)] += 1
    assert representatives == {
        ((-3, -1, 2), (-1, 2, -3)): 8,
        ((-3, -1, 2), (3, -1, -2)): 4,
        ((-2, -3, 1), (-1, 2, -3)): 8,
        ((-2, -3, 1), (2, 3, 1)): 4,
        ((1, -2, -3), (-1, 2, -3)): 1,
    }
    for index, (first, second) in enumerate(sorted(representatives)):
        _, equations = route_equations(first, second, direction, radius)
        scale = solve(equations[0], radius)[0]
        remaining_corner = cancel(equations[1].subs(radius, scale))
        endpoint = cancel(equations[2].subs(radius, scale))
        if index < 3:
            corner_num = fraction(remaining_corner)[0]
            endpoint_num = fraction(endpoint)[0]
            projection = Poly(resultant(corner_num, endpoint_num, slope), transverse)
            valuation = min(degree[0] for degree, _ in projection.terms())
            assert valuation in (3, 4)
            assert all(coefficient != 0 for degree, coefficient in projection.terms()
                       if degree[0] == valuation)
            corner_axis = Poly(corner_num.subs(transverse, 0), slope)
            assert 0 < min(degree[0] for degree, _ in corner_axis.terms())
        elif index == 3:
            assert remaining_corner == 0
            assert equations[0].subs(origin) == 0
            deficits, _ = route_equations(first, second, direction, radius)
            assert [deficits[i, i + 1].subs(origin) for i in range(3)] == [1, 0, 1]
        else:
            assert remaining_corner == 0
            assert cancel(endpoint - 4 * (transverse**2 - slope**2) / (1 + slope**2)) == 0
            for sign in (-1, 1):
                assert limit(scale.subs(transverse, sign * slope), slope, 0) == QQ(1, 2)


if __name__ == "__main__":
    check_orbit_chords()
    check_overlap_and_jacobian()
    check_rational_slope_curve()
    check_comparable_legs()
    check_collapsing_legs()
    print("Verified the orbit chords, both local branches, and their rational slope quartic.")
