"""Projective compatibility of two consecutive geodesic right joins."""

from collections import Counter
from functools import lru_cache
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

from sympy import ImmutableMatrix, Poly, QQ, Rational, expand, eye, radsimp, sqrt, symbols


jet = run_path(str(Path(__file__).with_name("native-qian-orbit-right-join-replay.py")))
difference = jet["difference"]
metric = jet["metric"]
metric_derivative = jet["metric_derivative"]
connection_pairing = jet["christoffel_pair"]
add = jet["add"]
scale = jet["scale"]
rotations = tuple(product(range(3), (1, -1), (1, -1)))
field = QQ.algebraic_field(sqrt(6))
x = symbols("x")


def rotate(rotation, vector):
    shift, first, second = rotation
    signs = (first, second, first * second)
    return tuple(sign * vector[(index - shift) % 3] for index, sign in enumerate(signs))


@lru_cache(maxsize=4)
def orbit(parameter):
    leading = (parameter, 1, -parameter - 1)
    quadratic = (-Fraction(parameter**2 + parameter + 1, 3),) * 3
    return tuple((rotate(rotation, leading), rotate(rotation, quadratic)) for rotation in rotations)


def interpolate(values):
    at_zero, at_one, at_negative_one = values[:3]
    linear = (at_one - at_negative_one) / 2
    quadratic = (at_one + at_negative_one - 2 * at_zero) / 2
    if len(values) == 3:
        return quadratic, linear, at_zero
    at_two = values[3]
    cubic = (at_two - 4 * quadratic - 2 * linear - at_zero) / 6
    return cubic, quadratic, linear - cubic, at_zero


def field_element(parts):
    rational, irrational = parts
    return field.convert(rational) + field.convert(irrational) * field.unit


def join_polynomials(start, midpoint, end):
    quadratic_values = []
    cubic_values = []
    for parameter in (0, 1, -1, 2):
        vertices = orbit(parameter)
        (a, a_second), (b, b_second), (c, c_second) = (vertices[index] for index in (start, midpoint, end))
        incoming, outgoing = difference(b, a), difference(c, b)
        incoming_second = difference(b_second, a_second)
        outgoing_second = difference(c_second, b_second)
        connection = add(connection_pairing(outgoing, incoming),
                         scale(-1, connection_pairing(incoming, outgoing)))
        cubic = add(metric(incoming_second, outgoing), metric(incoming, outgoing_second),
                    metric_derivative(b, incoming, outgoing), scale(Fraction(1, 2), connection))
        quadratic_values.append(field_element(metric(incoming, outgoing)))
        cubic_values.append(field_element(cubic))
    return (Poly.from_list(interpolate(quadratic_values[:3]), x, domain=field),
            Poly.from_list(interpolate(cubic_values), x, domain=field))


def reverse(poly, degree):
    return Poly.from_list([poly.nth(index) for index in range(degree + 1)], x, domain=field)


def compatible_factor(first, second, first_cubic, second_cubic):
    leading = first.gcd(second)
    if leading.degree() == 0:
        return leading
    obstruction = second.exquo(leading) * first_cubic - first.exquo(leading) * second_cubic
    return leading.gcd(obstruction)


def candidate_paths():
    joins = {indices: join_polynomials(*indices)
             for indices in product(range(12), repeat=3) if len(set(indices)) == 3}
    finite = []
    at_infinity = []
    checked = 0
    for a, b, c, d in product(range(12), repeat=4):
        if (a, b, c) not in joins or (b, c, d) not in joins:
            continue
        checked += 1
        first, first_cubic = joins[a, b, c]
        second, second_cubic = joins[b, c, d]
        factor = compatible_factor(first, second, first_cubic, second_cubic)
        if factor.degree() > 0:
            finite.append(((a, b, c, d), factor.monic()))
        if first.nth(2) == second.nth(2) == 0:
            at_origin = compatible_factor(reverse(first, 2), reverse(second, 2),
                                          reverse(first_cubic, 3), reverse(second_cubic, 3))
            if at_origin.nth(0) == 0:
                at_infinity.append((a, b, c, d))
    assert checked == 12 * 11 * 10 * 10
    return finite, at_infinity


@lru_cache(maxsize=1)
def metric_at_origin():
    coordinates = ImmutableMatrix(symbols("w0 w1 w2"))
    ones = ImmutableMatrix([1, 1, 1])
    summed = sum(coordinates)
    radius_squared = coordinates.dot(coordinates)
    # Terms of degrees 1 and 2 of cos(latitude)^2 in the sphere chart.
    latitude_linear = summed / 2
    latitude_quadratic = (radius_squared - summed**2) / 4
    reciprocal = (Rational(4, 3) - Rational(16, 9) * (latitude_linear + latitude_quadratic)
                  + Rational(64, 27) * latitude_linear**2)
    half_secant_squared = (Rational(1, 2) + reciprocal / 4
                            - sqrt(6) / 3 * (1 - 2 * (latitude_linear + latitude_quadratic) / 3
                                              + 2 * latitude_linear**2 / 3))
    latitude_gradient = ones + coordinates
    # Terms through degree 2 of g. Higher terms in these products do not enter below.
    metric_jet = (half_secant_squared * (eye(3) + coordinates * coordinates.T)
                  + (Rational(1, 2) - half_secant_squared) * reciprocal / 4
                  * latitude_gradient * latitude_gradient.T)
    origin = dict.fromkeys(coordinates, 0)
    at_origin = metric_jet.subs(origin)
    first = tuple(metric_jet.diff(v).subs(origin) for v in coordinates)
    second = tuple(tuple(metric_jet.diff(v, w).subs(origin) for w in coordinates) for v in coordinates)
    return at_origin, first, second


def directional(derivatives, vector):
    return sum((component * tensor for component, tensor in zip(vector, derivatives)), ImmutableMatrix.zeros(3))


@lru_cache(maxsize=1)
def connection_at_origin():
    metric_zero, first, second = metric_at_origin()
    inverse_metric = metric_zero.inv().applyfunc(lambda entry: expand(radsimp(entry)))

    def lowered(derivative, i, j):
        return ImmutableMatrix([(derivative[i][k, j] + derivative[j][i, k] - derivative[k][i, j]) / 2
                                for k in range(3)])

    indices = tuple(product(range(3), repeat=2))
    gamma = {(i, j): (inverse_metric * lowered(first, i, j)).applyfunc(expand) for i, j in indices}
    derivative = tuple({(i, j): (inverse_metric * (lowered(second[k], i, j) - first[k] * gamma[i, j]))
                       .applyfunc(expand) for i, j in indices} for k in range(3))
    return gamma, derivative


def connection_form(tensor, first, second):
    return sum((a * b * tensor[i, j] for i, a in enumerate(first) for j, b in enumerate(second)),
               ImmutableMatrix.zeros(3, 1))


def log_jet(base, difference_jet):
    gamma, derivative = connection_at_origin()
    leading, linear, quadratic = difference_jet
    correction = connection_form(gamma, leading, leading).applyfunc(expand)

    def gamma_derivative(vector):
        return sum((component * connection_form(tensor, leading, leading)
                    for component, tensor in zip(vector, derivative)), ImmutableMatrix.zeros(3, 1))

    second = (quadratic + connection_form(gamma, leading, linear) + gamma_derivative(base) / 2
              + (gamma_derivative(leading) + connection_form(gamma, leading, correction)) / 6)
    return leading, (linear + correction / 2).applyfunc(expand), second.applyfunc(expand)


@lru_cache(maxsize=None)
def moving_orbit(slope):
    # Substitute x=slope*epsilon in the exact Cayley chart.
    leading = (0, 1, -1)
    linear = (slope - Rational(1, 3), -Rational(1, 3), -slope - Rational(1, 3))
    quadratic = tuple(-slope / 3 - Rational(2, 3) * component for component in leading)
    return tuple(tuple(ImmutableMatrix(rotate(rotation, vector)) for vector in (leading, linear, quadratic))
                 for rotation in rotations)


@lru_cache(maxsize=None)
def quartic_pairing(path, slope):
    return fourth_order_pairing(*(moving_orbit(slope)[index] for index in path))


def fourth_order_pairing(start, mid, end):
    incoming = tuple(-vector for vector in log_jet(mid[0], tuple(a - b for a, b in zip(start, mid))))
    outgoing = log_jet(mid[0], tuple(c - b for c, b in zip(end, mid)))
    zero, first, second = metric_at_origin()
    metric_linear = directional(first, mid[0])
    metric_quadratic = (directional(first, mid[1])
                        + directional(tuple(directional(tensor, mid[0]) for tensor in second), mid[0]) / 2)
    metrics = (zero, metric_linear, metric_quadratic)

    def pairing(order):
        return expand(sum(u.dot(g * v) for i, u in enumerate(incoming) for j, v in enumerate(outgoing)
                          for k, g in enumerate(metrics) if i + j + k == order))

    assert pairing(0) == pairing(1) == 0, (pairing(0), pairing(1))
    return pairing(2)


def check_obstruction():
    finite, infinity = candidate_paths()
    assert Counter(factor.as_expr() for _, factor in finite) == {
        x: 48, x + 1: 48, x**2 + x + 1: 6, x**2 + 3*x + 3: 6,
        x**2 + x + Rational(1, 3): 6, x**2 - x + 1: 6,
    }
    assert len(infinity) == 48
    surviving = [path for path, factor in finite if factor.nth(0) == 0]
    fourth_order = Counter()
    for path in surviving:
        first, first_cubic = join_polynomials(*path[:3])
        second, second_cubic = join_polynomials(*path[1:])
        assert first.nth(1) != 0 and second.nth(1) != 0
        slope = expand(-first_cubic.nth(0) / first.nth(1)).simplify()
        assert expand(second.nth(1) * slope + second_cubic.nth(0)) == 0
        first_residual = quartic_pairing(path[:3], slope)
        second_residual = quartic_pairing(path[1:], slope)
        obstruction = expand(radsimp(first_residual / first.nth(1) - second_residual / second.nth(1)))
        fourth_order[obstruction] += 1
    positive_differences = {
        4 + 2*sqrt(6): 6, (28 + 10*sqrt(6))/9: 6,
        1 + 2*sqrt(6): 3, 7 + 2*sqrt(6): 3,
        (47 + 14*sqrt(6))/9: 3, (103 + 34*sqrt(6))/9: 3,
    }
    expected = Counter({sign * value: count for value, count in positive_differences.items() for sign in (-1, 1)})
    assert fourth_order == expected, fourth_order
    print("Verified 13,200 path patterns and all 48 representative fourth-order obstructions.")


def check_latitude_branch():
    path = (0, 4, 1, 6)
    leading = (0, 1, -1)
    zero = ImmutableMatrix.zeros(3, 1)
    root_six = sqrt(6)
    coefficient = 5 - 2 * root_six
    basis = tuple(tuple(int(i == j) for i in range(3)) for j in range(3))
    for start, end, address in zip(path, path[1:] + path[:1], (30030, 1155, 30030, 1155)):
        axis, = (axis for axis in jet["trigrams"] if jet["native"]["gate_address"](axis) == address)
        assert all(jet["rotate"](axis, rotate(rotations[start], vector)) == rotate(rotations[end], vector)
                   for vector in basis)
    vertices = [ImmutableMatrix(rotate(rotations[index], leading)) for index in path]
    points = [(point, zero, zero) for point in vertices]
    assert fourth_order_pairing(*points[:3]) == coefficient / 2
    points = [(point, zero, ImmutableMatrix(rotate(rotations[index], (Rational(3, 2), 0, 0))))
              for index, point in zip(path, vertices)]
    for index, expected in enumerate((0, 0, coefficient, coefficient)):
        assert fourth_order_pairing(*(points[(index + offset) % 4] for offset in range(3))) == expected

    # The round chord to the common endpoint has squared length 2. Every full orbit leg has length squared >= 2.
    assert (vertices[-1] - vertices[0]).dot(vertices[-1] - vertices[0]) == 2
    side_vectors = [b - a for a, b in zip(vertices, vertices[1:] + vertices[:1])]
    assert [v.dot(v) for v in side_vectors] == [6, 2, 6, 2]
    assert side_vectors[0] == -side_vectors[2] and side_vectors[1] == -side_vectors[3]
    full_orbit = [ImmutableMatrix(rotate(rotation, leading)) for rotation in rotations]
    assert min((a - b).dot(a - b) for a, b in product(full_orbit, repeat=2) if a != b) == 2
    print("Verified the variable-latitude branch coefficient, both closure defects and endpoint chord test.")


def check_meridional_branch():
    y = symbols("y")
    seed = (x, 1, -1 + y)
    metric_zero, metric_first, _ = metric_at_origin()
    gamma, _ = connection_at_origin()
    path = (2, 7, 3, 5)
    vertices = [ImmutableMatrix(rotate(rotations[index], seed)) for index in path]
    a = (5 - 2 * sqrt(6)) / 3
    cubic_at_zero = (sqrt(6) - 2) * (y - 2) * (y**2 - y + 1) / 9
    slopes = []
    for index, (start, mid, end) in enumerate(zip(vertices, vertices[1:], vertices[2:])):
        incoming = mid - start
        outgoing = end - mid
        quadratic = expand(incoming.dot(metric_zero * outgoing))
        connection = (incoming.dot(metric_zero * connection_form(gamma, outgoing, outgoing))
                      - outgoing.dot(metric_zero * connection_form(gamma, incoming, incoming))) / 2
        cubic = (incoming.dot(directional(metric_first, mid) * outgoing) + connection).subs(x, 0)
        expected = (-a*x*(x-y+1), -a*x*(x-1))[index]
        assert expand(quadratic - expected) == 0
        assert expand(cubic - (-1)**index*cubic_at_zero) == 0
        slopes.append(((-cubic / quadratic.diff(x)).subs(x, 0)).simplify())
    assert (slopes[1] - slopes[0]).subs(y, 0).simplify() == 0
    assert (slopes[1] - slopes[0]).diff(y).subs(y, 0).simplify() == (4 + 2*sqrt(6))/3
    assert 2*(Rational(39, 100)*Rational(99, 100)-Rational(11, 200))**2 / Rational(17, 1000) > 12
    print("Verified the second latitude branch and the rational clock-gap estimate.")


if __name__ == "__main__":
    check_obstruction()
    check_latitude_branch()
    check_meridional_branch()
