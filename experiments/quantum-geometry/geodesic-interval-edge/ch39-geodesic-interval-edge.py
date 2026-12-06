"""Check the short-edge polar correction in a two-polarization vacuum wave."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path


markings = run_path(str(
    Path(__file__).resolve().parents[1]
    / "world-operator-holonomy-markings"
    / "ch39-world-operator-holonomy-markings.py"
))
IDENTITY = markings["IDENTITY"]
METRIC = markings["METRIC"]
diagonal = markings["diagonal"]
multiply = markings["multiply"]
subtract = markings["subtract"]
null_rotation = markings["null_rotation"]
boost = markings["boost"]
is_lorentz = markings["is_lorentz"]

ORDER = 5
ZERO = diagonal(0, 0, 0, 0)


def add(left, right):
    return tuple(tuple(a + b for a, b in zip(row, other)) for row, other in zip(left, right))


def scale(coefficient, matrix):
    return tuple(tuple(coefficient * entry for entry in row) for row in matrix)


def adjoint(matrix):
    return multiply(METRIC, multiply(tuple(zip(*matrix)), METRIC))


def multiply_series(left, right):
    result = []
    for degree in range(ORDER + 1):
        coefficient = ZERO
        for index in range(degree + 1):
            coefficient = add(coefficient, multiply(left[index], right[degree - index]))
        result.append(coefficient)
    return result


def identity_series():
    return [IDENTITY] + [ZERO] * ORDER


def power_near_identity(series, exponent):
    correction = [subtract(series[0], IDENTITY), *series[1:]]
    assert correction[0] == ZERO
    result = identity_series()
    power = identity_series()
    coefficient = Fraction(1)
    for n in range(1, ORDER + 1):
        power = multiply_series(power, correction)
        coefficient *= (exponent - n + 1) / n
        result = [add(a, scale(coefficient, b)) for a, b in zip(result, power)]
    return result


def polar(series):
    metric_square = multiply_series(list(map(adjoint, series)), series)
    assert metric_square[0] == IDENTITY
    return multiply_series(series, power_near_identity(metric_square, Fraction(-1, 2)))


def screen_block(matrix, null_diagonal):
    return (
        (null_diagonal, 0, 0, 0),
        (0, null_diagonal, 0, 0),
        (0, 0, *matrix[0]),
        (0, 0, *matrix[1]),
    )


def jacobi_series(tide, tide_derivative):
    zero = diagonal(0, 0)
    coefficients = [zero, diagonal(1, 1)]
    for n in range(ORDER):
        forcing = multiply(tide, coefficients[n])
        if n:
            forcing = add(forcing, multiply(tide_derivative, coefficients[n - 1]))
        coefficients.append(scale(Fraction(1, (n + 1) * (n + 2)), forcing))
    return [screen_block(matrix, int(n == 0)) for n, matrix in enumerate(coefficients[1:])]


def check():
    tide = diagonal(1, -1)
    tide_derivative = ((0, 1), (1, 0))
    jacobi = jacobi_series(tide, tide_derivative)
    commutator = subtract(multiply(tide, tide_derivative), multiply(tide_derivative, tide))
    expected = screen_block(scale(Fraction(1, 720), commutator), 0)

    # Along the central geodesic the Brinkmann null frame is parallel.
    world_derivative = power_near_identity(jacobi, Fraction(-1))
    edge = polar(world_derivative)
    assert edge == identity_series()[:-1] + [expected]
    assert expected[2][3] == Fraction(1, 360)
    assert expected[3][2] == Fraction(-1, 360)
    assert polar(jacobi_series(tide, diagonal(0, 0))) == identity_series()

    reverse = polar(list(map(adjoint, world_derivative)))
    assert multiply_series(edge, reverse) == identity_series()
    assert multiply_series(list(map(adjoint, edge)), edge) == identity_series()

    left_frame = null_rotation(Fraction(2, 3), Fraction(-1, 5))
    right_frame = boost(Fraction(3, 2))
    assert is_lorentz(left_frame) and is_lorentz(right_frame)
    changed = [multiply(left_frame, multiply(term, adjoint(right_frame))) for term in world_derivative]
    expected_changed = [multiply(left_frame, multiply(term, adjoint(right_frame))) for term in edge]
    assert polar(changed) == expected_changed
    changed_reverse = polar(list(map(adjoint, changed)))
    assert multiply_series(expected_changed, changed_reverse) == identity_series()

    # The recursion bounds each coefficient in the full Jacobi series by one in
    # row-sum norm. The tail after degree five cannot cancel the skew term.
    h = Fraction(1, 1000)
    difference = sum(h**k * (matrix[3][2] - matrix[2][3]) for k, matrix in enumerate(jacobi))
    tail = 2 * h**6 / (1 - h)
    assert difference == h**5 / 180
    assert difference - tail > 0
    print("The polar edge first differs from parallel transport at degree five, with screen entry 1/360.")
    print("The sign at h=1/1000 survives the analytic Jacobi tail bound.")
    print("Rational independent Lorentz frame changes and edge reversal preserve the result through degree five.")


if __name__ == "__main__":
    check()
