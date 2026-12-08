"""Replay four symplectic corrections with exact Laurent coefficients."""

from fractions import Fraction


SIZE = 4
MAX_POWER = 6
ZERO = tuple((0,) * SIZE for _ in range(SIZE))
IDENTITY = tuple(tuple(int(i == j) for j in range(SIZE)) for i in range(SIZE))
SYMPLECTIC = (
    (0, 0, 1, 0),
    (0, 0, 0, 1),
    (-1, 0, 0, 0),
    (0, -1, 0, 0),
)


def scale_matrix(matrix, factor):
    return tuple(tuple(factor * entry for entry in row) for row in matrix)


def add_matrix(left, right):
    return tuple(tuple(a + b for a, b in zip(row, other)) for row, other in zip(left, right))


def multiply_matrix(left, right):
    columns = tuple(zip(*right))
    return tuple(
        tuple(sum(a * b for a, b in zip(row, column)) for column in columns)
        for row in left
    )


def clean(series):
    return {degree: coefficient for degree, coefficient in series.items() if coefficient != ZERO}


def add(left, right, factor=1):
    result = left.copy()
    for degree, coefficient in right.items():
        result[degree] = add_matrix(result.get(degree, ZERO), scale_matrix(coefficient, factor))
    return clean(result)


def multiply(left, right):
    result = {}
    for (left_power, left_time), left_matrix in left.items():
        for (right_power, right_time), right_matrix in right.items():
            power = left_power + right_power
            if power <= MAX_POWER:
                degree = power, left_time + right_time
                coefficient = multiply_matrix(left_matrix, right_matrix)
                result[degree] = add_matrix(result.get(degree, ZERO), coefficient)
    return clean(result)


def commutator(left, right):
    return add(multiply(left, right), multiply(right, left), -1)


def transpose(series):
    return {degree: tuple(zip(*matrix)) for degree, matrix in series.items()}


def time_derivative(series):
    return {(power, time - 1): scale_matrix(matrix, time)
            for (power, time), matrix in series.items() if time}


def order(series):
    return min(power for power, _ in series)


def split_generator(series):
    # In real canonical coordinates the diagonal Nambu block commutes with J.
    conjugated = multiply(multiply({(0, 0): SYMPLECTIC}, series), {(0, 0): SYMPLECTIC})
    diagonal = {degree: scale_matrix(matrix, Fraction(1, 2))
                for degree, matrix in add(series, conjugated, -1).items()}
    return diagonal, add(series, diagonal, -1)


def solve_sylvester(diagonal, off_diagonal, speeds):
    # For X anticommuting with J, [diag(c,c) J, X] = J (diag(c,c) X + X diag(c,c)).
    # The leading inverse therefore divides each entry of -J times the residual
    # by its speed sum. Higher coefficients account for the full diagonal block.
    doubled_speeds = speeds + speeds
    solution = {}
    for power in range(order(off_diagonal) + 1, MAX_POWER + 1):
        residual = add(off_diagonal, commutator(diagonal, solution), -1)
        for (radial_degree, time), matrix in residual.items():
            if radial_degree == power - 1:
                rotated = multiply_matrix(SYMPLECTIC, matrix)
                solution[power, time] = tuple(
                    tuple(-value / (doubled_speeds[i] + doubled_speeds[j])
                          for j, value in enumerate(row))
                    for i, row in enumerate(rotated)
                )
    residual = add(commutator(diagonal, solution), off_diagonal, -1)
    assert all(power >= MAX_POWER for power, _ in residual)
    return solution


def exponential(series, sign):
    assert order(series) > 0
    result = term = {(0, 0): IDENTITY}
    degree = 1
    while term:
        term = multiply(term, series)
        factor = Fraction(sign, degree)
        term = {key: scale_matrix(matrix, factor) for key, matrix in term.items()}
        result = add(result, term)
        degree += 1
    return result


def verify_frame(frame):
    # In (q+ip,q-ip) coordinates the doubled signature pulls back to 2iJ.
    metric = {(0, 0): SYMPLECTIC}
    assert multiply(multiply(transpose(frame), metric), frame) == metric


def fixture(speeds):
    c1, c2 = speeds
    principal = (
        (0, 0, c1, 0), (0, 0, 0, c2), (-c1, 0, 0, 0), (0, -c2, 0, 0),
    )
    # Bounded diagonal species mixing and a polynomial off-diagonal jet.
    return {
        (-1, 0): principal,
        (0, 0): ((0, 2, 1, 3), (-2, 0, 3, -1), (-1, -3, 0, 2), (-3, 1, -2, 0)),
        (0, 1): ((0, 0, 1, 2), (0, 0, 2, 0), (-1, -2, 0, 0), (-2, 0, 0, 0)),
        (1, 1): ((0, 2, 0, 1), (2, 0, 1, -1), (0, 1, 0, -2), (1, -1, -2, 0)),
        (1, 4): ((1, 2, 0, 3), (2, 0, 3, 1), (0, 3, -1, -2), (3, 1, -2, 0)),
        (2, 2): ((1, 0, 0, 1), (0, 2, 1, 0), (0, 1, -1, 0), (1, 0, 0, -2)),
    }


def verify_steps(speeds):
    original = current = fixture(speeds)
    accumulated = {(0, 0): IDENTITY}
    metric = {(0, 0): SYMPLECTIC}
    assert not add(multiply(transpose(original), metric), multiply(metric, original))
    residual_orders = [order(split_generator(original)[1])]
    for expected_order in range(1, 5):
        diagonal, off_diagonal = split_generator(current)
        assert order(off_diagonal) == expected_order
        correction = solve_sylvester(diagonal, off_diagonal, speeds)
        assert order(correction) == expected_order + 1
        assert correction == transpose(correction)
        frame = exponential(correction, -1)
        inverse = exponential(correction, 1)
        assert multiply(inverse, frame) == {(0, 0): IDENTITY}
        verify_frame(frame)

        current = multiply(inverse, add(multiply(current, frame), time_derivative(frame), -1))
        assert not add(multiply(transpose(current), metric), multiply(metric, current))
        new_diagonal, new_off_diagonal = split_generator(current)
        assert new_diagonal[-1, 0] == original[-1, 0]
        assert order(new_off_diagonal) == expected_order + 1
        # The first residual is the positive time derivative of the gauge generator.
        change = add(new_off_diagonal, time_derivative(correction), -1)
        assert all(power > expected_order + 1 for power, _ in change)
        accumulated = multiply(accumulated, frame)
        residual_orders.append(order(new_off_diagonal))

    verify_frame(accumulated)
    forward = add(multiply(original, accumulated), time_derivative(accumulated), -1)
    difference = add(forward, multiply(accumulated, current), -1)
    assert all(power >= MAX_POWER for power, _ in difference)
    assert all(power >= 2 for power, _ in add(accumulated, {(0, 0): IDENTITY}, -1))
    speed_label = ", ".join(map(str, speeds))
    print(f"speeds ({speed_label}), residual powers {residual_orders}, symplectic checks passed")


if __name__ == "__main__":
    verify_steps((Fraction(3, 2), Fraction(3, 2)))
    verify_steps((Fraction(3, 2), Fraction(5, 3)))
