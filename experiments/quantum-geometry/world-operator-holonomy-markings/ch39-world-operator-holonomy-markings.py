"""Compare unmarked and marked plane-wave holonomies using exact rationals."""

from fractions import Fraction


def diagonal(*entries):
    return tuple(
        tuple(value if row == col else 0 for col in range(len(entries)))
        for row, value in enumerate(entries)
    )


IDENTITY = diagonal(1, 1, 1, 1)
METRIC = ((0, -1, 0, 0), (-1, 0, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))
HALF_TURN = diagonal(1, 1, -1, -1)
CLOCK = (1, Fraction(1, 2), 0, 0)
NULL_LEG = (0, 1, 0, 0)
SCREEN_X = (0, 0, 1, 0)
SCREEN_Y = (0, 0, 0, 1)


def multiply(left, right):
    return tuple(
        tuple(sum(a * b for a, b in zip(row, col)) for col in zip(*right))
        for row in left
    )


def apply(matrix, vector):
    return tuple(sum(a * b for a, b in zip(row, vector)) for row in matrix)


def subtract(left, right):
    return tuple(tuple(a - b for a, b in zip(row, other)) for row, other in zip(left, right))


def pairing(left, right):
    return sum(a * b for a, b in zip(left, apply(METRIC, right)))


def is_lorentz(matrix):
    return multiply(tuple(zip(*matrix)), multiply(METRIC, matrix)) == METRIC


def null_rotation(sx, sy):
    half_squared = (sx**2 + sy**2) * Fraction(1, 2)
    return ((1, 0, 0, 0), (half_squared, 1, sx, sy), (sx, 0, 1, 0), (sy, 0, 0, 1))


def boost(r):
    # The corresponding spin-frame matrix is diag(r, 1/r).
    return diagonal(1 / r**2, r**2, 1, 1)


def rank(matrix):
    rows = [list(map(Fraction, row)) for row in matrix]
    pivot_row = 0
    for col in range(len(rows[0])):
        pivot = next((i for i in range(pivot_row, len(rows)) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[pivot_row], rows[pivot] = rows[pivot], rows[pivot_row]
        leading = rows[pivot_row]
        for i in range(pivot_row + 1, len(rows)):
            factor = rows[i][col] / leading[col]
            rows[i] = [a - factor * b for a, b in zip(rows[i], leading)]
        pivot_row += 1
    return pivot_row


def marked_readings(holonomy, clock, null_leg, screen_x, screen_y):
    assert pairing(clock, clock) == -1
    assert pairing(null_leg, null_leg) == 0
    assert pairing(clock, null_leg) == -1
    for axis in (screen_x, screen_y):
        assert pairing(axis, axis) == 1
        assert pairing(clock, axis) == pairing(null_leg, axis) == 0
    assert pairing(screen_x, screen_y) == 0
    assert apply(holonomy, null_leg) == null_leg

    transported_clock = apply(holonomy, clock)
    displacement = tuple(a - b for a, b in zip(transported_clock, clock))
    magnitude_squared = -2 * (pairing(clock, transported_clock) + 1)
    return magnitude_squared, pairing(screen_x, displacement), pairing(screen_y, displacement)


def check_loop(sx, sy):
    holonomy = null_rotation(sx, sy)
    reversed_loop = null_rotation(-sx, -sy)
    squared_amplitude = sx**2 + sy**2
    original_markings = (CLOCK, NULL_LEG, SCREEN_X, SCREEN_Y)

    assert is_lorentz(holonomy)
    assert multiply(holonomy, reversed_loop) == IDENTITY
    assert multiply(HALF_TURN, multiply(holonomy, HALF_TURN)) == reversed_loop
    assert rank(subtract(holonomy, IDENTITY)) == (2 if squared_amplitude else 0)
    assert marked_readings(holonomy, *original_markings) == (squared_amplitude, sx, sy)
    assert marked_readings(reversed_loop, *original_markings) == (squared_amplitude, -sx, -sy)
    rotated_markings = tuple(apply(HALF_TURN, vector) for vector in original_markings)
    assert marked_readings(reversed_loop, *rotated_markings) == (squared_amplitude, sx, sy)

    previous_distance = None
    for r in (Fraction(1), Fraction(1, 2), Fraction(1, 10), Fraction(1, 100)):
        frame = boost(r)
        assert is_lorentz(frame)
        boost_conjugate = multiply(frame, multiply(holonomy, boost(1 / r)))
        assert boost_conjugate == null_rotation(r**2 * sx, r**2 * sy)
        assert sum(boost_conjugate[i][i] for i in range(4)) == 4
        assert rank(subtract(boost_conjugate, IDENTITY)) == (2 if squared_amplitude else 0)

        difference = subtract(boost_conjugate, IDENTITY)
        distance_squared = sum(entry**2 for row in difference for entry in row)
        assert distance_squared == 2 * r**4 * squared_amplitude + r**8 * squared_amplitude**2 / 4
        if previous_distance is not None and squared_amplitude:
            assert distance_squared < previous_distance
        previous_distance = distance_squared

        # Change the clock and screen alongside the closed-loop matrix.
        new_markings = tuple(apply(frame, vector) for vector in original_markings)
        assert marked_readings(boost_conjugate, *new_markings) == (squared_amplitude, sx, sy)

    print(
        f"Loop ({sx}, {sy}) has trace 4, squared clock readout {squared_amplitude}, "
        f"and signed readout ({sx}, {sy})."
    )


def check_independent_endpoints():
    assert is_lorentz(HALF_TURN)
    assert apply(HALF_TURN, CLOCK) == CLOCK
    assert apply(HALF_TURN, NULL_LEG) == NULL_LEG
    assert apply(HALF_TURN, SCREEN_X) != SCREEN_X

    # An invertible example link must change if only the target frame changes.
    edge = null_rotation(Fraction(1, 7), Fraction(-4, 25))
    changed_edge = multiply(HALF_TURN, edge)
    assert changed_edge != edge
    assert multiply(changed_edge, null_rotation(Fraction(-1, 7), Fraction(4, 25))) == HALF_TURN

    # Three independent frame changes cancel at the intermediate vertices.
    first = null_rotation(Fraction(1, 7), 0)
    second = null_rotation(0, Fraction(-4, 25))
    third = null_rotation(0, 0)
    base_frame = boost(Fraction(2))
    other_frame = boost(Fraction(3))
    first_changed = multiply(HALF_TURN, multiply(first, boost(Fraction(1, 2))))
    second_changed = multiply(other_frame, multiply(second, HALF_TURN))
    third_changed = multiply(base_frame, multiply(third, boost(Fraction(1, 3))))
    original_loop = multiply(third, multiply(second, first))
    loop_changed = multiply(third_changed, multiply(second_changed, first_changed))
    assert loop_changed == multiply(base_frame, multiply(original_loop, boost(Fraction(1, 2))))
    markings = tuple(apply(base_frame, vector) for vector in (CLOCK, NULL_LEG, SCREEN_X, SCREEN_Y))
    assert marked_readings(loop_changed, *markings)[1:] == (Fraction(1, 7), Fraction(-4, 25))

    print(
        "Independent frame changes preserve marked loop readings. "
        "A target-only half-turn fixes the clock and null leg while changing the edge."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_loop(Fraction(0), Fraction(0))
    check_loop(Fraction(1, 7), Fraction(-4, 25))
    check_loop(Fraction(-1, 7), Fraction(4, 25))
    check_independent_endpoints()
