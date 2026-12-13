"""Replay the five-threshold inverse exactly on the six extreme word laws."""

from fractions import Fraction

# Each pair represents a + b * sqrt(3), with rational a and b.
def rational(value):
    return Fraction(value), Fraction(0)


def add(left, right):
    return left[0] + right[0], left[1] + right[1]


def scale(factor, value):
    return factor * value[0], factor * value[1]


def sub(left, right):
    return add(left, scale(-1, right))


def product(left, right):
    a, b = left
    c, d = right
    return a * c + 3 * b * d, a * d + b * c


def inverse(value):
    a, b = value
    norm = a * a - 3 * b * b
    return a / norm, -b / norm


HALF = Fraction(1, 2)
LAST = Fraction(15, 16)
THRESHOLDS = (0, Fraction(1, 4), HALF, Fraction(3, 4), LAST)
INV_BREAK = (Fraction(0), Fraction(2, 3))  # 1 / (sqrt(3) / 2)
ZERO = rational(0)
ONE = rational(1)


def one_step_at(t):
    """Conditional probabilities in the class order x, y, z, u, v, w."""
    if not 0 <= t <= 1:
        raise ValueError("Tolerance must lie in [0, 1]")
    if t == 1:
        return (ONE,) * 6
    capped = scale(t, INV_BREAK) if 4 * t * t < 3 else ONE
    mixed = rational((min(t, HALF) + t) * Fraction(2, 3))
    return rational(t), capped, ONE, mixed, rational(t >= HALF), ZERO


def weights_from_readings(readings):
    at_zero, at_quarter, at_half, at_three_quarters, at_last = readings
    low_slope = scale(4, sub(at_quarter, at_zero))
    middle_slope = scale(4, sub(at_three_quarters, at_half))
    z = at_zero
    v = sub(sub(at_half, z), scale(HALF, low_slope))
    u = scale(Fraction(3, 2), sub(low_slope, middle_slope))
    extrapolated = add(at_three_quarters, scale(LAST - Fraction(3, 4), middle_slope))
    excess = sub(scale(LAST, INV_BREAK), ONE)
    y = product(sub(extrapolated, at_last), inverse(excess))
    x = sub(sub(low_slope, product(y, INV_BREAK)), scale(Fraction(4, 3), u))
    w = ONE
    for weight in (x, y, z, u, v):
        w = sub(w, weight)
    return x, y, z, u, v, w


if __name__ == "__main__":
    if one_step_at(1) != (ONE,) * 6:
        raise AssertionError("Every class must pass at unit tolerance")
    for index, readings in enumerate(zip(*(one_step_at(t) for t in THRESHOLDS))):
        vertex = tuple(ONE if j == index else ZERO for j in range(6))
        if weights_from_readings(readings) != vertex:
            raise AssertionError(f"Inverse failed on class {index}")
    print("Five readings recover each of the six vertices over Q(sqrt(3)).")
