"""Exact replay of a finite two-register herald and its calibrated transport."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path


TABLE = run_path(str(Path(__file__).with_name("flat-product-fixed-herald-singlet.py")))["OCTONION_TABLE"]
BITS = (0, 1)
FLAGS = tuple(product(BITS, repeat=2))
ZERO = (0, 0)
X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)


def multiply(a, b):
    """Multiply Gaussian numbers stored as real and imaginary parts."""
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def add_terms(terms):
    real = imag = 0
    for a, b in terms:
        real += a
        imag += b
    return real, imag


def kraus_entry(wing, flag, output, source, corrected):
    """Return twice an entry of the local decoded Kraus map."""
    first, middle, last = source // 4, (source // 2) % 2, source % 2
    measured_first, measured_last = flag
    if first != measured_first:
        return ZERO
    twice_dagger = (((1, -1), (-1, -1)), ((1, -1), (1, 1)))
    real, imag = twice_dagger[measured_last][last]
    sign = 1
    result_middle = middle
    if wing == "Bob":
        sign *= (-1)**(middle * last)
        result_middle = 1 - middle
    if corrected and measured_last:
        sign *= (-1)**result_middle
        result_middle = 1 - result_middle
    return (sign * real, sign * imag) if output == result_middle else ZERO


def check_herald():
    cells = tuple(product(range(5), repeat=2))
    columns = [TABLE[i][j] for i, j in cells]
    environment = Counter(map(abs, columns))
    assert sorted(environment.values(), reverse=True) == [5, 4, 4, 4, 2, 2, 2, 2]
    assert sum(count**2 for count in environment.values()) == 89
    for i in range(5):
        # The signs in each row or column are on distinct environment lines.
        assert len({abs(TABLE[i][k]) for k in range(5)}) == 5
        assert len({abs(TABLE[k][i]) for k in range(5)}) == 5

    expected_probabilities = [[64, 64, 16, 16], [64, 64, 16, 16],
                              [16, 16, 4, 4], [16, 16, 4, 4]]
    singlet, parallel = (0, 1, -1, 0), (1, 0, 0, 1)
    for corrected in (False, True):
        probabilities = []
        for alice in FLAGS:
            row = []
            for bob in FLAGS:
                amplitudes = []
                for a, b in FLAGS:
                    # The source and both decoders contribute denominator 20.
                    state = []
                    for label in range(1, 9):
                        state.append(add_terms(
                            multiply(multiply(kraus_entry("Alice", alice, a, i, corrected),
                                              kraus_entry("Bob", bob, b, j, corrected)),
                                     (1 if signed == label else -1, 0))
                            for (i, j), signed in zip(cells, columns, strict=True)
                            if abs(signed) == label
                        ))
                    amplitudes.append(state)
                density = [
                    [add_terms(multiply(left, (right[0], -right[1]))
                               for left, right in zip(x, y, strict=True))
                     for y in amplitudes]
                    for x in amplitudes
                ]
                row.append(sum(density[a][a][0] for a in range(4)))
                if alice[0] == bob[0] == 0:
                    expected = singlet if corrected or alice[1] == bob[1] else parallel
                    assert density == [[(32 * x * y, 0) for y in expected] for x in expected]
            probabilities.append(row)
        assert probabilities == expected_probabilities
    assert sum(map(sum, expected_probabilities)) == 400
    assert Q(sum(sum(row[:2]) for row in expected_probabilities[:2]), 400) == Q(16, 25)
    print("PASS purified source and sixteen exact flag probabilities, corrected success 16/25")


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


def cross(a, b):
    return (a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0])


def quaternion_product(q, p):
    w, vector = q[0], q[1:]
    t, other = p[0], p[1:]
    return (w*t - dot(vector, other),) + tuple(
        w*a + t*b + c for a, b, c in zip(other, vector, cross(vector, other), strict=True)
    )


def conjugate(q):
    return (q[0],) + tuple(-x for x in q[1:])


def rotate(q, vector):
    result = quaternion_product(quaternion_product(q, (0,) + vector), conjugate(q))
    assert result[0] == 0
    return tuple(Q(x, dot(q, q)) for x in result[1:])


def score(q):
    b0 = tuple(Q(3*z + 4*x, 5) for z, x in zip(Z, X, strict=True))
    b1 = tuple(Q(4*z - 3*x, 5) for z, x in zip(Z, X, strict=True))
    r0, r1 = rotate(q, b0), rotate(q, b1)
    return -dot(Z, r0) - dot(Z, r1) - dot(X, r0) + dot(X, r1)


def check_transport():
    for w, x, y, z in product(range(-2, 3), repeat=4):
        q = (w, x, y, z)
        norm = dot(q, q)
        if norm:
            assert score(q) == -Q(2*(7*(w*w - y*y) - 2*w*y), 5*norm)
    assert score((3, 0, 1, 0)) == -2
    assert score((4, 0, 1, 0)) == -Q(194, 85)
    assert score((1, 0, 0, 0)) == -Q(14, 5)

    def rotor(a, b):
        return (1 + dot(a, b),) + cross(a, b)

    for a, b, c in ((Y, Z, X), (Y, (Q(3, 5), Q(4, 5), 0), (0, Q(4, 5), Q(3, 5)))):
        assert all(dot(v, v) == 1 for v in (a, b, c))
        scalar = 1 + dot(a, b) + dot(b, c) + dot(c, a)
        determinant = dot(a, cross(b, c))
        predicted = (scalar,) + tuple(determinant * value for value in a)
        actual = quaternion_product(rotor(c, a), quaternion_product(rotor(b, c), rotor(a, b)))
        assert dot(predicted, predicted) > 0 and dot(actual, actual) > 0
        assert all(u*v2 == v*u2 for u, u2 in zip(predicted, actual, strict=True)
                   for v, v2 in zip(predicted, actual, strict=True))
    print("PASS rational CHSH comparisons and two shortest-rotor loop rays")


def check_schedule():
    padding = Q(1, 16)
    source = (-6, Q(1, 2))
    delivery_a, delivery_b = (Q(-9, 2), 0), (Q(-9, 2), 1)
    flag_a, flag_b = (-4, 0), (-4, 1)
    send, receive, seal = (Q(-15, 4), 0), (Q(-5, 2), 1), (Q(-9, 4), 1)
    return_send, return_receive = (-2, 1), (Q(-3, 4), 0)
    setting_a, setting_b = (0, 0), (0, 1)
    readout_a, readout_b = (Q(1, 8), 0), (Q(1, 8), 1)
    joint_record = (2, Q(1, 2))
    links = (
        (source, delivery_a), (source, delivery_b), (delivery_a, flag_a), (delivery_b, flag_b),
        (flag_a, send), (send, receive), (receive, seal), (flag_b, seal), (seal, setting_a),
        (seal, setting_b), (setting_a, readout_a), (setting_b, readout_b),
        (readout_a, joint_record), (readout_b, joint_record),
    )
    return_links = ((seal, return_send), (return_send, return_receive), (return_receive, setting_a))

    def timelike_slack(a, b):
        return b[0] - a[0] - abs(b[1] - a[1]) - padding

    assert min(timelike_slack(a, b) for a, b in links) == Q(1, 16)
    assert min(timelike_slack(a, b) for a, b in return_links) == Q(3, 16)
    assert min(abs(b[1] - a[1]) - abs(b[0] - a[0]) - padding
               for a, b in product((setting_a, readout_a), (setting_b, readout_b))) == Q(13, 16)
    print("PASS causal slack 1/16, return slack 3/16, and cross-wing spacelike slack 13/16")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    check_herald()
    check_transport()
    check_schedule()
