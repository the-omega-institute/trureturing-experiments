"""Check the local correlation polynomials and rational probe height subsequences."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd


def chart_terms(y):
    """Enumerate all signed overlap numerators on (1, 1-3y, y, 0)."""
    x = 1 - 3*y
    norm = 1 + x*x + y*y
    rotation = (
        (1+x*x-y*y, 2*x*y, 2*y),
        (2*x*y, 1-x*x+y*y, -2*x),
        (-2*y, 2*x, 1-x*x-y*y),
    )
    signs = tuple(product((-1, 1), repeat=3))
    yield norm / 2
    for row in rotation:
        for entry in row:
            yield entry
            yield -entry
    for row in (*rotation, *zip(*rotation)):
        for axis in signs:
            yield sum(a*b for a, b in zip(row, axis)) / 2
    for left, right in product(signs, repeat=2):
        cross = sum(left[i]*rotation[i][j]*right[j] for i, j in product(range(3), repeat=2))
        yield (norm + cross) / 4


def coefficients(at_zero, at_one, at_two):
    quadratic = (at_two - 2*at_one + at_zero) / 2
    return at_zero, at_one - at_zero - quadratic, quadratic


def check_active_branches():
    # y* has minimal polynomial 1-7y+11y². An active numerator minus U
    # therefore equals a scalar multiple of this polynomial, including zero.
    minimal = (1, -7, 11)
    axis = (2, -6, 8)
    samples = [chart_terms(Fraction(i)) for i in range(3)]
    active = Counter()
    for values in zip(*samples):
        difference = tuple(a-b for a, b in zip(coefficients(*values), axis))
        multiple = difference[0]
        if difference == tuple(multiple*a for a in minimal):
            active[multiple] += 1
    assert active == {0: 3, -1: 4}, active
    return active


def check_convergents(count):
    q, p = 4, 1
    for index in range(count):
        value = q*q - 7*q*p + 11*p*p
        assert value == (-1)**(index+1)
        probe = (q, q-3*p, p, 0)
        norm = sum(a*a for a in probe)
        assert gcd(*probe) == 1 and norm % 4 == 2
        assert sum(a % 2 for a in probe) == 2
        if index == 0:
            assert 3*q*q == 48
        next_q, next_p = 4*q-11*p, q-3*p
        assert q < next_q <= 2*q and 0 < 4*next_p <= next_q
        q, p = next_q, next_p


if __name__ == '__main__':
    print('Active multiples of the minimal polynomial:', dict(check_active_branches()))
    check_convergents(80)
    print('Verified primitive heights and alternating Pell signs for 80 convergents.')
