"""Verify native signed axes exactly and the local Bernoulli scales numerically."""
from collections import Counter
from itertools import product
from math import atan, cos, sqrt


def multiply(q, r):
    a, b, c, d = q
    w, x, y, z = r
    return (a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y,
            a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w)


def conjugate(q):
    return q[0], -q[1], -q[2], -q[3]


def gate_counts():
    spinors = [(1, *signs) for signs in product((-1, 1), repeat=3)]
    axis_i = (0, 1, 0, 0)
    counts = Counter()
    for left, right in product(spinors, repeat=2):
        pulled = multiply(multiply(conjugate(right), axis_i), right)
        pushed = multiply(multiply(right, axis_i), conjugate(right))
        assert multiply(multiply(conjugate(right), pushed), right) == (0, 16, 0, 0)
        counts[pulled] += 1
    assert counts == {(0, 0, v, w): 16 for v, w in ((4, 0), (-4, 0), (0, 4), (0, -4))}
    print('pulled-back axes of 64 input addresses', sorted(counts.items()))


def angle(n, radius):
    return atan(radius / (n * (n + 1) + radius ** 2))


def shot(n, radius):
    from math import sin
    return sin(angle(n, radius) / 2) ** 2


if __name__ == '__main__':
    gate_counts()
    d = sqrt(2)
    for n in (32, 128, 512, 2048):
        h, other = shot(n, d), shot(n + 1, d)
        local = n ** 3 * (h - other) / sqrt(h * (1 - h))
        print('n', n, 'n^4 times mismatch', n ** 4 * h, 'local standardized shift', local)
    assert abs(local - 2 * d) < 0.01
