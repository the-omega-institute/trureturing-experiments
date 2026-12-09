"""Exact Fourier commutator for two positive transverse mediator weights."""

from fractions import Fraction as F


SPEED_SQUARED = F(7, 5)
MASS_SQUARED = F(13, 8)
ORIGIN = (0, 0, 0)
UNIT_Z = (0, 0, 1)


def add(a, b):
    return tuple(i + j for i, j in zip(a, b))


def scale(c, a):
    return tuple(c * i for i in a)


def dot(a, b):
    return sum(i * j for i, j in zip(a, b))


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return (y * w - z * v, z * u - x * w, x * v - y * u)


def transverse(k, value):
    if k == ORIGIN:
        return ORIGIN
    return add(value, scale(-F(dot(k, value), dot(k, k)), k))


def apply_operator(profile, symbol, *, position):
    result = {}
    for k, value in symbol.items():
        for harmonic, coefficient in profile.items():
            q = add(k, harmonic)
            new = transverse(q, value)
            if position:
                new = add(scale(MASS_SQUARED, new),
                          scale(-SPEED_SQUARED, cross(q, cross(k, value))))
            result[q] = add(result.get(q, ORIGIN), scale(coefficient, new))
    return result


def verify():
    a, b = F(2, 3), F(1, 4)
    assert abs(a) < 1 and abs(b) < 1
    f = {ORIGIN: F(1), (1, 0, 0): a / 2, (-1, 0, 0): a / 2}
    g = {ORIGIN: F(1), (0, 1, 0): b / 2, (0, -1, 0): b / 2}
    for n in (1, 2, 7, 61):
        initial = {(n, 0, 0): UNIT_Z}
        forward = apply_operator(f, apply_operator(g, initial, position=True), position=False)
        reverse = apply_operator(g, apply_operator(f, initial, position=True), position=False)
        observed = add(forward[(n + 1, 0, 0)], scale(-1, reverse[(n + 1, 0, 0)]))
        assert observed == scale(-SPEED_SQUARED * n * a / 2, UNIT_Z)
        print(f"n={n:2d}, A_f D_g minus A_g D_f at the upper x harmonic: {observed[2]}")


if __name__ == "__main__":
    verify()
