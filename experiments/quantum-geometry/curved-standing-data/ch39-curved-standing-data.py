"""Rational fixtures for the nonlinear standing-data constraints."""

from fractions import Fraction as Q


C2 = Q(7, 2)
LAMBDA = 1 + C2


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def outer(a, b):
    return tuple(tuple(x * y for y in b) for x in a)


def diagonal(entries):
    return tuple(tuple(entry if i == j else Q(0) for j in range(len(entries)))
                 for i, entry in enumerate(entries))


def add(a, b):
    return tuple(tuple(x + y for x, y in zip(row, other))
                 for row, other in zip(a, b))


def scale(factor, matrix):
    return tuple(tuple(factor * x for x in row) for row in matrix)


def trace(matrix):
    return sum(row[i] for i, row in enumerate(matrix))


def matrix_vector(matrix, vector):
    return tuple(dot(row, vector) for row in matrix)


def frobenius(a, b):
    return sum(dot(row, other) for row, other in zip(a, b))


def kinetic_pair(a, b):
    return frobenius(a, b) - LAMBDA * trace(a) * trace(b)


def transverse_pair(a, b):
    return frobenius(a, b) + LAMBDA / C2 * trace(a) * trace(b)


def momentum_column(matrix, direction):
    return tuple(x - LAMBDA * trace(matrix) * y
                 for x, y in zip(matrix_vector(matrix, direction), direction))


def completion(matrix, direction):
    return add(matrix, scale(-LAMBDA / C2 * trace(matrix),
                             outer(direction, direction)))


def check_axial(background):
    axial = (0, 0, 1)
    horizontal = diagonal((1, 1, 0))
    direction = completion(horizontal, axial)
    h = scale(Q(5, 24), diagonal((1, -1, 0)))
    mediator = (Q(5, 6), 0, 0)
    correction = Q(1, 8)
    source = frobenius(h, h) + dot(mediator, mediator)
    assert source == Q(25, 32)
    assert direction == diagonal((1, 1, Q(-18, 7)))
    assert kinetic_pair(direction, direction) == Q(50, 7)
    assert kinetic_pair(background, direction) == Q(-25, 7)
    assert kinetic_pair(background, h) == kinetic_pair(direction, h) == 0
    assert 1 - Q(14, 25) * source == Q(3, 4)**2
    assert correction == (1 - Q(3, 4)) / 2
    data = add(add(background, h), scale(correction, direction))
    assert momentum_column(data, axial) == momentum_column(background, axial)
    assert kinetic_pair(data, data) == -dot(mediator, mediator)

    # A negative expansion chooses the branch with the opposite sign.
    reversed_background = scale(-1, background)
    reversed_data = add(add(reversed_background, h), scale(-correction, direction))
    assert momentum_column(reversed_data, axial) == momentum_column(reversed_background, axial)
    assert kinetic_pair(reversed_data, reversed_data) == -dot(mediator, mediator)

    # Taylor term for H = a cos(z) diag(1,-1,0), with K=1.
    cosine = {-1: Q(1, 2), 1: Q(1, 2)}
    norm_squared = {
        n: 2 * sum(value * cosine.get(n - k, Q(0)) for k, value in cosine.items())
        for n in range(-2, 3)
    }
    assert norm_squared == {-2: Q(1, 2), -1: 0, 0: 1, 1: 0, 2: Q(1, 2)}
    mean_d = Q(7, 50) * norm_squared[0]
    assert mean_d * trace(direction) == Q(-2, 25)


def check_oblique(background):
    # The marked wave vector is (3,0,4) at s=1 on a 2π-period torus.
    e = (Q(3, 5), 0, Q(4, 5))
    r = (Q(4, 5), 0, Q(-3, 5))
    t = (0, 1, 0)
    assert dot(e, e) == dot(r, r) == dot(t, t) == 1
    assert dot(e, r) == dot(e, t) == dot(r, t) == 0
    transverse_curvature = add(scale(Q(2, 5), outer(r, r)),
                               scale(Q(-1, 2), outer(t, t)))
    direction = completion(transverse_curvature, e)
    assert kinetic_pair(background, direction) == kinetic_pair(direction, direction)
    a = transverse_pair(transverse_curvature, transverse_curvature)
    assert a == kinetic_pair(direction, direction) == Q(74, 175)
    polarization = add(outer(r, t), outer(t, r))
    assert transverse_pair(transverse_curvature, polarization) == 0

    amplitude = Q(148, 775)
    h = scale(amplitude, polarization)
    assert matrix_vector(h, e) == (0, 0, 0)
    assert trace(h) == 0
    assert 1 - transverse_pair(h, h) / a == Q(141, 155)**2
    theta = -1 + Q(141, 155)
    assert theta == Q(-14, 155)
    data = add(add(background, completion(h, e)), scale(theta, direction))
    assert momentum_column(data, e) == momentum_column(background, e)
    assert kinetic_pair(data, data) == 0


if __name__ == "__main__":
    background = diagonal((Q(-1, 2), Q(-1, 2), Q(2)))
    assert kinetic_pair(background, background) == 0
    check_axial(background)
    check_oblique(background)
    print("Axial and oblique standing-data constraints, mediator sign and harmonics verified.")
