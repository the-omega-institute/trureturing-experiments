"""Replay the finite orbit and actual-zero constants in the approximation bound."""

from itertools import permutations, product

from flint import acb, arb, ctx
from sympy import Matrix, Rational, sqrt


def hamilton(left, right):
    scalar, x, y, z = left
    real, u, v, w = right
    return (scalar*real - x*u - y*v - z*w,
            scalar*u + real*x + y*w - z*v,
            scalar*v + real*y + z*u - x*w,
            scalar*w + real*z + x*v - y*u)


def check_axes():
    coordinate_axes = [
        Matrix([sign if j == coordinate else 0 for j in range(3)])
        for coordinate, sign in product(range(3), (-1, 1))
    ]
    diagonals = [Matrix(signs) for signs in product((-1, 1), repeat=3)]
    axes = coordinate_axes + diagonals
    rotations = []
    for order, signs in product(permutations(range(3)), product((-1, 1), repeat=3)):
        rotation = Matrix(3, 3, lambda i, j: signs[i] if order[i] == j else 0)
        if rotation.det() == 1:
            rotations.append(rotation)
    assert len(rotations) == 24
    for first, second in product(axes, repeat=2):
        norm_first, norm_second = first.dot(first), second.dot(second)
        inner = first.dot(second)
        if inner**2 == norm_first * norm_second:
            continue
        orbit = {(tuple(rotation*first), tuple(rotation*second)) for rotation in rotations}
        prescribed = {
            (tuple(target_first), tuple(target_second))
            for target_first, target_second in product(axes, repeat=2)
            if target_first.dot(target_first) == norm_first
            and target_second.dot(target_second) == norm_second
            and target_first.dot(target_second) == inner
        }
        assert orbit == prescribed

    tetrahedron = [axis for axis in diagonals if axis[0]*axis[1]*axis[2] == 1]
    for vertices, corners in ((coordinate_axes, 4), (tetrahedron, 0)):
        base = vertices[0]
        chords = [axis - base for axis in vertices[1:]]
        accepted = [(u, v) for u, v in product(chords, repeat=2)
                    if 4*u.dot(v)**2 < u.dot(u)*v.dot(v)]
        assert len(accepted) == corners
        assert all(u.dot(v) == 0 and u.dot(u) == v.dot(v) for u, v in accepted)


def check_constants():
    assert Rational(7, 12)/(1-1/sqrt(3)) < Rational(36, 25)
    maximum_imaginary_square = Rational(36, 625)
    lift_multiplier = sqrt(2/(1+sqrt(1-maximum_imaginary_square)))
    assert lift_multiplier * Rational(6, 5) < Rational(5, 4)
    assert (Rational(1, 100) + Rational(2, 9) + Rational(1, 81)) / Rational(8, 9)**2 < Rational(1, 2)
    assert Rational(3, 100)*(1+2/sqrt(3)) < Rational(1, 10)
    assert Rational(11, 40) < Rational(99, 100)-Rational(1, 40)
    assert (4/sqrt(3))/250 < Rational(1, 100)
    maximum_epsilon = Rational(1, 400)
    maximum_error = maximum_epsilon/1000
    assert 4*(1-4*maximum_epsilon**2)-2*maximum_error > Rational(15, 4)


def check_actual_zeros():
    ctx.prec = 160
    primes = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    prime_logs = [arb(prime).log() for prime in primes]
    selected = {1: (0, -1, 0), 2: (1, 0, 0), 7: (0, 0, -1), 193: (0, 0, 0)}
    for index, zero in enumerate(acb.zeta_zeros(1, 193), 1):
        if index not in selected:
            continue
        phases = [(zero.imag * log_prime).cos() for log_prime in prime_logs]
        assert all(not value.contains(0) for value in phases)
        signs = [1 if value > 0 else -1 for value in phases]
        a, b, c, d = [(1, *signs[k:k+3]) for k in (0, 3, 6, 9)]
        left, right = hamilton(c, a), hamilton(d, b)
        row = tuple(-(left[0]*v + right[0]*u) for u, v in zip(left[1:], right[1:]))
        assert row == tuple(8 * value for value in selected[index])
        if index == 193:
            assert left == right == (4, 0, 0, 0)


if __name__ == "__main__":
    check_axes()
    check_constants()
    check_actual_zeros()
    print("Verified axis correspondences, chord separation constants and four actual-zero gates.")
