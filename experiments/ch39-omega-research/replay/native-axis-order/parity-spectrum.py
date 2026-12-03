# /// script
# requires-python = ">=3.12"
# dependencies = ["sympy==1.14.0"]
# ///
"""Compute the parity-resolved examples over the rationals and Q(sqrt(5))."""
from itertools import product
from math import lcm, prod

from sympy import Matrix, eye, simplify, sqrt, zeros

vertices = tuple(Matrix(v) for v in product((-1, 1), repeat=3))


def counts(rotation):
    proper = (rotation.T * rotation - eye(3)).applyfunc(simplify)
    assert proper == zeros(3) and simplify(rotation.det() - 1) == 0
    out = [0, 0]
    for s in vertices:
        if s[0] != -1:
            continue
        for t in vertices:
            if simplify(t.dot(rotation * s) + 1) == 0:
                out[0 if prod(s) * prod(t) == 1 else 1] += 1
    return tuple(out)


def quaternion_rotation(w, u):
    skew = Matrix(((0, -u[2], u[1]), (u[2], 0, -u[0]), (-u[1], u[0], 0)))
    return ((w*w-u.dot(u))*eye(3) + 2*u*u.T + 2*w*skew) / (w*w+u.dot(u))


def main():
    rational = ((0, 0, 1, -5), (0, 1, -4, -1), (0, 1, -4, -2),
                (0, 1, -5, -4), (0, 0, 0, 1))
    twist = Matrix(((0, -1, 0), (1, 0, 0), (0, 0, 1)))
    for (w, *v), n in zip(rational, (0, 1, 2, 6, 12), strict=True):
        rotation = quaternion_rotation(w, Matrix(v))
        got = counts(rotation)
        assert sorted(got) == [0, n] and counts(twist*rotation) == got[::-1]
        denom = lcm(*(int(entry.q) for entry in rotation))
        assert denom % 2 and all((denom * entry).is_integer for entry in rotation)
        parity = (-1) ** (int(sum(denom * rotation) + denom) // 2)
        if n:
            assert got[0 if parity == 1 else 1] == n
        print("rational", (w, *v), got)
    a = Matrix([1, 1, 1])
    b = Matrix([-1, 1, 1])
    c = Matrix([0, (1+sqrt(5))/2, (1-sqrt(5))/2])
    base = Matrix.hstack(a, c, a.cross(c)) * Matrix.hstack(a, b, a.cross(b)).inv()
    for t, expected in ((2, (1, 1)), (-sqrt(5), (2, 1)), (0, (6, 3))):
        rotation = base * quaternion_rotation(1, t*b)
        assert counts(rotation) == expected and counts(twist*rotation) == expected[::-1]
        print("quadratic frame parameter", t, expected)


if __name__ == "__main__":
    main()
