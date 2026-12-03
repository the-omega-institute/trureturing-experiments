"""Replay the ordered octant word, its lattice quotient and two polar angles."""

from fractions import Fraction
from math import atan, atan2, gcd, isclose, sqrt


def child(columns, digit):
    a, b, c = columns
    ab, bc, ca = (tuple(x + y for x, y in zip(i, j, strict=True))
                  for i, j in ((a, b), (b, c), (c, a)))
    if digit == 0:
        return a, ab, ca
    if digit == 3:
        return bc, ca, ab
    raise ValueError(digit)


def cross(a, b):
    return (a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0])


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def polar_angle(columns):
    """Right polar angle on the oriented invariant plane of the integer chart."""
    u = (1, 1, 1)
    v = (2, -1, -1)
    au, av = (tuple(dot(row, basis) for row in zip(*columns, strict=True)) for basis in (u, v))
    return atan2((dot(v, au) - dot(u, av)) / sqrt(18),
                 dot(u, au)/3 + dot(v, av)/6)


def gap(n):
    return atan(3*sqrt(2)*n/2) - atan(129*sqrt(2)*n/(65+126*n))


def verify():
    corner = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    count = 0
    for n in range(1, 129):
        for _ in range(3):
            corner = child(corner, 0)
        composite = corner
        for _ in range(6):
            composite = child(composite, 3)
        a, b, c = composite
        inverse_rows = (cross(b, c), cross(c, a), cross(a, b))
        assert dot(a, inverse_rows[0]) == 64
        angle = polar_angle(corner) - polar_angle(composite)
        assert isclose(angle, gap(n), rel_tol=1e-13, abs_tol=1e-14)
        assert gap(n+1) > angle > 0
        for residue in range(64):
            y = (3*residue-1, 1, 0)
            inverse_numerators = tuple(dot(row, y) for row in inverse_rows)
            denominator = 64 // gcd(64, *inverse_numerators)
            assert denominator == 64 // gcd(64, n-residue)
            assert (denominator == 1) == (n % 64 == residue)
            count += 1
    leading = Fraction(1, 3) - Fraction(129*65, 126**2 + 2*129**2)
    assert leading == Fraction(889, 5462)
    print(f"128 corner prefixes, 2 appended central frames, {count} Cramer denominator checks")
    print(f"limit of n² times the angular increment = {leading} sqrt(2)")


if __name__ == "__main__":
    verify()
