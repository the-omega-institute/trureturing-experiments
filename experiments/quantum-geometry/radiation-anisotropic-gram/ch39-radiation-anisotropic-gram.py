"""Replay sharp skew Gram compatibility fixtures."""

from fractions import Fraction as Q
from math import sqrt


def gram(a):
    return tuple(tuple(sum(x*y for x, y in zip(c, d))
                       for d in zip(*a)) for c in zip(*a))


def skew(a):
    return tuple(tuple(row[j] - a[j][i] for j in range(len(a)))
                 for i, row in enumerate(a))


def multiply(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col))
                       for col in zip(*b)) for row in a)


def construction(s1, s2, u, v, s3):
    assert u*u + v*v == 1
    return ((s1*v, -s2*u, 0), (s1*u, s2*v, 0), (0, 0, s3))


def exact_checks():
    for s1, s2, s3 in [(3, 1, 2), (0, 4, 2), (4, 0, 0), (0, 0, 3)]:
        for u, v in [(Q(3, 5), Q(4, 5)), (Q(-1), Q(0)), (Q(0), Q(1))]:
            a = construction(s1, s2, u, v, s3)
            expected = ((s1*s1, 0, 0), (0, s2*s2, 0), (0, 0, s3*s3))
            k = (s1+s2)*u
            assert gram(a) == expected
            assert skew(a) == ((0, -k, 0), (k, 0, 0), (0, 0, 0))
    assert 3+1 < 5 <= 2*3

    # Rational conjugation away from the original eigenbasis.
    o = ((Q(3, 5), 0, Q(-4, 5)), (0, 1, 0), (Q(4, 5), 0, Q(3, 5)))
    ot = tuple(zip(*o))
    a = construction(3, 1, Q(3, 5), Q(4, 5), 2)
    b = multiply(multiply(o, a), ot)
    assert gram(b) == multiply(multiply(o, gram(a)), ot)
    assert skew(b) == multiply(multiply(o, skew(a)), ot)

    # Strict counterexample: every coordinate bound and the norm bound pass.
    w = (Q(1), Q(3), Q(5, 2))
    assert all(abs(x) < bound for x, bound in zip(w, (5, 4, 3)))
    assert sum(x*x for x in w) < 36
    # m=(0,1,1); homogeneous squared support = 15 + 2 sqrt(26).
    excess = (w[1]+w[2])**2 - 15
    assert excess > 0 and excess**2 > 104
    print("exact block, degenerate, conjugation and strict witness checks passed")


def numerical_checks():
    try:
        import numpy as np
    except ImportError:
        print("NumPy unavailable; optional numerical checks skipped")
        return

    def cross(n):
        x, y, z = n
        return np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])

    def axis(s):
        return np.array([s[2, 1], s[0, 2], s[1, 0]])

    rng = np.random.default_rng(42395)
    for lengths in [(1, 2, 3), (0, 2, 3), (0, 0, 3), (0, 0, 0)]:
        basis, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        d = (basis * lengths) @ basis.T
        g = d @ d
        l1, l2, l3 = lengths
        cof = (basis * (l2*l3, l1*l3, l1*l2)) @ basis.T
        for _ in range(64):
            n = rng.normal(size=3)
            n /= np.linalg.norm(n)
            h = sqrt(max(0., np.trace(g) - n @ g @ n
                         + 2*sqrt(max(0., n @ cof @ cof @ n))))
            # cof above is cof(D), hence cof(D)^2 is cof(G).
            u, _, vt = np.linalg.svd(cross(n) @ d)
            sign = np.linalg.det(u @ vt)
            o = u @ np.diag([1., 1., sign]) @ vt
            a = o @ d
            np.testing.assert_allclose(a.T @ a, g, atol=2e-12)
            np.testing.assert_allclose(n @ axis(a-a.T), h, atol=3e-7)
            arbitrary, _ = np.linalg.qr(rng.normal(size=(3, 3)))
            a = arbitrary @ d
            assert abs(n @ axis(a-a.T)) <= h + 3e-7
    print("256 numerical directional maxima and arbitrary rotations passed")


if __name__ == "__main__":
    exact_checks()
    numerical_checks()
