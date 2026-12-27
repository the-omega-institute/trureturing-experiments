"""Shared helpers for the programs in this directory: a check counter, quaternions and the 64 gates.

A quaternion w + x i + y j + z k is the tuple (w, x, y, z).  Entries may be int, Fraction or float.
A trigram s = (s1, s2, s3) with entries +1 or -1 stands for u_s = (1 + s1 i + s2 j + s3 k)/2.
Rotations are 3 x 3 matrices stored as tuples of rows, in the basis i, j, k.
"""

import sys
from fractions import Fraction as F
from itertools import product

CHECKS = 0
FAILED = 0


def check(label, ok):
    """Record one check and print its result."""
    global CHECKS, FAILED
    CHECKS += 1
    if not ok:
        FAILED += 1
    print(("ok   " if ok else "FAIL ") + label, flush=True)


def close(label, got, want, tol=1e-10):
    check("%s: %.15g (expected %.15g, tolerance %g)" % (label, got, want, tol), abs(got - want) <= tol)


def finish():
    if FAILED:
        print("FAILED %d of %d checks" % (FAILED, CHECKS))
        sys.exit(1)
    print("PASS %d checks" % CHECKS)


def qmul(p, q):
    a, b, c, d = p
    w, x, y, z = q
    return (a*w - b*x - c*y - d*z, a*x + b*w + c*z - d*y, a*y - b*z + c*w + d*x, a*z + b*y - c*x + d*w)


def conj(q):
    return (q[0], -q[1], -q[2], -q[3])


def neg(q):
    return tuple(-x for x in q)


def dot(p, q):
    return sum(a*b for a, b in zip(p, q))


def rotation(q):
    """Matrix of v -> q v q^(-1); its columns are the images of i, j, k."""
    n = dot(q, q)
    cols = [qmul(qmul(q, e), conj(q)) for e in ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))]
    if isinstance(n, float):
        return tuple(tuple(cols[c][r + 1]/n for c in range(3)) for r in range(3))
    return tuple(tuple(F(cols[c][r + 1])/n for c in range(3)) for r in range(3))


def mm(a, b):
    return tuple(tuple(sum(a[i][k]*b[k][j] for k in range(3)) for j in range(3)) for i in range(3))


def transpose(a):
    return tuple(zip(*a))


ONE, QI, QJ, QK = (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)
SIGNS = tuple(product((1, -1), repeat=3))
UNITS = {s: (F(1, 2),) + tuple(F(x, 2) for x in s) for s in SIGNS}
Q8 = tuple(tuple(e*x for x in b) for b in (ONE, QI, QJ, QK) for e in (1, -1))
T24 = tuple(tuple(F(x) for x in q) for q in Q8) + tuple(
    tuple(F(x, 2) for x in q) for q in product((1, -1), repeat=4))


def simpson(f, a, b, n=2000):
    h = (b - a)/n
    return h/3*(f(a) + f(b) + 4*sum(f(a + (2*k + 1)*h) for k in range(n//2)) + 2*sum(f(a + 2*k*h) for k in range(1, n//2)))
