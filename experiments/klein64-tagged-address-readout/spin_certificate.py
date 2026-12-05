"""Real-ball and complex-ball helpers shared by the ordered cube certificates."""

from functools import cache
from math import comb

from flint import arb, acb, arb_mat, acb_mat
import sympy as sp
from sympy.physics.wigner import clebsch_gordan


def adj(m):
    return m.conjugate().transpose()


def eye(n):
    return arb_mat([[int(i == j) for j in range(n)] for i in range(n)])


def sub(m, rows, cols):
    return acb_mat([[m[i, j] for j in cols] for i in rows])


def stack(mats):
    return acb_mat([r for m in mats for r in m.tolist()])


def hermitian_positive(A):
    """Certify positive Schur pivots using the lower Hermitian triangle."""
    B = acb_mat(A)
    n = B.nrows()
    for j in range(n):
        d = B[j, j].real
        assert d > 0, (n, j, d)
        for i in range(j + 1, n):
            a = B[i, j] / d
            for k in range(j + 1, i + 1):
                B[i, k] -= a * B[k, j].conjugate()


def real_symmetric(entries, n, scale):
    mat = arb_mat(n, n)
    pos = 0
    for i in range(n):
        for j in range(i + 1):
            mat[i, j] = mat[j, i] = arb(entries[pos]) / scale
            pos += 1
    assert pos == len(entries)
    return mat


def polynomial(vectors):
    z = [acb(1)]
    for a, b in vectors:
        r = [acb(0)] * (len(z) + 1)
        for k, c in enumerate(z):
            r[k] += a * c
            r[k + 1] += b * c
        z = r
    z = [c / arb(comb(len(z) - 1, k)).sqrt() for k, c in enumerate(z)]
    norm = sum(c.real * c.real + c.imag * c.imag for c in z).sqrt()
    return [c / norm for c in z]


@cache
def cg(i, j, L, mi, mj):
    """The first two spins and the magnetic indices are doubled integers."""
    r = sp.Rational
    value = clebsch_gordan(r(i, 2), r(j, 2), L, r(mi, 2), r(mj, 2), r(mi + mj, 2))
    sq = value**2
    assert sq.is_Rational
    return int(sp.sign(value)) * (arb(int(sq.p)) / int(sq.q)).sqrt()
