"""Enclose the sixteen-qubit common-rotation fixed-reference optimum."""

import json
from functools import cache
from math import comb
from pathlib import Path
from flint import arb, acb, arb_mat, acb_mat, ctx
import sympy as sp
from sympy.physics.wigner import clebsch_gordan
from verify import RECIPROCAL_SUCCESS

ctx.prec = 384
one = arb(1)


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


g = arb(RECIPROCAL_SUCCESS.numerator) / RECIPROCAL_SUCCESS.denominator
v = [(1, 0), (0, 1)]
w = acb(-one / 2, arb(3).sqrt() / 2)
for k in range(3):
    v.extend(
        [
            ((one * 2 / 3).sqrt(), w**k / arb(3).sqrt()),
            (one / arb(3).sqrt(), -(w**k) * (one * 2 / 3).sqrt()),
        ]
    )
f = [polynomial(v[:i] + v[i + 1 :]) for i in range(8)]
top = acb_mat([[z] for z in polynomial(v + v)])
targets = [(a, b) for a in range(8) for b in range(8)]
classes = [[] for _ in range(4)]
for I, (a, b) in enumerate(targets):
    u = sum(acb(v[a][i]).conjugate() * v[b][i] for i in (0, 1))
    hits = [
        t for t in range(4) if (3 * (u.real * u.real + u.imag * u.imag)).contains(t)
    ]
    assert len(hits) == 1, (a, b, u, hits)
    classes[hits[0]].append(I)
assert [len(c) for c in classes] == [8, 24, 24, 8]
h = acb_mat([polynomial([v[a], v[b]]) for a, b in targets]).transpose()
pair = acb_mat(
    [[f[a][k] * f[b][t] for a, b in targets] for k in range(8) for t in range(8)]
)
# A row block is indexed by total spin, coupled signal spin, and reference spin.
Z = {}
for l in range(8):
    transform = arb_mat(2 * l + 1, 64)
    for k in range(8):
        for t in range(8):
            m = 7 - k - t
            if abs(m) <= l:
                transform[l - m, 8 * k + t] = cg(7, 7, l, 7 - 2 * k, 7 - 2 * t)
    projected = acb_mat(transform) * pair
    for J in (0, 1):
        for L in range(abs(l - J), l + J + 1):
            z = acb_mat(2 * L + 1, 64)
            for a in range(2 * J + 1):
                for k in range(2 * l + 1):
                    m = J - a + l - k
                    if abs(m) > L:
                        continue
                    c = (
                        cg(2 * J, 2 * l, L, 2 * (J - a), 2 * (l - k))
                        * (arb(2 * L + 1) / (2 * J + 1)).sqrt()
                    )
                    for i in range(64):
                        z[L - m, i] += c * projected[k, i] * (h[a, i] if J else 1)
            if L == 8:
                projected_top = adj(top) * z
                assert (z - top * projected_top).contains(acb_mat(z.nrows(), 64))
                z = projected_top
            Z[J, l, L] = z


def inds(L, s):
    if L == 8:
        return [0] if s == 0 else []
    return [k for k in range(2 * L + 1) if (L - k) % 3 == s]


witness = json.loads(Path(__file__).with_name("fixed_sixteen_witness.json").read_text())
scale = witness["scale"]
eps = one / 10**7
split = [arb(t) / scale for t in witness["split"]]
assert all(t >= 0 and t <= 1 for t in split)
Q = {}
allowance = {}
for L in range(9):
    for s in range(3):
        n = len(inds(L, s))
        if n:
            Q[L, s] = real_symmetric(witness["Q_%d_%d" % (L, s)], n, scale) + eps * eye(
                n
            )
            allowance[L, s] = eye(n)
scores = [[arb(0) for _ in range(4)] for J in (0, 1)]
for J in (0, 1):
    for par in (0, 1):
        for s in range(3):
            keys = [k for k in Z if k[0] == J and k[1] % 2 == par and inds(k[2], s)]
            if not keys:
                continue
            # Align rows in ascending signal spin, then ascending reference spin.
            keys.sort()
            rows = stack([sub(Z[k], inds(k[2], s), range(64)) for k in keys])
            n = rows.nrows()
            # Rational interior perturbations certify both strict positivity and the budget.
            Y = (
                real_symmetric(witness["Y_%d_%d_%d" % (J, par, s)], n, scale)
                + (one / 10**8) * eye(n)
            ) / (1 + (one / 10**8) * 10)
            hermitian_positive(Y)
            block = arb_mat(n, n)
            start = 0
            for _, l, L in keys:
                d = Q[L, s].nrows()
                for i in range(d):
                    for j in range(d):
                        block[start + i, start + j] = Q[L, s][i, j]
                        allowance[L, s][i, j] -= Y[start + i, start + j]
                start += d
            gap = acb_mat(block)
            for c, index in enumerate(classes):
                X = sub(rows, range(n), index)
                frame = X * adj(X)
                scores[J][c] += (acb_mat(Y) * frame).trace().real
                gap -= frame * (split[c] if J == 0 else 1 - split[c])
            hermitian_positive(gap)
for gap in allowance.values():
    hermitian_positive(gap)
cost_upper = sum(q.trace() for q in Q.values())
cost_lower = sum(min(x, y) for x, y in zip(*scores))
rate_lower = g * g / cost_upper
rate_upper = g * g / cost_lower
assert rate_lower > arb(2088671816) / 10**12
assert rate_upper < arb(2088672059) / 10**12
print("certified costs", cost_lower, cost_upper)
print("certified rates", rate_lower, rate_upper)
