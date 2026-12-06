"""Fifteen-qubit reciprocal columns and the shared star-budget certificate."""

import sympy as sp
from flint import arb, acb, arb_mat, acb_mat
from spin_certificate import (
    adj,
    cg,
    eye,
    hermitian_positive,
    polynomial,
    real_symmetric,
    stack,
    sub,
)


def star_columns():
    one = arb(1)
    sqrt2 = arb(2).sqrt()
    sqrt3 = arb(3).sqrt()
    phase3 = acb(-one / 2, sqrt3 / 2)
    phase6 = acb(one / 2, sqrt3 / 2)
    v = [(1, 0)]
    for k in (0, 1):
        for i in range(3):
            v.append(
                (
                    (sqrt2 if k == 0 else one) / sqrt3,
                    phase6**k * phase3**i * (one if k == 0 else sqrt2) / sqrt3,
                )
            )
    v.append((0, 1))
    f = [polynomial(v[:i] + v[i + 1 :]) for i in range(8)]
    top = acb_mat([[z] for z in polynomial(v + v[1:])])
    targets = [(0, i) for i in range(8)] + [(i, 0) for i in range(1, 8)]
    pair = acb_mat(
        [[f[a][k] * f[b][t] for a, b in targets] for k in range(8) for t in range(8)]
    )
    Z = {}
    for l in range(8):
        transform = arb_mat(2 * l + 1, 64)
        for k in range(8):
            for t in range(8):
                m = 7 - k - t
                if abs(m) <= l:
                    transform[l - m, 8 * k + t] = cg(7, 7, l, 7 - 2 * k, 7 - 2 * t)
        proj = acb_mat(transform) * pair
        for J in (2 * l - 1, 2 * l + 1):
            if J < 0:
                continue
            z = acb_mat(J + 1, 15)
            for a in (0, 1):
                for k in range(2 * l + 1):
                    twice_m = 1 - 2 * a + 2 * l - 2 * k
                    if abs(twice_m) > J:
                        continue
                    coefficient = cg(
                        1, 2 * l, sp.Rational(J, 2), 1 - 2 * a, 2 * (l - k)
                    )
                    c = coefficient * (arb(J + 1) / 2).sqrt()
                    for i, (x, y) in enumerate(targets):
                        z[(J - twice_m) // 2, i] += c * proj[k, i] * v[max(x, y)][a]
            if J == 15:
                comp = adj(top) * z
                assert (z - top * comp).contains(acb_mat(z.nrows(), 15))
                z = comp
            Z[J, l] = z
    return v, pair, targets, top, Z


def star_budget(w, top, Z, diagonal_fraction, extra_columns=()):
    one = arb(1)

    def indices(J, s):
        if J == 15:
            t = next(k for k in range(16) if abs(top[k, 0]) > one / 100)
            return [0] if (J - 2 * t) % 3 == s else []
        return [k for k in range(J + 1) if (J - 2 * k) % 3 == s]

    eps = one / 10**8
    primal_margin = (1000 if extra_columns else 10) * eps
    Q = {}
    A = {}
    for j in range(1, 16, 2):
        for s in range(3):
            n = len(indices(j, s))
            if not n:
                continue
            Q[j, s] = real_symmetric(
                w["Q_%d_%d" % (j, s)], n, w["star_scale"]
            ) + primal_margin * eye(n)
            A[j, s] = eye(n)
    scores = [arb(0) for _ in range(15)]
    for par in (0, 1):
        for s in range(3):
            keys = sorted(k for k in Z if k[1] % 2 == par and indices(k[0], s))
            rows = stack([sub(Z[k], indices(k[0], s), range(15)) for k in keys])
            n = rows.nrows()
            Y = (
                real_symmetric(w["Y_%d_%d" % (par, s)], n, w["star_scale"])
                + eps * eye(n)
            ) / (1 + 8 * eps)
            hermitian_positive(Y)
            block = arb_mat(n, n)
            start = 0
            for j, l in keys:
                d = Q[j, s].nrows()
                for i in range(d):
                    for t in range(d):
                        block[start + i, start + t] = Q[j, s][i, t]
                        A[j, s][i, t] -= Y[start + i, start + t]
                start += d
            first = sub(rows, range(n), [0])
            F = rows * adj(rows) + (1 - 2 * diagonal_fraction) * first * adj(first)
            if extra_columns:
                extra = sub(rows, range(n), extra_columns)
                F += extra * adj(extra) / 100
            gap = acb_mat(block) - F
            hermitian_positive(gap)
            charges = adj(rows) * acb_mat(Y) * rows
            scores = [x + charges[i, i].real for i, x in enumerate(scores)]
    for gap in A.values():
        hermitian_positive(gap)
    return sum(q.trace() for q in Q.values()), scores
