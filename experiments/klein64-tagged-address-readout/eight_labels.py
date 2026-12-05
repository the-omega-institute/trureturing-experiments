"""Certify the worst-cell rate with fifteen reference qubits and eight labels."""

import itertools
import json
from pathlib import Path

import sympy as sp
from flint import arb, acb, arb_mat, acb_mat, ctx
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
from verify import RECIPROCAL_SUCCESS

ctx.prec = 384
one = arb(1)
g = arb(RECIPROCAL_SUCCESS.numerator) / RECIPROCAL_SUCCESS.denominator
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
                coefficient = cg(1, 2 * l, sp.Rational(J, 2), 1 - 2 * a, 2 * (l - k))
                c = coefficient * (arb(J + 1) / 2).sqrt()
                for i, (x, y) in enumerate(targets):
                    z[(J - twice_m) // 2, i] += c * proj[k, i] * v[max(x, y)][a]
        if J == 15:
            comp = adj(top) * z
            assert (z - top * comp).contains(acb_mat(z.nrows(), 15))
            z = comp
        Z[J, l] = z
w = json.loads(Path(__file__).with_name("eight_label_witness.json").read_text())


def indices(J, s):
    if J == 15:
        t = next(k for k in range(16) if abs(top[k, 0]) > one / 100)
        return [0] if (J - 2 * t) % 3 == s else []
    return [k for k in range(J + 1) if (J - 2 * k) % 3 == s]


eps = one / 10**8
Q = {}
A = {}
for j in range(1, 16, 2):
    for s in range(3):
        n = len(indices(j, s))
        if not n:
            continue
        Q[j, s] = real_symmetric(
            w["Q_%d_%d" % (j, s)], n, w["star_scale"]
        ) + 10 * eps * eye(n)
        A[j, s] = eye(n)
cost_lower = arb(0)
for par in (0, 1):
    for s in range(3):
        keys = sorted(k for k in Z if k[1] % 2 == par and indices(k[0], s))
        rows = stack([sub(Z[k], indices(k[0], s), range(15)) for k in keys])
        n = rows.nrows()
        Y = (
            real_symmetric(w["Y_%d_%d" % (par, s)], n, w["star_scale"]) + eps * eye(n)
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
        F = rows * adj(rows) + first * adj(first)
        gap = acb_mat(block) - F
        hermitian_positive(gap)
        cost_lower += (acb_mat(Y) * F).trace().real
for gap in A.values():
    hermitian_positive(gap)
upper = sum(q.trace() for q in Q.values())
print("uniform star costs", cost_lower, upper, flush=True)
print("uniform star rates", g * g / (4 * upper), g * g / (4 * cost_lower), flush=True)
# Rotations of this vertex numbering are the signed proper permutations of the cube.
xyz = []
for x, y in v:
    z = acb(x).conjugate() * y
    xyz.append(
        (
            2 * z.real,
            2 * z.imag,
            acb(x).real * acb(x).real
            - acb(y).real * acb(y).real
            - acb(y).imag * acb(y).imag,
        )
    )
# Build the rotation list from exact distance classes and orientation.
M = [[None] * 8 for i in range(8)]
for i in range(8):
    for j in range(8):
        t = sum(acb(v[i][k]).conjugate() * v[j][k] for k in (0, 1))
        val = 3 * (t.real * t.real + t.imag * t.imag)
        hit = [k for k in range(4) if val.contains(k)]
        assert len(hit) == 1
        M[i][j] = hit[0]


def det(tr):
    return arb_mat([list(xyz[j]) for j in tr]).det()


rot = []
# Code the same canonical order by the images of vertices zero, one, two.
for p in itertools.permutations(range(8)):
    if (
        all(M[a][b] == M[p[a]][p[b]] for a in range(8) for b in range(a))
        and det((0, 1, 2)) * det(p[:3]) > 0
    ):
        rot.append(p)
assert len(rot) == 24, (len(rot), det((0, 1, 2)), xyz)
stab = [p for p in rot if p[0] == 0]
scores = {}
for rep in (1, 4, 7):
    budget = {j: acb_mat(eye(1 if j == 15 else j + 1)) for j in range(1, 16, 2)}
    totals = [arb(0) for _ in targets]
    for par in (0, 1):
        keys = sorted(k for k in Z if k[1] % 2 == par)
        rows = stack([Z[k] for k in keys])
        n = rows.nrows()
        re, im = w["iso_Y_%d_%d" % (rep, par)]
        p = 0
        Y = acb_mat(n, n)
        for i in range(n):
            for t in range(i + 1):
                z = acb(re[p], im[p]) / w["iso_scale"]
                p += 1
                Y[i, t] = z
                Y[t, i] = z.conjugate()
        assert p == len(re) == len(im)
        Y = (Y + acb_mat(eye(n)) * (one / 1000)) / (1 + one / 100)
        hermitian_positive(Y)
        starts = 0
        for j, l in keys:
            d = budget[j].nrows()
            for i in range(d):
                for t in range(d):
                    budget[j][i, t] -= Y[starts + i, starts + t]
            starts += d
        u = adj(rows) * Y * rows
        totals = [x + u[i, i].real for i, x in enumerate(totals)]
    for B in budget.values():
        hermitian_positive(B)
    perm = next(p for p in rot if p[0] == rep)
    for p in stab:
        i = p[rep]
        for idx, (a, b) in enumerate(targets):
            scores[i, p[perm[a]], p[perm[b]]] = totals[idx]
lower_iso = arb(0)
for a in range(8):
    for b in range(8):
        if a == b == 0:
            continue
        options = [scores[i, a, b] for i in {a, b} if i != 0]
        lower_iso += min(options)
print("isolated cost lower bound", lower_iso, flush=True)
assert lower_iso > 802 and lower_iso > 4 * upper
assert g * g / (4 * upper) > arb(720338408) / 10**12
assert g * g / (4 * cost_lower) < arb(720338484) / 10**12
