"""Certify the worst-cell rate with fifteen reference qubits and eight labels."""

import itertools
import json
from pathlib import Path
from flint import arb, acb, arb_mat, acb_mat, ctx
from spin_certificate import adj, eye, hermitian_positive, stack
from star_certificate import star_columns, star_budget
from verify import RECIPROCAL_SUCCESS

ctx.prec = 384
one = arb(1)
g = arb(RECIPROCAL_SUCCESS.numerator) / RECIPROCAL_SUCCESS.denominator
v, pair, targets, top, Z = star_columns()
w = json.loads(Path(__file__).with_name("eight_label_witness.json").read_text())
upper, charges = star_budget(w, top, Z, arb(0))
cost_lower = sum(charges) + charges[0]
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
