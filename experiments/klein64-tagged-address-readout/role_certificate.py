"""Transport and verify star dual charges with designated roles omitted."""

import itertools
from flint import arb, acb, arb_mat, acb_mat
from spin_certificate import adj, eye, hermitian_positive, stack


def cube_rotations(v):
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
    return rot


def core_dual_scores(w, targets, Z, rot, representatives, padding, shrinkage):
    stab = [p for p in rot if p[0] == 0]
    scores = {}
    for rep in representatives:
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
            Y = (Y + acb_mat(eye(n)) * padding) / (1 + shrinkage)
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
    return scores
