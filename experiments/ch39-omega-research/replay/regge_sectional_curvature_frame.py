"""Exact frame on algebraic curvature tensors for the five simplex generators."""

from itertools import combinations, combinations_with_replacement, permutations

import sympy as sp
from flint import fmpq, fmpq_mat
from regge_ambient_hinge_action import V, add, neg, sheet, star, transform

if not __debug__:
    raise RuntimeError(
        "Run the certificate without Python optimization so every exact check is active."
    )

pairs = list(combinations(range(4), 2))
coords = list(combinations_with_replacement(range(6), 2))
v = list(sp.eye(4).columnspace()) + [-sp.ones(4, 1)]
G = sp.eye(4) - sp.ones(4) / 5
g2 = sp.Matrix(6, 6, lambda i, j: G.extract(pairs[i], pairs[j]).det())


def wedge(a, b):
    return sp.Matrix([a[i] * b[j] - a[j] * b[i] for i, j in pairs])


def covector(a, b):
    w = wedge(a, b)
    return [w[i] * w[j] * (1 + int(i != j)) for i, j in coords]


def entries(row, i, j, k, l):
    if i == j or k == l:
        return 0
    a = pairs.index(tuple(sorted([i, j])))
    b = pairs.index(tuple(sorted([k, l])))
    return row[coords.index(tuple(sorted([a, b])))] * (1 if (i < j) == (k < l) else -1)


def verify_sectional_frame():
    standard = sp.eye(21).columnspace()
    bianchi = sp.Matrix(
        [
            [
                entries(r, 0, 1, 2, 3) - entries(r, 0, 2, 1, 3) + entries(r, 0, 3, 1, 2)
                for r in standard
            ]
        ]
    )
    Gi = G.inv()
    ric = sp.Matrix(
        [
            [
                sum(
                    Gi[k, l] * entries(r, k, i, l, j)
                    for k in range(4)
                    for l in range(4)
                )
                for r in standard
            ]
            for i, j in combinations_with_replacement(range(4), 2)
        ]
    )
    first = [(v[i], v[j]) for i, j in combinations(range(5), 2)]
    second = []
    for i in range(5):
        for j, k in combinations([m for m in range(5) if m != i], 2):
            plane = (v[i], v[j] + v[k])
            if covector(*plane) not in [covector(*x) for x in second]:
                second.append(plane)
    A, B = [sp.Matrix([covector(a, b) for a, b in group]) for group in (first, second)]
    C = sp.Matrix.hstack(*bianchi.nullspace())
    W = sp.Matrix.hstack(*bianchi.col_join(ric).nullspace())
    print(
        "algebraic, Weyl, sample counts/ranks",
        C.cols,
        W.cols,
        A.rows,
        B.rows,
        (A * C).rank(),
        (A * W).rank(),
        (B * C).rank(),
        (A.col_join(B) * C).rank(),
        (A.col_join(B) * W).rank(),
    )
    # Euclidean Gram of squared bivector evaluation functionals on algebraic curvature.
    wa = [wedge(a, b) for a, b in first + second]
    gram = sp.Matrix(len(wa), len(wa), lambda i, j: ((wa[i].T * g2 * wa[j])[0]) ** 2)
    print("first gram", gram[:10, :10].eigenvals())
    print("second gram", gram[10:, 10:].eigenvals())
    print("joint gram", gram.eigenvals())

    assert (C.cols, W.cols, A.rows, B.rows) == (20, 10, 10, 15)
    assert (
        (A * C).rank(),
        (A * W).rank(),
        (B * C).rank(),
        (A.col_join(B) * C).rank(),
        (A.col_join(B) * W).rank(),
    ) == (10, 5, 15, 20, 10)
    q = sp.Rational
    assert gram[10:, 10:].eigenvals() == {q(8, 5): 1, q(22, 25): 5, q(2, 5): 9}
    assert gram[:10, :10].eigenvals() == {q(3, 5): 1, q(2, 5): 4, q(7, 25): 5}
    assert gram.eigenvals() == {
        q(11, 5): 1,
        q(4, 5): 4,
        q(2, 5): 5,
        (29 - sp.sqrt(241)) / 50: 5,
        (29 + sp.sqrt(241)) / 50: 5,
        0: 5,
    }


def verify_mixed_hinge_planes():
    a, b = V[0], add(V[1], V[2])
    hinges, counts, edges = star()
    rays = {a, b, add(a, b), neg(a), neg(b), neg(add(a, b))}
    group = []
    for pi in permutations(V):
        for sign in (1, -1):
            M = tuple(tuple(sign * pi[j][i] for j in range(4)) for i in range(4))
            if {transform(M, z) for z in rays} == rays:
                group.append(M)
    assert len(group) == 16
    orbits = []
    for h in hinges:
        if not sp.Matrix((a, b, *h)).det():
            continue
        orb = frozenset(tuple(sorted(transform(M, z) for z in h)) for M in group)
        if orb not in orbits:
            orbits.append(orb)
    H = [
        [sum(hinges[h][e] for h in orb) for orb in orbits] + [sheet(a, b).get(e, 0)]
        for e in edges
    ]
    R, n = fmpq_mat(H).rref()
    ans = {}
    for i in range(n):
        j = next(k for k in range(len(orbits) + 1) if R[i, k])
        if j == len(orbits):
            raise ValueError("No solution")
        ans[j] = R[i, len(orbits)]
    print(len(orbits), n, ans)
    for i, orb in enumerate(orbits):
        h = min(orb)
        print(i, len(orb), counts[h], h, ans.get(i, 0))
    assert (len(orbits), n) == (5, 5)
    expected = {
        ((-1, -1, -1, -1), (-1, -1, 0, 0)): (16, 4, fmpq(1, 4)),
        ((-1, -1, -1, -1), (-1, -1, 0, -1)): (16, 6, fmpq(1, 6)),
        ((-1, -1, -1, -1), (0, -1, 0, -1)): (16, 4, fmpq(1, 8)),
        ((-1, -1, 0, -1), (-1, -1, 0, 0)): (16, 4, fmpq(1, 8)),
        ((-1, -1, -1, -1), (0, -1, 0, 0)): (8, 6, fmpq(1, 3)),
    }
    assert {
        min(orbit): (len(orbit), counts[min(orbit)], ans[i])
        for i, orbit in enumerate(orbits)
    } == expected
    assert all(sum(v * r[j] for j, v in ans.items()) == r[-1] for r in H)


if __name__ == "__main__":
    verify_sectional_frame()
    verify_mixed_hinge_planes()
