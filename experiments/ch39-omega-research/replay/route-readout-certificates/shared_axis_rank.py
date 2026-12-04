"""Frame-free classification at unknown visibility, using symmetric-matrix coordinates."""

from gram_witnesses import coeff, pairs, Mat as fmpq_mat
from itertools import combinations
from collections import Counter
from math import sqrt


def gap(a, b, ticks):
    rows = [
        coeff(a[i], a[j]) + [-v for v in coeff(b[i], b[j])]
        for i, j in combinations(ticks, 2)
    ]
    D = fmpq_mat([r[:12] for r in rows])
    assert D.rank() == 12
    V = fmpq_mat(
        [
            [
                r[j] - (r[2] if j in (0, 1) else 0)
                for j in (0, 1, 3, 4, 5, 6, 7, 8, 9, 10, 11)
            ]
            for r in rows
        ]
    )
    d = fmpq_mat([[r[2]] for r in rows])
    w = d - V * (V.transpose() * V).solve(V.transpose() * d)
    assert all(t == 0 for t in V.transpose() * w)
    return (w.transpose() * w)[0, 0] / (4 * 1296**2 * len(rows))


if __name__ == "__main__":
    for t in combinations(range(7), 6):
        g = Counter(gap(x, y, t) for a, b in pairs for x, y in ((a, b), (b, a)))
        m = min(g)
        lo, hi = 0, 10**8
        while hi - lo > 1:
            v = (lo + hi) // 2
            if v * v * m.denominator < 10**16 * m.numerator:
                lo = v
            else:
                hi = v
        print("visibility", t, "half-gap^2", m, "bound*1e8", lo, hi, "instances", g[m])
