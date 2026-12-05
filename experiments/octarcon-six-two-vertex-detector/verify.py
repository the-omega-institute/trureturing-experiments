"""Certified invariant measurements on a fixed six-plus-two cube token."""

from itertools import product
from math import comb, prod
from flint import acb, acb_mat, arb, ctx

ctx.prec = 256
I = acb(0, 1)


def sqrt_ratio(a, b=1):
    return (arb(a) / b).sqrt()


omega = (-1 + I * sqrt_ratio(3)) / 2
spinors = (
    [(1, 0)]
    + [(sqrt_ratio(2, 3), omega**i / sqrt_ratio(3)) for i in range(3)]
    + [(1 / sqrt_ratio(3), -sqrt_ratio(2, 3) * omega**i) for i in range(3)]
    + [(0, 1)]
)


def conj(z):
    return acb(z).conjugate()


def adj(M):
    return M.transpose().conjugate()


def norm(z):
    return (z * conj(z)).real


def projected(inds):
    """Apply 3 P_top + P_next to the ordered local product and normalize."""
    n = len(inds)
    words = list(product((0, 1), repeat=n))
    v = [prod(spinors[i][b] for i, b in zip(inds, row)) for row in words]

    def sym(fixed):
        buckets = {}
        for i, row in enumerate(words):
            key = (sum(row), row[fixed] if fixed is not None else 0)
            buckets.setdefault(key, []).append(i)
        ans = [0] * len(words)
        for ix in buckets.values():
            mean = sum((acb(v[i]) for i in ix), acb(0)) / len(ix)
            for i in ix:
                ans[i] = mean
        return ans

    top = sym(None)
    singles = [sym(i) for i in range(n)]
    vec = [
        (4 - n) * a + arb(n - 1) / n * sum(row) for a, row in zip(top, zip(*singles))
    ]
    size = sum(norm(a) for a in vec).sqrt()
    return [a / size for a in vec]


def coherent(i, n):
    a, b = [acb(x) for x in spinors[i]]
    return [sqrt_ratio(comb(n, k)) * a ** (n - k) * b**k for k in range(n + 1)]


def get_columns(i, reference):
    """Couple one physical reference qubit at a time, keeping each multiplicity path."""
    signal = coherent(i, 7)
    cur = [(7, [[a * b for b in reference] for a in signal])]
    for s in range(8):
        nxt = []
        for n, arr in cur:
            h = len(arr[0]) // 2
            plus = [[acb(0) for j in range(h)] for k in range(n + 2)]
            minus = [[acb(0) for j in range(h)] for k in range(n)]
            for k, row in enumerate(arr):
                u, d = row[:h], row[h:]
                g1, g2 = sqrt_ratio(n + 1 - k, n + 1), sqrt_ratio(k + 1, n + 1)
                g3, g4 = sqrt_ratio(k, n + 1), sqrt_ratio(n - k, n + 1)
                for j in range(h):
                    plus[k][j] += g1 * u[j]
                    plus[k + 1][j] += g2 * d[j]
                    if k > 0:
                        minus[k - 1][j] -= g3 * u[j]
                    if k < n:
                        minus[k][j] += g4 * d[j]
            nxt.append((n + 1, plus))
            if n:
                nxt.append((n - 1, minus))
        cur = nxt
    out = {}
    for n, arr in cur:
        out.setdefault(n, []).append([row[0] for row in arr])
    return {n: acb_mat(rows) for n, rows in out.items()}


def positive(A):
    # Interval LDL*. Use the proven real diagonal of the Hermitian input.
    n = A.nrows()
    mins = []
    for i in range(n):
        d = A[i, i].real
        if not d > 0:
            raise ArithmeticError(f"undecided LDL pivot {i}: {d}")
        mins.append(d)
        for j in range(i + 1, n):
            ratio = A[j, i] / d
            for k in range(i + 1, j + 1):
                A[j, k] -= ratio * conj(A[k, i])
    return min(x.lower() for x in mins)


def rates(matrices, n, correct):
    """Check the effect sum by its eight-column Gram matrix and enclose wrong reports."""
    S = sum(
        (V * adj(V) for V in matrices),
        acb_mat(matrices[0].nrows(), matrices[0].nrows()),
    )
    R = S + acb_mat(
        [
            [arb(1) / 1024 if i == j else 0 for j in range(S.nrows())]
            for i in range(S.nrows())
        ]
    )
    target = [
        V * acb_mat([[conj(z)] for z in coherent(i, n)]) for i, V in enumerate(matrices)
    ]
    Z = R.solve(
        acb_mat([[target[j][i, 0] for j in range(8)] for i in range(R.nrows())])
    )
    G = adj(Z) * Z
    signals = [adj(V) * Z for V in matrices]
    probs = [
        [sum(norm(M[k, i]) for k in range(n + 1)) for i in range(8)] for M in signals
    ]
    G = -G
    for i in range(8):
        if not probs[i][i] > 0:
            raise ArithmeticError(f"unresolved correct weight {i}")
        G[i, i] += probs[i][i] / correct
    wrong = (
        correct
        * sum(
            sum(probs[j][i] for j in range(8) if j != i) / probs[i][i] for i in range(8)
        )
        / 8
    )
    print("sector", n, "min slack pivot", positive(G), "wrong", wrong, flush=True)
    return wrong


def main():
    reference = [u * v for u in projected(list(range(1, 7))) for v in projected([0, 7])]
    columns = [get_columns(i, reference) for i in range(8)]
    p0 = arb(4) / 397
    c3 = arb(9) / 1000
    c5 = arb(1) / 40 - p0 - c3
    W = sum(rates([d[n] for d in columns], n, c) for n, c in [(3, c3), (5, c5)])
    print("wrong total", W, "target 1/40", flush=True)
    if not W < arb(2743353745) / 10**12:
        raise ArithmeticError(f"wrong-rate upper bound failed: {W}")
    # Upper bounds on C - slope*W give a lower bound valid for every POVM.
    eps = arb(1) / 10**7
    slope = arb(23) / 4
    bounds = arb(0)
    for n in [1, 3, 5, 7, 9, 11, 13, 15]:
        V = [d[n] for d in columns]
        h = V[0].nrows()
        states = [v * adj(v) for v in V]
        S = sum(states, acb_mat(h, h))
        bound = acb_mat(h, h)
        if n == 1:
            cols = [
                v * acb_mat([[conj(z)] for z in coherent(i, 1)])
                for i, v in enumerate(V)
            ]
            A = acb_mat([[c[j, 0] for c in cols] for j in range(h)])
            e = acb_mat([[1 / sqrt_ratio(8)] for i in range(8)])
            w = A * e
            bound = (A * adj(A) - w * adj(w)) * (arb(59) / 50)
        for i in range(h):
            bound[i, i] += eps
        for state in states:
            positive(bound + slope * S - (1 + slope) * state)
        bounds += sum(bound[j, j].real for j in range(h)) / 8
        print("dual sector", n, h, flush=True)
    lb = (arb(1) / 40 - bounds) / slope
    print("fixed-reference mean wrong lower bound", lb)
    if not lb > arb(20211300) / 10**10:
        raise ArithmeticError(f"fixed-reference lower bound failed: {lb}")


if __name__ == "__main__":
    main()
