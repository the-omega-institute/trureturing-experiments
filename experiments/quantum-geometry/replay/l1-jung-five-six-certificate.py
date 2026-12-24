"""Upper bound 3/4 for the Jung constant of l_1^5 and l_1^6 (Appendix E.8.1.15 with E.8.1.19.1).

A minimal contact certificate of a point cloud of diameter at most 1 and radius R has n labels with
sign vectors s_a in {-1,1}^d, contact points y_a and weights alpha_a > 0 such that
    sum alpha_a = 1,   sum alpha_a s_a = 0,   s_a . y_a = R,
and the weights are the only solution of the two balance equations.  If R > 3/4, every weight is
below 1/4, so both sign groups of every coordinate have at least three labels.  That leaves
    d = 5:  n = 6 and every coordinate splits the labels 3|3;
    d = 6:  n = 6 as before, or n = 7 and every coordinate splits the labels 3|4.
For vectors w_ab = -w_ba in R^d with sum_b w_ab = alpha_a s_a,
    R = sum_a alpha_a s_a . y_a = sum_{a<b} w_ab . (y_a - y_b) <= sum_{a<b} max_k |w_ab,k|,
because all l_1 distances are at most 1.

The program lists these patterns up to relabelling.  A coordinate is stored as its shore, the
three-label sign group (for n = 6 the one containing label 0; changing the sign of a coordinate
exchanges the two groups).  For one pattern of each class it finds vectors w by an exact rational
simplex run, then checks the identity sum_b w_ab = alpha_a s_a and the value of the bound in exact
arithmetic.  The conclusion uses only this last check and the enumeration.

Run with Python, no third-party package (about two minutes):
    python l1-jung-five-six-certificate.py"""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations


def weights(n, shores):
    """The solution of sum(alpha) = 1, alpha(shore) = 1/2 for every shore, or None unless unique."""
    rows = [[F(2)] * n + [F(2)]] + [[F(2 * (i in s)) for i in range(n)] + [F(1)] for s in shores]
    for col in range(n):
        piv = next((r for r in range(col, len(rows)) if rows[r][col] != 0), None)
        if piv is None:
            return None
        rows[col], rows[piv] = rows[piv], rows[col]
        p = rows[col][col]
        rows[col] = [x / p for x in rows[col]]
        for r in range(len(rows)):
            f = rows[r][col]
            if r != col and f != 0:
                rows[r] = [x - f * y for x, y in zip(rows[r], rows[col])]
    assert all(r[n] == 0 for r in rows[n:])
    return [rows[i][n] for i in range(n)]


def simplex_max(rows, rhs, cost, nvar):
    """max cost.x subject to rows.x <= rhs, x >= 0, with rhs >= 0.  Sparse exact tableau,
    smallest-index rule.  Returns the optimum and the multipliers of the rows."""
    m = len(rows)
    tab = []
    for i, row in enumerate(rows):
        r = dict(row)
        r[nvar + i] = F(1)
        if rhs[i]:
            r[-1] = F(rhs[i])
        tab.append(r)
    z = {j: -v for j, v in cost.items()}
    basis = list(range(nvar, nvar + m))
    while True:
        entering = [j for j, v in z.items() if j >= 0 and v < 0]
        if not entering:
            break
        col = min(entering)
        best = None
        for i in range(m):
            a = tab[i].get(col)
            if a is not None and a > 0:
                ratio = tab[i].get(-1, 0) / a
                if best is None or ratio < best[0] or (ratio == best[0] and basis[i] < basis[best[1]]):
                    best = (ratio, i)
        if best is None:
            raise RuntimeError("unbounded")
        i = best[1]
        piv = tab[i][col]
        prow = {j: v / piv for j, v in tab[i].items()}
        tab[i] = prow
        for target in [tab[r] for r in range(m) if r != i] + [z]:
            f = target.get(col)
            if f:
                for j, v in prow.items():
                    x = target.get(j, 0) - f * v
                    if x:
                        target[j] = x
                    else:
                        target.pop(j, None)
        basis[i] = col
    return z.get(-1, F(0)), [z.get(nvar + i, F(0)) for i in range(m)]


def flows(n, d, sign, alpha):
    """Vectors w[(a, b)], a < b, read off the multipliers of
    max sum_a alpha_a s_a . y_a  subject to  sum_k |y_ak - y_bk| <= 1,  y >= 0."""
    pairs = list(combinations(range(n), 2))
    ny = n * d
    rows, rhs = [], []
    for p, (a, b) in enumerate(pairs):
        for k in range(d):
            e = ny + p * d + k
            rows.append({a * d + k: F(1), b * d + k: F(-1), e: F(-1)})
            rows.append({a * d + k: F(-1), b * d + k: F(1), e: F(-1)})
            rhs += [0, 0]
        rows.append({ny + p * d + k: F(1) for k in range(d)})
        rhs.append(1)
    cost = {a * d + k: alpha[a] * sign[a][k] for a in range(n) for k in range(d)}
    _, mult = simplex_max(rows, rhs, cost, ny + len(pairs) * d)
    w = {}
    for p, pair in enumerate(pairs):
        base = p * (2 * d + 1)
        w[pair] = [mult[base + 2 * k] - mult[base + 2 * k + 1] for k in range(d)]
    return w


def certified_bound(n, d, sign, alpha, w):
    """Check sum_b w_ab = alpha_a s_a exactly and return sum_{a<b} max_k |w_ab,k|."""
    for a in range(n):
        for k in range(d):
            total = sum(w[(a, b)][k] for b in range(a + 1, n)) - sum(w[(b, a)][k] for b in range(a))
            if total != alpha[a] * sign[a][k]:
                raise RuntimeError("flow identity fails")
    return sum(max(abs(x) for x in v) for v in w.values())


def classes(n, d):
    """One pattern from every class under relabelling, with its weights and the class size
    inside the enumerated family."""
    full = (1 << n) - 1
    mask = lambda s: sum(1 << i for i in s)
    norm = (lambda m: m if m & 1 else full ^ m) if n == 6 else (lambda m: m)
    perms = list(permutations(range(n)))
    image = [[norm(sum(1 << p[i] for i in range(n) if m >> i & 1)) for m in range(full + 1)] for p in perms]
    if n == 6:
        shores = [s for s in combinations(range(n), 3) if 0 in s]
        family = combinations_with_replacement(shores, d)
    else:  # weights are unique only when the six shores differ; relabel so that one of them is {0, 1, 2}
        shores = list(combinations(range(n), 3))
        family = (((0, 1, 2),) + rest for rest in combinations(shores[1:], d - 1))
    seen, out, total = {}, [], 0
    for pattern in family:
        key = tuple(sorted(mask(s) for s in pattern))
        if key in seen:
            total += 1
            out[seen[key]][2] += 1
            continue
        alpha = weights(n, pattern)
        if alpha is None or min(alpha) <= 0 or max(alpha) >= F(1, 4):
            continue
        total += 1
        for table in image:
            seen[tuple(sorted(table[m] for m in key))] = len(out)
        out.append([pattern, alpha, 1])
    return out, total


def main():
    ok = True
    for d, n in ((5, 6), (6, 6), (6, 7)):
        reps, total = classes(n, d)
        bounds = {}
        for pattern, alpha, size in reps:
            sign = [[-1 if a in s else 1 for s in pattern] for a in range(n)]
            bound = certified_bound(n, d, sign, alpha, flows(n, d, sign, alpha))
            bounds.setdefault((bound, tuple(sorted(alpha))), []).append(size)
            ok = ok and bound <= F(3, 4)
        print("d = %d, n = %d: %d patterns in %d classes" % (d, n, total, len(reps)))
        for (bound, alpha), sizes in sorted(bounds.items()):
            print("  bound %s  weights %s  classes %d  patterns %d"
                  % (bound, " ".join(str(x) for x in alpha), len(sizes), sum(sizes)))
    print("RESULT:", "every pattern has bound <= 3/4" if ok else "NOT as stated")


if __name__ == "__main__":
    main()
