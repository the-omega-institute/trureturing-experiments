"""Exact finite check for T_lambda mirror obstructions. See README.md."""

import sympy as s
from math import gcd, comb, isqrt
from collections import Counter

X = s.symbols("x")


def stable(f):
    """Necessary disk test by successive reciprocal-polynomial reductions."""
    g = [a * 6 ** (len(f) - 1 - i) * 5**i for i, a in enumerate(f)]
    while len(g) > 1:
        u, v = g[0], g[-1]
        if abs(v) >= u:
            return False
        g = [u * g[k] - v * g[-1 - k] for k in range(len(g) - 1)]
        c = gcd(*g)
        g = [a // c for a in g]
    return True


def candidates(n, *, residue=False):
    """Use Newton sums to bound the next monic coefficient."""
    S = [0] + [(n * 6**k - 1) // 5**k for k in range(1, n + 1)]
    B = [(comb(n, k) * 6**k - 1) // 5**k for k in range(n + 1)]
    counts = Counter()

    def dfs(f, p, carry):
        k = len(f)
        b = sum(f[i] * p[k - i] for i in range(1, k))
        lower = max(-B[k], -((S[k] + b) // k))
        u = min(B[k], (S[k] - b) // k)
        if k < n:
            choices = range(lower, u + 1)
            if carry is not None:
                choices = range(lower + (lower + carry) % 2, u + 1, 2)
            for a in choices:
                next_carry = None if carry is None else (carry + a) // 2
                yield from dfs(f + [a], p + [-b - k * a], next_carry)
            return
        if carry is not None:
            lower = max(lower, -carry)
            u = min(u, -carry)
        for a in range(lower, min(u, -1) + 1):
            v = f + [a]
            if carry is not None:
                assert abs(sum(c << i for i, c in enumerate(v))) == 1
            counts["bound"] += 1
            if sum(v) <= 0 or sum(v[::2]) <= sum(v[1::2]):
                continue
            counts["endpoints"] += 1
            if not stable(v):
                continue
            counts["schur"] += 1
            pol = s.Poly.from_list(v, X)
            if not pol.is_irreducible:
                continue
            counts["irr"] += 1
            if pol.count_roots(0, s.oo) != 1 or pol.count_roots(-s.oo, -1):
                continue
            counts["remain"] += 1
            yield tuple(v)

    # Each initial carry fixes one sign of the reciprocal evaluation.
    starts = (0, 1) if residue else (None,)
    out = sorted(v for c in starts for v in dfs([1], [n], c))
    print(n, counts)
    return out


N = 1 << 48


def root(v, z):
    """Enclose a reciprocal root by n|P/P'| using Gaussian integers."""
    a, b = round(z.real * N), round(z.imag * N)
    P = Q = D = E = 0
    for j, c in enumerate(reversed(v)):
        D, E = D * a - E * b + P * N, D * b + E * a + Q * N
        P, Q = P * a - Q * b + c * N**j, P * b + Q * a
    assert D or E
    radius = isqrt((len(v) - 1) ** 2 * N * N * (P**2 + Q**2) // (D**2 + E**2)) + 1
    assert (D**2 + E**2) * radius**2 > (len(v) - 1) ** 2 * N**2 * (P**2 + Q**2)
    R = isqrt(a * a + b * b) + 1 + radius
    return a, b, radius, R


def cproof(v, z):
    a, b, e, R = root(v, z)
    if R >= N:
        return None
    x, y = N, 0
    M = N
    L = N
    d = 0
    for j in range(1, 1025):
        M = (M * R + N - 1) // N
        d = (R * d + e * (abs(x) + abs(y)) + N - 1) // N + 2
        x, y = (x * a - y * b) // N + 2 * N, (x * b + y * a) // N
        L = min(L, x - d - M)
        if L <= 0:
            return None
        if 2 * M < N - R:
            return j, L, e


def disks(z, cen, r, depth=20, cap=5000):
    """Floating proposals only. Every accepted disk is checked again exactly."""
    seen = 0

    def visit(c, rad, d):
        nonlocal seen
        seen += 1
        if seen > cap or d > depth:
            return False
        if d and rad + abs(c - cen) < r - 0.00001:
            return True
        if abs(c + 1) <= rad + 0.00001:
            return False
        g = abs(c + 1) ** 2 - rad * rad
        return visit(2 + z * c, abs(z) * rad, d + 1) and visit(
            2 * (c + 1).conjugate() / g, 2 * rad / g, d + 1
        )

    if visit(cen, r, 0):
        return seen


def searchdisk(v):
    targets = sorted(
        [
            1 / complex(z)
            for z in s.nroots(s.Poly.from_list(v, X))
            if z.as_real_imag()[1] > 0 and abs(complex(z)) > 1
        ],
        key=abs,
    )
    best = (1e6, None)
    for w in targets:
        for i in range(2, 25):
            for j in range(-12, 9):
                c = (i + 1j * j) / 8
                lo = max(abs(c - 1), abs(c - 2))
                for k in range(int(8 * lo) + 1, int(8 * abs(1 + c)) + 1):
                    n = disks(w, c, k / 8, 22, min(1500, best[0]))
                    if n and n < best[0]:
                        best = (n, (w, c, k / 8))
    return best


def exactdisk(v, w, c, r):
    a, b, e, R = root(v, w)
    assert R < N
    x0, y0, t0 = int(c.real * N), int(c.imag * N), int(r * N)
    assert all((x0 - i * N) ** 2 + y0 * y0 < t0 * t0 for i in (1, 2))
    seen = 0
    ub = 0

    def visit(x, y, t, d):
        nonlocal seen, ub
        seen += 1
        assert seen <= 50000 and d <= 150
        if d and t < t0 and (x - x0) ** 2 + (y - y0) ** 2 < (t0 - t) ** 2:
            return
        ub = max(ub, x + t)
        g = (x + N) ** 2 + y * y - t * t
        assert g > 0
        visit(
            (x * a - y * b) // N + 2 * N,
            (x * b + y * a) // N,
            (R * t + e * (abs(x) + abs(y))) // N + 3,
            d + 1,
        )
        visit(
            2 * N * N * (x + N) // g,
            (-2 * N * N * y) // g,
            2 * t * N * N // g + 3,
            d + 1,
        )

    visit(x0, y0, t0, 0)
    return seen, ub // N + 1


def grid(w, k, cap):
    a, b, e, R = 0, -w, 1, w + 1
    assert R < N
    m = 1 << k
    S = N // m
    t = (7072 * S + 9999) // 10000
    Q = [(i * m + x, y) for i in [1, 2] for x in [-1, 0] for y in [-1, 0]]
    seen = set(Q)

    def hit(cx, cy, r):
        for i in range((cx - r) // S, (cx + r) // S + 1):
            dx = max(i * S - cx, cx - (i + 1) * S, 0)
            ry = isqrt(r * r - dx * dx)
            for j in range((cy - ry) // S, (cy + ry) // S + 1):
                if (i, j) not in seen:
                    Q.append((i, j))
                    seen.add((i, j))

    while Q:
        i, j = Q.pop()
        x, y = i * S + S // 2, j * S + S // 2
        g = (x + N) ** 2 + y * y - t * t
        assert g > 0
        hit(
            (x * a - y * b) // N + 2 * N,
            (x * b + y * a) // N,
            (R * t + e * (abs(x) + abs(y))) // N + 3,
        )
        hit(2 * N * N * (x + N) // g, (-2 * N * N * y) // g, 2 * t * N * N // g + 3)
        assert len(seen) <= cap
    return (
        "closed",
        len(seen),
        max(x + 1 for x, y in seen if y in [0, -1]),
    )


def check_eight():
    # For x^8+x^2-1 the reciprocal root is -i*r with r^8+r^6=1.
    def poly(j):
        return j**8 + j**6 * N**2 - N**8

    lo, hi = 0, N
    while hi - lo > 1:
        c = (hi + lo) // 2
        if poly(c) < 0:
            lo = c
        else:
            hi = c
    assert poly(lo) < 0 < poly(hi)
    answer = grid(lo, 6, 150000)
    assert answer == ("closed", 37019, 237)
    return answer


def check_six():
    x = X
    p = s.Poly(x**6 + x**4 - 1, x)
    r = s.Rational
    ((lo, hi),) = [
        interval for interval, _ in p.intervals(eps=r(1, 10**12)) if interval[0] > 0
    ]
    a, b = s.Poly(1, x), s.Poly(2, x)
    trace = []
    for j in range(8):
        if j == 1:
            A, B = a, b
        h = a - b
        L = sum(min(h.nth(i) * lo**i, h.nth(i) * hi**i) for i in range(6))
        H = sum(max(h.nth(i) * lo**i, h.nth(i) * hi**i) for i in range(6))
        if L > 0:
            a = (h * s.Poly(x, x)) % p
            trace.append("1")
        elif H < 0:
            b = (-h * s.Poly(x, x)) % p
            trace.append("2")
        else:
            raise ValueError()
    assert "".join(trace) == "21222221"
    assert ((a * B - b * A) % p).is_zero
    return "".join(trace)


def check_radius():
    x, y = s.symbols("x y")
    Q = s.Rational
    r = Q(5, 6)
    for k in range(1, 5):
        p = s.Poly(
            6**k
            * (
                2 * sum(r**j * s.chebyshevt(j, x) for j in range(k))
                + r**k * (s.chebyshevt(k, x) - 1)
            ),
            x,
        )
        assert p.count_roots(-1, 1) == 0 and p.eval(-1) > 0
        points = {
            1: [-1, 1],
            2: [-1, -Q(1, 2), 0, 1],
            3: [-1, 0, 1],
            4: [-1, 0, Q(1, 4), Q(1, 2), 1],
        }[k]
        for a, b in zip(points, points[1:]):
            assert (
                min(
                    s.Poly(
                        s.cancel(
                            (1 + y) ** k * p.as_expr().subs(x, (a + b * y) / (1 + y))
                        ),
                        y,
                    ).all_coeffs()
                )
                > 0
            )
        print(k, p.as_expr(), p.eval(-1))
    assert (Q(12, 5) * (x**2 + Q(11, 36)) - (x**2 + 2 * x)).expand().as_poly(
        x
    ).discriminant() < 0
    assert r**5 * Q(12, 5) < 1
    print("tail", r**5 * Q(12, 5))


def classify(v):
    if v == (1, 0, 1, 0, 0, 0, -1):
        return "cycle", check_six()
    if v == (1, 0, 0, 0, 0, 0, 1, 0, -1):
        return "grid", check_eight()
    for z in s.nroots(s.Poly.from_list(v, X)):
        if z.as_real_imag()[1] > 0:
            proof = cproof(v, 1 / complex(z))
            if proof:
                return "half-plane", proof
    _, proposal = searchdisk(v)
    if proposal is None:
        raise ArithmeticError(f"unresolved {v}")
    return "disk", exactdisk(v, *proposal)


def main():
    if not __debug__:
        raise RuntimeError("assertions must be enabled")
    check_radius()
    for n, expected in [(5, 8), (6, 5), (7, 93), (8, 111)]:
        fs = candidates(n)
        assert len(fs) == expected
        counts = Counter()
        for v in fs:
            kind, data = classify(v)
            counts[kind] += 1
            if kind != "half-plane":
                print(v, kind, data)
        print("degree", n, counts)
        direct = [v for v in fs if abs(sum(a << i for i, a in enumerate(v))) == 1]
        assert direct == candidates(n, residue=True)
        print("residue survivors", n, len(direct))
    for n in (9, 10):
        fs = candidates(n, residue=True)
        assert len(fs) == 8
        for v in fs:
            kind, data = classify(v)
            assert kind == "half-plane"
            print(v, kind, data)
        print("degree", n, "verified", len(fs))


if __name__ == "__main__":
    main()
