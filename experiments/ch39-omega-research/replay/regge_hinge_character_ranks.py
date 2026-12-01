"""Ranks depend only on products of subsets of phases that equal one."""

import math
from collections import Counter
from itertools import combinations, combinations_with_replacement

import sympy as sp
from flint import fmpq_mat
from regge_ambient_hinge_action import star

if not __debug__:
    raise RuntimeError(
        "Run the certificate without Python optimization so every exact check is active."
    )

universe = set(range(5))
edges = [frozenset(i) for n in (1, 2) for i in combinations(range(5), n)]
tri = []
for a, b in combinations(edges, 2):
    if a & b:
        continue
    c = frozenset(universe - a - b)
    if not c:
        continue
    t = tuple(sorted([a, b, c], key=lambda s: (len(s), tuple(sorted(s)))))
    if t not in tri:
        tri.append(t)
assert len(tri) == 25


def edge(s):
    return (s, 1) if len(s) <= 2 else (frozenset(universe - s), -1)


def rank(neutral):
    rows = []
    for parts in tri:
        places = [edge(x) for x in parts]
        zeroes = [e for e, _ in places if e in neutral]
        r = [0] * 15
        if len(zeroes) == 1:
            r[edges.index(zeroes[0])] = 1
        if len(zeroes) == 0:
            for e, sign in places:
                r[edges.index(e)] = sign
        rows.append(r)
    return fmpq_mat(rows).rank()


def possible(m, d):
    """Generic non-self-inverse phases in the character fiber d·theta=m/2 mod 1."""
    if not any(d):
        return m % 2 == 0
    g = math.gcd(*d)
    v = tuple(k // g for k in d)
    i = next(i for i, n in enumerate(v) if n)
    prohibited = []
    for a in range(len(v)):
        row = [0] * len(v)
        row[a] = 2
        prohibited.append(row)
        for b in range(a):
            for s in (-1, 1):
                row = [0] * len(v)
                row[a] = 1
                row[b] = s
                prohibited.append(row)
    for j in range(g):
        trapped = False
        for row in prohibited:
            if row[i] % v[i] == 0:
                r = row[i] // v[i]
                if (
                    all(q == r * n for q, n in zip(row, v))
                    and r * (m + 2 * j) % (2 * g) == 0
                ):
                    trapped = True
                    break
        if not trapped:
            return True
    return False


def classify():
    # Entry 0 is phase +1, 1 is -1; (2+2j,3+2j) are a nontrivial inverse pair.
    signatures = set()
    for row in combinations_with_replacement(range(12), 5):
        counts = Counter(row)
        d = [
            counts[2 + 2 * j] - counts[3 + 2 * j]
            for j in range(5)
            if counts[2 + 2 * j] + counts[3 + 2 * j]
        ]
        if not possible(counts[1], d):
            continue
        key = set()
        for subset in edges:
            letters = [row[i] for i in subset]
            if len(letters) == 1:
                neutral = letters[0] == 0
            else:
                a, b = letters
                neutral = (a == b and a < 2) or (a >= 2 and (a ^ 1) == b)
            if neutral:
                key.add(subset)
        n = rank(key)
        expected = (
            0
            if counts[0] == 5
            else 7
            if counts[0] == 3 or counts[1] == 4 and counts[0] == 1
            else 11
        )
        assert n == expected, (counts, n, expected)
        signatures.add((counts[0], sum(len(e) == 2 for e in key), n))
    print("exhaustive unit-circle character signatures:", sorted(signatures))


def matrix(hinges, z):
    ans = []
    for h, w in sorted(hinges.items()):
        r = [0] * 15
        for (edge, p), v in w.items():
            idx = sum(k << i for i, k in enumerate(edge)) - 1
            phase = sp.prod(sp.sympify(z[i]) ** k for i, k in enumerate(p))
            r[idx] += sp.Rational(int(v.p), int(v.q)) * phase
        ans.append(r)
    return sp.Matrix(ans)


def verify_ambient_minor():
    hs, _, _ = star()
    q = sp.symbols("q", nonzero=True)
    T = matrix(hs, [1, 1, 1, q])
    # Pivot choice at 2 selects one Laurent polynomial minor; factor it before using it on the unit circle.
    fixed = T.subs(q, 2)
    rr = fixed.T.rref()[1]
    cc = fixed[list(rr), :].rref()[1]
    det = sp.factor(T[list(rr), list(cc)].det(method="domain-ge"))
    assert sp.cancel(det - 2187 * (q - 1) ** 12 / (8192 * q**10)) == 0
    print(rr, cc, det)
    for z in ((-1, -1, -1, -1), (1, 1, 1, 1)):
        rank = matrix(hs, list(map(sp.Integer, z))).rank()
        assert rank == (5 if z[0] == 1 else 11)
        print(z, rank)


if __name__ == "__main__":
    classify()
    verify_ambient_minor()
