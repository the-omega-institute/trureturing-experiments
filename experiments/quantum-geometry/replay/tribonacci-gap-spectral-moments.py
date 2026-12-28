#!/usr/bin/env python3
"""Exact controls for Tribonacci gap-slope cosine moments.

All coefficient arithmetic is in Z[t]/(t^3+t^2+t-1).  This
checks the finite supertile counting formula, not the spectral theorem.
"""
from collections import Counter

SUB = {"A": "AB", "B": "AC", "C": "A"}
K = {"A": 2, "B": 1, "C": 0}
F = {"A": (0, 1, 0), "B": (0, 0, 1), "C": (1, -1, -1)}
FF = {"AA": (-1, 2, 0), "AB": F["B"], "BA": F["B"],
      "AC": F["C"], "CA": F["C"]}

def step(word):
    return "".join(SUB[a] for a in word)

def blocks(n):
    result = {a: a for a in SUB}
    for _ in range(n):
        result = {a: step(w) for a, w in result.items()}
    return result

def add(a, b):
    return tuple(x+y for x, y in zip(a, b))

def scale(a, n):
    return tuple(n*x for x in a)

def times_t(a):
    u, v, w = a
    return (w, u-w, v-w)

def within(U, h):
    return sum(K[U[j]]*K[U[j+h]] for j in range(len(U)-h))

def cross(U, V, h):
    assert min(len(U), len(V)) > h
    return sum(K[U[j]]*K[V[j+h-len(U)]]
               for j in range(len(U)-h, len(U)))

def minimal_level(h):
    n, U = 0, blocks(0)
    while min(map(len, U.values())) <= h:
        n += 1
        U = {a: step(w) for a, w in U.items()}
    return n

def covariance(h, n):
    U = blocks(n)
    assert min(map(len, U.values())) > h
    coeff = (0, 0, 0)
    for a, f in F.items():
        coeff = add(coeff, scale(f, within(U[a], h)))
    for ab, f in FF.items():
        coeff = add(coeff, scale(f, cross(U[ab[0]], U[ab[1]], h)))
    for _ in range(n):
        coeff = times_t(coeff)
    return add(coeff, (-3, 2, 0))

EXPECTED = [( -3, 6, 1), (-7, 10, 4), (-3, 5, 2),
            (-8, 12, 4), (2, -3, -1), (-11, 18, 4),
            (1, -4, 4), (-13, 22, 4), (-5, 4, 9),
            (-3, 8, -4), (-10, 14, 7)]

def main():
    W = blocks(9)["A"]
    assert set(a+b for a, b in zip(W, W[1:])) == set(FF)
    pairs = Counter(a+b for a, b in zip(W, W[1:]))
    letters = Counter(W)
    controls = 0
    for h in range(65):
        n = minimal_level(h)
        U = blocks(n)
        observed = covariance(h, n)
        assert observed == covariance(h, n+1) == covariance(h, n+2)
        if h < len(EXPECTED):
            assert observed == EXPECTED[h], (h, observed)
        # Exact finite count on a real substitution block. No irrational
        # numerical approximation is needed to check the decomposition.
        expanded = "".join(U[a] for a in W)
        lhs = within(expanded, h)
        rhs = sum(letters[a]*within(U[a], h) for a in SUB)
        rhs += sum(pairs[ab]*cross(U[ab[0]], U[ab[1]], h) for ab in FF)
        assert lhs == rhs, (h, lhs, rhs)
        controls += 1
    print("PASS: 65 exact finite-word partitions; 130 independent-level identities; 11 explicit moments")
    for h, c in enumerate(EXPECTED):
        print(h, scale(c, 16))

if __name__ == "__main__":
    main()
