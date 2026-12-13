"""Replay the exact squared CHSH cutoff in the rational planar family."""

from fractions import Fraction
from itertools import product
from math import gcd, isqrt


CEILING = 200_000
BRUTE_CEILING = 256


def primitive_triples(ceiling):
    for m in range(2, isqrt(ceiling - 1) + 1):
        largest_n = min(m - 1, isqrt(ceiling - m * m))
        for n in range(1, largest_n + 1):
            if (m - n) % 2 == 1 and gcd(m, n) == 1:
                a, b = sorted((m * m - n * n, 2 * m * n))
                yield a, b, m * m + n * n


def brute_primitives(ceiling):
    triples = set()
    for a in range(1, ceiling):
        for b in range(a, isqrt(ceiling * ceiling - a * a) + 1):
            hypotenuse_squared = a * a + b * b
            c = isqrt(hypotenuse_squared)
            if c * c == hypotenuse_squared and gcd(a, b) == 1:
                triples.add((a, b, c))
    return triples


def pell_parameters(ceiling):
    m, n = 2, 1
    while m * m + n * n <= ceiling:
        assert abs(m * m - n * n - 2 * m * n) == 1
        yield m, n
        m, n = 2 * m + n, m


def pell_hypotenuses(ceiling):
    for m, n in pell_parameters(ceiling):
        yield m * m + n * n


def verify():
    triples = list(primitive_triples(CEILING))
    brute = brute_primitives(BRUTE_CEILING)
    assert {triple for triple in triples if triple[2] <= BRUTE_CEILING} == brute

    scores_at_hypotenuse = {}
    for a, b, c in triples:
        score = Fraction(4 * (a + b)**2, c * c)
        scores_at_hypotenuse[c] = max(score, scores_at_hypotenuse.get(c, 0))

    rungs = tuple(pell_hypotenuses(CEILING))
    rung_set = set(rungs)
    expected_hypotenuse = 5
    winning_hypotenuse = 0
    best_score = Fraction(0)
    records = []
    control = None
    for cutoff in range(5, CEILING + 1):
        candidate = scores_at_hypotenuse.get(cutoff, 0)
        if candidate > best_score:
            best_score = candidate
            winning_hypotenuse = cutoff
            records.append(cutoff)
        if cutoff in rung_set:
            expected_hypotenuse = cutoff
        deficit = Fraction(4, expected_hypotenuse**2)
        assert winning_hypotenuse == expected_hypotenuse, cutoff
        assert best_score == 8 - deficit, cutoff
        if cutoff == 13:
            control = winning_hypotenuse, 8 - best_score

    assert tuple(records) == rungs
    assert control == (5, Fraction(4, 25))
    print(f"{len(triples):,} primitive triples agree with the Pell formula at all "
          f"{CEILING - 4:,} integer cutoffs from 5 through {CEILING:,}")
    print(f"Independent leg enumeration matches all {len(brute)} primitive triples through {BRUTE_CEILING}")
    print(f"Strict record hypotenuses {', '.join(map(str, records))}")
    print(f"At cutoff 13 the winning hypotenuse is {control[0]} and the squared deficit is {control[1]}")


X = ((0, 1), (1, 0))
Z = ((1, 0), (0, -1))


def kron(left, right):
    return tuple(
        tuple(left[i][j] * right[k][l] for j, l in product(range(2), repeat=2))
        for i, k in product(range(2), repeat=2)
    )


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def apply(matrix, vector):
    return tuple(dot(row, vector) for row in matrix)


def chsh(a0, a1, b0, b1):
    zz, zx, xz, xx = kron(a0, b0), kron(a0, b1), kron(a1, b0), kron(a1, b1)
    return tuple(
        tuple(zz[i][j] + zx[i][j] + xz[i][j] - xx[i][j] for j in range(4))
        for i in range(4)
    )


def verify_fixed_pauli_preparation():
    s = chsh(Z, X, Z, X)
    phi_minus = (1, 0, 0, -1)
    psi_plus = (0, 1, 1, 0)
    assert apply(s, phi_minus) == (2, 2, 2, -2)
    assert apply(s, psi_plus) == (2, -2, -2, -2)

    for m, n in pell_parameters(CEILING):
        seed = tuple(m * u + n * v for u, v in zip(phi_minus, psi_plus))
        score = Fraction(dot(seed, apply(s, seed)), dot(seed, seed))
        h = m*m + n*n
        assert abs(m*m - 2*m*n - n*n) == 1
        assert score == Fraction(2*(m*m - n*n + 2*m*n), h)
        assert score**2 == 8 - Fraction(4, h*h)
        print((m, n), "c=", h, "CHSH=", score, "squared gap=", 8 - score**2)

    opposite_x = tuple(tuple(-entry for entry in row) for row in X)
    opposite_z = tuple(tuple(-entry for entry in row) for row in Z)
    pauli = (X, Z, opposite_x, opposite_z)
    phi_plus = (1, 0, 0, 1)
    fixed_seed_bound = max(
        abs(Fraction(dot(phi_plus, apply(chsh(*axes), phi_plus)), 2))
        for axes in product(pauli, repeat=4)
    )
    assert fixed_seed_bound == 2
    print("Fixed Phi+ and this four-direction menu: maximum", fixed_seed_bound)



if __name__ == "__main__":
    verify()
    verify_fixed_pauli_preparation()
