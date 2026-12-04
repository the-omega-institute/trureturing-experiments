"""Verify projection witnesses and the arithmetic split of the half-retention census."""

import argparse
from fractions import Fraction
from itertools import product
from math import comb, gcd

from check_census import egf


def prime_factors(n):
    factors = []
    p = 2
    while p*p <= n:
        if n % p == 0:
            factors.append(p)
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        factors.append(n)
    return factors


def quadratic_product(x, y):
    """Product of integer coefficient pairs in Z[sqrt(3)]."""
    a, b = x
    c, d = y
    return a*c + 3*b*d, a*d + b*c


def dot(x, y):
    terms = [quadratic_product(a, b) for a, b in zip(x, y)]
    return tuple(map(sum, zip(*terms)))


def frame_degree(groups, rank, size, norm_squared):
    """Each group consists of a row and its multiplicity, without expanding repeats."""
    assert sum(count for _, count in groups) == size
    assert all(len(row) == rank and dot(row, row) == (norm_squared, 0) for row, _ in groups)
    for i in range(rank):
        for j in range(rank):
            terms = [quadratic_product(row[i], row[j]) for row, _ in groups]
            for h in (0, 1):
                value = sum(count*term[h] for (_, count), term in zip(groups, terms))
                assert rank*value == (size*norm_squared if i == j and h == 0 else 0)
    # The normalized Gram is a rank-r projection by the checked tight-frame identity.
    return 2 if any(dot(x, y)[1] for x, _ in groups for y, _ in groups) else 1


def rank_two_frame(m):
    unit = (2, 0)
    zero = (0, 0)
    pairs = m//2 if m % 2 == 0 else (m-3)//2
    groups = [([unit, zero], pairs), ([zero, unit], pairs)] if pairs else []
    if m % 2:
        groups += [([unit, zero], 1), ([(-1, 0), (0, 1)], 1), ([(-1, 0), (0, -1)], 1)]
    return frame_degree(groups, 2, m, 4)


def fourier_degree(p, frequencies):
    """Check each cyclic diagonal of P²=P in Q[X]/Phi_p at X=zeta_p."""
    assert prime_factors(p) == [p] and p > 2
    residues = {f % p for f in frequencies}
    assert len(residues) == len(frequencies) and {(-f) % p for f in residues} == residues
    for shift in range(p):
        defect = [0]*p
        for a in residues:
            for b in residues:
                for j in range(p):
                    defect[(a*j + b*(shift-j)) % p] += 1
            defect[(a*shift) % p] -= p
        # A polynomial of degree <p vanishes iff all p coefficients are equal.
        assert len(set(defect)) == 1

    # Offsets are Galois conjugates of the neighbor entry and hence lie in
    # its field. Distinct exponents are compared modulo the same Phi_p.
    orbit = set()
    for multiplier in range(1, p):
        polynomial = [0]*p
        for frequency in residues:
            polynomial[multiplier*frequency % p] += 1
        orbit.add(tuple(value-polynomial[-1] for value in polynomial[:-1]))
    return len(orbit)


def rank_two_index(m):
    degrees = [rank_two_frame(m)]
    for p in prime_factors(m):
        if p % 4 == 3:
            degree = fourier_degree(p, (-1, 1))
            assert degree == (p-1)//2
            # Repeating each row m/p times replaces P by P tensor J_(m/p)/(m/p).
            degrees.append(degree)
    upper = gcd(*degrees)
    # The written reciprocity obstruction supplies the lower bound for index two.
    even_degree_required = m % 2 and all(p % 4 == 1 for p in prime_factors(m))
    assert upper == (2 if even_degree_required else 1)
    return upper


def half_retention():
    # Rank three on seven slots: three axis vectors, four tetrahedron vertices.
    axes = [([(3*int(i == j), 0) for j in range(3)], 1) for i in range(3)]
    vertices = [([(0, s) for s in signs], 1) for signs in product((-1, 1), repeat=3)
                if signs[0]*signs[1]*signs[2] == 1]
    assert frame_degree(axes + vertices, 3, 7, 9) == 2
    assert fourier_degree(7, (-1, 0, 1)) == 3
    # Full cube on eight slots gives an entirely rational rank-three Gram.
    cube = [([(s, 0) for s in signs], 1) for signs in product((-1, 1), repeat=3)]
    assert frame_degree(cube, 3, 8, 3) == 1
    higher_ranks = {(m, k) for m in range(2, 9) for k in range(2, m) if 2*k < m}
    assert higher_ranks == {(5, 2), (6, 2), (7, 2), (7, 3), (8, 2), (8, 3)}
    assert {m for m, k in higher_ranks if k == 2 and rank_two_index(m) == 2} == {5}

    # A five-slot rank-two block leaves three labels. Each is empty/flat,
    # or all three form one rank-one block with 2^(3-1) sign assignments.
    exceptional = comb(8, 5)*(2**3 + 2**(3-1))
    total = int(sum(egf(Fraction(1)).values()))
    assert (exceptional, total-exceptional) == (672, 49937)
    print(f"Half-retention index two: {exceptional}; index one: {total-exceptional}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sizes", nargs="*", type=int, default=[2, 3, 5, 7, 9, 13, 15, 25])
    args = parser.parse_args()
    if not __debug__ or any(m < 2 for m in args.sizes):
        parser.error("Enable assertions and use sizes of at least two.")
    for m in args.sizes:
        print(f"Rank two, size {m}: index {rank_two_index(m)}.")
    half_retention()
