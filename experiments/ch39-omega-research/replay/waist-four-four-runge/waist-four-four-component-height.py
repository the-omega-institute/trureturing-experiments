"""Exact bounded-height search on the four selected 4+4 components."""

from fractions import Fraction
from math import gcd
from pathlib import Path
from runpy import run_path
from sys import argv

from flint import fmpq_poly, nmod_poly


def coefficients(primitive):
    width = max(powers[2] for powers in primitive)
    table = [[0] * (width + 1) for _ in range(49)]
    for (t, s, tau), value in primitive.items():
        assert s == 0
        table[t][tau] = value
    return table


def viable_transport_residues(table, prime):
    rows = [nmod_poly(row, prime) for row in table]
    allowed = set()
    for tau in range(prime + 1):
        specialized = ([row(tau) for row in rows] if tau < prime
                       else [row[-1] % prime for row in table])
        if not specialized[-1]:
            # The first control may reduce to the point at infinity.
            allowed.add(tau)
            continue
        polynomial = nmod_poly(specialized, prime)
        t = nmod_poly([0, 1], prime)
        if polynomial.gcd(pow(t, prime, polynomial) - t).degree() > 0:
            allowed.add(tau)
    return allowed


def exact_fibre(table, tau):
    a, b = tau.numerator, tau.denominator
    degree = len(table[0]) - 1
    basis = [a**power * b**(degree - power) for power in range(degree + 1)]
    return fmpq_poly([sum(x*y for x, y in zip(row, basis, strict=True)) for row in table])


def scan(height, table, *, allow_reciprocal=False, excluded_transports=frozenset(), verbose=True):
    primes = (59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113,
              127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199)
    allowed = {prime: viable_transport_residues(table, prime) for prime in primes}
    counts = [0] * (1 + len(primes))
    candidates = []
    for b in range(1, height + 1):
        inverse = {prime: pow(b, -1, prime) if b % prime else 0 for prime in primes}
        filters = [(prime, inverse[prime], allowed[prime]) for prime in primes]
        for a in range(-height, height + 1):
            if gcd(a, b) != 1:
                continue
            counts[0] += 1
            for index, (prime, inv, residues) in enumerate(filters, 1):
                if (a * inv % prime if inv else prime) not in residues:
                    break
                counts[index] += 1
            else:
                candidates.append(Fraction(a, b))
    if verbose:
        print(f"Height {height}: {counts[0]} reduced transports", flush=True)
        for prime, count in zip(primes, counts[1:], strict=True):
            print(f"mod {prime}: {len(allowed[prime])}/{prime+1} residues and {count} transports retained",
                  flush=True)
    unresolved = []
    exact_candidates = [tau for tau in candidates if tau not in excluded_transports]
    for tau in sorted(exact_candidates):
        polynomial = exact_fibre(table, tau)
        if not polynomial:
            unresolved.append((str(tau), "zero fibre"))
            continue
        acute = [str(root) for root, _ in polynomial.roots()
                 if root not in (0, 1, -1) and (allow_reciprocal or abs(root) < 1)]
        if acute:
            unresolved.append((str(tau), acute))
    if verbose:
        print("Acute rational projected candidates:", unresolved, flush=True)
    return counts[0], len(exact_candidates), unresolved


if __name__ == "__main__":
    source = Path(__file__).with_name("waist-four-four-component-genus.py")
    model = run_path(str(source))
    height = int(argv[1]) if len(argv) > 1 else 2048
    expected = (1225, 412, 444, 309)
    for case, expected_survivors in zip(model["CASES"], expected, strict=True):
        polynomial = model["certify"](*case)
        table = coefficients(model["integer_primitive"](polynomial))
        total, surviving, candidates = scan(height, table)
        if height == 2048:
            assert (total, surviving, candidates) == (5102343, expected_survivors, [])
        order, mounting = case[:2]
        print(f"{order}, {mounting:+d}: height {height}, {total} tested, "
              f"{surviving} exact fibres, acute candidates {candidates}", flush=True)
