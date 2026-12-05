"""Certify independence of the Gaussian shared-branch square classes."""

from fractions import Fraction
from itertools import chain, product
from math import lcm
from pathlib import Path
from runpy import run_path

from sympy import primerange
from sympy.polys.domains import QQ_I


HERE = Path(__file__).resolve().parent
PRIME_LIMIT = 3433


def branch_constants():
    shared = run_path(str(HERE / "waist-four-four-double-diagonal.py"))
    model = run_path(str(HERE / "waist-four-four-equal-first-elimination.py"))
    projections = run_path(str(HERE / "waist-four-four-global-finiteness.py"))
    for order, mounting in product((Fraction(3, 14), Fraction(1, 3)), (-1, 1)):
        systems = projections["phase_systems"](model, order, mounting)
        first = next(systems)
        boundary, jets = shared["reset_boundary"](first[1].to_dict(), order, mounting)
        for _, _, _, _, phase, _ in chain((first,), systems):
            _, active = shared["transport_modulus"](phase, boundary, jets)
            for _, (_, _, kappa) in sorted(active.items()):
                yield QQ_I(0, 2) * kappa


def integer_representatives():
    values = []
    for eta in branch_constants():
        denominator = lcm(int(eta.x.denominator), int(eta.y.denominator))
        # Multiplying by the square of the common denominator preserves its class.
        real = int(eta.x * denominator) * denominator
        imaginary = int(eta.y * denominator) * denominator
        values.extend(((real, imaginary), (real, -imaginary)))
    assert len(values) == 256
    return values


def main():
    values = integer_representatives()
    pivots = {}
    contributing_primes = []
    for prime in primerange(5, PRIME_LIMIT + 1):
        if prime % 4 != 1:
            continue
        exponent = (prime - 1) // 2
        nonsquare = 2
        while pow(nonsquare, exponent, prime) == 1:
            nonsquare += 1
        gaussian_root = pow(nonsquare, exponent // 2, prime)
        assert gaussian_root**2 % prime == prime - 1
        previous_rank = len(pivots)
        for embedding in (gaussian_root, -gaussian_root):
            residues = [(real + imaginary * embedding) % prime for real, imaginary in values]
            if not all(residues):
                continue
            row = sum(1 << column for column, residue in enumerate(residues)
                      if pow(residue, exponent, prime) == prime - 1)
            while row:
                leading = row.bit_length()
                if leading not in pivots:
                    pivots[leading] = row
                    break
                row ^= pivots[leading]
        if len(pivots) > previous_rank:
            contributing_primes.append(prime)
        if len(pivots) == len(values):
            break
    assert len(pivots) == 256
    print(f"Rank 256 from {len(contributing_primes)} split primes through {contributing_primes[-1]}.")
    print("The 128 shared-branch constants and their 128 conjugates are independent.")


if __name__ == "__main__":
    main()
