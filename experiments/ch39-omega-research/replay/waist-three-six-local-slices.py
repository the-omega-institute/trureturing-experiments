"""Certify local points at every prime through the Hasse–Weil cutoff."""

from math import comb, gcd
from pathlib import Path
from runpy import run_path

from flint import fmpz, nmod_poly


ROOT = Path(__file__).resolve().parent
COMPONENTS = run_path(str(ROOT / "waist-three-six-projective-fibre-bound.py"))
LIMIT = 530_000
# Target, middle sign, prime, first control, reciprocal chart, residue, modulus.
WITNESSES = (
    (4, -1, 2, -24, False, 2, 4),
    (4, -1, 3, -24, False, 9, 27),
    (4, -1, 7, -30, False, 31, 49),
    (4, -1, 17, -30, False, 867, 4913),
    (4, -1, 29, -29, False, 210, 841),
    (4, 1, 2, -24, False, 0, 4),
    (4, 1, 3, -24, False, 3, 9),
    (4, 1, 5, -30, False, 2, 25),
    (4, 1, 7, -30, False, 23, 49),
    (4, 1, 17, -30, False, 867, 4913),
    (4, 1, 29, -29, False, 744, 841),
    (6, -1, 2, -24, True, 2, 4),
    (6, -1, 3, -24, False, 8, 9),
    (6, -1, 7, -30, False, 6, 49),
    (6, -1, 17, -30, False, 3468, 4913),
    (6, -1, 29, -29, False, 350, 841),
    (6, -1, 197, -30, False, 17533, 38809),
    (6, 1, 2, -24, False, 0, 2),
    (6, 1, 3, -24, False, 1, 9),
    (6, 1, 17, -30, False, 3468, 4913),
    (6, 1, 29, -29, False, 649, 841),
    (6, 1, 197, -30, False, 17533, 38809),
)


def translate(coefficients, base, scale):
    return tuple(scale**j * sum(value*comb(i,j)*base**(i-j)
                                for i,value in enumerate(coefficients) if i >= j)
                 for j in range(len(coefficients)))


def evaluate(coefficients, point, modulus):
    value = 0
    for coefficient in reversed(coefficients):
        value = (value*point+coefficient) % modulus
    return value


def verify():
    primes = [p for p in range(2,LIMIT+1) if fmpz(p).is_prime()]
    for target, branch, rows in COMPONENTS["select_components"]():
        places = set()
        for index, sign, prime, fixed, reciprocal, residue, modulus in WITNESSES:
            if (index, sign) != (target, branch):
                continue
            controls = [fixed**i for i in range(21)]
            specialized = [sum(c*x for c,x in zip(row,controls,strict=True)) for row in rows]
            scale = modulus//prime
            base, digit = residue % scale, residue//scale
            coefficients = translate(specialized[::-1] if reciprocal else specialized, base, scale)
            content = gcd(*coefficients)
            assert content > 0
            reduced = [coefficient//content for coefficient in coefficients]
            derivative = [i*value for i,value in enumerate(reduced) if i]
            assert evaluate(reduced, digit, prime) == 0
            assert evaluate(derivative, digit, prime) != 0
            chart = "1/b" if reciprocal else "b"
            print(f"Target {index}, middle {sign:+d}, p={prime}: simple root at "
                  f"{chart}={residue} mod {modulus} after scaling.", flush=True)
            places.add(prime)
        for prime in primes:
            if prime in places:
                continue
            reductions = [nmod_poly(row,prime) for row in rows]
            for a in range(prime):
                fibre = nmod_poly([poly(a) for poly in reductions],prime)
                if fibre and any(multiplicity == 1 for _,multiplicity in fibre.roots()):
                    break
            else:
                raise AssertionError((target,branch,prime))
        print(f"Target {target}, middle {branch:+d}: all {len(primes)} primes through "
              f"{LIMIT} have certified local points.", flush=True)


if __name__ == "__main__":
    verify()
