"""Eliminate the outer controls in bounded rational inner slices."""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import product
from math import gcd, lcm, prod
from pathlib import Path
from runpy import run_path

from flint import fmpq_mpoly_ctx, fmpq_poly, nmod_poly


HERE = Path(__file__).resolve().parent
MODEL = run_path(str(HERE / "waist-three-six-outer-projection.py"))
RING = fmpq_mpoly_ctx.get(("a", "b"), "lex")
PROJECTIVE_PRIMES = (31, 59, 71, 83, 151)


def specialize(polynomial, coordinate, value):
    terms = {}
    for (a, b, c), coeff in polynomial.to_dict().items():
        key, power = ((a, b), c) if coordinate == "c" else ((0, b), a)
        terms[key] = terms.get(key, 0) + coeff * value**power
    return RING.from_dict(terms)


def univariate(polynomial, coordinate):
    coefficients = polynomial.to_dict()
    if coordinate == "a":
        return fmpq_poly([coefficients.get((i, 0), 0)
                          for i in range(polynomial.degrees()[0]+1)])
    return fmpq_poly([coefficients.get((0, i), 0)
                      for i in range(polynomial.degrees()[1]+1)])


def scan(reset, phases, c):
    f = specialize(reset, "c", c)
    roots = set()
    for phase in phases[1 if c > 0 else -1]:
        h = specialize(phase, "c", c)
        resultant = univariate(f.resultant(h, "b"), "a")
        assert resultant, c
        for a, _ in resultant.roots():
            roots.add(str(a))
            if not 0 < abs(a) < 1:
                continue
            fibre = univariate(specialize(f, "a", a), "b").gcd(
                univariate(specialize(h, "a", a), "b"))
            assert fibre and all(not 0 < abs(b) < 1 for b, _ in fibre.roots())
    return roots


def primitive_integer_terms(polynomial):
    rows = polynomial.to_dict()
    denominator = lcm(*(int(value.denominator) for value in rows.values()))
    integers = {key: int(value * denominator) for key, value in rows.items()}
    divisor = gcd(*integers.values())
    return {key: value // divisor for key, value in integers.items()}


def fibre_rows(terms, degree, prime):
    control = pow(3, -1, prime)
    powers = [pow(control, n, prime) for n in range(degree+1)]
    rows = [[0]*(degree+1) for _ in range(degree+1)]
    for (a, b, c), value in terms.items():
        rows[b][a] = (rows[b][a] + value * powers[c]) % prime
    return [nmod_poly(row, prime) for row in rows]


def has_projective_common_root(first, second, prime):
    for a in range(prime+1):
        first_values = [row(a) if a < prime else row[len(first)-1] for row in first]
        second_values = [row(a) if a < prime else row[len(second)-1] for row in second]
        if not first_values[-1] and not second_values[-1]:
            return True
        common = nmod_poly(first_values, prime).gcd(nmod_poly(second_values, prime))
        if not common or (common.degree() > 0 and common.roots()):
            return True
    return False


def certify_projective_class():
    _, reset, phase, _ = MODEL["equations"](6)
    assert reset.degrees() == (8, 8, 8)
    first = primitive_integer_terms(reset)
    pending = {}
    for a, b, c, third, fifth in product((-1, 1), repeat=5):
        signs = a, b, c, 1, third, fifth
        polynomial = phase(signs)
        assert polynomial.degrees() == (6, 6, 6)
        pending[signs] = primitive_integer_terms(polynomial)
    excluded = []
    for prime in PROJECTIVE_PRIMES:
        first_rows = fibre_rows(first, 8, prime)
        remaining = {key: phase_terms for key, phase_terms in pending.items()
                     if has_projective_common_root(first_rows, fibre_rows(phase_terms, 6, prime), prime)}
        excluded.append(len(pending)-len(remaining))
        pending = remaining
    assert not pending and excluded == [16, 2, 4, 8, 2]
    print("Target 6 projective class 3c=1 modulo", prod(PROJECTIVE_PRIMES),
          "excludes charts", excluded, flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--height", type=int, default=24)
    parser.add_argument("--class-only", action="store_true")
    args = parser.parse_args()
    certify_projective_class()
    if args.class_only:
        raise SystemExit(0)
    controls = tuple(
        Fraction(n, d) for d in range(2, args.height+1) for n in range(1-d, d)
        if n and gcd(n, d) == 1
    )
    for index in (4, 6):
        _, reset, phase, _ = MODEL["equations"](index)
        phases = {sign: [phase((a, b, sign, 1, third, fifth))
                         for a, b, third, fifth in product((-1, 1), repeat=4)]
                  for sign in (-1, 1)}
        all_roots = set()
        for c in controls:
            all_roots.update(scan(reset, phases, MODEL["flint_rational"](c)))
        if args.height == 24:
            assert len(controls) == 358 and all_roots == {"-1", "1"}
        print(index, len(controls), "controls,", 16 * len(controls), "sign systems,",
              "rational resultant roots:", sorted(all_roots), flush=True)
