"""Certify the specialized product S48^64 at the common mod-23 transport."""

from fractions import Fraction
from itertools import product
from math import gcd, lcm, prod
from pathlib import Path
from runpy import run_path

from flint import fmpq, fmpq_poly, nmod_poly
from sympy import primerange


HERE = Path(__file__).resolve().parent
DENOMINATOR = 264817382100
MARKED_PERIOD = 477806502227
LONG_PRIME_CYCLES = {29, 31, 37, 41, 43, 47}


def reconstruct():
    arms = run_path(str(HERE / "waist-four-four-equal-first-elimination.py"))
    model = run_path(str(HERE / "waist-four-four-global-finiteness.py"))
    for order, mounting in product((Fraction(3, 14), Fraction(1, 3)), (-1, 1)):
        for _, reset, signs, branch, phase, _ in model["phase_systems"](arms, order, mounting):
            reset_scale, phase_scale = (lcm(*(int(c.denominator) for c in form.to_dict().values()))
                                        for form in (reset, phase))
            reset_degree, phase_degree = (form.degrees() for form in (reset, phase))
            transport_degree_bound = reset_degree[2] * phase_degree[1] + phase_degree[2] * reset_degree[1]
            for inverse, tau in enumerate((fmpq(1, DENOMINATOR), fmpq(-DENOMINATOR))):
                left, right = (form.subs({2: tau}) for form in (reset, phase))
                assert left.degrees()[1] == reset_degree[1] and right.degrees()[1] == phase_degree[1]
                projected = left.resultant(right, "s")
                coefficients = {}
                for (first, second, transport), value in projected.to_dict().items():
                    assert second == transport == 0
                    coefficients[first] = value
                univariate = fmpq_poly([coefficients.get(i, 0) for i in range(max(coefficients)+1)])
                scale = reset_scale**phase_degree[1] * phase_scale**reset_degree[1]
                if not inverse:
                    scale *= DENOMINATOR**transport_degree_bound
                integer_coefficients = [value * scale for value in univariate]
                assert all(value.denominator == 1 for value in integer_coefficients)
                content = gcd(*(int(value) for value in integer_coefficients))
                assert content > 0
                unit, factors = univariate.factor()
                rebuilt = fmpq_poly([unit])
                for factor, multiplicity in factors:
                    rebuilt *= factor**multiplicity
                assert rebuilt == univariate
                (main_factor,) = (factor for factor, power in factors
                                  if factor.degree() == 48 and power == 1)
                label = (str(order), mounting, signs, branch, inverse)
                print("Reconstructed", *label, flush=True)
                yield (label, list(map(int, main_factor.numer())), content)


def cycle_lengths(coefficients, prime):
    reduced = nmod_poly(coefficients, prime)
    if reduced.degree() != 48 or reduced.gcd(reduced.derivative()).degree() != 0:
        return None
    unit, factors = reduced.factor()
    rebuilt = nmod_poly([unit], prime)
    cycles = []
    for factor, power in factors:
        assert power == 1
        cycles.append(factor.degree())
        rebuilt *= factor
    assert rebuilt == reduced
    return tuple(sorted(cycles))


def gf2_insert(row, basis):
    while row:
        leading = row.bit_length()-1
        if leading not in basis:
            basis[leading] = row
            return True
        row ^= basis[leading]
    return False


def certify(rows):
    assert len(rows) == 64
    assert len({label for label, _, _ in rows}) == 64
    assert all(len(coefficients) == 49 and coefficients[-1] for _, coefficients, _ in rows)
    irreducible, long_cycle, transposition = {}, {}, {}
    basis, independent_primes = {}, []
    for prime in primerange(19, 5000):
        patterns = [cycle_lengths(coefficients, prime) for _, coefficients, _ in rows]
        for index, pattern in enumerate(patterns):
            if pattern is None:
                continue
            if index not in irreducible and pattern == (48,):
                irreducible[index] = prime
            if index not in long_cycle and LONG_PRIME_CYCLES.intersection(pattern):
                long_cycle[index] = (prime, pattern)
            if index not in transposition and pattern.count(2) == 1 and all(d == 2 or d % 2 for d in pattern):
                transposition[index] = (prime, pattern)
        if all(pattern is not None for pattern in patterns):
            signs = sum((len(pattern) % 2) << index for index, pattern in enumerate(patterns))
            if gf2_insert(signs, basis):
                independent_primes.append((prime, signs))
        if len(irreducible) == len(long_cycle) == len(transposition) == len(basis) == 64:
            break
    print("Irreducible reductions", len(irreducible), "long prime cycle witnesses", len(long_cycle),
          "transpositions", len(transposition),
          "joint sign rank", len(basis), flush=True)
    assert len(irreducible) == len(long_cycle) == len(transposition) == len(basis) == 64
    witness_primes = {prime for prime, _ in independent_primes}
    for index, (label, _, _) in enumerate(rows):
        prime_cycle, swap = long_cycle[index], transposition[index]
        print(*label, irreducible[index], prime_cycle, swap, flush=True)
        witness_primes.update((irreducible[index], prime_cycle[0], swap[0]))
    print("Independent sign rows", independent_primes, flush=True)
    return sorted(witness_primes)


def valuation(value, prime):
    exponent = 0
    while value % prime == 0:
        value //= prime
        exponent += 1
    return exponent


def main():
    rows = list(reconstruct())
    primes = certify(rows)
    precision = [(prime, 1 + max(valuation(content, prime) for _, _, content in rows))
                 for prime in primes]
    step = lcm(MARKED_PERIOD, prod(prime**exponent for prime, exponent in precision))
    print("Denominator step", step, flush=True)
    print("Witness prime precisions", precision, flush=True)


if __name__ == "__main__":
    main()
