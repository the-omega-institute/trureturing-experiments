"""Exact rational Cayley grids, prescribed local poles and sieve densities."""
from fractions import Fraction
from itertools import product
from math import gcd, prod

from sympy import cancel, factorint, fraction, symbols, totient

from certification import Records, ball
from suite2_hilbert_symbols_ramification_reciprocity import local_symbols, norm, val_unit


PAIRS = ((2, 3), (2, 5), (3, 7), (3, 5))
TEST_PRIMES = (2, 3, 5, 7, 11)


def bad_primes(a, b):
    return tuple(p for p, sign in local_symbols(a, b).items() if sign == -1)


def cayley(a, b, v):
    n = norm(a, b, (0, *v))
    d = 1 + n
    assert d != 0
    return tuple(Fraction(x, d) for x in (1 - n, *(2*x for x in v)))


def valuation(value, p):
    if value == 0:
        return float("inf")
    return val_unit(value.numerator, p)[0] - val_unit(value.denominator, p)[0]


def check_trace(a, b, v, ramified):
    element = cayley(a, b, v)
    assert norm(a, b, element) == 1
    trace = 2*element[0]
    assert all(valuation(trace, p) >= 0 for p in ramified)
    return element, trace


def check_symbolic(records):
    a, b, x, y, z = symbols("a b x_1 x_2 x_3")
    n = norm(a, b, (0, x, y, z))
    d = 1 + n
    q = ((1-n)/d, 2*x/d, 2*y/d, 2*z/d)
    assert fraction(cancel(norm(a, b, q) - 1)) == (0, 1)
    assert cancel(2*q[0] - 2*(1-n)/(1+n)) == 0
    records.exact("cayley_symbolic", {
        "pure_norm": str(n), "reduced_norm": "1",
        "reduced_trace": str(2*q[0]), "condition": "1+N(v) != 0",
    })


def sweep(a, b, ramified, grid):
    valid = singular = zero_trace = 0
    minima = {p: float("inf") for p in ramified}
    for v in product(grid, repeat=3):
        if 1 + norm(a, b, (0, *v)) == 0:
            singular += 1
            continue
        _, trace = check_trace(a, b, v, ramified)
        valid += 1
        zero_trace += trace == 0
        for p in ramified:
            minima[p] = min(minima[p], valuation(trace, p))
    assert valid + singular == len(grid)**3
    assert all(isinstance(v, int) for v in minima.values())
    return {
        "grid_coordinate_count": len(grid), "triples": len(grid)**3,
        "valid_triples": valid, "excluded_singular": singular,
        "zero_traces": zero_trace, "minimum_valuations": minima,
    }


def pole_witnesses(a, b, prime):
    # The diagonal norm depends on squares. Search one orthant in
    # increasing sup norm, then lexicographic order within each shell.
    found = {}
    for radius in range(33):
        for v in product(range(radius + 1), repeat=3):
            if max(v) != radius:
                continue
            d = 1 + norm(a, b, (0, *v))
            numerator = 4 - 2*d
            if d == 0 or numerator == 0:
                continue
            order = val_unit(d, prime)[0] - val_unit(numerator, prime)[0]
            if 1 <= order <= 3:
                found.setdefault(order, v)
        if len(found) == 3:
            return sorted(found.items())
    raise AssertionError(f"missing integer pole for {(a, b, prime)}")


def check_localizations(records):
    for key, pairs, expected_primes, expected_density in (
        ("through_7", PAIRS, (2, 3, 5, 7), Fraction(8, 35)),
        ("with_5_13", (*PAIRS, (5, 13)), (2, 3, 5, 7, 13), Fraction(96, 455)),
        ("through_13", (*PAIRS, (2, 11), (5, 13)), (2, 3, 5, 7, 11, 13), Fraction(192, 1001)),
    ):
        primes = sorted(set().union(*(bad_primes(*pair) for pair in pairs)))
        assert tuple(primes) == expected_primes
        modulus = prod(primes)
        coprime_residues = sum(gcd(n, modulus) == 1 for n in range(modulus))
        density = Fraction(coprime_residues, modulus)
        assert density == expected_density == prod(Fraction(p-1, p) for p in primes)
        records.exact(f"localization/{key}", {
            "algebras": pairs, "locked_primes": primes, "modulus": modulus,
            "coprime_residues": coprime_residues, "density": density,
        })
        records.interval(f"localization/{key}", ball(density))

    modulus = 1
    for p in sorted(factorint(prod((2, 3, 5, 7, 11, 13, 17, 19, 23, 29)))):
        modulus *= p
        density = Fraction(int(totient(modulus)), modulus)
        assert density == prod(Fraction(q-1, q) for q in factorint(modulus))
        records.exact(f"sieve/P={p:02}", {"modulus": modulus, "density": density})
        records.interval(f"sieve/P={p:02}", ball(density))


def main():
    records = Records("suite3")
    check_symbolic(records)
    for a, b in PAIRS:
        ramified = bad_primes(a, b)
        key = f"algebra/({a},{b})"
        for denominator, bound in ((1, 5), (2, 2), (3, 2)):
            grid = [Fraction(x, denominator)
                    for x in range(-bound*denominator, bound*denominator + 1)]
            records.exact(f"{key}/grid/{denominator}", sweep(a, b, ramified, grid))
        for ell in sorted(set(TEST_PRIMES).difference(ramified)):
            for order, v in pole_witnesses(a, b, ell):
                element, trace = check_trace(a, b, v, ramified)
                assert valuation(trace, ell) == -order
                records.exact(f"{key}/pole/{ell}/{order}", {
                    "integer_triple": v, "element": element, "norm": 1,
                    "trace": trace, "valuation": -order,
                    "ramified_valuations": {p: valuation(trace, p) for p in ramified},
                })
    check_localizations(records)
    records.write()


if __name__ == "__main__":
    main()
