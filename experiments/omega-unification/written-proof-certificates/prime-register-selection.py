#!/usr/bin/env python3
"""Interval certificate for the stable selections of the six prime registers
(Omega Unification, Appendix G.8.1, minimal stable selections).

T_p x has entries sum_m m q^(m-1) x_{jm}, q = p^(-1/2).  The program checks
  * the two left filters for the register pairs (3,7) and (5,7): the maximum norm
    of P T_p + Q T_s - I and the resulting inverse constants 48 and 20;
  * that a subset of {2,3,5,7,11,13} contains {11}, {13}, {3,7} or {5,7} unless
    it lies in {2,7} or in {2,3,5};
  * for {2,7} and {2,3,5} a common zero of the symbols
    B_p(z) = sum_m m q^(m-1) chi_z(m), chi_z completely multiplicative with
    values z at the listed primes and 0 at the others, by a contraction argument.

Run from the repository root with python-flint 0.9.0:
    python3 experiments/omega-unification/written-proof-certificates/prime-register-selection.py
"""
import sys
from itertools import combinations

from flint import arb, arb_mat, ctx, fmpq, fmpq_mat, fmpz

LAST_INDEX = 80            # product indices combined exactly in the filter bound
TERMS = 160                # symbol terms summed before the tail
RADIUS = arb(1) / 10**6    # half width of the search boxes
DECAY = arb(1) / 10**4     # |chi(k)| <= k^(-DECAY)
CHECKS = 0
FAILURES = 0


def check(name, ok):
    global CHECKS, FAILURES
    CHECKS += 1
    if not ok:
        FAILURES += 1
    print(("ok   " if ok else "FAIL ") + name)


def rate(p):
    return 1 / arb(p).sqrt()


def tail(q, last):
    """sum over m > last of m q^(m-1)."""
    return q**last * (last + 1 - last * q) / (1 - q) ** 2


def square_tail(q, last):
    """sum over m > last of m^2 q^(m-1), from sum k^2, k and 1 against q^k."""
    n = last + 1
    return q**last * (n**2 / (1 - q) + 2 * n * q / (1 - q) ** 2 + q * (1 + q) / (1 - q) ** 3)


def filter_norm(pair, filters):
    total = arb(0)
    for k in range(1, LAST_INDEX + 1):
        entry = arb(-1 if k == 1 else 0)
        for p, coefficients in zip(pair, filters):
            for j, c in enumerate(coefficients, 1):
                if k % j == 0:
                    entry += arb(c) / 1000 * (k // j) * rate(p) ** (k // j - 1)
        total += abs(entry)
    for p, coefficients in zip(pair, filters):
        for j, c in enumerate(coefficients, 1):
            total += arb(abs(c)) / 1000 * tail(rate(p), LAST_INDEX // j)
    return total


def exponents(m, primes):
    """Exponents of m over the listed primes, or None if another prime divides m."""
    found = []
    for p in primes:
        e = 0
        while m % p == 0:
            m //= p
            e += 1
        found.append(e)
    return found if m == 1 else None


def symbol_and_gradient(p, primes, z, moving):
    """B_p and its derivatives in the moving coordinates, tails included."""
    q = rate(p)
    value, gradient = arb(0), [arb(0) for _ in moving]
    for m in range(1, TERMS + 1):
        e = exponents(m, primes)
        if e is None:
            continue
        scale = m * q ** (m - 1)
        term = scale
        for x, n in zip(z, e):
            term *= x**n
        value += term
        for row, i in enumerate(moving):
            if e[i]:
                term = scale * e[i] * z[i] ** (e[i] - 1)
                for k, (x, n) in enumerate(zip(z, e)):
                    if k != i:
                        term *= x**n
                gradient[row] += term
    value += arb(0, tail(q, TERMS).upper())
    error = arb(0, square_tail(q, TERMS).upper())
    return value, [g + error for g in gradient]


def dyadic(x):
    """The midpoint of x rounded to a multiple of 2^-80."""
    return fmpq((x.mid() * fmpz(2) ** 80).floor().unique_fmpz(), fmpz(2) ** 80)


def row_norm(matrix):
    return max((sum((abs(matrix[i, j]) for j in range(matrix.ncols())), arb(0)).upper()
                for i in range(matrix.nrows())))


def common_zero(registers, primes, centre, moving, contraction, displacement):
    name = "{" + ",".join(map(str, registers)) + "}"
    centre = [arb(c) for c in centre]
    box = [x + arb(0, RADIUS.upper()) if i in moving else x for i, x in enumerate(centre)]
    size = len(registers)
    at_centre = [symbol_and_gradient(p, primes, centre, moving) for p in registers]
    on_box = [symbol_and_gradient(p, primes, box, moving) for p in registers]
    inverse = arb_mat([g for _, g in at_centre]).inv()
    a = fmpq_mat(size, size, [dyadic(inverse[i, j]) for i in range(size) for j in range(size)])
    check(f"{name}: the dyadic matrix A is invertible", a.det() != 0)
    a = arb_mat(a)
    identity = arb_mat([[int(i == j) for j in range(size)] for i in range(size)])
    lipschitz = row_norm(identity - a * arb_mat([g for _, g in on_box]))
    shift = row_norm(a * arb_mat([[v] for v, _ in at_centre]))
    print("     Lipschitz constant", lipschitz.str(4), " displacement", shift.str(4))
    check(f"{name}: z - A B(z) has Lipschitz constant < {contraction}", lipschitz < arb(contraction))
    check(f"{name}: displacement of the centre < {displacement}", shift < arb(displacement))
    check(f"{name}: the box is mapped into itself", shift + lipschitz * RADIUS < RADIUS)
    check(f"{name}: |chi(p)| <= p^(-0.0001) on the box",
          all(abs(x).upper() < arb(p) ** (-DECAY) for p, x in zip(primes, box)))


def main():
    ctx.prec = 200
    data = [((3, 7), ((-225, 118, 71, -47), (1225, -503, -371, 133)), "0.943874", 48),
            ((5, 7), ((-1042, 680, 262, -513), (2042, -1292, -512, 813)), "0.639427", 20)]
    for pair, filters, bound, constant in data:
        norm = filter_norm(pair, filters)
        print("     D =", norm.str(8))
        check(f"registers {pair}: filter norm < {bound}", norm < arb(bound))
        size = arb(sum(abs(c) for row in filters for c in row)) / 1000
        check(f"registers {pair}: inverse constant < {constant}", size / (1 - arb(bound)) < constant)

    six = (2, 3, 5, 7, 11, 13)
    stable = ({11}, {13}, {3, 7}, {5, 7})
    subsets = [set(s) for n in range(1, 7) for s in combinations(six, n)]
    check("the subsets without a stable selection are those of {2,7} and {2,3,5}",
          all(any(t <= s for t in stable) != (s <= {2, 7} or s <= {2, 3, 5}) for s in subsets))

    common_zero((2, 7), (2, 3, 5, 7),
                ("-0.9741999071", "-0.99", "-0.99", "0.7515936022"), (0, 3),
                "0.000041", "5.1e-11")
    common_zero((2, 3, 5), (2, 3, 5, 7, 11, 13, 17, 19),
                ("-0.95742403", "-0.99312445", "0.05005393", "0.52527",
                 "-0.99261", "-0.83093", "-0.99859", "-0.99285"), (0, 1, 2),
                "0.000269", "3.663e-9")

    if FAILURES:
        print(f"FAIL {FAILURES} of {CHECKS} checks")
        return 1
    print(f"PASS {CHECKS} checks")
    return 0


if __name__ == "__main__":
    sys.exit(main())
