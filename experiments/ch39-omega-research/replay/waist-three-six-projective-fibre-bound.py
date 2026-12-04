"""Exclude low first-control denominators on four certified outer components."""

from fractions import Fraction
from itertools import product
from math import gcd, lcm
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq, fmpz, nmod_mpoly_ctx, nmod_poly


BOUND = 65536
PRIMES = (
    19, 23, 31, 43, 47, 59, 67, 71, 79, 83, 101, 103, 107, 127, 131,
    139, 151, 163, 167, 179, 191, 199, 211, 223, 227, 239, 251, 263,
    271, 283, 307, 311,
)
EXPECTED = {(4, -1): 78, (4, 1): 92, (6, -1): 135, (6, 1): 143}
EXPECTED_EMPTY_29 = {4: 16, 6: 18}


def normalized_rows(polynomial):
    terms = polynomial.to_dict()
    denominator = lcm(*(int(value.denominator) for value in terms.values()))
    integers = {key: int(value * denominator) for key, value in terms.items()}
    content = gcd(*integers.values())
    rows = [[0] * 21 for _ in range(21)]
    for (a, b, c), value in integers.items():
        assert c == 0
        rows[b][a] = value // content
    return rows


def select_components():
    source = Path(__file__).with_name("waist-three-six-outer-projection.py")
    model = run_path(str(source))
    ctx.prec = 160
    for index, middle, center in model["EXISTENCE"]["BOXES"]:
        ring, reset, phase, (sine, normal) = model["equations"](index)
        points = [arb(fmpq(Fraction(value).numerator, Fraction(value).denominator))
                  for value in center]
        radius = arb(fmpq(1, 10**10))
        boxes = (points[0] + arb(0, radius), points[1] + arb(0, radius), points[2])
        third, fifth = (model["evaluate"](value, boxes) for value in (sine, normal))
        assert all(not value.contains(0) for value in (*boxes, third, fifth))
        signs = (*(1 if x > 0 else -1 for x in boxes), middle,
                 1 if third > 0 else -1, 1 if fifth > 0 else -1)
        projected = model["projected_factors"](reset, phase(signs), ring)
        ((factor, multiplicity),) = [
            (factor, multiplicity) for factor, multiplicity in projected
            if model["evaluate"](factor, boxes).contains(0)
        ]
        assert multiplicity == 1 and factor.degrees() == (20, 20, 0)
        yield index, middle, normalized_rows(factor)


def fibre(rows, prime, first):
    coefficients = ([int(row[20]) for row in rows] if first == prime
                    else [int(row(first)) for row in rows])
    return coefficients


def allowed_residues(rows, prime):
    modular = [nmod_poly(row, prime) for row in rows]
    allowed = []
    for first in range(prime + 1):
        coefficients = fibre(modular, prime, first)
        if coefficients[-1] == 0 or nmod_poly(coefficients, prime).roots():
            allowed.append(first)
    return allowed


def projective_masks(prime, allowed, bound):
    """Encode each numerator residue class over the full signed range."""
    repetitions = (2 * bound - 2) // prime + 1
    repeating_word = ((1 << (repetitions * prime)) - 1) // ((1 << prime) - 1)
    offset = 1 - bound
    for denominator in range(prime):
        if denominator:
            residues = (first * denominator % prime for first in allowed if first < prime)
        elif prime in allowed:
            residues = range(1, prime)
        else:
            residues = ()
        word = sum(1 << ((n - offset) % prime) for n in residues)
        yield word * repeating_word


def candidates(rows, bound):
    residues = [(p, allowed_residues(rows, p)) for p in PRIMES]
    residues.sort(key=lambda item: len(item[1]) / (item[0] + 1))
    masks = [(p, tuple(projective_masks(p, allowed, bound))) for p, allowed in residues]
    for denominator in range(2, bound + 1):
        valid = ((1 << (2 * denominator - 1)) - 1) << (bound - denominator)
        for prime, reductions in masks:
            valid &= reductions[denominator % prime]
            if not valid:
                break
        while valid:
            bit = valid & -valid
            numerator = bit.bit_length() - bound
            if numerator and gcd(numerator, denominator) == 1:
                yield numerator, denominator
            valid ^= bit


def empty_fibre(rows, numerator, denominator, prime):
    first = numerator * pow(denominator, -1, prime) % prime if denominator % prime else prime
    coefficients = fibre([nmod_poly(row, prime) for row in rows], prime, first)
    if coefficients[-1] == 0 or nmod_poly(coefficients, prime).roots():
        return False
    # Independently check every finite value and the infinity value.
    for second in range(prime):
        value = 0
        for coefficient in reversed(coefficients):
            value = (value * second + coefficient) % prime
        assert value != 0
    return True


def certify(index, middle, rows):
    possible = list(candidates(rows, BOUND))
    assert len(possible) == EXPECTED[index, middle]
    extra = [p for p in range(313, 390) if fmpz(p).is_prime()]
    certificates = {}
    for numerator, denominator in possible:
        witness = next((p for p in extra if empty_fibre(rows, numerator, denominator, p)), None)
        assert witness is not None, (index, middle, numerator, denominator)
        certificates[numerator, denominator] = witness
    print(f"Target {index}, middle {middle:+d}, excluded {len(certificates)} remaining "
          f"first controls by empty fibres through prime {max(certificates.values())}.", flush=True)
    return certificates


def local_residue_exclusions(index, middle, rows):
    ring = nmod_mpoly_ctx.get(("a", "b"), 17, "lex")
    a, b = ring.gens()
    reduction = ring.from_dict({
        (i, j): value % 17
        for j, row in enumerate(rows) for i, value in enumerate(row)
        if value % 17
    })
    expected_factor = a**2 * b**2 * (a*a - 1)**8 * (b*b - 1)**8
    assert reduction and not reduction % expected_factor
    assert reduction.degrees() == expected_factor.degrees()
    prime = 17
    for transposed in (False, True):
        for reciprocal in (False, True):
            low_terms = [[0] * 21 for _ in range(3)]
            for j, row in enumerate(rows):
                for i, value in enumerate(row):
                    power, other_power = (j, i) if transposed else (i, j)
                    if reciprocal:
                        power = 20 - power
                    scaled = value * prime**(2*power)
                    assert scaled % prime**4 == 0
                    if power <= 2:
                        low_terms[power][other_power] = scaled//prime**4 % prime
            terms_by_power = [nmod_poly(row, prime) for row in low_terms]
            for other in range(2, prime-1):
                equation = nmod_poly([row(other) for row in terms_by_power], prime)
                roots = equation.roots()
                assert equation.degree() == 2 and len(roots) == 2
                assert all(multiplicity == 1 for _, multiplicity in roots)
    print(f"Target {index}, middle {middle:+d}, verified both simple 17-adic branches "
          "in all four sine-zero charts with a generic other control.", flush=True)

    # A singular projective residue has a quadratic residual after
    # substitution of its next digits and division by 29^2.
    prime = 29
    modulus = prime**3
    reversed_rows = [row[::-1] for row in rows]
    charts = (
        (rows, product(range(prime), repeat=2)),
        (rows[::-1], ((a0, 0) for a0 in range(prime))),
        (reversed_rows, ((0, b0) for b0 in range(prime))),
        (reversed_rows[::-1], [(0, 0)]),
    )

    def evaluate(coefficients, first, second):
        result = 0
        for row in reversed(coefficients):
            value = 0
            for entry in reversed(row):
                value = (value * first + entry) % modulus
            result = (result * second + value) % modulus
        return result

    rejected = 0
    for coefficients, points in charts:
        for first, second in points:
            value = evaluate(coefficients, first, second)
            if value % prime:
                continue
            x = evaluate(coefficients, first + prime, second)
            y = evaluate(coefficients, first, second + prime)
            assert value % prime**2 == (x - value) % prime**2 == (y - value) % prime**2 == 0
            xx = evaluate(coefficients, first + 2*prime, second)
            xy = evaluate(coefficients, first + prime, second + prime)
            yy = evaluate(coefficients, first, second + 2*prime)
            qx = (xx - 2*x + value)//prime**2 * pow(2, -1, prime) % prime
            qy = (yy - 2*y + value)//prime**2 * pow(2, -1, prime) % prime
            qxy = (xy - x - y + value)//prime**2 % prime
            lx = (x-value)//prime**2 - qx
            ly = (y-value)//prime**2 - qy
            constant = value//prime**2
            if all((constant + lx*u + ly*v + qx*u*u + qxy*u*v + qy*v*v) % prime
                   for u, v in product(range(prime), repeat=2)):
                rejected += 1
    assert rejected == EXPECTED_EMPTY_29[index]
    print(f"Target {index}, middle {middle:+d}, excluded {rejected} projective "
          "outer pairs at 29 by the full test modulo 29^3.", flush=True)


if __name__ == "__main__":
    for index, middle, rows in select_components():
        certify(index, middle, rows)
        local_residue_exclusions(index, middle, rows)
