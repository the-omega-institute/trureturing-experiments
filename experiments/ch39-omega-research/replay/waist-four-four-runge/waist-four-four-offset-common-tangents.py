#!/usr/bin/env python3
"""Factor rational norms of the tangent cones over the common Gaussian controls."""

from argparse import ArgumentParser
from ast import literal_eval
from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, factorial, isqrt
from pathlib import Path
from runpy import run_path
import re


def homogeneous_jet(terms, first_sign, order):
    from flint import fmpq_poly

    real = [0] * (order + 1)
    imaginary = [0] * (order + 1)
    for i in range(order + 1):
        j = order - i
        for (a, b, _), coefficient in terms:
            if a < i or b < j:
                continue
            power = (first_sign * (a - i) + (b - j)) % 4
            target = real if power % 2 == 0 else imaginary
            entry = coefficient * comb(a, i) * comb(b, j)
            target[i] += entry if power < 2 else -entry
    return fmpq_poly(real), fmpq_poly(imaginary)


def first_tangent_jet(terms, first_sign, upper_bound):
    for order in range(upper_bound + 1):
        real, imaginary = homogeneous_jet(terms, first_sign, order)
        if real or imaginary:
            return order, real, imaginary
    raise ValueError("no nonzero tangent jet up to the ruling contact bound")


def excluded_gaussian_roots(real, imaginary, degree, limit):
    coefficients = []
    for index in range(degree + 1):
        parts = real[index], imaginary[index]
        assert all(part.denominator == 1 for part in parts)
        coefficients.append(tuple(int(part) for part in parts))

    excluded = []
    for prime in range(5, limit + 1, 4):
        if any(prime % divisor == 0 for divisor in range(2, isqrt(prime) + 1)):
            continue
        root = next(i for i in range(1, prime) if (i*i + 1) % prime == 0)
        for gaussian_root in (root, prime - root):
            slope = [(a + gaussian_root*b) % prime for a, b in coefficients]
            if not slope[-1]:
                # The tangent cone at this prime has the infinite slope.
                continue
            if all(eval_mod(slope, x, prime) for x in range(prime)):
                excluded.append((prime, gaussian_root))
    return sorted(excluded)


def eval_mod(coefficients, value, prime):
    result = 0
    for coefficient in reversed(coefficients):
        result = (result*value + coefficient) % prime
    return result


def repeated_slope_check(terms, sign, degree, first):
    from sympy import Poly, QQ, QQ_I, Symbol

    slope = Symbol("slope")

    def gaussian_polynomial(real, imaginary):
        coefficients = {}
        for index in range(max(real.degree(), imaginary.degree()) + 1):
            parts = [QQ(int(part.numerator), int(part.denominator))
                     for part in (real[index], imaginary[index])]
            coefficients[index,] = QQ_I(*parts)
        return Poly.from_dict(coefficients, slope, domain=QQ_I)

    leading = gaussian_polynomial(*first)
    assert leading.degree() == degree
    repeated = leading.gcd(leading.diff())
    next_order = gaussian_polynomial(*homogeneous_jet(terms, sign, degree+1))
    regular = []
    singular = []
    second_cones = []
    for factor, multiplicity in repeated.factor_list()[1]:
        case = factor.degree(), multiplicity+1
        if next_order.rem(factor).is_zero:
            singular.append(case)
            if multiplicity == 1:
                jets = [leading, next_order]
                jets.extend(gaussian_polynomial(*homogeneous_jet(terms, sign, degree+index))
                            for index in (2, 3, 4))
                second = residual_quadratic(factor, jets)
                if second is not None:
                    second_cones.append((factor.degree(), second))
        else:
            regular.append(case)
    return sorted(regular), sorted(singular), sorted(second_cones)


def residual_quadratic(factor, jets):
    from sympy import Poly, QQ, Symbol

    slope = factor.gen
    parts = factor.rep.to_dict()
    real = Poly.from_dict({power: value.x for power, value in parts.items()}, slope, domain=QQ)
    imaginary = Poly.from_dict({power: value.y for power, value in parts.items()}, slope, domain=QQ)
    norm = real*real + imaginary*imaginary
    if norm.degree() != 2*factor.degree() or not norm.is_irreducible:
        return None
    field = QQ.algebraic_field((norm.monic(), Symbol("alpha")))
    root = field([1, 0])
    unit_i = field(((-real*imaginary.invert(norm)).rem(norm)).rep.to_list())
    assert unit_i**2 == -field.one

    def evaluate(polynomial):
        value = field.zero
        for coefficient in polynomial.rep.to_list():
            value = value*root + field(coefficient.x) + field(coefficient.y)*unit_i
        return value

    assert not evaluate(factor)
    new_slope = Symbol("second_slope")

    def expanded(order):
        coefficients = {
            (power,): evaluate(jets[order-power].diff((slope, power)).rem(factor))/field(factorial(power))
            for power in range(order+1)
        }
        return Poly.from_dict(coefficients, new_slope, domain=field)

    quadratic = expanded(2)
    assert quadratic.degree() == 2
    factors = quadratic.factor_list()[1]
    second = sorted((part.degree(), count) for part, count in factors)
    if second != [(1, 2)]:
        return second, "resolved"

    double = factors[0][0].monic()
    cubic = expanded(3)
    if cubic.rem(double):
        return second, "regular at the double slope"
    third_coefficients = {
        (2,): quadratic.rep.to_dict()[2,],
        (1,): cubic.diff().rem(double).rep.to_dict().get((0,), field.zero),
        (0,): expanded(4).rem(double).rep.to_dict().get((0,), field.zero),
    }
    third = Poly.from_dict(third_coefficients, new_slope, domain=field)
    assert third.degree() == 2
    return second, sorted((part.degree(), count) for part, count in third.factor_list()[1])


def verify_census(root):
    degrees = (root / "waist-four-four-offset-degree-exact.log").read_text().splitlines()
    assert len(degrees) == 32
    pattern = re.compile(r"(equal|opposite) multiplicity (\d+) slope norm factors (\[.*\]) "
                         r"infinite norm multiplicity (\d+) disjoint supports at least (\d+)")
    seen = set()
    counts = Counter()
    for label in ("samples", "remaining"):
        path = root / f"waist-four-four-offset-common-tangents-{label}.log"
        rows = path.read_text().splitlines()
        assert len(rows) % 3 == 0, path
        for signature, same, opposite in zip(rows[::3], rows[1::3], rows[2::3]):
            row = int(signature.split(maxsplit=1)[0])
            assert 1 <= row <= 32 and row not in seen, signature
            seen.add(row)
            exact = degrees[row - 1].rsplit(" ", 5)
            assert signature == exact[0]
            base = int(exact[2])
            support_counts = []
            for orientation, line, degree in (("equal", same, base),
                                              ("opposite", opposite, 24-base)):
                match = pattern.fullmatch(line)
                assert match and match[1] == orientation and int(match[2]) == degree, line
                factors = literal_eval(match[3])
                infinity = int(match[4])
                assert all(d > 0 and e > 0 for d, e in factors)
                assert sum(d*e for d, e in factors)+infinity == 2*degree
                support_count = len(factors)+int(infinity > 0)
                assert int(match[5]) == support_count
                support_counts.append(support_count)
            counts[tuple(support_counts)] += 1
    assert len(seen) == 32
    threshold = min(k_same+k_opp-1 for k_same, k_opp in counts)
    print("32 exact tangent support counts (equal, opposite):", sorted(counts.items()))
    print("Uniform common-gcd distinct odd prime threshold:", threshold)


def verify_third_cones(root):
    degrees = (root / "waist-four-four-offset-degree-exact.log").read_text().splitlines()
    seen = set()
    counts = Counter()
    third_label = "second tangent factors over slope fields "
    combined = (root / "waist-four-four-offset-common-third-cone.log").read_text()
    combined += (root / "waist-four-four-offset-common-third-cone-remaining.log").read_text()
    lines = combined.splitlines()
    assert len(lines) == 7*32
    for i in range(0, len(lines), 7):
        signature, *records = lines[i:i+7]
        row = int(signature.split(maxsplit=1)[0])
        assert 1 <= row <= 32 and row not in seen, signature
        seen.add(row)
        exact = degrees[row - 1].rsplit(" ", 5)
        assert signature == exact[0]
        base = int(exact[2])
        count = []
        for orientation, multiplicity, start in (("equal", base, 0), ("opposite", 24-base, 3)):
            direction, repeated, third = records[start:start+3]
            assert direction.startswith(f"{orientation} multiplicity {multiplicity} ")
            assert "infinite norm multiplicity 0" in direction
            assert repeated == "repeated slopes after blow-up: regular [] singular [(2, 2)]"
            assert third.startswith(third_label)
            [(field_degree, (double, terminal))] = literal_eval(third[len(third_label):])
            assert field_degree == 2 and double == [(1, 2)]
            assert terminal == ([(2, 1)] if multiplicity == 8 else [(1, 1), (1, 1)])
            support = int(direction.rsplit(" ", 1)[1])
            count.append(support + len(terminal) - 1)
        counts[tuple(count)] += 1
    assert counts == {(3, 6): 16, (6, 3): 16}
    print("32 third-cone support lower bounds (equal, opposite):", sorted(counts.items()))
    print("Uniform common-gcd distinct odd prime threshold: 8")
    print("Common Gaussian delta sum:", 2*(comb(8, 2)+comb(16, 2)+8))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("rows", type=int, nargs="*")
    parser.add_argument("--prime-limit", type=int, default=0, help="sieve split primes up to this bound")
    parser.add_argument("--repeat-check", action="store_true", help="check repeated slopes after one blow-up")
    parser.add_argument("--verify-census", action="store_true", help="check the two exact output logs")
    parser.add_argument("--verify-third", action="store_true", help="check the full third-cone census")
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    if args.verify_census:
        verify_census(root)
        return
    if args.verify_third:
        verify_third_cones(root)
        return
    selected = set(args.rows)
    if not selected or not selected <= set(range(1, 33)):
        parser.error("choose row numbers from 1 through 32")
    geometry = run_path(str(root / "waist-four-four-equal-first-elimination.py"))
    finiteness = run_path(str(root / "waist-four-four-global-finiteness.py"))
    degrees = (root / "waist-four-four-offset-degree-exact.log").read_text().splitlines()
    row = 0
    for order, mounting in product((Fraction(3, 14), Fraction(1, 3)), (-1, 1)):
        for ring, reset, signs, index, phase, _ in finiteness["phase_systems"](geometry, order, mounting):
            row += 1
            if row not in selected:
                continue
            width, base = map(int, degrees[row - 1].rsplit(" ", 5)[1:3])
            resultant = reset.resultant(phase, "tau")
            projection, = (factor for factor, _ in finiteness["factor_checked"](resultant, ring)
                           if factor.degrees() == (width, width, 0))
            terms = list(projection.to_dict().items())
            print(row, order, mounting, signs, index, flush=True)
            for orientation, sign, bound in (("equal", 1, base), ("opposite", -1, 24 - base)):
                multiplicity, real, imaginary = first_tangent_jet(terms, sign, bound)
                affine = real * real + imaginary * imaginary
                infinity = 2 * multiplicity - affine.degree()
                factor_degrees = sorted((f.degree(), e) for f, e in affine.factor()[1])
                support_count = len(factor_degrees) + int(infinity > 0)
                print(orientation, "multiplicity", multiplicity,
                      "slope norm factors", factor_degrees, "infinite norm multiplicity", infinity,
                      "disjoint supports at least", support_count, flush=True)
                if args.prime_limit:
                    excluded = excluded_gaussian_roots(real, imaginary, multiplicity, args.prime_limit)
                    print("excluded (prime, residue of i)", excluded, flush=True)
                if args.repeat_check:
                    regular, singular, second = repeated_slope_check(terms, sign, multiplicity, (real, imaginary))
                    print("repeated slopes after blow-up: regular", regular, "singular", singular, flush=True)
                    print("second tangent factors over slope fields", second, flush=True)
            if row == max(selected):
                return


if __name__ == "__main__":
    main()
