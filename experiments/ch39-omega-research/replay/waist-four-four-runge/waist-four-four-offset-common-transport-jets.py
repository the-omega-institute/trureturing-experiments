#!/usr/bin/env python3
"""Eliminate the first slope from the reset and phase at common Gaussian controls."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path
from runpy import run_path

from sympy import Poly, QQ, QQ_I, symbols


X, TAU = symbols("X tau")
I = QQ_I(0, 1)


def leading(poly, first_sign):
    terms = [(powers, QQ_I(QQ(int(c.numerator), int(c.denominator)), 0))
             for powers, c in poly.to_dict().items()]
    for order in range(sum(poly.degrees()[:2]) + 1):
        values = {}
        for r in range(order+1):
            j = order-r
            for (a, b, c), value in terms:
                if a >= r and b >= j:
                    term = value * comb(a, r) * comb(b, j) * I**((first_sign*(a-r)+(b-j)) % 4)
                    values[r, c] = values.get((r, c), QQ_I.zero) + term
        result = Poly.from_dict(values, (X, TAU), domain=QQ_I)
        if not result.is_zero:
            return order, result
    raise ValueError("nonzero equation has no leading control jet")


def slice_coefficient(poly, fixed, power):
    other = 1-fixed
    values = {(powers[other],): value for powers, value in poly.rep.to_dict().items()
              if powers[fixed] == power}
    return Poly.from_dict(values, poly.gens[other], domain=QQ_I)


def transport_condition(reset, phase, phase_order):
    if phase_order == 0:
        return slice_coefficient(phase, 0, 0)
    a0, a1, a2 = (slice_coefficient(reset, 0, index) for index in range(3))
    b0, b1 = (slice_coefficient(phase, 0, index) for index in range(2))
    return a2*b0**2 - a1*b0*b1 + a0*b1**2


def signed_overlap(equal, opposite):
    gaussian = Poly(TAU**2 + 1, TAU, domain=QQ_I)
    equal = equal.sqf_part().monic()
    opposite = opposite.sqf_part().monic()
    equal = equal.exquo(equal.gcd(gaussian))
    opposite = opposite.exquo(opposite.gcd(gaussian))
    conjugate = Poly.from_dict({powers: QQ_I(value.x, -value.y)
                               for powers, value in opposite.rep.to_dict().items()},
                              TAU, domain=QQ_I)
    return equal.gcd(opposite).monic(), equal.gcd(conjugate).monic()


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("rows", nargs="*", type=int)
    parser.add_argument("--polynomials", action="store_true")
    parser.add_argument("--orientation-overlap", action="store_true")
    args = parser.parse_args()
    selected = set(args.rows) or set(range(1, 33))
    assert selected <= set(range(1, 33))
    root = Path(__file__).resolve().parent
    geometry = run_path(str(root / "waist-four-four-equal-first-elimination.py"))
    finiteness = run_path(str(root / "waist-four-four-global-finiteness.py"))
    census = Counter()
    overlaps = Counter()
    row = 0
    for order, mounting in product((Fraction(3, 14), Fraction(1, 3)), (-1, 1)):
        for _, reset, signs, index, phase, _ in finiteness["phase_systems"](geometry, order, mounting):
            row += 1
            if row not in selected:
                continue
            print(row, order, mounting, signs, index, flush=True)
            conditions = []
            for sign in (1, -1):
                reset_order, f = leading(reset, sign)
                phase_order, g = leading(phase, sign)
                assert reset_order == 2 and phase_order in (0, 1)
                assert (f.degree(X), f.degree(TAU)) == (2, 8)
                assert (g.degree(X), g.degree(TAU)) == (phase_order, 6)
                infinity = slice_coefficient(f, 1, 8).gcd(slice_coefficient(g, 1, 6)).degree()
                condition = transport_condition(f, g, phase_order)
                assert condition
                conditions.append(condition)
                factors = tuple(sorted((part.degree(), count) for part, count in condition.factor_list()[1]))
                result = phase_order, infinity, factors
                census[result] += 1
                print(" sign", sign, "phase order, infinity gcd degree, finite factors", result, flush=True)
                if args.polynomials:
                    print(condition.monic().as_expr(), flush=True)
            if args.orientation_overlap:
                pair = signed_overlap(*conditions)
                overlaps[tuple(polynomial.degree() for polynomial in pair)] += 1
                print("orientation overlaps", tuple(polynomial.as_expr() for polynomial in pair), flush=True)
            if row == max(selected):
                print("census", sorted(census.items()), flush=True)
                if args.orientation_overlap:
                    print("overlap degrees", sorted(overlaps.items()), flush=True)
                return


if __name__ == "__main__":
    main()
