#!/usr/bin/env python3
"""Replay the binary A4 determinant comparison using exact rationals."""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import product
from math import comb, prod


ANGLE_BOXES = (
    (1665780304, Fraction("-9.33795355399e-8"), Fraction("-9.33795355397e-8")),
    (2852211511, Fraction("9.34152325953e-8"), Fraction("9.34152325955e-8")),
)
# Charge 6Y, weak dimension, color dimension, copies, mass in GeV.
FIELDS = (
    (1, 2, 3, 10, 10**9),
    (-4, 1, 3, 9, 10**9),
    (2, 1, 3, 9, 10**9),
    (-3, 2, 1, 15, 10**9),
    (6, 1, 1, 9, 10**9),
    (1, 2, 3, 2, 0),
    (-4, 1, 3, 1, 0),
)
M_KK = 2 * 10**16


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def atan_reciprocal_box(n, terms):
    partial = sum(
        (-1)**k * Fraction(1, (2*k + 1) * n**(2*k + 1))
        for k in range(terms)
    )
    adjacent = partial + (-1)**terms * Fraction(1, (2*terms + 1) * n**(2*terms + 1))
    return min(partial, adjacent), max(partial, adjacent)


def integer_enclosure(lower, upper, scale):
    lower *= scale
    upper *= scale
    return lower.numerator // lower.denominator, -((-upper.numerator) // upper.denominator)


def charge_box(charge, angle_lo, angle_hi, pi_lo, pi_hi):
    d_lo, d_hi = sorted((abs(angle_lo), abs(angle_hi)))
    require(angle_lo < angle_hi and angle_lo * angle_hi > 0, "signed angle box")
    x_lo = 2 * abs(charge) * pi_lo * d_lo
    x_hi = 2 * abs(charge) * pi_hi * d_hi
    require(0 < x_lo < x_hi < 1, "Taylor window")
    lower = x_lo**2 - x_hi**4 / 12
    upper = x_hi**2 - x_lo**4 / 12 + x_hi**6 / 360
    scale = 10**32
    lo_int, hi_int = integer_enclosure(lower, upper, scale)
    return Fraction(lo_int, scale), Fraction(hi_int, scale)


def charge_coordinate(u, charge):
    if charge == 0:
        return Fraction(0)
    x = 1 - u / 2
    previous, value = Fraction(1), x
    for _ in range(1, abs(charge)):
        previous, value = value, 2*x*value - previous
    return 2 * (1 - value)


def determinant(h, u):
    return (h*(h + 8) + 4*u) * ((h + 8)*(h + 16) + 4*u)**3 * (h + 8)**6 * (h + 16)**2


def block_determinant(h, u):
    """Enumerate the parity blocks of the sixteen-character graph operator."""
    square = 16 - 4*u
    result = Fraction(1)
    for bits in product((0, 1), repeat=3):
        weight = sum(bits)
        center = h + 4 + 4*weight
        result *= center**2 if weight % 2 else center**2 - square
    return result


def paired_inverse_trace(h, u, order):
    """Trace of the inverse power on the four even blocks."""
    square = 16 - 4*u
    result = Fraction(0)
    for center, copies in ((h + 4, 1), (h + 12, 3)):
        numerator = 2 * sum(
            comb(order, 2*k) * center**(order - 2*k) * square**k
            for k in range(order//2 + 1)
        )
        result += copies * numerator / (center**2 - square)**order
    return result


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int, default=4, help="largest mass derivative order to check")
    args = parser.parse_args()
    if args.order < 1:
        parser.error("--order must be positive")

    atan5_lo, atan5_hi = atan_reciprocal_box(5, 18)
    atan239_lo, atan239_hi = atan_reciprocal_box(239, 6)
    pi_lo = 16*atan5_lo - 4*atan239_hi
    pi_hi = 16*atan5_hi - 4*atan239_lo
    charges = sorted({abs(row[0]) for row in FIELDS})
    by_zero = []
    for ordinal, d_lo, d_hi in ANGLE_BOXES:
        boxes = {q: charge_box(q, d_lo, d_hi, pi_lo, pi_hi) for q in charges}
        u = sum(boxes[1]) / 2
        for q, (lo, hi) in boxes.items():
            require(0 < lo < charge_coordinate(u, q) < hi < 4, f"coordinate box at {ordinal}, q={q}")
        by_zero.append(boxes)
        print(f"Ordinal {ordinal}: {len(boxes)} charge boxes enclose one rational Chebyshev orbit")

    rows = []
    for charge, weak, color, copies, mass in FIELDS:
        h = Fraction(mass, M_KK)**2
        count = weak * color * copies
        u1_lo, u1_hi = by_zero[0][abs(charge)]
        u2_lo, u2_hi = by_zero[1][abs(charge)]
        require(u1_hi < u2_lo, f"separated coordinates for charge {charge}")
        for u in (u1_lo, u1_hi, u2_lo, u2_hi):
            require(determinant(h, u) == block_determinant(h, u), "parity block determinant")
        rows.append((h, count, u1_lo, u1_hi, u2_lo, u2_hi))
    components = sum(row[1] for row in rows)
    require(components == 168, "complex component count")

    ratio_lo = prod(
        (determinant(h, second_lo) / determinant(h, first_hi))**count
        for h, count, _, first_hi, second_lo, _ in rows
    )
    ratio_hi = prod(
        (determinant(h, second_hi) / determinant(h, first_lo))**count
        for h, count, first_lo, _, _, second_hi in rows
    )
    require(Fraction("1.1361346220") < ratio_lo < ratio_hi < Fraction("1.1361346238"),
            "strict determinant ratio bounds")
    lo, hi = integer_enclosure(ratio_lo, ratio_hi, 10**10)
    print(f"{len(rows)} rows, {components} complex components, 16 modes per component")
    print(f"Determinant ratio (second/first): [{lo}, {hi}] / 10^10")

    for order in range(1, args.order + 1):
        trace_lo = Fraction(0)
        trace_hi = Fraction(0)
        for h, count, first_lo, first_hi, second_lo, second_hi in rows:
            trace_lo += count * (paired_inverse_trace(h, second_hi, order)
                                 - paired_inverse_trace(h, first_lo, order))
            trace_hi += count * (paired_inverse_trace(h, second_lo, order)
                                 - paired_inverse_trace(h, first_hi, order))
        require(trace_lo < trace_hi < 0, f"ordered inverse traces at order {order}")
        if order == 1:
            require(-365990106962 < trace_lo < trace_hi < -365990102860,
                    "strict common mass-squared derivative bounds")
            lo, hi = integer_enclosure(trace_lo, trace_hi, 1)
            print(f"Common mass-squared logarithmic derivative at zero shift: [{lo}, {hi}]")
    print(f"Strict alternating logarithmic derivatives at zero shift through order {args.order}")


if __name__ == "__main__":
    main()
