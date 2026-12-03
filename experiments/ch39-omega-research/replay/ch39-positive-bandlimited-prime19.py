"""Enclose the shifted sinc-product return on the pinned height boxes."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from struct import Struct

from flint import __FLINT_VERSION__, __version__, arb, ctx


CENTER = 1024
SCALE = 128
FACTORS = 32
HEIGHT_GRID = 2**48
DECIMAL_GRID = 10**12
CUTOFFS = {2048: 1561, 8192: 8049}
TABLE_SHA256 = "0fd7547e4476c8091581f315f4b3b96a5a68fc2b92048ffeea060e8ecab243b0"
RECORD = Struct(">QQ")


def require(condition, description):
    if not condition:
        raise ArithmeticError(description)


def ball(rational):
    return arb(rational.numerator) / rational.denominator


def enclosure(value):
    scaled = value * DECIMAL_GRID
    return [
        int(scaled.lower().floor().unique_fmpz()),
        int(scaled.upper().ceil().unique_fmpz()),
    ]


def box(dyadic):
    return arb(2 * dyadic + 1, 1) / (2 * HEIGHT_GRID)


def squared_product(height, center, tail):
    argument = (height - center) / SCALE
    partial = arb(1)
    for _ in range(FACTORS):
        partial *= argument.sinc()
        argument /= 2
    return partial**2 * tail


def replay(table):
    ctx.prec = 160
    raw = table.read_bytes()
    require(sha256(raw).hexdigest() == TABLE_SHA256, "pinned table SHA-256")
    require(len(raw) == CUTOFFS[8192] * RECORD.size, "pinned table size")
    rows = tuple(RECORD.iter_unpack(raw))
    for column in zip(*rows, strict=True):
        require(14 * HEIGHT_GRID < column[0] < column[-1] < 8193 * HEIGHT_GRID,
                "table height range")
        require(all(a + 1 < b for a, b in zip(column, column[1:])),
                "table height ordering")
    for cutoff, count in CUTOFFS.items():
        require(rows[count - 1][0] + 1 < cutoff * HEIGHT_GRID, "last actual ordinate")
        if count < len(rows):
            require(cutoff * HEIGHT_GRID < rows[count][0], "first excluded actual ordinate")

    frequency = arb(19).log()
    bandwidth = arb(1) / 32
    require(arb(2).log() > bandwidth, "baseband")
    require(frequency - arb(18).log() > bandwidth, "previous integer logarithm")
    require(arb(20).log() - frequency > bandwidth, "next integer logarithm")
    require(arb(16) - 5 * arb.pi() > arb(29) / 100, "translate separation lower bound")
    require(arb(16) - 5 * arb.pi() < arb(30) / 100, "translate separation upper bound")

    # For either translate throughout the table, |(t +/- c)/128| < 73.
    # Use sinc(x) >= 1 - x**2/6 and sum the omitted geometric squares.
    epsilon = Fraction(2 * 73**2, 9 * 4**FACTORS)
    tail = ball((1 - epsilon)**2).union(arb(1))
    denominators = [arb(0), arb(0)]
    harmonics = [arb(0), arb(0)]
    results = {}
    for count, pair in enumerate(rows, 1):
        for index, dyadic in enumerate(pair):
            height = box(dyadic)
            window = squared_product(height, CENTER, tail)
            window += squared_product(height, -CENTER, tail)
            require(window > 0, f"positive enclosure at row {count}, column {index}")
            denominators[index] += window
            harmonics[index] += window * (frequency * height).cos()
        if count in CUTOFFS.values():
            cutoff = next(cut for cut, included in CUTOFFS.items() if included == count)
            results[str(cutoff)] = {}
            for index, label in enumerate(("actual", "paired_smooth")):
                ratio = harmonics[index] / denominators[index]
                results[str(cutoff)][label] = {
                    "unnormalized_mass": enclosure(denominators[index]),
                    "unnormalized_harmonic": enclosure(harmonics[index]),
                    "weighted_return": enclosure((145 + 17 * ratio) / 162),
                }

    # N(t) <= t log(t) and the dyadic annulus estimate in derivation.md.
    ratio = Fraction(1, 2**11)
    series = 14 / (1 - ratio) + ratio / (1 - ratio)**2
    require(series < 15, "dyadic zero-count bound")
    tail_mass = 60 * 8192 * Fraction(2**15, 56**6)**2
    tail_ball = ball(tail_mass)
    infinite_mass = denominators[0] + arb(0).union(tail_ball)
    infinite_harmonic = harmonics[0] + arb(0, tail_ball)
    require(infinite_mass > 0 and infinite_harmonic < 0, "all-height actual return sign")
    return {
        "height_table_sha256": TABLE_SHA256,
        "python_flint": __version__,
        "flint": __FLINT_VERSION__,
        "enclosure_grid": DECIMAL_GRID,
        "product_factors": FACTORS,
        "finite_prefixes": results,
        "positive_ordinate_unnormalized_tail_mass_upper_bound": str(tail_mass),
        "all_actual_positive_ordinate_weighted_return": enclosure(
            (145 + 17 * infinite_harmonic / infinite_mass) / 162
        ),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("heights", type=Path)
    print(json.dumps(replay(parser.parse_args().heights), indent=2, allow_nan=False))
