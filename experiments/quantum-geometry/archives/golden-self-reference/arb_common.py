"""Shared deterministic serialization and rigorous Arb endpoint rounding."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

from flint import arb, ctx, fmpq


def write_json(path, value):
    Path(path).write_text(
        json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def as_arb(value):
    value = Fraction(value)
    return arb(fmpq(value.numerator, value.denominator))


def dyadic(endpoint):
    mantissa, exponent = map(int, endpoint.man_exp())
    return [mantissa, exponent]


def as_fraction(endpoint):
    mantissa, exponent = endpoint
    return mantissa * Fraction(2) ** exponent


def decimal6(value):
    rounded = round(value * 10**6)
    whole, fractional = divmod(abs(rounded), 10**6)
    sign = "-" if rounded < 0 else ""
    return f"{sign}{whole}.{fractional:06d}"


def certify(value):
    # Add a symmetric, outward-rounded error allowance to the computed ball.
    assert value.is_finite()
    padded = value + arb(0, arb((1, 32 - ctx.prec)))
    assert padded.contains(value)
    lower = dyadic(padded.lower())
    upper = dyadic(padded.upper())
    low_round = decimal6(as_fraction(lower))
    high_round = decimal6(as_fraction(upper))
    assert low_round == high_round == decimal6(as_fraction(dyadic(value.mid())))
    return {"lower": lower, "upper": upper, "round6": low_round}


def fibs(highest):
    values = [0, 1]
    while len(values) <= highest:
        values.append(values[-1] + values[-2])
    return values


def run_suite(name, evaluate):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("precision", type=int, choices=(256, 320))
    args = parser.parse_args()
    ctx.threads = 1
    ctx.prec = args.precision
    exact, values = evaluate()
    write_json(f"{name}_{ctx.prec}.json", {
        "precision_bits": ctx.prec,
        "threads": ctx.threads,
        "exact": exact,
        "balls": {key: certify(value) for key, value in values.items()},
    })
