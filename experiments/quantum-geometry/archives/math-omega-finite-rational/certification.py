"""Canonical exact records and outward-padded FLINT/Arb enclosures."""
import json
import sys
from fractions import Fraction
from pathlib import Path

from flint import arb, ctx, fmpq


def write_json(path, data):
    Path(path).write_text(json.dumps(data, default=str, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def ball(value):
    value = Fraction(value)
    return arb(fmpq(value.numerator, value.denominator))


def dyadic(exact_arb):
    mantissa, exponent = map(int, exact_arb.man_exp())
    return Fraction(mantissa) * Fraction(2) ** exponent


def endpoints(value):
    assert value.is_finite()
    center, radius = dyadic(value.mid()), dyadic(value.rad())
    return center - radius, center + radius


class Records:
    def __init__(self, suite):
        self.bits = int(sys.argv[1])
        assert self.bits in (256, 320)
        ctx.threads = 1
        ctx.prec = self.bits
        self.stem = f"{suite}_{self.bits}"
        self.exact_values = {}
        self.ball_values = {}

    def exact(self, key, value):
        assert key not in self.exact_values
        self.exact_values[key] = value

    def interval(self, key, value, rational=None):
        assert key not in self.ball_values
        low, high = endpoints(value)
        guard = max(Fraction(1), abs(low), abs(high)) / 2**(self.bits - 20)
        padded = value + arb(0, ball(guard))
        lower, upper = endpoints(padded)
        assert lower <= low - guard < low <= high < high + guard <= upper
        if rational is not None:
            rational = Fraction(rational)
            assert low <= rational <= high
        self.ball_values[key] = {
            "lower": str(lower), "upper": str(upper),
            "arb_lower": str(low), "arb_upper": str(high), "guard": str(guard),
            "exact_rational": None if rational is None else str(rational),
        }
        return lower, upper

    def write(self):
        write_json(f"{self.stem}_exact.json", self.exact_values)
        write_json(f"{self.stem}_balls.json", self.ball_values)
