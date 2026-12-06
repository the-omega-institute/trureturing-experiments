"""Deterministic exact and Arb records shared by the three suites."""
import csv
import json
import sys
from fractions import Fraction
from pathlib import Path

from flint import arb, ctx, fmpq


def ball(value):
    value = Fraction(value)
    return arb(fmpq(value.numerator, value.denominator))


def dyadic(value):
    mantissa, exponent = map(int, value.man_exp())
    return Fraction(mantissa) * Fraction(2) ** exponent


def endpoints(value):
    assert value.is_finite()
    midpoint, radius = dyadic(value.mid()), dyadic(value.rad())
    return midpoint - radius, midpoint + radius


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def conjugate(q):
    w, x, y, z = q
    return w, -x, -y, -z


def hamilton(a, b):
    w, x, y, z = a
    W, X, Y, Z = b
    return (w*W-x*X-y*Y-z*Z, w*X+x*W+y*Z-z*Y,
            w*Y-x*Z+y*W+z*X, w*Z+x*Y-y*X+z*W)


class Records:
    def __init__(self, suite):
        self.bits = int(sys.argv[1])
        assert self.bits in (256, 320)
        ctx.prec = self.bits
        ctx.threads = 1
        self.stem = f"{suite}_{self.bits}"
        self.exact_values = {}
        self.ball_values = {}

    def exact(self, key, value):
        assert key not in self.exact_values
        self.exact_values[key] = json.dumps(value, default=str, separators=(",", ":"))

    def interval(self, key, value):
        assert key not in self.ball_values
        # Keep the computed Arb enclosure and add a precision-scaled dyadic guard.
        low, high = endpoints(value)
        guard = max(Fraction(1), abs(low), abs(high)) / 2**(self.bits - 20)
        enclosure = value + arb(0, ball(guard))
        lower, upper = endpoints(enclosure)
        assert lower < low <= high < upper
        self.ball_values[key] = (str(lower), str(upper), str(enclosure))

    def write(self):
        for name, records, header in (
            ("exact", self.exact_values, ("key", "value")),
            ("balls", self.ball_values, ("key", "lower", "upper", "arb")),
        ):
            with Path(f"{self.stem}_{name}.csv").open("w", newline="", encoding="utf-8") as handle:
                writer = csv.writer(handle, lineterminator="\n")
                writer.writerow(header)
                for key, row in sorted(records.items()):
                    writer.writerow((key, *row) if name == "balls" else (key, row))
