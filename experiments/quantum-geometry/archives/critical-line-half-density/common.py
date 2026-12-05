"""Deterministic certificate I/O and shared critical-line enclosures."""

import argparse
import csv
from pathlib import Path

import flint
from flint import acb, arb, ctx


def setup():
    parser = argparse.ArgumentParser()
    parser.add_argument("bits", type=int, choices=(256, 320))
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Python assertions are required")
    assert (flint.__version__, flint.__FLINT_VERSION__) == ("0.9.0", "3.6.0")
    ctx.prec = args.bits
    ctx.threads = 1
    return args


class Records:
    def __init__(self):
        self.rows = {}

    def insert(self, key, kind, data):
        assert key not in self.rows, key
        self.rows[key] = (kind, *data)

    def exact(self, key, value):
        self.insert(key, "exact", (str(value), "", ""))

    def ball(self, key, value):
        assert value.is_finite(), key
        # Serialize an outward enclosure. Relative padding also gives a
        # reproducible enclosure when the native Arb result is an exact point.
        padding = max(value.abs_upper() * arb((1, 20 - ctx.prec)), arb((1, -2 * ctx.prec)))
        padded = value + arb(0, padding)
        self.insert(key, "ball", padded.mid_rad_10exp(ctx.dps + 6))

    def complex(self, key, value):
        self.ball(key + ".re", value.real)
        self.ball(key + ".im", value.imag)

    def write(self, path):
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(("key", "kind", "value_or_mid", "radius", "exponent"))
            for key, row in sorted(self.rows.items()):
                writer.writerow((key, *row))


def sign(value):
    if value > 0:
        return 1
    if value < 0:
        return -1
    raise ArithmeticError(f"Indeterminate sign: {value}")


def enclose(lower, upper):
    assert lower < upper
    return lower.union(upper)


def hardy_z(t):
    theta = acb(arb(1) / 4, t / 2).lgamma().imag - t * arb.pi().log() / 2
    result = acb(0, theta).exp() * acb(arb(1) / 2, t).zeta()
    assert result.imag.contains(0)
    return result.real


def certified_zeta_ordinates(n, cutoff):
    """Hardy sign changes prove existence. N(T) counts multiplicities."""
    resolution = ctx.prec - 57
    scale = arb((1, resolution))
    results = []
    previous = arb(0)
    assert arb(cutoff).zeta_nzeros() == n
    for zero_seed in acb.zeta_zeros(1, n):
        integer = int((zero_seed.imag.mid() * scale).floor().unique_fmpz())
        lo = arb((integer - 1, -resolution))
        hi = arb((integer + 2, -resolution))
        assert previous < lo < hi < cutoff
        left_sign, right_sign = sign(hardy_z(lo)), sign(hardy_z(hi))
        assert left_sign == -right_sign
        results.append((enclose(lo, hi), lo, hi, left_sign, right_sign))
        previous = hi
    return results
