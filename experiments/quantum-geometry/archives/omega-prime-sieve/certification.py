"""Shared I/O and exact dyadic serialization for the Arb experiments."""
import argparse
import csv
from pathlib import Path

import flint
import mpmath
import sympy
from flint import arb, ctx


def start(suite):
    parser = argparse.ArgumentParser(description=suite)
    parser.add_argument("bits", type=int, choices=(256, 320))
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    assert (flint.__version__, flint.__FLINT_VERSION__, sympy.__version__, mpmath.__version__) == (
        "0.9.0", "3.6.0", "1.14.0", "1.3.0"
    )
    ctx.prec = args.bits
    ctx.threads = 1
    return Records(suite, args.bits, args.output)


class Records:
    def __init__(self, suite, bits, output):
        self.prefix = output / f"{suite}_{bits}"
        self.exact_rows = {}
        self.ball_rows = {}

    def exact(self, key, value):
        assert key not in self.exact_rows and key not in self.ball_rows, key
        self.exact_rows[key] = str(value)

    def ball(self, key, value):
        assert key not in self.exact_rows and key not in self.ball_rows, key
        assert value.is_finite() and not value.is_exact(), (key, value)
        lower = tuple(map(int, value.lower().man_exp()))
        upper = tuple(map(int, value.upper().man_exp()))
        self.ball_rows[key] = (*lower, *upper, value.mid().str(16, radius=False))

    def complex(self, key, value):
        self.ball(key + ".real", value.real)
        self.ball(key + ".imag", value.imag)

    def save(self):
        tables = (
            ("exact", ("key", "value"), self.exact_rows),
            ("balls", ("key", "lower_m", "lower_e", "upper_m", "upper_e", "mid_display"), self.ball_rows),
        )
        for suffix, header, rows in tables:
            filename = self.prefix.with_name(self.prefix.name + f"_{suffix}.csv")
            with filename.open("w", encoding="utf-8", newline="") as file:
                writer = csv.writer(file, lineterminator="\n")
                writer.writerow(header)
                for key, value in sorted(rows.items()):
                    fields = (value,) if suffix == "exact" else value
                    writer.writerow((key, *fields))


def unique_floor(x):
    integer = x.floor().unique_fmpz()
    assert integer is not None, x
    integer = int(integer)
    assert arb(integer) < x < arb(integer + 1), x
    return integer


def continued_fraction(x, last_index, records):
    convergents = []
    previous_p, p, previous_q, q = 0, 1, 1, 0
    for index in range(last_index + 1):
        a = unique_floor(x)
        previous_p, p = p, a * p + previous_p
        previous_q, q = q, a * q + previous_q
        convergents.append((a, p, q))
        records.exact(f"cf/{index:02d}", f"{a},{p}/{q}")
        records.ball(f"cf/{index:02d}/complete_quotient", x)
        x = 1 / (x - a)
    return convergents
