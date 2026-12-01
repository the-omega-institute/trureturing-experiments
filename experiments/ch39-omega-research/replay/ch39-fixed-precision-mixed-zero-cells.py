"""认证第 76290 枚附近的双角整盒与固定格宽的混合比例下界。"""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from importlib import import_module
import json
from math import ceil
import os
from pathlib import Path
from unittest.mock import patch

for key in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

from flint import arb, ctx


CENTER = Fraction("58851.192309")
SPAN = Fraction(1, 256)
RADIUS = Fraction(1, 4000)
PADDING = Fraction(1, 1792)
GAUGE_EDGE = Fraction(-45, 100)
ORIGINAL = (Fraction(941619, 16), Fraction(235405, 4))


def ball(q):
    return arb(q.numerator) / q.denominator


def outward(x, denominator):
    return [int((x.lower().fmpq() * denominator).floor()),
            int((x.upper().fmpq() * denominator).ceil())]


def square_class(value):
    prime = 2
    factor, kernel = 1, 1
    while prime * prime <= value:
        power = 0
        while value % prime == 0:
            value //= prime
            power += 1
        factor *= prime ** (power // 2)
        if power % 2:
            kernel *= prime
        prime += 1
    return factor, kernel * value


def arithmetic():
    rows = []
    for d in (244, 724, 804):
        factor, kernel = square_class(d * (3468 - d))
        trace = 2 - Fraction(d, 867)
        assert d * (3468 - d) == factor**2 * kernel and 1 < trace < 2
        rows.append([d, factor, kernel, str(trace)])
    assert len({row[2] for row in rows}) == 3
    return rows


def finite_data(physical):
    source = Path(__file__).with_name("ch39-prime-square-fifth-thousand-verification.md")
    raw = source.read_bytes()
    assert sha256(raw).hexdigest() == "62170098bcbd536744c1543ddaf8d8dbd115af6448fa52d0eee07d1b153d54de"
    routes = [json.loads(line[7:]) for line in raw.decode().splitlines() if line.startswith("RESULT ")]
    assert len(routes) == 2
    actual = routes[0]["classifications"]["actual"]
    assert actual == routes[1]["classifications"]["actual"] and actual["gauge"] == actual["joint"]
    positives = set(actual["joint"])
    positive_codes = {row["n"]: int(row["code"]) for row in routes[0]["matter"] if row["n"] in positives}
    assert set(positive_codes) == positives
    left, right = 58850, 59363
    first, last = physical.at(Fraction(left)) + 1, physical.at(Fraction(right))
    assert 76153 <= first <= min(positives) <= max(positives) <= last <= 77152
    result = []
    for d in (1, 2, 4, 128):
        cells = set()
        for n, code in positive_codes.items():
            height = Fraction(code, 2**80)
            j = d * height // 1
            assert Fraction(j, d) < height - Fraction(1, 2**81)
            assert height + Fraction(1, 2**81) < Fraction(j + 1, d)
            cells.add(j)
        mixed = []
        for j in sorted(cells):
            a, b = physical.at(Fraction(j, d)), physical.at(Fraction(j + 1, d))
            pos = [n for n in range(a+1, b+1) if n in positives]
            neg = [n for n in range(a+1, b+1) if n not in positives]
            assert pos
            if neg:
                mixed.append([j, pos, neg])
        result.append({"D": d, "cells": (right-left)*d, "zeros": last-first+1, "mixed": mixed})
    return result


def gauge_box(physical, t, inside):
    square = import_module("ch39-actual-clock-square-roots")
    theory, model = physical.theory, physical.model
    phases = model["phases"](ball(t))
    tables = square.tables_for(model, physical.reference, phases, ball(RADIUS))
    center_logs = theory.charged["phase_spectra"](model, phases, radius_text="1e-12")
    center_tables = [r + 12 * v for r, v in zip(physical.reference, center_logs, strict=True)]
    center = theory.search_center(center_tables, (arb("-.45"), arb("28.8294")))
    radii = (arb(".001"), arb(".02"))
    broad = tuple(c + theory.pad(r) for c, r in zip(center, radii))
    tube = theory.root_tube(tables, center, radii, central_tables=center_tables)
    assert tube is not None, (str(t), "根管")
    w, ell = tube
    assert w < arb("-.40") and arb("1e12").log() < ell < arb("1e13").log()
    signed_distance = w - ball(GAUGE_EDGE) if inside else ball(GAUGE_EDGE) - w
    assert signed_distance > 0
    excluded, contained = physical.decade["classify"](tables, broad)
    assert excluded + contained > 0 and (not inside or contained > 0)
    return {"t": str(t), "w_1e12": outward(w, 10**12),
            "ell_1e12": outward(ell, 10**12), "window_boxes": [excluded, contained]}


def matter_strip(physical):
    native = import_module("ch39-full-catalog-gauge-yukawa-replay")
    cells, _, rates, _, modes, *_ = native.model()
    assert len(modes) == 14281 and len(rates) == 2 and 0 < rates[0] < rates[1] < 1
    assert rates[1] * ball(PADDING) > ball(RADIUS)
    original_strength = cells["local_strength"]
    records = []

    def tile(left, right):
        # 正号核另含所有竞争动量。只在整盒通过后保存两支基态的强度下界。
        local_bounds = []
        def record(mode, *args):
            result = original_strength(mode, *args)
            local_bounds.append((mode, result[0].lower()))
            return result
        with patch.dict(cells, {"local_strength": record}):
            passed = physical.positive_strength(left - PADDING, right + PADDING)
        if passed:
            assert {k for k, _ in local_bounds} == {(0, 6, 0, 7), (0, 7, 0, 6)}
            lower = min(value for _, value in local_bounds)
            assert lower > arb(".49196")
            records.append((left, right, lower))
            return
        assert right - left > Fraction(1, 8192), (left, right)
        middle = (left + right) / 2
        tile(left, middle)
        tile(middle, right)

    left, right = ORIGINAL
    assert left < CENTER - SPAN / 2 < CENTER + SPAN / 2 < right
    for i in range(64):
        tile(left + (right-left) * i / 64, left + (right-left) * (i+1) / 64)
    assert records[0][0] == left and records[-1][1] == right
    assert all(a[1] == b[0] for a, b in zip(records, records[1:]))
    lower = min(row[2] for row in records)
    return {"tube_radians": str(RADIUS), "pad_height": str(PADDING),
            "tiles_by_width": dict(sorted(Counter(str(b-a) for a, b, _ in records).items())),
            "J_floor_1e8": outward(lower, 10**8)[0], "momentum_orbits": len(modes)}


def bounds(d):
    delta = Fraction(1, d)
    n = ceil(2 * SPAN / delta)
    h = SPAN / n
    assert 0 < h <= delta / 2
    cell = RADIUS**2 / n
    per_sign = cell * (1 - h / delta)
    return {"D": d, "n": n, "h": str(h), "pi2_cell": str(cell),
            "pi2_each_sign": str(per_sign)}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--denominator", type=int, nargs="+", default=[16, 128, 1024, 2**20])
    args = parser.parse_args()
    if not all(d >= 1 for d in args.denominator):
        parser.error("分母须为正整数")
    physical = import_module("ch39-count-cell-physical-readout")
    ctx.prec = 256
    print("FINITE", json.dumps(finite_data(physical), separators=(",", ":")), flush=True)
    physical.initialize()
    ctx.prec = 256
    print("ROTORS", json.dumps(arithmetic(), separators=(",", ":")), flush=True)
    for index, sign in ((-1, True), (1, False)):
        row = gauge_box(physical, CENTER + index * SPAN / 2, sign)
        print("GAUGE", json.dumps(row, separators=(",", ":")), flush=True)
    print("MATTER", json.dumps(matter_strip(physical), separators=(",", ":")), flush=True)
    print("BOUNDS", json.dumps([bounds(d) for d in args.denominator], separators=(",", ":")))


if __name__ == "__main__":
    main()
