"""Count closed-box visits and zeta zeros on the finite two-clock orbit."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import ceil, floor
from pathlib import Path

from flint import acb, acb_series, arb, ctx, fmpq

WINDOW = (60000, 1048576)
COARSE = 512
FINE = 32768
REFINE = FINE // COARSE
CLOCK_SCALE = 1 << 96
HEIGHT_SCALE = 1 << 64
COVER_SHA = "538e2d384765cac0486428b6950e0cd8961d8cbf616a11baff6d5c4bb11409be"
UNION_SHA = "7692f94b45da4c035a0a312442fab960911ef70a6e9700e51c8a5bf8a3859674"

# Endpoints in fine-grid units, ordered by the first coordinate.
BOXES = (
    ((7677, 7683), (7165, 7171)),
    ((8796, 8804), (24220, 24228)),
    ((9053, 9059), (24861, 24867)),
    ((23709, 23715), (7901, 7907)),
    ((23964, 23972), (8540, 8548)),
    ((25085, 25091), (25597, 25603)),
)


def json_bytes(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":")).encode("ascii")


def verify_cover(path):
    data = path.read_bytes()
    assert sha256(data).hexdigest() == COVER_SHA, path
    report = json.loads(data.splitlines()[-1])
    cover = report["cover"]
    assert sha256(json_bytes(cover)).hexdigest() == report["union_sha256"] == UNION_SHA
    assert (cover["size"], cover["fine_size"]) == (COARSE, FINE)
    assert all(index != 3 for _, _, index in cover["whole"])
    cells = set()
    for u, v, w, index in cover["fine_rows"]:
        if index == 3:
            assert 0 <= u < FINE and 0 <= v < w <= FINE
            assert v // REFINE == (w - 1) // REFINE, (u, v, w)
            for j in range(v, w):
                assert (u, j) not in cells, (u, j)
                cells.add((u, j))
    rectangular_cells = {
        (u, v) for (x0, x1), (y0, y1) in BOXES
        for u in range(x0, x1) for v in range(y0, y1)
    }
    assert cells == rectangular_cells and len(cells) == report["fine_counts"]["3"] == 272

    parents = []
    for (x0, x1), (y0, y1) in BOXES:
        assert 0 < x0 < x1 < FINE and 0 < y0 < y1 < FINE
        parents.append(sorted({(u // REFINE, v // REFINE)
                               for u in range(x0, x1) for v in range(y0, y1)}))
        assert ((FINE - x1, FINE - x0), (FINE - y1, FINE - y0)) in BOXES
    for (a, b), (c, d) in combinations(BOXES, 2):
        assert a[1] < c[0] or c[1] < a[0] or b[1] < d[0] or d[1] < b[0]
    return {"cells": len(cells), "cells_sha256": sha256(json_bytes(sorted(cells))).hexdigest(),
            "coarse_parents_by_box": parents, "cover_sha256": COVER_SHA}


def shell_clocks():
    radial = (1, 5, 29)
    endpoints = ((13, 13, 23), (13, 23, 13), (23, 13, 13))
    radius_sq = sum(x*x for x in radial)
    assert radius_sq == 867
    assert all(sum(x*x for x in p) == radius_sq for p in endpoints)
    chords = [sum((x-y)**2 for x, y in zip(radial, p)) for p in endpoints]
    assert chords == [244, 724, 804]
    angles = [(arb(sum(x*y for x, y in zip(radial, p))) / radius_sq).acos()
              for p in endpoints]
    clocks = [(angle - angles[0]) / (2*arb.pi()) for angle in angles[1:]]
    codes = [lower_code(clock, CLOCK_SCALE) for clock in clocks]
    assert codes == [5196497859748491246312295324, 5898555020299856066413017401]
    for clock, k in zip(clocks, codes):
        assert as_arb(Fraction(k, CLOCK_SCALE)) < clock < as_arb(Fraction(k+1, CLOCK_SCALE))
    return clocks, codes


def as_arb(value):
    return arb(fmpq(value.numerator, value.denominator))


def lower_code(ball, scale):
    return int((ball * scale).lower().floor().unique_fmpz())


def axis_bounds(turn, sides, slope_code):
    """Closed lower/upper bounds for each of the two actual edge heights."""
    a, b = (turn * FINE + side for side in sides)
    assert 0 < a <= b and slope_code > 0
    lower_den = FINE * slope_code
    upper_den = FINE * (slope_code + 1)
    return (Fraction(a * CLOCK_SCALE, upper_den), Fraction(a * CLOCK_SCALE, lower_den),
            Fraction(b * CLOCK_SCALE, upper_den), Fraction(b * CLOCK_SCALE, lower_den))


def visits_by_second_clock(codes):
    """Enumerate lifted rectangles over the entire closed height window."""
    alpha, beta = codes
    start, end = WINDOW
    for box, (x, y) in enumerate(BOXES):
        first = ceil(Fraction(start * beta, CLOCK_SCALE) - Fraction(y[1], FINE))
        last = floor(Fraction(end * (beta+1), CLOCK_SCALE) - Fraction(y[0], FINE))
        for second in range(first, last+1):
            y0, y1, y2, y3 = axis_bounds(second, y, beta)
            lo, hi = max(start, y0), min(end, y3)
            if lo > hi:
                continue
            # The first-clock range over this entire second-clock time slab.
            first_x = ceil(lo * Fraction(alpha, CLOCK_SCALE) - Fraction(x[1], FINE))
            last_x = floor(hi * Fraction(alpha+1, CLOCK_SCALE) - Fraction(x[0], FINE))
            for first in range(first_x, last_x+1):
                x0, x1, x2, x3 = axis_bounds(first, x, alpha)
                entry = max(lo, x0), max(start, y1, x1)
                exit_ = min(end, y2, x2), min(hi, x3)
                if entry[0] > exit_[1]:
                    continue
                assert entry[1] < exit_[0], (box, first, second, entry, exit_)
                assert start < entry[0] and exit_[1] < end, (box, first, second)
                yield box, (first, second), entry, exit_


def grid_crossings(box, turns, codes, entry, exit_):
    """Check every internal grid cut has resolved order and glues two closed pieces."""
    cuts = []
    for axis, (turn, (lo, hi), code) in enumerate(zip(turns, BOXES[box], codes)):
        for edge in range(lo+1, hi):
            lower, upper, _, _ = axis_bounds(turn, (edge, edge), code)
            if upper < entry[0] or exit_[1] < lower:
                continue
            assert entry[1] < lower <= upper < exit_[0], (box, turns, axis, edge)
            cuts.append((lower, upper, edge % REFINE == 0))
    cuts.sort()
    assert all(left[1] < right[0] for left, right in zip(cuts, cuts[1:])), (box, turns)
    return len(cuts) + 1, sum(is_coarse for _, _, is_coarse in cuts)


def integer_count(height):
    count = height.zeta_nzeros()
    integer = count.unique_fmpz()
    assert count.is_exact() and integer is not None, height
    return int(integer)


def dyadic_guard(interval):
    lo, hi = interval
    return floor(lo * HEIGHT_SCALE)-1, ceil(hi * HEIGHT_SCALE)+1


def count_visit(entry, exit_):
    a, b = dyadic_guard(entry)
    c, d = dyadic_guard(exit_)
    assert a < b < c < d
    counts = [integer_count(as_arb(Fraction(k, HEIGHT_SCALE))) for k in (a, b, c, d)]
    assert counts[0] == counts[1] <= counts[2] == counts[3], ((a, b, c, d), counts)
    return (a, b, c, d), counts


def check_number(index, clocks, box, turns, guards):
    zero = acb.zeta_zero(index)
    assert zero.real == arb(1)/2
    t = zero.imag
    _, b, c, _ = guards
    assert as_arb(Fraction(b, HEIGHT_SCALE)) < t < as_arb(Fraction(c, HEIGHT_SCALE))
    margins = []
    fine_cell = []
    fine_margins = []
    for slope, turn, (lo, hi) in zip(clocks, turns, BOXES[box]):
        phase = t * slope - turn
        for margin in (phase - arb(lo)/FINE, arb(hi)/FINE - phase):
            ticks = lower_code(margin, 10**15)
            assert ticks > 0, (index, box)
            margins.append(ticks)
        cell = lower_code(phase, FINE)
        assert lo <= cell < hi
        fine_cell.append(cell)
        for margin in (phase - arb(cell)/FINE, arb(cell+1)/FINE - phase):
            ticks = lower_code(margin, 10**15)
            assert ticks > 0, (index, cell)
            fine_margins.append(ticks)

    # zeta(z+s) has coefficient zeta'(z) at s^1, over the entire zero ball.
    derivative = abs(acb_series([zero, acb(1)], prec=2).zeta()[1])
    derivative_lower = lower_code(derivative, 1000)
    assert derivative_lower > 0, index
    lo, hi = lower_code(t, HEIGHT_SCALE), -lower_code(-t, HEIGHT_SCALE)
    assert hi == lo+1
    assert as_arb(Fraction(lo, HEIGHT_SCALE)) < t < as_arb(Fraction(hi, HEIGHT_SCALE))
    return {"index": index, "height_bracket_codes": [lo, hi],
            "edge_margin_lower_ticks": margins, "fine_cell": fine_cell,
            "fine_edge_margin_lower_ticks": fine_margins,
            "derivative_lower_ticks": derivative_lower}


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("cover", type=Path, help="fixed magnetic-cover replay stdout")
    args = parser.parse_args()
    ctx.prec = 192
    ctx.threads = 1
    cover = verify_cover(args.cover)
    clocks, codes = shell_clocks()
    # Equal counts at guards on either side rule out zeros at the closed height ends.
    window_counts = [[integer_count(as_arb(Fraction(t) + Fraction(k, HEIGHT_SCALE)))
                      for k in (-1, 0, 1)] for t in WINDOW]
    assert all(a == b == c for a, b, c in window_counts)
    assert window_counts == [[77963]*3, [1839931]*3]
    rows = []
    hits = []
    fine_subarcs, coarse_crossings = Counter(), Counter()
    for box, turns, entry, exit_ in visits_by_second_clock(codes):
        guards, counts = count_visit(entry, exit_)
        assert all(WINDOW[0]*HEIGHT_SCALE < k < WINDOW[1]*HEIGHT_SCALE for k in guards)
        fine, coarse = grid_crossings(box, turns, codes, entry, exit_)
        fine_subarcs[box] += fine
        coarse_crossings[box] += coarse
        visits = {"box": box, "turns": turns, "guard_codes": guards, "counts": counts,
                  "fine_subarcs": fine, "coarse_crossings": coarse}
        rows.append(visits)
        for index in range(counts[1]+1, counts[2]+1):
            hits.append({"box": box, "turns": turns, **check_number(index, clocks, box, turns, guards)})
    rows.sort(key=lambda row: row["guard_codes"][0])
    hits.sort(key=lambda hit: hit["index"])
    assert all(left["guard_codes"][-1] < right["guard_codes"][0]
               for left, right in zip(rows, rows[1:]))
    assert len({(row["box"], *row["turns"]) for row in rows}) == len(rows)
    visits_by_box = [sum(row["box"] == box for row in rows) for box in range(len(BOXES))]
    assert visits_by_box == [26, 35, 27, 27, 35, 27]
    indices = [hit["index"] for hit in hits]
    assert indices == sorted(set(indices)) == [89706, 897428, 1117804, 1558711]
    print(json_bytes({
        "window": WINDOW, "window_guard_counts": window_counts,
        "cover": cover, "rectangles": BOXES, "clock_scale": CLOCK_SCALE,
        "clock_lower_codes": codes, "height_scale": HEIGHT_SCALE,
        "visits": len(rows), "visits_by_box": visits_by_box,
        "fine_subarcs_by_box": [fine_subarcs[b] for b in range(len(BOXES))],
        "coarse_crossings_by_box": [coarse_crossings[b] for b in range(len(BOXES))],
        "margin_scale": 10**15, "derivative_scale": 1000,
        "zero_count": len(hits), "hits": hits, "rows": rows,
    }).decode("ascii"))


if __name__ == "__main__":
    main()
