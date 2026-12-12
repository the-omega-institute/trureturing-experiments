"""Replay the closed Central-to-East strip and its upper-q face at trial 14.332."""

import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
COORDINATES = ("y", "f", "q", "L")
SCOPE = ((F(273, 800), F(89, 250)), (F(0), F(11, 2000)),
         (F(489999, 10**6), F(490001, 10**6)), (F(0), F(47, 4000)))
CENTRAL = "14332-central-positive/verify.py"


def closed_margins(central, core, connected, box):
    (yl, yu), (fl, fu), (ql, qu), (ll, lu) = box
    limits = core["tile"].__wrapped__.__globals__
    assert limits["YL"] <= yl < yu <= limits["YU"]
    assert 0 <= fl < fu <= limits["FU"]
    assert limits["QL"] <= ql <= qu <= limits["QU"]
    assert (ll, lu) == (0, F(47, 4000))
    a, mark = core["A"], core["S"]
    assert (a, mark, connected["TRIAL"]) == (3-central["TRIAL"]/5, central["MARK"], central["TRIAL"])
    trace = (1-a-yu-fu-qu)/2
    entry = 1-fu-qu
    retained = core["H"]-yu-fu
    largest_low = max(mark, core["H"]-yl-fl+2*lu)
    assert trace > 0 and entry > 0 and fu < min(retained, mark, F(1, 20))
    assert 0 <= 2*lu < yl and 5*lu/4 < F(51, 1000)
    assert mark+largest_low < 1 and largest_low < 1-lu and fu+largest_low < 1
    return {
        "strict_trace_lower": trace,
        "entry_cap_margin": entry,
        "shifted_capacity_lower": entry/(1-fu),
        "retained_square_lower": retained,
        "largest_low_square_upper": largest_low,
        "z_upper": 2*lu,
        "crossing_references": connected["crossing_margins"](yl, yu),
    }


def replay_grid(central, core, connected, counts, axes, minimum):
    box = tuple((axis[0], axis[-1]) for axis in axes)
    margins = closed_margins(central, core, connected, box)
    intervals = tuple(tuple(pairwise(axis)) if len(axis) > 1 else ((axis[0], axis[0]),)
                      for axis in axes)
    before = counts.copy()
    rows = [central["cover"](core, connected, panel, minimum=minimum)
            for panel in product(*intervals)]
    weakest = min(rows, key=lambda row: row["weakest"]["bracket_1e12"][0])
    return {
        "closed_box": box,
        "shape": tuple(map(len, intervals)),
        "panels": len(rows),
        "strata": prod(2*len(axis)-1 for axis in axes),
        "positive_ordered_leaves": sum(row["positive_leaves"] for row in rows),
        "outside_ordered_leaves": sum(row["outside_ordered_leaves"] for row in rows),
        "maximum_deficit_depth": max(row["max_depth"] for row in rows),
        "minimum_floor_down_1e12": weakest["weakest"]["bracket_1e12"][0],
        "weakest_panel": weakest,
        "ordered_rows_sha256": sha256(central["encode"](rows).encode()).hexdigest(),
        "directed_checks": {key: counts[key]-before[key] for key in counts},
        "guard_margins": margins,
    }


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    grid_bytes = (HERE / "grid.json").read_bytes()
    grid = json.loads(grid_bytes)
    pins = grid["source_pins"]
    assert len(pins) == 5 and CENTRAL in pins
    for name, digest in pins.items():
        assert sha256((HERE.parent / name).read_bytes()).hexdigest() == digest, name
    central = run_path(str(HERE.parent / CENTRAL))
    assert pins == {CENTRAL: pins[CENTRAL], **central["SOURCE_PINS"]}
    assert (central["TRIAL"], central["MARK"], central["SCALE"]) == (F(3583, 250), F(5427, 20000), 10**12)
    assert (grid["stopping_floor"], grid["floor_scale"]) == (1, central["SCALE"])
    axes = tuple(tuple(map(F, axis)) for axis in grid["axes"])
    assert tuple((axis[0], axis[-1]) for axis in axes) == SCOPE
    assert all(lo < hi for axis in axes for lo, hi in pairwise(axis))
    assert tuple(len(axis) for axis in axes) == (11, 13, 2, 10)

    core, connected, counts = central["load_sources"]()
    strip = replay_grid(central, core, connected, counts, axes, grid["stopping_floor"])
    q_upper_axes = (axes[0], axes[1], (axes[2][-1],), axes[3])
    q_upper = replay_grid(central, core, connected, counts, q_upper_axes, grid["stopping_floor"])
    transcript = {
        "trial": central["TRIAL"],
        "marked_square": central["MARK"],
        "floor_scale": central["SCALE"],
        "root_grid": core["GRID"],
        "coordinate_order": COORDINATES,
        "grid_sha256": sha256(grid_bytes).hexdigest(),
        "strip": strip,
        "q_upper_face": q_upper,
    }
    print(central["encode"](transcript))


if __name__ == "__main__":
    main()
