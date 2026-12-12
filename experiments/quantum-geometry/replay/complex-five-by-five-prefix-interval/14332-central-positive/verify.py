"""Replay the closed central exclusion at trial 3583/250."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, pairwise, product
import json
from pathlib import Path
import runpy
import sys


HERE = Path(__file__).resolve().parent
SHARED_CORE = HERE.parent / "14332-mixed-core"
EAST_PATH = HERE.parent / "14332-east"
sys.path[:0] = [str(SHARED_CORE), str(EAST_PATH)]
from east_floor import mixed_credit

SOURCE_PINS = {
    "14332-east/east_floor.py": "39f5e33799208b5d2c02115537bc556acd5ebf805f02f5427c4dba8051f15163",
    "14332-mixed-core/core_floor.py": "91acc9080a1e646c453cc12cdbe7978d8cf8569f17451d41453e8bf554a4ae5e",
    "14332-mixed-core/verify_mixed_core.py": "f58d835bfaf2342228d4a20f8dc062687cc2db910bf56e20419e57091360dc62",
    "14332-connected-core/verify.py": "f84b3053543d9ac94d8fe79e4242743adac235d5f7a4bc2946ab4e9ea6665a87",
}
TRIAL, MARK, SCALE = F(3583, 250), F(5427, 20000), 10**12
DEFICITS = ((F(0), F(1)),) * 2
COMPONENTS = ("lower_y", "broad", "corner")
SLACK_KNOTS = "0 .0005 .001 .002 .0035 .005 .0075 .01175"
BROAD_F_KNOTS = (
    "0 .0003 .001 .0015 .002 .0024 .0028 .0032 .0034 "
    + " ".join(str(F(i, 10000)) for i in range(36, 56))
)
KNOTS = tuple(
    tuple(tuple(map(F, axis.split())) for axis in axes)
    for axes in (
        (".335 .337 .339999", ".0054 .0055", ".44 .455 .47 .48 .489999 .490001", SLACK_KNOTS),
        (".339999 .340001 .34025 .3405 .34075 .341 .34125", BROAD_F_KNOTS,
         ".489999 .490001", "0 .0005 .001 .0025 .005 .01175"),
        (".339999 .34 .3405 .341 .34125", ".0054 .0055", ".44 .455 .47 .48 .489999", SLACK_KNOTS),
    )
)
STOPPING_FLOORS = (1, 2727, 1)


def load_sources():
    paths = {name: HERE.parent / name for name in SOURCE_PINS}
    for name, path in paths.items():
        assert sha256(path.read_bytes()).hexdigest() == SOURCE_PINS[name], name
    connected = runpy.run_path(str(paths["14332-connected-core/verify.py"]))
    core = connected["load_floor"](F(490001, 10**6))
    # load_floor installs a fresh module and caches for this replay.
    core["tile"].__wrapped__.__globals__["FU"] = F(11, 2000)
    rounding = connected["check_directed_arithmetic"](core)
    mixed = runpy.run_path(str(paths["14332-mixed-core/verify_mixed_core.py"]))
    assert connected["first_order_identity"]() == 25
    mixed["check_polarization"]()
    return core, connected, rounding


def guard_margins(core, connected, box):
    (yl, yu), (fl, fu), (ql, qu), (ll, lu) = box
    assert F(61, 200) < yl < yu < F(89, 250)
    assert 0 <= fl < fu <= F(11, 2000)
    assert F(1, 4) < ql < qu <= F(490001, 10**6)
    assert (ll, lu) == (0, F(47, 4000))
    a, mark = core["A"], core["S"]
    assert (a, mark, connected["TRIAL"]) == (3 - TRIAL / 5, MARK, TRIAL)
    trace = (1 - a - yu - fu - qu) / 2
    entry = 1 - fu - qu
    retained = core["H"] - yu - fu
    largest_low = max(mark, core["H"] - yl - fl + 2*lu)
    assert trace > 0 and entry > 0 and fu < min(retained, mark, F(1, 20))
    assert 0 <= 2*lu < yl and mark + largest_low < 1
    assert largest_low < 1 - lu and fu + largest_low < 1
    return dict(strict_trace_lower=trace, entry_cap_margin=entry,
                shifted_capacity_lower=entry/(1-fu), retained_square_lower=retained,
                largest_low_square_upper=largest_low, z_upper=2*lu,
                crossing_references=connected["crossing_margins"](yl, yu))


def retained_credit(core, connected, box, band, tile):
    _, yu, fl, _, ql, _ = box
    m = 3 - core["A"]
    increment = 1 / max(MARK, tile["rhi"]) - 1
    assert increment >= 0
    contrast = (0, 0, increment, increment, -1)
    mean = sum(contrast) / 5
    squared_norm = 2 * sum((value - mean)**2 for value in contrast)
    assert squared_norm == (8 + 8*increment + 12*increment**2) / 5
    spread = F(5, 2)*yu**2 + tile["spread"][1]
    penalty = core["hi"](squared_norm * spread)
    constant = 2*m - 1 - core["A"] + fl + ql + 2*increment*(2*m - 4)
    joint = tile["weight"] * fl * max(0, constant - penalty) / 4
    return max(joint, connected["first_order_credit"](core, box, band))


def encode(value, *, indent=None):
    return json.dumps(value, default=str, allow_nan=False, sort_keys=True, indent=indent,
                      separators=(",", ":") if indent is None else None)


def cover(core, connected, panel, minimum):
    y, f, q, band = panel
    box = y + f + q
    tile = core["tile"](box, band[1])
    retained = retained_credit(core, connected, box, band, tile)
    mixed = mixed_credit(box, band[1], tile, True, lo=core["lo"], hi=core["hi"])
    cap_lo, cap_hi = 1-tile["bu"], 1-tile["bl"]
    pending = [""]
    leaves = []
    weakest = None
    while pending:
        path = pending.pop()
        raw = connected["path_box"](path)
        ordered = connected["clip_ordered"](raw)
        if ordered is None:
            leaves.append((path, "outside_ordered_triangle", None))
            continue
        signed = core["floor"](box, ordered, band[1], slack_lower=band[0])
        physical = tuple((cap_lo*left, cap_hi*right) for left, right in ordered)
        value = signed + mixed(physical) + retained
        lower, upper = core["bracket"](value)
        if lower >= minimum:
            leaves.append((path, "positive", lower))
            if weakest is None or (lower, path) < (weakest["bracket_1e12"][0], weakest["path"]):
                weakest = dict(path=path, bracket_1e12=[lower, upper], normalized_deficits=ordered)
            continue
        assert len(path) < 18, (panel, path, lower)
        pending.extend((path+"1", path+"0"))

    connected["verify_tree"](leaves)
    assert weakest is not None
    return dict(panel=panel, weakest=weakest, positive_leaves=sum(v is not None for _, _, v in leaves),
                outside_ordered_leaves=sum(v is None for _, _, v in leaves),
                max_depth=max(len(path) for path, _, _ in leaves),
                tree_sha256=sha256(encode(leaves).encode()).hexdigest())


def intersection(*boxes):
    common = tuple((max(lo for lo, _ in axis), min(hi for _, hi in axis))
                   for axis in zip(*boxes, strict=True))
    assert all(lo <= hi for lo, hi in common)
    return common


def contains(box, point):
    return all(lo <= value <= hi for (lo, hi), value in zip(box, point, strict=True))


def compose(boxes):
    lower, broad, corner = boxes
    high_f = ((lower[0][0], corner[0][1]), *lower[1:])
    intersections = {
        "+".join(names): intersection(*members)
        for size in (2, 3)
        for names, members in zip(combinations(COMPONENTS, size), combinations(boxes, size), strict=True)
    }
    # Membership is constant on each closed endpoint or adjacent open interval stratum.
    strata = []
    hull = ((F(61, 200), F(77, 200)), (F(0), F(7, 200)), (F(0), F(1)), (F(0), F(1, 5)))
    for axis in zip(*boxes, hull, strict=True):
        endpoints = sorted({x for interval in axis for x in interval})
        strata.append([*endpoints, *((a+b)/2 for a, b in pairwise(endpoints))])
    for point in product(*strata):
        y, f, q, slack = point
        y_start, y_end = high_f[0]
        seam = broad[0][0]
        in_slack = high_f[3][0] <= slack <= high_f[3][1]
        in_high_f = contains(high_f[1:3], (f, q))
        in_broad_f = contains(broad[1:3], (f, q))
        before = in_slack and (
            (y_start <= y <= seam and in_high_f) or (seam <= y <= y_end and in_broad_f)
        )
        after = in_slack and (
            (y_start <= y <= y_end and in_high_f) or (seam <= y <= y_end and in_broad_f)
        )
        assert before == (contains(lower, point) or contains(broad, point))
        assert after == any(contains(box, point) for box in boxes)
        assert after == (contains(high_f, point) or contains(broad, point))
    return dict(high_f=high_f, broad=broad, intersections=intersections,
                checked_membership_strata=len(tuple(product(*strata))))


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    core, connected, rounding = load_sources()
    boxes = tuple(tuple((axis[0], axis[-1]) for axis in grid) for grid in KNOTS)
    union = compose(boxes)
    reports = {}
    for name, grid, minimum, box in zip(COMPONENTS, KNOTS, STOPPING_FLOORS, boxes, strict=True):
        assert all(list(axis) == sorted(set(axis)) for axis in grid)
        margins = guard_margins(core, connected, box)
        # A and C retain the stopping rule of the source replays. B targets its reviewed floor.
        panels = [cover(core, connected, panel, minimum) for panel in product(*map(pairwise, grid))]
        floor = min(row["weakest"]["bracket_1e12"][0] for row in panels)
        assert floor >= minimum
        reports[name] = dict(closed_box=box, knots=grid, guard_margins=margins,
                             stopping_floor_down_1e12=minimum, floor_down_1e12=floor,
                             panels=panels)

    floors = {name: report["floor_down_1e12"] for name, report in reports.items()}
    high_f = union["high_f"][1]
    assert high_f in tuple(pairwise(reports["broad"]["knots"][1]))
    broad_high_f_floor = min(
        row["weakest"]["bracket_1e12"][0]
        for row in reports["broad"]["panels"] if row["panel"][1] == high_f
    )
    for report in reports.values():
        panels = report.pop("panels")
        report.update(
            outer_cells=len(panels),
            positive_deficit_leaves=sum(row["positive_leaves"] for row in panels),
            maximum_depth=max(row["max_depth"] for row in panels),
            weakest_panel=min(panels, key=lambda row: row["weakest"]["bracket_1e12"]),
            panels_sha256=sha256(encode(panels).encode()).hexdigest(),
        )
    print(encode(dict(trial=TRIAL, marked_square=MARK, floor_scale=SCALE,
                      coordinate_order=["y", "f", "q", "L"], normalized_deficits=DEFICITS,
                      source_sha256=SOURCE_PINS, components=reports, closed_union=union,
                      broad_high_f_floor_down_1e12=broad_high_f_floor,
                      high_f_floor_down_1e12=min(floors["lower_y"], floors["corner"], broad_high_f_floor),
                      union_floor_down_1e12=min(floors.values()), directed_rounding_checks=rounding),
                 indent=2))


if __name__ == "__main__":
    main()
