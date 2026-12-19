"""Replay guarded Central lower-q panels against the pinned evaluator."""
from fractions import Fraction as F
from functools import partial
from hashlib import sha256
from itertools import pairwise, product
import json
from pathlib import Path
from runpy import run_path


CENTRAL = Path(__file__).resolve().parent
PINS = {
    "verify.py": "36a2a068a4dc269c09f842c2daea38b0e5b17fe5b0e8a6e03a6943e2e7f62dbf",
    "verify_central_north.py": "f44086ab561e9df92e341e59fc02a996bb34a4365fb2f6483ef57e01e46ab5ad",
    "central-wide-guards.exact.json": "3411809ac890f7deded18325ff2a4b816e4192a21a670b7a8050bbfcf9548b06",
    "central-north-west-extension.exact.json": "5ba6bf0cfe35e8740b98a2a2d5a2e059aacf1c288b7fe896ec18f5d2a13d0306",
}
F_KNOTS = "0 .0003 .001 .0015 .0024 .0034 .004 .0046 .005 .0054 .0055"
L_KNOTS = ".0028 .0035 .005 .0075 .01175"
NORTH = ".34125 .343 .345 .347 .349 .351 .353 .355 .355999"
SOUTH = ".335 .337 .339 .34125"

def replay_grid(central, core, connected, axes):
    knots = tuple(tuple(map(F, values.split())) for values in axes)
    assert all(tuple(sorted(set(axis))) == axis for axis in knots)
    hull = tuple((axis[0], axis[-1]) for axis in knots)
    guard_hull = hull[:3] + ((F(0), F(47, 4000)),)
    guards = scope(core, connected, guard_hull)
    panels = [
        central["cover"](core, connected, panel, 1)
        for panel in product(*map(pairwise, knots))
    ]
    weakest = min(panels, key=lambda row: row["weakest"]["bracket_1e12"][0])
    return dict(closed_box=hull, knots=knots, guard_hull=guard_hull, guards=guards,
                panels=len(panels), positive_leaves=sum(p["positive_leaves"] for p in panels),
                outside_leaves=sum(p["outside_ordered_leaves"] for p in panels),
                max_depth=max(p["max_depth"] for p in panels),
                floor_numerator=weakest["weakest"]["bracket_1e12"][0], weakest_panel=weakest,
                panels_sha256=sha256(central["encode"](panels).encode()).hexdigest())

def scope(core, connected, hull):
    (yl, yu), (fl, fu), (ql, qu), (ll, lu) = hull
    assert F(67, 200) <= yl < yu <= F(89, 250)
    assert 0 <= fl < fu <= F(11, 2000)
    assert F(1, 20) <= ql < qu <= F(490001, 10**6)
    assert (ll, lu) == (0, F(47, 4000))
    a, mark = core["A"], core["S"]
    assert (a, mark, connected["TRIAL"]) == (F(167, 1250), F(5427, 20000), F(3583, 250))
    trace = (1-a-yu-fu-qu)/2
    entry = 1-fu-qu
    retained = core["H"]-yu-fu
    largest_low = max(mark, core["H"]-yl-fl+2*lu)
    assert trace > 0 and entry > 0 and fu < min(retained, mark, F(1, 20))
    assert 0 < ql / (1 - fl) <= qu / (1 - fu) < 1
    assert 0 <= 2*lu < yl and mark+largest_low < 1
    assert largest_low < 1-lu and fu+largest_low < 1
    return dict(strict_trace_lower=trace, entry_cap_margin=entry,
                shifted_capacity_lower=entry/(1-fu), retained_square_lower=retained,
                largest_low_square_upper=largest_low, z_upper=2*lu,
                crossing_references=connected["crossing_margins"](yl, yu))


ALL_Y = ".335 .337 .339 .34125 .343 .345 .347 .349 .351 .353 .355 .356"
COMPONENTS = {
    "west_tail": (".34125 .345 .349 .353 .355999", F_KNOTS,
                  ".05 .075 .10 .125 .15 .175 .20", ".0035 .0045 .006 .008 .01175"),
    "subquarter": (ALL_Y, F_KNOTS, ".20 .205 .21 .22 .23 .24 .25 .250001",
                   ".0028 .00305 .00325 .0035 .004 .005 .0075 .01175"),
    "east_strip": (".355999 .356", F_KNOTS,
                   ".250001 .26 .27 .28 .29 .30 .31 .32 .33 .34 .35 .36 .37 .38 .39 .40", L_KNOTS),
    "north_lower": (NORTH, F_KNOTS, ".250001 .26 .27 .28 .29 .30 .31 .32 .33 .34 .35 .36 .37", L_KNOTS),
    "north_west": (NORTH, F_KNOTS, ".37 .38 .39", L_KNOTS),
    "south": (SOUTH, F_KNOTS, ".35 .36 .37 .38 .39 .40", L_KNOTS),
}


def read_box(raw):
    return tuple(tuple(map(F, axis)) for axis in raw)


def replay(directory=CENTRAL):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    files = {name: (directory / name).read_bytes() for name in PINS}
    for name, contents in files.items():
        assert sha256(contents).hexdigest() == PINS[name], name
    central = run_path(str(directory / "verify.py"))
    north = run_path(str(directory / "verify_central_north.py"))
    trial, mark, scale = (central[name] for name in ("TRIAL", "MARK", "SCALE"))
    assert (trial, mark, scale) == (F(3583, 250), F(5427, 20000), 10**12)
    core, connected, rounding = central["load_sources"]()
    domain = (F(67, 200), F(89, 250), F(11, 2000), F(1, 20), F(490001, 10**6))
    bounded_core = dict(core, tile=partial(core["tile"], domain=domain),
                        floor=partial(core["floor"], domain=domain))
    components = {name: replay_grid(central, bounded_core, connected, grid)
                  for name, grid in COMPONENTS.items()}
    assert all(row["floor_numerator"] > 0 for row in components.values())
    west = json.loads(files["central-north-west-extension.exact.json"])
    south = json.loads(files["central-wide-guards.exact.json"])
    assert (F(west["trial"]), F(west["marked_square"]), west["floor_scale"]) == (trial, mark, scale)
    assert (F(south["trial"]), F(south["marked_square"]), south["floor_denominator"]) == (trial, mark, scale)
    inherited = (west, south["components"]["higher_slack"])
    boxes = [(row["closed_box"], row["floor_numerator"]) for row in components.values()]
    boxes.extend((read_box(row["closed_box"]), row["floor_numerator"]) for row in inherited)
    moderate = read_box(((".335", ".356"), ("0", ".0055"), (".20", ".40"), (".0028", ".01175")))
    further_west = read_box(((".34125", ".355999"), ("0", ".0055"), (".05", ".39"), (".0035", ".01175")))
    joins = {name: north["compose"](central, box, boxes)
             for name, box in (("moderate_slack", moderate), ("further_west", further_west))}
    return central["encode"](dict(
        trial=trial, marked_square=mark, floor_scale=scale, coordinate_order=("y", "f", "q", "L"),
        other_deficit_order="transposition", domain=domain, directed_checks=rounding,
        source_sha256={**{f"14332-central-positive/{name}": pin for name, pin in PINS.items()},
                       **central["SOURCE_PINS"]},
        components=components, joins=joins,
    ), indent=2)


if __name__ == "__main__":
    print(replay())
