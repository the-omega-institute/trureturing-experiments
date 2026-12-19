"""Replay the western extension of the northern Central certificate."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
import json
from pathlib import Path
from runpy import run_path


CENTRAL = Path(__file__).resolve().parent
PINS = {
    "verify.py": "36a2a068a4dc269c09f842c2daea38b0e5b17fe5b0e8a6e03a6943e2e7f62dbf",
    "central-north.exact.json": "218d26ad79c9833408e6b615fb96b5d5962c02b631533cbba856708a5a9b64e2",
}
AXES = (
    ".34125 .343 .345 .347 .349 .351 .353 .355 .355999",
    "0 .0003 .001 .0015 .0024 .0034 .004 .0046 .005 .0054 .0055",
    ".39 .40 .41 .42 .43 .44",
    ".0028 .0035 .005 .0075 .01175",
)


def replay():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    sources = {name: (CENTRAL / name).read_bytes() for name in PINS}
    for name, data in sources.items():
        assert sha256(data).hexdigest() == PINS[name], name
    central = run_path(str(CENTRAL / "verify.py"))
    trial, mark, scale = (central[name] for name in ("TRIAL", "MARK", "SCALE"))
    north = json.loads(sources["central-north.exact.json"])
    assert (F(north["trial"]), F(north["marked_square"]), north["floor_scale"]) == (
        trial, mark, scale
    )
    core, connected, rounding = central["load_sources"]()
    grid = tuple(tuple(map(F, values.split())) for values in AXES)
    assert all(tuple(sorted(set(axis))) == axis for axis in grid)
    west = tuple((axis[0], axis[-1]) for axis in grid)
    guard_box = (*west[:3], (F(0), west[3][1]))
    guards = central["guard_margins"](core, connected, guard_box)
    panels = [central["cover"](core, connected, panel, 1)
              for panel in product(*map(pairwise, grid))]
    weakest = min(panels, key=lambda panel: panel["weakest"]["bracket_1e12"][0])
    floor = weakest["weakest"]["bracket_1e12"][0]
    assert floor > 0

    north_record = north["north_join"]
    east = tuple(tuple(map(F, interval)) for interval in north_record["closed_box"])
    assert west[:2] == east[:2]
    assert west[2][1] == east[2][0]
    assert east[3][0] <= west[3][0] <= west[3][1] <= east[3][1]
    join = (*west[:2], (west[2][0], east[2][1]), west[3])
    return central["encode"](dict(
        trial=trial, marked_square=mark, floor_scale=scale,
        coordinate_order=("y", "f", "q", "L"), other_deficit_order="transposition",
        source_sha256={**{f"14332-central-positive/{name}": digest for name, digest in PINS.items()},
                       **central["SOURCE_PINS"]},
        directed_checks=rounding, closed_box=west, grid=grid, guard_box=guard_box, guards=guards,
        panels=len(panels), positive_leaves=sum(panel["positive_leaves"] for panel in panels),
        outside_ordered_leaves=sum(panel["outside_ordered_leaves"] for panel in panels),
        floor_numerator=floor, weakest_panel=weakest,
        panels_sha256=sha256(central["encode"](panels).encode()).hexdigest(),
        north_join=dict(closed_box=join, floor_numerator=min(floor, north_record["floor_numerator"])),
    ), indent=2)


if __name__ == "__main__":
    print(replay())
