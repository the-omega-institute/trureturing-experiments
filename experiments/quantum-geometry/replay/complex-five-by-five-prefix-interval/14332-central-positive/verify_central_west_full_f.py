"""Certify the full-f join of two low-f Central bands with the eastern seam."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
import json
from pathlib import Path
from runpy import run_path


CENTRAL = Path(__file__).resolve().parent
PINS = {
    "verify.py": "36a2a068a4dc269c09f842c2daea38b0e5b17fe5b0e8a6e03a6943e2e7f62dbf",
    "lower-y-slack.exact.json": "5c86735fa20be6a2bb157945f2b859661d00511759292d67a22794924302f5c6",
    "central-east-lower-f.exact.json": "73f9cd5ed40796eb55fb1b501e198056cd383745a18d89da6970e51ed8cc3e64",
}
KNOTS = tuple(tuple(map(F, axis.split())) for axis in (
    ".335 .336 .337 .338 .339 .3395 .339999 .34025 .3405 .34075 .341 .34125",
    "0 .0003 .001 .0015 .002 .0024 .0028 .0032 .0034 "
    + " ".join(str(F(i, 10000)) for i in range(36, 55)),
    ".48 .485 .489999",
    "0 .0005 .001 .0025 .005 .01175",
))


def read_box(raw):
    return tuple(tuple(map(F, axis)) for axis in raw)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    files = {name: (CENTRAL / name).read_bytes() for name in PINS}
    for name, contents in files.items():
        assert sha256(contents).hexdigest() == PINS[name], name
    central = run_path(str(CENTRAL / "verify.py"))
    core, connected, rounding = central["load_sources"]()
    encode, contains, intersection = (central[key] for key in ("encode", "contains", "intersection"))
    high = json.loads(files["lower-y-slack.exact.json"])
    seam = json.loads(files["central-east-lower-f.exact.json"])
    for previous in (high, seam):
        assert F(previous["trial"]) == central["TRIAL"]
        assert F(previous["marked_square"]) == central["MARK"]
        assert previous.get("scale", previous.get("floor_scale")) == central["SCALE"]

    assert all(tuple(sorted(set(axis))) == axis for axis in KNOTS)
    y, f, q, slack = ((axis[0], axis[-1]) for axis in KNOTS)
    rows = []
    for q_band in pairwise(KNOTS[2]):
        band = (y, f, q_band, slack)
        guards = central["guard_margins"](core, connected, band)
        panels = [central["cover"](core, connected, panel, 1)
                  for panel in product(pairwise(KNOTS[0]), pairwise(KNOTS[1]),
                                       (q_band,), pairwise(KNOTS[3]))]
        weakest = min(panels, key=lambda row: row["weakest"]["bracket_1e12"][0])
        floor = weakest["weakest"]["bracket_1e12"][0]
        assert floor > 0
        rows.append(dict(
            box=band, guards=guards, floor_numerator=floor, panels=len(panels),
            positive_ordered_leaves=sum(row["positive_leaves"] for row in panels),
            outside_ordered_leaves=sum(row["outside_ordered_leaves"] for row in panels),
            maximum_depth=max(row["max_depth"] for row in panels),
            panels_sha256=sha256(encode(panels).encode()).hexdigest(),
            weakest_panel=weakest,
        ))

    high_box = read_box(high["joined_high_f_box"])
    seam_box = read_box(seam["closed_corridor"])
    assert high_box[0] == y and high_box[1][0] == f[1] and high_box[3] == slack
    assert seam_box[0][0] == y[0] and y[1] <= seam_box[0][1]
    assert seam_box[1] == (f[0], high_box[1][1]) and seam_box[3] == slack
    assert high_box[2][0] <= q[0] < q[1] == seam_box[2][0]
    assert seam_box[2][1] == high_box[2][1]

    hull = (y, seam_box[1], (q[0], seam_box[2][1]), slack)
    boxes = [row["box"] for row in rows]
    affected = (*boxes, intersection(high_box, hull), intersection(seam_box, hull))
    assert all(affected)
    points = []
    for axis, *intervals in zip(hull, *affected, strict=True):
        knots = sorted({x for interval in (axis, *intervals) for x in interval})
        assert (knots[0], knots[-1]) == axis
        points.append(knots + [(a + b) / 2 for a, b in pairwise(knots)])
    strata = 0
    for point in product(*points):
        assert any(contains(box, point) for box in affected), point
        strata += 1

    new_floor = min(row["floor_numerator"] for row in rows)
    joined_floor = min(new_floor, high["joined_high_f_floor_numerator"], seam["corridor_floor_numerator"])
    assert joined_floor > 0
    print(encode(dict(
        trial=central["TRIAL"], marked_square=central["MARK"], floor_scale=central["SCALE"],
        source_sha256=dict(PINS, **central["SOURCE_PINS"]), coordinate_order=("y", "f", "q", "L"),
        knots=KNOTS, bands=rows, new_floor_numerator=new_floor,
        joined_box=hull, joined_floor_numerator=joined_floor, joined_strata=strata,
        directed_arithmetic_checks=rounding, other_order="transposition",
    ), indent=2))


if __name__ == "__main__":
    main()
