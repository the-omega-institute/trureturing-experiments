"""Replay the closed Central north and west panels and the East seam join."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
import json
from pathlib import Path
from runpy import run_path


CENTRAL = Path(__file__).resolve().parent
PINS = {
    "verify.py": "36a2a068a4dc269c09f842c2daea38b0e5b17fe5b0e8a6e03a6943e2e7f62dbf",
    "central-east-lower-f.exact.json": "73f9cd5ed40796eb55fb1b501e198056cd383745a18d89da6970e51ed8cc3e64",
    "central-west-full-f.exact.json": "45d5da2669a9838b0981ea223e6a14da30e8832f9e567f9073f40eef584a464b",
}
F_KNOTS = tuple(map(F, "0 .0003 .001 .0015 .002 .0024 .0028 .0032 .0034".split())) + tuple(
    F(i, 10000) for i in range(36, 56)
)
SLACK_KNOTS = tuple(map(F, "0 .0005 .001 .0025 .005 .01175".split()))
Q_HIGH = tuple(map(F, ".48 .485 .489999".split()))
Q_WEST = tuple(map(F, ".44 .445 .45 .455 .46 .465 .47 .475 .48".split()))
Y_HIGH = tuple(map(F, ".345 .346 .347 .348 .349 .350 .351 .352 .353 .354 .355 .355999".split()))


def fifths(low, high):
    return tuple(low + (high - low) * i / 5 for i in range(6))


SCHEDULES = (
    ("lower_connector", fifths(F(273, 800), F(137, 400)), Q_HIGH, True),
    ("upper_connector", fifths(F(137, 400), F(69, 200)), Q_HIGH, True),
    ("west", tuple(map(F, ".34125 .342 .343 .344 .345".split())), Q_WEST, False),
    ("north", Y_HIGH, Q_HIGH, False),
    ("northwest", Y_HIGH, Q_WEST, False),
)


def leaf_floor(panel):
    return panel["weakest"]["bracket_1e12"][0]


def replay_grid(central, core, connected, y_knots, q_knots, combine_y):
    grid = (y_knots, F_KNOTS, q_knots, SLACK_KNOTS)
    assert all(tuple(sorted(set(axis))) == axis for axis in grid)
    box = tuple((axis[0], axis[-1]) for axis in grid)
    guards = central["guard_margins"](core, connected, box)
    y_bands = tuple(pairwise(y_knots))
    groups = (y_bands,) if combine_y else tuple((band,) for band in y_bands)
    records = []
    for group in groups:
        panels = [central["cover"](core, connected, panel, 1)
                  for panel in product(group, *map(pairwise, grid[1:]))]
        weakest = min(panels, key=leaf_floor)
        assert leaf_floor(weakest) > 0
        records.append(dict(y=(group[0][0], group[-1][1]), panels=len(panels),
                            positive_leaves=sum(panel["positive_leaves"] for panel in panels),
                            outside_leaves=sum(panel["outside_ordered_leaves"] for panel in panels),
                            maximum_depth=max(panel["max_depth"] for panel in panels),
                            floor_numerator=leaf_floor(weakest), weakest_panel=weakest,
                            panels_sha256=sha256(central["encode"](panels).encode()).hexdigest()))
    return dict(closed_box=box, guards=guards, groups=records,
                floor_numerator=min(record["floor_numerator"] for record in records))


def read_box(raw):
    return tuple(tuple(map(F, axis)) for axis in raw)


def compose(central, hull, sources):
    knots = []
    for (lo, hi), *sides in zip(hull, *(box for box, _ in sources), strict=True):
        cuts = sorted({lo, hi} | {x for edge in sides for x in edge if lo <= x <= hi})
        knots.append(cuts + [(a + b) / 2 for a, b in pairwise(cuts)])
    floors = []
    for point in product(*knots):
        covering = [floor for box, floor in sources if central["contains"](box, point)]
        assert covering, point
        floors.append(max(covering))
    return dict(closed_box=hull, coordinate_strata=len(floors), floor_numerator=min(floors))


def replay():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    files = {name: (CENTRAL / name).read_bytes() for name in PINS}
    for name, data in files.items():
        assert sha256(data).hexdigest() == PINS[name], name
    central = run_path(str(CENTRAL / "verify.py"))
    core, connected, rounding = central["load_sources"]()
    trial, mark, scale = (central[name] for name in ("TRIAL", "MARK", "SCALE"))
    seam = json.loads(files["central-east-lower-f.exact.json"])
    south = json.loads(files["central-west-full-f.exact.json"])
    for receipt in (seam, south):
        assert (F(receipt["trial"]), F(receipt["marked_square"]), receipt["floor_scale"]) == (trial, mark, scale)
    patches = {name: replay_grid(central, core, connected, y, q, combine_y)
               for name, y, q, combine_y in SCHEDULES}
    records = [record for patch in patches.values() for record in patch["groups"]]
    assert len(records) == 28 and sum(record["panels"] for record in records) == 22680
    assert sum(record["positive_leaves"] for record in records) == 292619
    seam_source = (read_box(seam["closed_corridor"]), seam["corridor_floor_numerator"])
    source_floors = [(patch["closed_box"], patch["floor_numerator"]) for patch in patches.values()]
    north = read_box(((".34125", ".355999"), ("0", ".0055"), (".44", ".490001"), ("0", ".01175")))
    north_join = compose(central, north, [*source_floors, seam_source])
    assert north_join["floor_numerator"] == 342
    south_box = read_box(south["joined_box"])
    high_q = ((south_box[0][0], north[0][1]), *south_box[1:])
    south_join = compose(central, high_q, [*source_floors, seam_source,
                                         (south_box, south["joined_floor_numerator"])])
    assert south_join["floor_numerator"] == 2456
    return central["encode"](dict(
        trial=trial, marked_square=mark, floor_scale=scale, coordinate_order=("y", "f", "q", "L"),
        other_deficit_order="transposition", directed_checks=rounding,
        source_sha256={**{f"14332-central-positive/{name}": digest for name, digest in PINS.items()},
                       **central["SOURCE_PINS"]},
        patches=patches, north_join=north_join, high_q_join=south_join,
    ), indent=2)


if __name__ == "__main__":
    print(replay())
