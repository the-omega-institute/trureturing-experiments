"""Certify the missing lower-f box on the Central-to-East q seam."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
import json
from pathlib import Path
from runpy import run_path

CENTRAL = Path(__file__).resolve().parent
SOURCE = CENTRAL.parent
PINS = {
    "14332-central-positive/verify.py": "36a2a068a4dc269c09f842c2daea38b0e5b17fe5b0e8a6e03a6943e2e7f62dbf",
    "14332-central-positive/exact.json": "bfde4625afa585e9098826a8575044beda7847fab33f3666b0561099e6b9025c",
    "14332-central-east-strip/exact.json": "9233f66ac656ebb0b17be065e4e50e71d6079514809c546b0faa06a6653dc965",
    "14332-connected-core/exact.json": "3b0a8b8856856f30918271842e27ecb7a9fc946d807bed6c6e35c012c9d47ed6",
}
KNOTS = tuple(tuple(map(F, axis.split())) for axis in (
    ".335 .336 .337 .338 .339 .3395 .339999",
    "0 .0003 .001 .0015 .002 .0024 .0028 .0032 .0034 "
    + " ".join(str(F(i, 10000)) for i in range(36, 55)),
    ".489999 .490001",
    "0 .0005 .001 .0025 .005 .01175",
))


def read_box(data):
    return tuple(tuple(map(F, axis)) for axis in data)


def check_geometry(central, corridor, prior, patch):
    axes = []
    for axis, *boxes in zip(corridor, *prior, patch, strict=True):
        endpoints = sorted({x for interval in (axis, *boxes) for x in interval
                            if axis[0] <= x <= axis[1]})
        axes.append([(x, False) for x in endpoints]
                    + [((a + b) / 2, True) for a, b in pairwise(endpoints)])
    strata = covered_before = residual_interior = 0
    (y0, y1), (f0, f1), _, _ = patch
    narrow_f = prior[-1][1]
    for stratum in product(*axes):
        point, interior = zip(*stratum, strict=True)
        y, f, _, _ = point
        old = any(central["contains"](box, point) for box in prior)
        new = central["contains"](patch, point)
        assert old or new, point
        assert (not old) == (y0 <= y < y1 and f0 <= f < f1
                             and not narrow_f[0] <= f <= narrow_f[1]), point
        strata += 1
        covered_before += old
        residual_interior += not old and all(interior)
    assert residual_interior == 2
    return dict(strata_checked=strata, covered_before=covered_before,
                newly_covered=strata - covered_before, uncovered_after=0,
                coarse_residual_interiors_before=residual_interior,
                coarse_residual_interiors_after=0)


def main():
    assert __debug__
    files = {name: (SOURCE / name).read_bytes() for name in PINS}
    for name, data in files.items():
        assert sha256(data).hexdigest() == PINS[name], name
    central = run_path(str(CENTRAL / "verify.py"))
    fixtures = {name: json.loads(data) for name, data in files.items() if name.endswith(".json")}
    for fixture in fixtures.values():
        assert F(fixture["trial"]) == central["TRIAL"]
        assert F(fixture["marked_square"]) == central["MARK"]
        assert fixture.get("scale", fixture.get("floor_scale")) == central["SCALE"]
    original = fixtures["14332-central-positive/exact.json"]
    east = fixtures["14332-central-east-strip/exact.json"]["strip"]
    connected_fixture = fixtures["14332-connected-core/exact.json"]
    high = read_box(original["closed_union"]["high_f"])
    broad = read_box(original["closed_union"]["broad"])
    east_box = read_box(east["closed_box"])
    narrow = read_box(connected_fixture["closed_projection_union"][0]) + (
        tuple(map(F, connected_fixture["L_closed"])),)
    assert all(tuple(sorted(set(axis))) == axis for axis in KNOTS)
    patch = tuple((axis[0], axis[-1]) for axis in KNOTS)
    y, f, q, slack = patch
    assert high[0][0] == y[0] and high[1][0] == f[1]
    assert broad[0][0] == y[1] and broad[0][1] == high[0][1] == east_box[0][0]
    assert broad[1:] == east_box[1:] == ((f[0], high[1][1]), q, slack)
    assert high[3] == slack and high[2][0] <= q[0] < q[1] == high[2][1]

    corridor = ((y[0], east_box[0][1]), (f[0], high[1][1]), q, slack)
    prior = (high, broad, east_box, narrow)
    geometry = check_geometry(central, corridor, prior, patch)
    intersection = central["intersection"]
    faces = dict(high_f=intersection(patch, high), central_broad=intersection(patch, broad),
                 east=intersection(broad, east_box))
    assert faces["high_f"] == (y, (f[1], f[1]), q, slack)
    assert faces["central_broad"] == ((y[1], y[1]), f, q, slack)
    assert faces["east"] == ((broad[0][1], broad[0][1]), *broad[1:])

    core, connected, rounding = central["load_sources"]()
    guards = central["guard_margins"](core, connected, patch)
    panels = [central["cover"](core, connected, panel, 1)
              for panel in product(*map(pairwise, KNOTS))]
    weakest = min(panels, key=lambda row: row["weakest"]["bracket_1e12"][0])
    floor = weakest["weakest"]["bracket_1e12"][0]
    assert floor == 15718 and len(panels) == 810
    joined_floor = min(floor, original["high_f_floor_down_1e12"],
                       original["components"]["broad"]["floor_down_1e12"],
                       east["minimum_floor_down_1e12"],
                       connected_fixture["narrow_f_floor_down_1e12"])
    assert joined_floor == floor
    report = dict(
        trial=central["TRIAL"], marked_square=central["MARK"], floor_scale=central["SCALE"],
        coordinate_order=("y", "f", "q", "L"), root_grid=10**14,
        inputs=dict(PINS, **central["SOURCE_PINS"]), closed_band=patch, knots=KNOTS,
        normalized_deficit_domain="Complete ordered triangle with transposition supplying the second order.",
        guard_margins=guards, directed_arithmetic_checks=rounding,
        panels=len(panels), stopping_floor_numerator=1, directed_floor_numerator=floor,
        positive_ordered_leaves=sum(row["positive_leaves"] for row in panels),
        outside_ordered_leaves=sum(row["outside_ordered_leaves"] for row in panels),
        maximum_depth=max(row["max_depth"] for row in panels), weakest_panel=weakest,
        panels_sha256=sha256(central["encode"](panels).encode()).hexdigest(),
        closed_corridor=corridor, corridor_floor_numerator=joined_floor,
        prior_corridor_boxes=dict(high_f=high, central_broad=broad, east=east_box, narrow_f=narrow),
        shared_faces=faces, geometry=geometry,
    )
    print(central["encode"](report, indent=2))


if __name__ == "__main__":
    main()
