"""Replay the lower-y patch adjoining the Central upper-y certificate."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
PINS = {
    "q350-extension.exact.json": "d7f569c55d515ec0de344c7ec7c467c293d3933d0094192dcc7e1e5d91efea49",
    "upper-y-slack.exact.json": "7812031f938adc8df4dd8d41fe7450b38eba42b306e0a2b8ee617583a0191a43",
    "exact.json": "bfde4625afa585e9098826a8575044beda7847fab33f3666b0561099e6b9025c",
}
COORDINATE_ORDER = ("y", "f", "q", "L")


def read_fixture(name):
    data = (HERE / name).read_bytes()
    assert sha256(data).hexdigest() == PINS[name], name
    return json.loads(data)


def read_box(axes):
    return tuple(tuple(map(F, axis)) for axis in axes)


def check_join(contains, hull, extension, panels, prior_boxes, upper_boxes, faces, upper_face):
    # Box membership is constant on endpoints and adjacent open intervals.
    representatives = []
    for axis in zip(hull, *panels, *prior_boxes, *upper_boxes, strict=True):
        knots = sorted({value for interval in axis for value in interval})
        assert (knots[0], knots[-1]) == axis[0]
        representatives.append(knots + [(a + b) / 2 for a, b in pairwise(knots)])

    counts = dict(strata_checked=0, predecessor_covered=0, patch_only=0,
                  boundary_overlap=0, joined=0)
    for point in product(*representatives):
        accepted = any(contains(box, point) for box in prior_boxes)
        from_upper = any(contains(box, point) for box in upper_boxes)
        patch = any(contains(box, point) for box in panels)
        assert patch == contains(extension, point), point
        assert (patch and from_upper) == contains(upper_face, point), point
        prior = accepted or from_upper
        assert (patch and prior) == any(contains(box, point) for box in faces), point
        assert (patch or prior) == contains(hull, point), point
        counts["strata_checked"] += 1
        counts["predecessor_covered"] += prior
        counts["patch_only"] += patch and not prior
        counts["boundary_overlap"] += patch and prior
        counts["joined"] += patch or prior
    return counts


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")

    central = run_path(str(HERE / "verify.py"))
    previous = run_path(str(HERE / "verify_below_q.py"))
    accepted = read_fixture("q350-extension.exact.json")
    upper = read_fixture("upper-y-slack.exact.json")
    east = read_fixture("exact.json")
    for fixture in (accepted, upper, east):
        assert F(fixture["trial"]) == central["TRIAL"]
        assert F(fixture["marked_square"]) == central["MARK"]
    for fixture in (accepted, upper):
        assert tuple(fixture["coordinate_order"]) == COORDINATE_ORDER
        assert fixture["scale"] == central["SCALE"]
    assert east["floor_scale"] == central["SCALE"]

    hull = read_box(upper["joined_hull"])
    assert hull == read_box(accepted["joined_hull"])
    extension = read_box(upper["residual"]["box"])
    assert tuple(upper["residual"]["open_upper_axes"]) == ("y", "q", "L")
    y, f, q, band = extension
    assert f == hull[1]
    assert (y[0], q[0], band[0]) == (hull[0][0], hull[2][0], hull[3][0])
    split_y = F(337, 1000)
    split_q = read_box(accepted["panel"]["panel"])[2][1]
    assert y[0] < split_y < y[1] and q[0] < split_q < q[1]
    panels = tuple(
        (y_band, f, q_band, band)
        for y_band, q_band in product(pairwise((y[0], split_y, y[1])),
                                     pairwise((q[0], split_q, q[1])))
    )

    intersect, contains = central["intersection"], central["contains"]
    prior_boxes = tuple(map(read_box, accepted["joined_union"]))
    upper_boxes = tuple(read_box(row["panel"]) for row in upper["panels"])
    full_y_seam = (y[1],) * 2, f, q, band
    faces = dict(
        upper_y=intersect(extension, read_box(upper["joined_rectangle"])),
        right=intersect(extension, prior_boxes[0]),
        clearance=intersect(extension, prior_boxes[1]),
        upper_y_candidate=intersect(extension, read_box(upper["extension"])),
        accepted_tiny=intersect(extension, read_box(accepted["joined_rectangle"])),
        internal_y=intersect(panels[0], panels[2])[:2] + (q, band),
        internal_q=(y, f) + intersect(panels[0], panels[1])[2:],
    )
    assert faces["upper_y"] == full_y_seam
    assert faces["right"] == (y, f, (q[1],) * 2, band)
    assert faces["clearance"] == (y, f, q, (band[1],) * 2)
    assert faces["internal_y"] == ((split_y,) * 2, f, q, band)
    assert faces["internal_q"] == (y, f, (split_q,) * 2, band)
    partition = previous["verify_cover"](contains, extension, panels, (extension,))
    geometry = check_join(
        contains, hull, extension, panels, prior_boxes, upper_boxes,
        tuple(faces[name] for name in ("upper_y", "right", "clearance")),
        faces["upper_y_candidate"],
    )

    core, connected, rounding = central["load_sources"]()
    assert core["GRID"] == accepted["root_grid"] == upper["root_grid"]
    rows = []
    for panel in panels:
        guards = central["guard_margins"](core, connected, (*panel[:3], hull[3]))
        row = central["cover"](core, connected, panel, minimum=1)
        rows.append(dict(row, strict_trace_lower=guards["strict_trace_lower"]))
    floor = min(row["weakest"]["bracket_1e12"][0] for row in rows)
    assert floor > 0
    joined_floor = min(floor, accepted["joined_floor_numerator"], upper["extension_floor_numerator"])
    assert joined_floor > 0

    eastern_box = read_box(east["closed_union"]["high_f"])
    assert eastern_box[:2] == hull[:2] and eastern_box[3] == hull[3]
    assert hull[2][1] == eastern_box[2][0] < eastern_box[2][1]
    final_box = (*hull[:2], (hull[2][0], eastern_box[2][1]), hull[3])
    final_floor = min(joined_floor, east["high_f_floor_down_1e12"])
    assert final_floor > 0
    report = dict(
        trial=central["TRIAL"], marked_square=central["MARK"], coordinate_order=COORDINATE_ORDER,
        root_grid=core["GRID"], scale=central["SCALE"], fixture_sha256=PINS,
        directed_arithmetic_checks=rounding, guard_slack_interval=hull[3], extension=extension,
        panels=rows, extension_floor_numerator=floor,
        positive_ordered_leaves=sum(row["positive_leaves"] for row in rows),
        maximum_depth=max(row["max_depth"] for row in rows), shared_faces=faces,
        geometry=dict(geometry, panel_partition=partition), joined_hull=hull,
        joined_floor_numerator=joined_floor, joined_high_f_box=final_box,
        joined_high_f_floor_numerator=final_floor,
        high_f_right_face=intersect(hull, eastern_box),
    )
    print(central["encode"](report, indent=2))


if __name__ == "__main__":
    main()
