"""Replay the guarded Central small-slack panels and their complement."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import chain, pairwise, product
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
PINS = {
    "verify_below_q.py": "cb6650bce952b42c721f268e7ea5d593259801ef67fba972b345617adf946f19",
    "below-q.exact.json": "0245ff01a626a13dbe9de45fe72cbdbede8b06f6a93a40575f7d8ed6ce2e343b",
    "lower-q.exact.json": "d9ed583a921daf93b7e3d31058b3f9cb2c3a9a2309107fedb51e73f7ddd3d41f",
}
Q_START, Q_JOIN = F(37, 100), F(187, 500)
L_START, L_END = F(1, 2000), F(9, 10000)
GAP_FAILURE_PATH = "000111110101011111"
REMAINING_SLACK_SHA256 = "3e96b22c6be9fadac0e335a4a9431e79e329797f42cb88e2c4cb70fc7e01ff3b"
LOWER_Q_SEAM_SHA256 = "7cbc50eb3fabb367b09a363b7e03cedc97110d46c7f02c9711b53110347780e6"
LOWER_Q_SEAM_Y_EXTENSION_SHA256 = "c360ed3a6e2cae1d8730c8feae565c42199f8c450798cf8aac78984a70a0d4e4"
BELOW_LOWER_Q_SEAM_SHA256 = "d68057680c198030d289255f6b9ceae7d604d1393ccc1aa3445b78141a602bea"
Q350_EXTENSION_SHA256 = "d7f569c55d515ec0de344c7ec7c467c293d3933d0094192dcc7e1e5d91efea49"


def read_box(axes):
    return tuple(tuple(map(F, axis)) for axis in axes)


def read_pinned_fixture(central, name, digest):
    data = (HERE / name).read_bytes()
    assert sha256(data).hexdigest() == digest, name
    fixture = json.loads(data)
    assert (F(fixture["trial"]), F(fixture["marked_square"]), fixture["scale"]) == (
        central["TRIAL"], central["MARK"], central["SCALE"],
    )
    assert fixture["coordinate_order"] == ["y", "f", "q", "L"]
    return fixture


def panel_summary(panel, rows, trace, encode):
    _, f, q, _ = panel
    weakest = min(rows, key=lambda row: row["weakest"]["bracket_1e12"][0])
    return dict(
        panel=panel, strict_trace_lower=trace,
        physical_deficit_cap_bounds=(1 - q[1] / (1 - f[1]), 1 - q[0] / (1 - f[0])),
        outer_tiles=len(rows),
        positive_leaves=sum(row["positive_leaves"] for row in rows),
        outside_ordered_leaves=sum(row["outside_ordered_leaves"] for row in rows),
        maximum_depth=max(row["max_depth"] for row in rows),
        minimum_down_1e12=weakest["weakest"]["bracket_1e12"][0],
        weakest_tile=weakest,
        ordered_rows_sha256=sha256(encode(rows).encode()).hexdigest(),
    )


def remaining_slack_report(prior, central, previous):
    y, f, q, tiny_slack = prior["r291"]["panel"]
    hull = prior["joined_hull"]
    old_union = prior["joined_closed_union"]
    clearance = previous["CLEARANCE"]
    lower = (y, f, q, (hull[3][0], tiny_slack[0]))
    upper = (y, f, q, (tiny_slack[1], clearance))
    y_knots = (y[0], previous["Y_SPLIT"], previous["Y_TINY_SPLIT"], y[1])
    q_knots = (q[0], F(93, 250), q[1])
    slack_knots = (lower[3][0], F(1, 8000), F(3, 8000), lower[3][1])
    bands = (*pairwise(slack_knots), upper[3])
    lower_tiles = tuple(
        (ys, f, qs, band)
        for band, ys, qs in product(bands[:-1], pairwise(y_knots), pairwise(q_knots))
    )
    tiles = (*lower_tiles, upper)
    contains = central["contains"]
    lower_partition = previous["verify_cover"](contains, lower, lower_tiles, (lower,))

    joined_union = ((y, f, (q[0], hull[2][1]), hull[3]), old_union[1])
    geometry = dict(checked=0, previously_covered=0, newly_covered=0, unresolved=0)
    strata = []
    for axis in zip(hull, *old_union, *joined_union, *tiles, strict=True):
        knots = sorted({endpoint for interval in axis for endpoint in interval})
        assert (knots[0], knots[-1]) == axis[0]
        strata.append((*knots, *((a + b) / 2 for a, b in pairwise(knots))))
    for point in product(*strata):
        _, _, q_value, slack = point
        had = any(contains(box, point) for box in old_union)
        added = any(contains(tile, point) for tile in tiles)
        joined = any(contains(box, point) for box in joined_union)
        assert (had or added) == joined, point
        assert (added and not had) == (
            q[0] <= q_value < q[1] and (slack < tiny_slack[0] or tiny_slack[1] < slack < clearance)
        ), point
        assert (not joined) == (q_value < q[0] and slack < clearance), point
        geometry["checked"] += 1
        geometry["previously_covered"] += had
        geometry["newly_covered"] += added and not had
        geometry["unresolved"] += not joined

    intersect = central["intersection"]
    tiny = prior["r291"]["panel"]
    right = prior["r292"]["panel"]
    faces = dict(
        lower_at_tiny=intersect(lower, tiny), upper_at_tiny=intersect(upper, tiny),
        lower_at_right=intersect(lower, right), upper_at_right=intersect(upper, right),
        upper_at_3519=intersect(upper, old_union[1]),
    )

    core, connected, _ = central["load_sources"]()
    guards = central["guard_margins"](core, connected, (y, f, q, hull[3]))
    trace = guards["strict_trace_lower"]
    encode = central["encode"]
    rows = [central["cover"](core, connected, tile, minimum=1) for tile in tiles]
    summaries = [
        panel_summary((y, f, q, band), [row for row in rows if row["panel"][3] == band], trace, encode)
        for band in bands
    ]
    floor = min(summary["minimum_down_1e12"] for summary in summaries)
    assert floor > 0
    return dict(
        trial=prior["trial"], marked_square=prior["marked_square"], coordinate_order=prior["coordinate_order"],
        scale=prior["floor_scale"], root_grid=prior["root_grid"], minimum_leaf_floor_numerator=1,
        panel_guards=guards, bands=summaries, positive_outer_panels=len(rows),
        ordered_leaf_counts=dict(
            positive=sum(row["positive_leaves"] for row in rows),
            outside_ordered_triangle=sum(row["outside_ordered_leaves"] for row in rows),
        ),
        ordered_rows_sha256=sha256(encode(rows).encode()).hexdigest(),
        lower_partition=lower_partition, y_knots=y_knots, q_knots=q_knots,
        shared_faces=faces, geometry=geometry, joined_hull=hull, joined_union=joined_union,
        extension_floor_numerator=floor, joined_floor_numerator=min(prior["joined_minimum_down_1e12"], floor),
    )


def lower_q_seam_report(prior, central, previous):
    encode = central["encode"]
    fixture = (HERE / "remaining-slack.exact.json").read_bytes()
    assert sha256(fixture).hexdigest() == REMAINING_SLACK_SHA256
    assert (encode(prior, indent=2) + "\n").encode() == fixture

    hull = prior["joined_hull"]
    right, clearance = prior["joined_union"]
    full_y, f, full_q, full_slack = hull
    q_seam = right[2][0]
    assert right == (full_y, f, (Q_START, full_q[1]), full_slack)
    assert clearance == (full_y, f, full_q, (previous["CLEARANCE"], full_slack[1]))

    y = previous["Y_TINY_SPLIT"], full_y[1]
    q_knots = F(46, 125), F(737, 2000), F(369, 1000)
    slack_knots = full_slack[0], F(1, 16000), F(1, 8000)
    slack = slack_knots[0], slack_knots[-1]
    left = y, f, (q_knots[0], q_knots[-1]), slack
    bridge = y, f, (q_knots[-1], q_seam), slack
    extension = y, f, (q_knots[0], q_seam), slack
    restricted_right = y, f, right[2], slack
    joined_rectangle = y, f, (q_knots[0], full_q[1]), slack

    left_tiles = tuple((y, f, q, band)
                       for q, band in product(pairwise(q_knots), pairwise(slack_knots)))
    tiles = (*left_tiles, bridge)
    intersect = central["intersection"]
    faces = dict(q_369=intersect(left, bridge), q_370=intersect(bridge, right))
    assert faces["q_369"] == (y, f, (q_knots[-1],) * 2, slack)
    assert faces["q_370"] == (y, f, (q_seam,) * 2, slack)

    check_cover = previous["verify_cover"]
    contains = central["contains"]
    joined_union = (*prior["joined_union"], extension)
    # The two prior regions overlap to the right of the seam.
    clearance_left = full_y, f, (full_q[0], q_seam), clearance[3]
    geometry = dict(
        left=check_cover(contains, left, left_tiles, (left,)),
        extension=check_cover(contains, extension, tiles, (extension,)),
        through_right=check_cover(contains, joined_rectangle, (*tiles, restricted_right), (joined_rectangle,)),
        full_union=check_cover(contains, hull, (right, clearance_left, *tiles), joined_union),
    )

    core, connected, rounding = central["load_sources"]()
    guard_boxes = dict(left=(*left[:3], full_slack), extension=(*extension[:3], full_slack))
    guards = {name: central["guard_margins"](core, connected, box) for name, box in guard_boxes.items()}
    rows = []
    for tile in tiles:
        row = central["cover"](core, connected, tile, minimum=prior["minimum_leaf_floor_numerator"])
        weakest = row["weakest"]
        components = previous["ablation"](
            central, core, connected, tile, weakest["normalized_deficits"],
        )["brackets_1e12"]
        assert components["total"] == weakest["bracket_1e12"]
        row["weakest_components_1e12"] = components
        rows.append(row)
    left_floor = min(row["weakest"]["bracket_1e12"][0] for row in rows[:-1])
    bridge_floor = rows[-1]["weakest"]["bracket_1e12"][0]
    extension_floor = min(left_floor, bridge_floor)
    joined_floor = min(prior["joined_floor_numerator"], extension_floor)

    return dict(
        trial=prior["trial"], marked_square=prior["marked_square"], coordinate_order=prior["coordinate_order"],
        scale=prior["scale"], root_grid=prior["root_grid"],
        minimum_leaf_floor_numerator=prior["minimum_leaf_floor_numerator"], directed_arithmetic_checks=rounding,
        prior_fixture_sha256=REMAINING_SLACK_SHA256, guard_boxes=guard_boxes, guard_margins=guards,
        left_q_knots=q_knots, left_L_knots=slack_knots, panels=rows,
        left_floor_numerator=left_floor, bridge_floor_numerator=bridge_floor,
        extension_floor_numerator=extension_floor, joined_floor_numerator=joined_floor,
        positive_leaves=sum(row["positive_leaves"] for row in rows),
        outside_ordered_leaves=sum(row["outside_ordered_leaves"] for row in rows),
        maximum_depth=max(row["max_depth"] for row in rows), shared_faces=faces, geometry=geometry,
        extension_box=extension, right_box=restricted_right, joined_rectangle=joined_rectangle,
        joined_hull=hull, joined_union=joined_union,
    )


def lower_q_seam_y_extension_report(central, previous):
    pins = {
        "lower-q-seam.exact.json": LOWER_Q_SEAM_SHA256,
        "remaining-slack.exact.json": REMAINING_SLACK_SHA256,
    }
    seam, prior = (read_pinned_fixture(central, name, digest) for name, digest in pins.items())
    assert seam["prior_fixture_sha256"] == REMAINING_SLACK_SHA256

    hull = read_box(prior["joined_hull"])
    right, clearance = map(read_box, prior["joined_union"])
    seam_box = read_box(seam["extension_box"])
    assert read_box(seam["joined_hull"]) == hull
    assert tuple(map(read_box, seam["joined_union"])) == (right, clearance, seam_box)
    y, f, q, band = extension = (
        (F(339, 1000), F(17, 50)), (F(27, 5000), F(11, 2000)),
        (F(46, 125), F(37, 100)), (F(0), F(1, 8000)),
    )
    y_join = (y[0], seam_box[0][1]), f, q, band
    restricted_right = y_join[0], f, right[2], band
    through_right = y_join[0], f, (q[0], right[2][1]), band
    intersect = central["intersection"]
    y_face = intersect(extension, seam_box)
    q_face = intersect(y_join, right)
    assert y_face == ((y[1],) * 2, f, q, band)
    assert q_face == (y_join[0], f, (q[1],) * 2, band)
    assert intersect(restricted_right, right) == restricted_right

    check_cover, contains = previous["verify_cover"], central["contains"]
    joined_union = right, clearance, y_join
    clearance_left = (*clearance[:2], (hull[2][0], right[2][0]), clearance[3])
    geometry = dict(
        y_join=check_cover(contains, y_join, (extension, seam_box), (y_join,)),
        through_right=check_cover(contains, through_right, (extension, seam_box, restricted_right),
                                  (through_right,)),
        full_union=check_cover(contains, hull, (right, clearance_left, seam_box, extension), joined_union),
    )
    assert band[1] < clearance[3][0]
    core, connected, rounding = central["load_sources"]()
    guards = central["guard_margins"](core, connected, (*extension[:3], hull[3]))
    minimum = 215228447
    panel = central["cover"](core, connected, extension, minimum=minimum)
    floor = panel["weakest"]["bracket_1e12"][0]
    y_floor = min(floor, seam["extension_floor_numerator"])
    joined_floor = min(y_floor, prior["joined_floor_numerator"])
    return dict(
        trial=central["TRIAL"], marked_square=central["MARK"], coordinate_order=prior["coordinate_order"],
        scale=central["SCALE"], root_grid=core["GRID"], prior_fixture_sha256=pins,
        directed_arithmetic_checks=rounding,
        guard_margins=guards, guard_slack_interval=hull[3], stopping_floor_numerator=minimum,
        panels=[panel], extension_floor_numerator=floor,
        shared_faces=dict(y_at_seam=y_face, q_at_right=q_face), closed_y_join=y_join,
        y_join_floor_numerator=y_floor, closed_through_right=through_right, joined_hull=hull,
        joined_union=joined_union, joined_floor_numerator=joined_floor, geometry=geometry,
    )


def below_lower_q_seam_report(central, previous):
    upper_name = "lower-q-seam.exact.json"
    lower_name = "lower-q-seam-y-extension.exact.json"
    prior_name = "remaining-slack.exact.json"
    pins = {
        upper_name: LOWER_Q_SEAM_SHA256,
        lower_name: LOWER_Q_SEAM_Y_EXTENSION_SHA256,
        prior_name: REMAINING_SLACK_SHA256,
    }
    upper, lower, prior = (read_pinned_fixture(central, name, digest) for name, digest in pins.items())
    assert lower["prior_fixture_sha256"] == {upper_name: pins[upper_name], prior_name: pins[prior_name]}
    assert upper["prior_fixture_sha256"] == pins[prior_name]

    hull = read_box(prior["joined_hull"])
    assert read_box(lower["joined_hull"]) == hull
    right, clearance = map(read_box, prior["joined_union"])
    seam = read_box(lower["closed_y_join"])
    assert tuple(map(read_box, lower["joined_union"])) == (right, clearance, seam)
    upper_panel = read_box(upper["extension_box"])
    (lower_row,) = lower["panels"]
    lower_panel = read_box(lower_row["panel"])
    y, f, seam_q, band = seam
    y_split = previous["Y_TINY_SPLIT"]
    assert upper_panel == ((y_split, y[1]), f, seam_q, band)
    assert lower_panel == ((y[0], y_split), f, seam_q, band)

    q = F(9, 25), seam_q[0]
    panel = y, f, q, band
    intersect = central["intersection"]
    faces = dict(upper=intersect(panel, upper_panel), lower=intersect(panel, lower_panel),
                 combined=intersect(panel, seam))
    q_face = (q[1],) * 2
    assert faces == dict(upper=(upper_panel[0], f, q_face, band),
                         lower=(lower_panel[0], f, q_face, band), combined=(y, f, q_face, band))

    restricted_right = y, f, right[2], band
    assert intersect(restricted_right, right) == restricted_right
    assert read_box(lower["closed_through_right"]) == (y, f, (q[1], right[2][1]), band)
    rectangle = y, f, (q[0], right[2][1]), band
    joined_union = right, clearance, seam, panel
    clearance_left = (*clearance[:2], (hull[2][0], right[2][0]), clearance[3])
    check_cover, contains = previous["verify_cover"], central["contains"]
    geometry = dict(
        through_right=check_cover(contains, rectangle, (panel, lower_panel, upper_panel, restricted_right),
                                  (rectangle,)),
        full_union=check_cover(contains, hull, (right, clearance_left, lower_panel, upper_panel, panel),
                               joined_union),
    )

    core, connected, rounding = central["load_sources"]()
    assert core["GRID"] == upper["root_grid"] == lower["root_grid"] == prior["root_grid"]
    guards = central["guard_margins"](core, connected, (*panel[:3], hull[3]))
    minimum = 1
    row = central["cover"](core, connected, panel, minimum=minimum)
    weakest = row["weakest"]
    components = previous["ablation"](central, core, connected, panel,
                                      weakest["normalized_deficits"])["brackets_1e12"]
    assert components["total"] == weakest["bracket_1e12"]
    floor = weakest["bracket_1e12"][0]
    tile = core["tile"](y + f + q, band[1])
    y_floor = min(upper["extension_floor_numerator"], lower["extension_floor_numerator"])
    assert y_floor == lower["y_join_floor_numerator"]
    inherited_floor = min(y_floor, prior["joined_floor_numerator"])
    assert inherited_floor == lower["joined_floor_numerator"]
    seam_floor = min(floor, y_floor)
    joined_floor = min(floor, inherited_floor)
    assert joined_floor > 0
    return dict(
        trial=central["TRIAL"], marked_square=central["MARK"], coordinate_order=lower["coordinate_order"],
        scale=central["SCALE"], root_grid=core["GRID"], prior_fixture_sha256=pins,
        directed_arithmetic_checks=rounding, guard_margins=guards, guard_slack_interval=hull[3],
        stopping_floor_numerator=minimum, panel=row, weakest_components_1e12=components,
        physical_deficit_cap_bounds=(1 - tile["bu"], 1 - tile["bl"]),
        extension_floor_numerator=floor, shared_faces=faces, seam_floor_numerator=seam_floor,
        joined_rectangle=rectangle, joined_hull=hull, joined_union=joined_union,
        joined_floor_numerator=joined_floor, geometry=geometry,
    )


def q350_extension_report(central, previous):
    prior = read_pinned_fixture(central, "below-lower-q-seam.exact.json", BELOW_LOWER_Q_SEAM_SHA256)
    hull = read_box(prior["joined_hull"])
    previous_rectangle = read_box(prior["joined_rectangle"])
    y, f, previous_q, band = previous_rectangle
    q = hull[2][0], previous_q[0]
    panel = y, f, q, band
    rectangle = y, f, (q[0], previous_q[1]), band

    right, clearance, seam, prior_panel = prior_union = tuple(map(read_box, prior["joined_union"]))
    assert read_box(prior["panel"]["panel"]) == prior_panel
    intersection = central["intersection"]
    face = intersection(panel, prior_panel)
    assert face == intersection(panel, previous_rectangle) == (y, f, (q[1],) * 2, band)
    restricted_right = y, f, right[2], band
    assert intersection(restricted_right, right) == restricted_right

    joined_union = (*prior_union, panel)
    clearance_left = (*clearance[:2], (hull[2][0], right[2][0]), clearance[3])
    check_cover, contains = previous["verify_cover"], central["contains"]
    geometry = dict(
        through_right=check_cover(contains, rectangle, (panel, prior_panel, seam, restricted_right),
                                  (rectangle,)),
        full_union=check_cover(contains, hull, (right, clearance_left, seam, prior_panel, panel),
                               joined_union),
    )

    core, connected, rounding = central["load_sources"]()
    assert core["GRID"] == prior["root_grid"]
    guards = central["guard_margins"](core, connected, (*panel[:3], hull[3]))
    minimum = 1
    row = central["cover"](core, connected, panel, minimum=minimum)
    weakest = row["weakest"]
    components = previous["ablation"](central, core, connected, panel,
                                      weakest["normalized_deficits"])["brackets_1e12"]
    assert components["total"] == weakest["bracket_1e12"]
    floor = weakest["bracket_1e12"][0]
    joined_floor = min(floor, prior["joined_floor_numerator"])
    assert joined_floor > 0
    tile = core["tile"](y + f + q, band[1])
    return dict(
        trial=central["TRIAL"], marked_square=central["MARK"], coordinate_order=prior["coordinate_order"],
        root_grid=core["GRID"], scale=central["SCALE"], directed_arithmetic_checks=rounding,
        stopping_floor_numerator=minimum, panel=row, extension_floor_numerator=floor,
        weakest_components_1e12=components, guard_margins=guards, guard_slack_interval=hull[3],
        physical_deficit_cap_bounds=(1 - tile["bu"], 1 - tile["bl"]),
        shared_face=face, joined_rectangle=rectangle, joined_floor_numerator=joined_floor,
        joined_hull=hull, joined_union=joined_union, geometry=geometry,
    )


def upper_y_slack_report(central, previous):
    prior_name = "q350-extension.exact.json"
    prior = read_pinned_fixture(central, prior_name, Q350_EXTENSION_SHA256)
    hull = read_box(prior["joined_hull"])
    prior_union = tuple(map(read_box, prior["joined_union"]))
    right, clearance = prior_union[:2]
    tiny = read_box(prior["joined_rectangle"])
    y, f, q, tiny_slack = tiny
    assert q == hull[2]
    split_q = read_box(prior["panel"]["panel"])[2][1]
    band = tiny_slack[1], clearance[3][0]
    extension = y, f, (q[0], right[2][0]), band
    panels = tuple((y, f, q_band, band) for q_band in pairwise((q[0], split_q, right[2][0])))

    contains = central["contains"]
    partition = previous["verify_cover"](contains, extension, panels, (extension,))
    intersect = central["intersection"]
    faces = dict(tiny=intersect(extension, tiny), clearance=intersect(extension, clearance),
                 right=intersect(extension, right), internal=intersect(*panels))
    assert faces == dict(tiny=(*extension[:3], (band[0],) * 2),
                         clearance=(*extension[:3], (band[1],) * 2),
                         right=(y, f, (right[2][0],) * 2, band),
                         internal=(y, f, (split_q,) * 2, band))

    rectangle = y, f, q, hull[3]
    joined_union = right, clearance, rectangle
    residual = (hull[0][0], y[0]), f, extension[2], (hull[3][0], band[1])
    strata = []
    for axis in zip(hull, *prior_union, *panels, *joined_union, strict=True):
        knots = sorted({endpoint for interval in axis for endpoint in interval})
        assert (knots[0], knots[-1]) == axis[0]
        strata.append((*knots, *((a + b) / 2 for a, b in pairwise(knots))))
    geometry = dict(strata=0, old=0, new_only=0, joined=0, residual=0,
                    in_joined_upper_y_rectangle=0, panel_partition=partition)
    for point in product(*strata):
        y_value, _, q_value, slack = point
        had = any(contains(box, point) for box in prior_union)
        added = any(contains(panel, point) for panel in panels)
        joined = any(contains(box, point) for box in joined_union)
        new_only = added and not had
        assert (had or added) == joined, point
        assert new_only == (y[0] <= y_value and q_value < extension[2][1]
                            and band[0] < slack < band[1]), point
        assert (not joined) == (y_value < y[0] and q_value < extension[2][1]
                                and slack < band[1]), point
        geometry["strata"] += 1
        geometry["old"] += had
        geometry["new_only"] += new_only
        geometry["joined"] += joined
        geometry["residual"] += not joined
        geometry["in_joined_upper_y_rectangle"] += contains(rectangle, point)
    assert geometry["old"] == prior["geometry"]["full_union"]["covered_strata"]

    core, connected, rounding = central["load_sources"]()
    assert core["GRID"] == prior["root_grid"]
    minimum = 1
    rows = []
    for panel in panels:
        guards = central["guard_margins"](core, connected, (*panel[:3], hull[3]))
        row = central["cover"](core, connected, panel, minimum=minimum)
        rows.append(dict(row, strict_trace_lower=guards["strict_trace_lower"]))
    floor = min(row["weakest"]["bracket_1e12"][0] for row in rows)
    assert floor >= minimum
    return dict(
        trial=central["TRIAL"], marked_square=central["MARK"], coordinate_order=prior["coordinate_order"],
        root_grid=core["GRID"], scale=central["SCALE"], prior_fixture_sha256={prior_name: Q350_EXTENSION_SHA256},
        directed_arithmetic_checks=rounding, guard_slack_interval=hull[3], stopping_floor_numerator=minimum,
        extension=extension, panels=rows, extension_floor_numerator=floor,
        positive_ordered_leaves=sum(row["positive_leaves"] for row in rows),
        maximum_depth=max(row["max_depth"] for row in rows), shared_faces=faces,
        joined_rectangle=rectangle, joined_hull=hull, joined_union=joined_union,
        joined_floor_numerator=min(floor, prior["joined_floor_numerator"]), geometry=geometry,
        residual=dict(box=residual, open_upper_axes=("y", "q", "L")),
    )


def main(*, remaining_slack=False, lower_q_seam=False, lower_q_seam_y_extension=False,
         below_lower_q_seam=False, extend_to_q350=False, upper_y_slack=False):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")

    for name, digest in PINS.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    previous = run_path(str(HERE / "verify_below_q.py"))
    for name, digest in previous["SOURCE_PINS"].items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    central = run_path(str(HERE / "verify.py"))
    encode = central["encode"]
    if upper_y_slack:
        print(encode(upper_y_slack_report(central, previous), indent=2))
        return
    if extend_to_q350:
        print(encode(q350_extension_report(central, previous), indent=2))
        return
    if below_lower_q_seam:
        print(encode(below_lower_q_seam_report(central, previous), indent=2))
        return
    if lower_q_seam_y_extension:
        print(encode(lower_q_seam_y_extension_report(central, previous), indent=2))
        return

    below_fixture = json.loads((HERE / "below-q.exact.json").read_bytes())
    old_fixture = json.loads((HERE / "lower-q.exact.json").read_bytes())
    lower_q = run_path(str(HERE / "verify_lower_q.py"))
    core, connected, _ = central["load_sources"]()
    for fixture in (below_fixture, old_fixture):
        assert F(fixture["trial"]) == central["TRIAL"]
        assert F(fixture["marked_square"]) == central["MARK"]
        assert fixture["floor_scale"] == central["SCALE"]

    full, clearance = map(read_box, below_fixture["closed_union"])
    old = read_box(old_fixture["closed_cell"])
    y, f, old_q, slack = old
    q_low, q_split = previous["Q_LOW"], previous["Q_SPLIT"]
    l_cutoff, l_upper = previous["CLEARANCE"], previous["UPPER"]
    assert full == (y, f, (q_split, old_q[0]), slack)
    assert clearance == (y, f, (q_low, old_q[0]), (l_cutoff, slack[1]))
    assert q_low < Q_START < Q_JOIN < q_split
    assert slack[0] < L_START < L_END < l_cutoff < l_upper < slack[1]

    tiny = y, f, (Q_START, Q_JOIN), (L_START, L_END)
    gap = y, f, (Q_JOIN, q_split), (slack[0], l_cutoff)
    intersection = central["intersection"]
    faces = dict(
        between_new_panels=intersection(tiny, gap),
        gap_with_3519_full=intersection(gap, full),
        gap_with_3519_clearance=intersection(gap, clearance),
        between_3519_and_3509=intersection(full, old),
    )
    assert faces == dict(
        between_new_panels=(y, f, (Q_JOIN, Q_JOIN), tiny[3]),
        gap_with_3519_full=(y, f, (q_split, q_split), gap[3]),
        gap_with_3519_clearance=(y, f, gap[2], (l_cutoff, l_cutoff)),
        between_3519_and_3509=(y, f, (old_q[0], old_q[0]), slack),
    )
    assert faces["between_3519_and_3509"] == read_box(below_fixture["lower_q_face"])

    gap_knots = ((y[0], previous["Y_SPLIT"], previous["Y_TINY_SPLIT"], y[1]), f, gap[2],
                 (slack[0], F(1, 8000), F(1, 4000), L_START, L_END, l_cutoff))
    gap_tiles = tuple(product(*(pairwise(axis) for axis in gap_knots)))
    verify_cover = previous["verify_cover"]
    contains = central["contains"]
    gap_geometry = verify_cover(contains, gap, gap_tiles, (gap,))

    upper_slack = y, f, (q_low, old_q[0]), (l_upper, slack[1])
    clearance_tile = y, f, (q_low, q_split), (l_cutoff, l_upper)
    below_tiles = (*previous["partition"](full, upper_slack), clearance_tile)
    old_tiles = tuple(chain.from_iterable(lower_q["panel_groups"]().values()))
    hull = y, f, (q_low, old_q[1]), slack
    closed_union = (
        (y, f, (Q_JOIN, old_q[1]), slack),
        (y, f, hull[2], (l_cutoff, slack[1])),
        (y, f, (Q_START, old_q[1]), tiny[3]),
    )
    joined_geometry = verify_cover(
        contains, hull, (tiny, *gap_tiles, *below_tiles, *old_tiles), closed_union,
    )

    cover = central["cover"]
    guard_margins = central["guard_margins"]
    tiny_trace = guard_margins(core, connected, (*tiny[:3], slack))["strict_trace_lower"]
    gap_trace = guard_margins(core, connected, (*gap[:3], slack))["strict_trace_lower"]
    assert (tiny_trace, gap_trace) == (F(2913, 40000), F(2893, 40000))
    tiny_rows = [cover(core, connected, tiny, minimum=1)]
    gap_rows = [cover(core, connected, tile, minimum=1) for tile in gap_tiles]
    tiny_result = panel_summary(tiny, tiny_rows, tiny_trace, encode)
    gap_result = panel_summary(gap, gap_rows, gap_trace, encode)

    deficits = connected["clip_ordered"](connected["path_box"](GAP_FAILURE_PATH))
    ablation = previous["ablation"]
    whole = ablation(central, core, connected, gap, deficits)["brackets_1e12"]["total"]
    refined = [ablation(central, core, connected, tile, deficits)["brackets_1e12"]["total"]
               for tile in gap_tiles]
    assert whole == [-121139, -121138] and all(lower > 0 for lower, _ in refined)

    floor = min(tiny_result["minimum_down_1e12"], gap_result["minimum_down_1e12"],
                below_fixture["minimum_down_1e12"], old_fixture["minimum_down_1e12"])
    report = dict(
        trial=central["TRIAL"], marked_square=central["MARK"],
        coordinate_order=("y", "f", "q", "L"), floor_scale=central["SCALE"],
        root_grid=core["GRID"], r291=tiny_result, r292=gap_result,
        r292_outer_knots=gap_knots, r292_partition=gap_geometry,
        shared_faces=faces, joined_closed_union=closed_union,
        joined_hull=hull, joined_geometry=joined_geometry, joined_minimum_down_1e12=floor,
        r292_unsplit_diagnostic=dict(path=GAP_FAILURE_PATH, normalized_deficits=deficits,
                                    whole=whole, refined=refined),
    )
    if remaining_slack or lower_q_seam:
        report = remaining_slack_report(report, central, previous)
    if lower_q_seam:
        report = lower_q_seam_report(report, central, previous)
    print(encode(report, indent=2))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--remaining-slack", action="store_true", help="replay the R296 complement at q >= 0.37")
    modes.add_argument("--lower-q-seam", action="store_true", help="replay the small-slack extension to q = 0.368")
    modes.add_argument("--lower-q-seam-y-extension", action="store_true",
                       help="extend the small-slack lower-q seam to y = 0.339")
    modes.add_argument("--below-lower-q-seam", action="store_true",
                       help="extend the small-slack region below q = 0.368")
    modes.add_argument("--extend-to-q350", action="store_true",
                       help="extend the small-slack region down to q = 0.350")
    modes.add_argument("--upper-y-slack", action="store_true",
                       help="close the remaining small slack in the upper-y band")
    args = parser.parse_args()
    main(remaining_slack=args.remaining_slack, lower_q_seam=args.lower_q_seam,
         lower_q_seam_y_extension=args.lower_q_seam_y_extension, below_lower_q_seam=args.below_lower_q_seam,
         extend_to_q350=args.extend_to_q350, upper_y_slack=args.upper_y_slack)
