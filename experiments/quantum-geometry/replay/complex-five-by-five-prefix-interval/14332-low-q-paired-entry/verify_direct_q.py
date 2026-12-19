"""Check closed four-panel low-q coverage with the accepted #3552 sources."""

from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha256
from io import StringIO
from itertools import product
import json
from pathlib import Path
from runpy import run_path

PINS = {
    "verify_larger_slack.py": "95b670bfcd695eaccd66a9979bf70fe4a15cc821f13305063e9f60e7a05d6a51",
    "exact-larger-slack.json": "7c0741538547360a17e4679a0e4cb307c84da0a03847160009e12b634d3b39eb",
}


def main(source):
    for filename, expected in PINS.items():
        assert sha256((source / filename).read_bytes()).hexdigest() == expected
    band = run_path(str(source / "verify_larger_slack.py"))
    transcript = StringIO()
    with redirect_stdout(transcript):
        band["main"](source)
    assert transcript.getvalue().encode() == (source / "exact-larger-slack.json").read_bytes()

    base = run_path(str(source / "verify.py"))
    rectangle = run_path(str(source / "verify_rectangle.py"))
    core, connected, _ = run_path(str(source.parent / base["CENTRAL"]))["load_sources"]()
    accepted = json.loads(transcript.getvalue())
    rectangle_fixture = json.loads((source / "exact-rectangle.json").read_bytes())
    y, low_f, old_q, slack = rectangle["rational_box"](accepted["joined_box"])
    assert y == base["Y"] and old_q == (base["LOW_Q"][0], base["HIGH_Q"][1])
    panel_width = base["HIGH_Q"][1] - base["HIGH_Q"][0]
    assert panel_width == F(1, 512)
    q = (old_q[0], old_q[1] + panel_width)
    assert q[0] < old_q[1] < q[1]
    f_parts = (low_f, (low_f[1], base["DOMAIN"][2]))
    slack_parts = (base["SLACK"], band["SLACK"])
    assert slack_parts[0][1] == slack_parts[1][0]
    assert slack == (slack_parts[0][0], slack_parts[1][1])
    crossing = connected["crossing_margins"](*y)
    assert len(crossing) == 4 and 2 * base["MARK"] < 1
    assert (core["S"], core["SCALE"], connected["TRIAL"]) == (
        base["MARK"], base["SCALE"], base["TRIAL"])

    high_tree, = {tuple(row[0] for row in panel["leaves"])
                  for panel in rectangle_fixture["new_panels"]}
    band_tree = tuple(row["path"] for row in accepted["leaves"])
    paths = (base["FIXED_PATHS"], band_tree, high_tree, high_tree)
    panels = []
    for index, ((f_index, f), L) in enumerate(product(enumerate(f_parts), slack_parts)):
        box = (y, f, q, L)
        if L[0] == 0:
            tail = (band["TAIL"], rectangle["TAIL"])[f_index]
            guards, bounds = base["latitude"](core, box, tail)
            credit = base["paired_credit"](core, box, guards["retained_square_lower"])["added_old_floor"]
        else:
            guards = band["band_guards"](base, core, box)
            bounds = dict(ratio=guards["ratio"], scalar_part_upper=guards["marked_scalar_upper"])
            credit = band["paired_guards"](core, box, guards)["signed_floor_credit"]
        check = base["leaf_checker"](core, connected, box, bounds, credit)
        rows = [check(path) for path in paths[index]]
        cover, _ = base["summarize"](connected, rows, base["PAIRED"])
        assert cover["positive"] == len(rows) and cover["outer"] == cover["unresolved"] == 0
        panels.append(dict(box=box, bounds=bounds, credit=credit, paths=paths[index],
                           floor=cover["weakest"][0], path=cover["weakest"][1],
                           bracket=cover["weakest_bracket"], depth=cover["depth"],
                           area=cover["closed_ordered_area"], digest=cover["tree_sha256"]))

    # Both incident estimates use bounds proved on their closed panels.
    faces = []
    for axis, first, second in ((1, 0, 2), (1, 1, 3), (3, 0, 1), (3, 2, 3)):
        incident = (panels[first], panels[second])
        face = tuple((max(a, c), min(b, d)) for (a, b), (c, d) in
                     zip(incident[0]["box"], incident[1]["box"], strict=True))
        assert face[axis] == (incident[0]["box"][axis][1],) * 2
        assert all(lo < hi for dim, (lo, hi) in enumerate(face) if dim != axis)
        assert face[2] == q
        covers = [band["evaluate_face"](base, core, connected, face, panel["paths"],
                                        panel["bounds"], panel["credit"]) for panel in incident]
        faces.append(dict(box=face, floors=[cover["weakest"][0] for cover in covers]))

    floors = [panel["floor"] for panel in panels]
    assert floors == [27004257, 12151201, 174046592, 75613654]
    leaf_counts = [len(panel["paths"]) for panel in panels]
    assert leaf_counts == [15, 17, 5, 5]
    assert all(panel["area"] == F(1, 2) for panel in panels)
    print(base["encode"](dict(
        closed_box=(y, (f_parts[0][0], f_parts[1][1]), q, slack),
        floor_numerator_1e12=min(floors), positive_leaves=sum(leaf_counts),
        trial=base["TRIAL"], marked_square=base["MARK"],
        panels=panels, internal_closed_faces=faces, global_trial_status="open")))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    main(Path(__file__).resolve().parent)
