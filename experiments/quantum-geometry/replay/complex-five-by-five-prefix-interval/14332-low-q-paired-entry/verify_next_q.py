"""Replay exact #3572 and certify the next closed q band with its four trees."""

from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha256
from io import StringIO
from itertools import product
import json
from pathlib import Path
from runpy import run_path


HEAD = "a1138e610d74425c218ad7a702321aa284648dcd"
PRIOR_DRIVER_SHA256 = "22d26f9027d38d059820144a8979b1bef40f9f332b444fd6e91dd508c567ac9d"
PRIOR_FIXTURE_SHA256 = "bfe277152360000e5b87fab77fdf86aa0610b5f04590aaa5a333872cd22204ce"


def panel_intersection(first_box, second_box, axis, edge):
    overlap = tuple((max(a, c), min(b, d)) for (a, b), (c, d) in
                    zip(first_box, second_box, strict=True))
    assert overlap[axis] == (edge, edge)
    assert all(lo < hi for dim, (lo, hi) in enumerate(overlap) if dim != axis)
    return overlap


def main(source):
    prior_bytes = (source / "exact-direct-q.json").read_bytes()
    assert sha256(prior_bytes).hexdigest() == PRIOR_FIXTURE_SHA256
    prior_driver = source / "verify_direct_q.py"
    assert sha256(prior_driver.read_bytes()).hexdigest() == PRIOR_DRIVER_SHA256
    original = run_path(str(prior_driver))
    out = StringIO()
    with redirect_stdout(out):
        original["main"](source)
    assert out.getvalue().encode() == prior_bytes
    prior = json.loads(prior_bytes)

    base = run_path(str(source / "verify.py"))
    band = run_path(str(source / "verify_larger_slack.py"))
    rectangle = run_path(str(source / "verify_rectangle.py"))
    core, connected, _ = run_path(str(source.parent / base["CENTRAL"]))["load_sources"]()
    rational_box = rectangle["rational_box"]
    y, f, old_q, slack = rational_box(prior["closed_box"])
    assert (y, f, old_q, slack) == (
        (F(2827, 8000), F(283, 800)), (F(0), F(11, 2000)),
        (F(1, 4), F(131, 512)), (F(0), F(1, 8000)),
    )
    q = old_q[1], F(33, 128)
    assert q[1] - q[0] == F(1, 512)
    f_edge, slack_edge = F(29, 8000), F(1, 16000)
    f_parts = ((f[0], f_edge), (f_edge, f[1]))
    slack_parts = ((slack[0], slack_edge), (slack_edge, slack[1]))
    assert slack_parts == (base["SLACK"], band["SLACK"])
    crossing = connected["crossing_margins"](*y)
    assert len(crossing) == 4 and 2 * base["MARK"] < 1
    assert (core["S"], core["SCALE"], connected["TRIAL"]) == (
        base["MARK"], base["SCALE"], base["TRIAL"])
    assert (F(prior["marked_square"]), F(prior["trial"])) == (base["MARK"], base["TRIAL"])
    assert (base["MARK"], base["TRIAL"], base["SCALE"]) == (F(5427, 20000), F(3583, 250), 10**12)

    def face_floor(face, panel):
        cover = band["evaluate_face"](base, core, connected, face, panel["paths"],
                                     panel["bounds"], panel["credit"])
        return cover["weakest"][0]

    panels, q_faces = [], []
    for index, ((f_part, slack_part), old_panel) in enumerate(
            zip(product(f_parts, slack_parts), prior["panels"], strict=True)):
        old_box = rational_box(old_panel["box"])
        assert old_box == (y, f_part, old_q, slack_part)
        box = (y, f_part, q, slack_part)
        if slack_part[0] == 0:
            tail = (band["TAIL"], rectangle["TAIL"])[index // 2]
            guards, bounds = base["latitude"](core, box, tail)
            paired = base["paired_credit"](core, box, guards["retained_square_lower"])
            credit = paired["added_old_floor"]
        else:
            guards = band["band_guards"](base, core, box)
            bounds = dict(ratio=guards["ratio"], scalar_part_upper=guards["marked_scalar_upper"])
            credit = band["paired_guards"](core, box, guards)["signed_floor_credit"]
        paths = old_panel["paths"]
        check = base["leaf_checker"](core, connected, box, bounds, credit)
        rows = [check(path) for path in paths]
        cover, _ = base["summarize"](connected, rows, base["PAIRED"])
        assert cover["unresolved"] == cover["outer"] == 0
        assert cover["positive"] == len(paths) and cover["closed_ordered_area"] == F(1, 2)
        assert cover["weakest"][0] > 0
        panel = dict(
            box=box, bounds=bounds, credit=credit, paths=paths, cover=cover,
            leaf_brackets_1e12=[(row[0], row[base["PAIRED"]]) for row in rows],
        )
        panels.append(panel)

        old_bounds = {name: F(old_panel["bounds"][name])
                      for name in ("ratio", "scalar_part_upper")}
        old_side = dict(paths=paths, bounds=old_bounds, credit=F(old_panel["credit"]))
        face = panel_intersection(old_box, box, 2, q[0])
        q_faces.append(dict(box=face, floors=[face_floor(face, side) for side in (old_side, panel)]))

    internal_faces = []
    for axis, edge, first, second in (
        (1, f_edge, 0, 2), (1, f_edge, 1, 3),
        (3, slack_edge, 0, 1), (3, slack_edge, 2, 3),
    ):
        left, right = panels[first], panels[second]
        face = panel_intersection(left["box"], right["box"], axis, edge)
        assert face[2] == q
        internal_faces.append(dict(box=face, floors=[face_floor(face, side) for side in (left, right)]))

    band_floor = min(panel["cover"]["weakest"][0] for panel in panels)
    band_leaves = sum(panel["cover"]["positive"] for panel in panels)
    old_floor = prior["floor_numerator_1e12"]
    print(base["encode"](dict(
        source_head=HEAD, source_fixture_sha256=PRIOR_FIXTURE_SHA256,
        trial=base["TRIAL"], marked_square=base["MARK"], floor_denominator=base["SCALE"],
        closed_band=dict(box=(y, f, q, slack), floor_numerator=band_floor, positive_leaves=band_leaves),
        closed_union=dict(box=(y, f, (old_q[0], q[1]), slack),
                          floor_numerator=min(old_floor, band_floor),
                          positive_leaves=prior["positive_leaves"] + band_leaves),
        panels=panels, internal_closed_faces=internal_faces, shared_q_faces=q_faces,
        other_order="transposition", global_trial_status="open",
    )))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    main(Path(__file__).resolve().parent)
