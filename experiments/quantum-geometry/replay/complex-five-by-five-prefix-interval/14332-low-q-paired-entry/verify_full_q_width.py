"""Replay the closed q range through the upper endpoint of the guarded domain."""

from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha256
from io import StringIO
from itertools import pairwise, product
import json
from pathlib import Path
from runpy import run_path


PRIOR_PINS = {
    "verify_next_q.py": "26f7e0ac1396d82f1243ff99f47dc4ae13029c1c0de84b6dd0561ee8e61cd176",
    "exact-next-q.json": "298e4e0a52824cfbaeccbc20a80b245741be332e7c4e5c7f6d7c4fd05dca81e4",
}
MAX_DEPTH = 10


def evaluate_panel(evaluate, summarize, paths, column, minimum):
    def walk(path):
        row = evaluate(path)
        bracket = row[column]
        if bracket is None or bracket[0] >= minimum or len(path) == MAX_DEPTH:
            return [row]
        return walk(path + "0") + walk(path + "1")

    rows = [row for path in paths for row in walk(path)]
    cover, _ = summarize(rows)
    assert cover["unresolved"] == 0 and cover["weakest"][0] >= minimum
    return cover, [row[0] for row in rows]


def replay(source):
    for name, digest in PRIOR_PINS.items():
        assert sha256((source / name).read_bytes()).hexdigest() == digest, name
    with redirect_stdout(StringIO()) as output:
        run_path(str(source / "verify_next_q.py"))["main"](source)
    prior_bytes = (source / "exact-next-q.json").read_bytes()
    assert output.getvalue().encode() == prior_bytes
    prior = json.loads(prior_bytes)
    base = run_path(str(source / "verify.py"))
    band = run_path(str(source / "verify_larger_slack.py"))
    rectangle = run_path(str(source / "verify_rectangle.py"))
    core, connected, _ = run_path(str(source.parent / base["CENTRAL"]))["load_sources"]()
    rational_box = rectangle["rational_box"]
    y, f, prior_q, slack = rational_box(prior["closed_union"]["box"])
    _, _, _, q_min, q_max = base["DOMAIN"]
    knots = (prior_q[1], F(133, 512), F("0.30"), F("0.34"), F("0.38"),
             F("0.42"), F("0.46"), q_max)
    assert prior_q == (q_min, F(33, 128)) and all(lo < hi for lo, hi in pairwise(knots))
    assert q_max == F(490001, 1000000)
    f_edge, slack_edge = F(29, 8000), F(1, 16000)
    parts = tuple(product(((f[0], f_edge), (f_edge, f[1])),
                          ((slack[0], slack_edge), (slack_edge, slack[1]))))
    assert tuple((rational_box(p["box"])[1], rational_box(p["box"])[3])
                 for p in prior["panels"]) == parts
    assert prior["other_order"] == "transposition"
    assert (F(prior["trial"]), F(prior["marked_square"]), prior["floor_denominator"]) == (
        base["TRIAL"], base["MARK"], base["SCALE"])
    minimum = prior["closed_union"]["floor_numerator"]
    assert minimum > 0

    def face_floor(face, panel):
        box, bounds, credit, paths = panel
        assert all(lo <= a <= b <= hi for (lo, hi), (a, b) in zip(box, face, strict=True))
        cover = band["evaluate_face"](base, core, connected, face, paths, bounds, credit)
        assert cover["unresolved"] == 0 and cover["weakest"][0] > 0
        return cover["weakest"][0]

    def seam(left, right, axis):
        edge = left[0][axis][1]
        assert edge == right[0][axis][0]
        face = tuple((max(a, c), min(b, d)) for (a, b), (c, d) in
                     zip(left[0], right[0], strict=True))
        assert face[axis] == (edge, edge)
        assert all(lo < hi for i, (lo, hi) in enumerate(face) if i != axis)
        return dict(box=face, floors=[face_floor(face, side) for side in (left, right)])

    def summarize(rows):
        return base["summarize"](connected, rows, base["PAIRED"])

    previous = [
        (rational_box(p["box"]), {key: F(p["bounds"][key]) for key in ("ratio", "scalar_part_upper")},
         F(p["credit"]), p["paths"])
        for p in prior["panels"]
    ]
    initial_paths = [p[3] for p in previous]
    tails = (band["TAIL"], rectangle["TAIL"])
    bands = []
    for q in pairwise(knots):
        panels, covers = [], []
        for index, (f_part, slack_part) in enumerate(parts):
            box = (y, f_part, q, slack_part)
            if slack_part[0] == 0:
                guards, bounds = base["latitude"](core, box, tails[index // 2])
                credit = base["paired_credit"](core, box, guards["retained_square_lower"])["added_old_floor"]
            else:
                guards = band["band_guards"](base, core, box)
                bounds = dict(ratio=guards["ratio"], scalar_part_upper=guards["marked_scalar_upper"])
                credit = band["paired_guards"](core, box, guards)["signed_floor_credit"]
            evaluate = base["leaf_checker"](core, connected, box, bounds, credit)
            cover, paths = evaluate_panel(evaluate, summarize, initial_paths[index], base["PAIRED"], minimum)
            covers.append(cover)
            panels.append((box, bounds, credit, paths))
        bands.append(dict(
            q=q, panels=[dict(box=panel[0], **cover) for panel, cover in zip(panels, covers, strict=True)],
            floor_numerator=min(cover["weakest"][0] for cover in covers),
            positive_leaves=sum(cover["positive"] for cover in covers),
            incoming_q_faces=[seam(left, right, 2) for left, right in zip(previous, panels, strict=True)],
            internal_faces=[seam(panels[i], panels[j], axis)
                            for axis, i, j in ((1, 0, 2), (1, 1, 3), (3, 0, 1), (3, 2, 3))],
        ))
        previous = panels

    outer_faces = []
    for panel in previous:
        _, f_part, _, slack_part = panel[0]
        face = (y, f_part, (q_max, q_max), slack_part)
        outer_faces.append(dict(box=face, floor=face_floor(face, panel)))
    extension_floor = min(band["floor_numerator"] for band in bands)
    extension_leaves = sum(band["positive_leaves"] for band in bands)
    return base["encode"](dict(
        trial=base["TRIAL"], marked_square=base["MARK"],
        coordinate_order=("y", "f", "q", "L"), floor_denominator=base["SCALE"],
        prior_pins=PRIOR_PINS,
        closed_extension=dict(box=(y, f, (knots[0], q_max), slack),
                              floor_numerator=extension_floor, positive_leaves=extension_leaves),
        closed_union=dict(box=(y, f, (prior_q[0], q_max), slack),
                          floor_numerator=min(extension_floor, minimum),
                          positive_leaves=prior["closed_union"]["positive_leaves"] + extension_leaves),
        maximum_depth=MAX_DEPTH, other_order="transposition",
        global_trial_status="open", bands=bands, upper_q_faces=outer_faces,
    ))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    print(replay(Path(__file__).resolve().parent))
