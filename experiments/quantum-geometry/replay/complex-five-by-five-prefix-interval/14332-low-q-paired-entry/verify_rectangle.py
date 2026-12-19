"""Extend the pinned #3537 replay to the closed low-q rectangle."""

from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha256
from io import StringIO
from itertools import pairwise
import json
from math import ceil, floor
from pathlib import Path
from runpy import run_path

BASE_PINS = {
    "verify.py": "0db82febf50235cd3cf0b3c21e552f2ae104887b2847e3ba4d415aa439c8c0ff",
    "exact.jsonl": "6188c4f172c6e943ead48eb0d5832ceb4ac570388a040e04e7ab8379575e233e",
}
TAIL, DEPTH = F(21, 500), 4
EXPECTED = {
    (2, 0): (114642306, "3223ebe08fb8da3bb6c6d001d354f087bf1528fe091453519e52404c59a67aa9"),
    (1, 1): (65827484, "ad92baf7c161ca25eae78936efbb0499df3f175e0d28f3bd2ed395f988fa4ca1"),
    (2, 1): (121857466, "aebd37091457d3004157a244307afab0cc646296604464cf77fa5210f63ddd35"),
}


def pinned_bytes(path, expected):
    data = path.read_bytes()
    if sha256(data).hexdigest() != expected:
        raise SystemExit(f"SHA-256 mismatch for {path}")
    return data


def rational_box(box):
    return tuple(tuple(map(F, interval)) for interval in box)


def seam_piece(base, core, connected, axis, lower, upper):
    face = tuple((max(a, c), min(b, d)) for (a, b), (c, d) in
                 zip(lower["box"], upper["box"], strict=True))
    assert face[axis] == (lower["box"][axis][1], upper["box"][axis][0])
    assert face[axis][0] == face[axis][1]
    assert all(lo < hi for dim, (lo, hi) in enumerate(face) if dim != axis)
    assert all(face[dim] == lower["box"][dim] == upper["box"][dim]
               for dim in range(len(face)) if dim != axis)
    floors = []
    for panel in (lower, upper):
        # Bounds and credit proved on a closed panel also hold on its face.
        check = base["leaf_checker"](core, connected, face, panel["latitude"], panel["credit"])
        rows = [check(path) for path in panel["paths"]]
        cover, _ = base["summarize"](connected, rows, base["PAIRED"])
        assert cover["outer"] == cover["unresolved"] == 0
        assert cover["weakest"][0] > 0
        floors.append(cover["weakest"][0])
    return dict(box=face, floors_1e12=floors)


def main(base_dir):
    driver, fixture = base_dir / "verify.py", base_dir / "exact.jsonl"
    pinned_bytes(driver, BASE_PINS[driver.name])
    data = pinned_bytes(fixture, BASE_PINS[fixture.name])
    base = run_path(str(driver))
    transcript = StringIO()
    with redirect_stdout(transcript):
        base["main"](base_dir.parent)
    assert transcript.getvalue().encode() == data
    base_f, base_q = map(json.loads, data.splitlines())

    core, connected, rounding = run_path(str(base_dir.parent / base["CENTRAL"]))["load_sources"]()
    y, slack = base["Y"], base["SLACK"]
    low_f, middle_f = base["LOW_F"], base["HIGH_F"]
    next_f = (middle_f[1], F(29, 8000))
    f_edges = (*low_f, middle_f[1], next_f[1])
    assert low_f[1] == middle_f[0]
    f_bands = tuple(pairwise(f_edges))
    q_bands = (base["LOW_Q"], base["HIGH_Q"])
    assert q_bands[0][1] == q_bands[1][0]
    inherited = {
        (0, 0): base_q["lower_q_control"],
        (0, 1): base_q["q_neighbor"],
        (1, 0): base_f["neighbor"],
    }
    assert base_f["adjacent"]["box"] == inherited[0, 0]["box"]
    assert base_f["adjacent"]["cover"]["tree_sha256"] == inherited[0, 0]["cover"]["tree_sha256"]

    panels = {}
    new_panels = []
    for i, f in enumerate(f_bands):
        for j, q in enumerate(q_bands):
            box = (y, f, q, slack)
            assert all(lo < hi for lo, hi in box)
            if (i, j) in inherited:
                prior = inherited[i, j]
                assert rational_box(prior["box"]) == box
                tree = prior.get("leaves_with_brackets", prior.get("leaves"))
                credit = prior.get("paired", {}).get("added_old_floor", 0)
                ratio, scalar = (F(prior["latitude"][key]) for key in ("ratio", "scalar_part_upper"))
                panels[i, j] = dict(box=box, paths=[row[0] for row in tree],
                                    credit=F(credit), latitude=dict(ratio=ratio, scalar_part_upper=scalar),
                                    minimum=prior["cover"]["weakest"][0], positive=prior["cover"]["positive"])
                continue

            guards, latitude = base["latitude"](core, box, TAIL)
            assert 2 * core["S"] < 1
            assert latitude["coefficient_on_e4"] == F(4042, 2063)
            check = base["leaf_checker"](core, connected, box, latitude, F(0))
            rows = base["adaptive_rows"](check, base["LATITUDE"], DEPTH)
            cover, _ = base["summarize"](connected, rows, base["LATITUDE"])
            minimum, tree_hash = EXPECTED[i, j]
            base["expect_cover"](cover, (minimum, "01"), 5, 0, DEPTH, tree_hash)
            assert cover["weakest_bracket"] == (minimum, minimum + 1)
            assert check.cache_info().misses == 2 * len(rows) - 1 == 9
            leaves = []
            for path, paired, adjusted, signed in rows:
                assert adjusted == paired and adjusted[0] > 0
                ordered = connected["clip_ordered"](connected["path_box"](path))
                raw = core["floor"](y + f + q, ordered, slack[1], slack_lower=slack[0],
                                    domain=base["DOMAIN"])
                rescaled = latitude["ratio"] * raw - (latitude["ratio"] - 1) * latitude["scalar_part_upper"]
                for bracket, value in ((signed, raw), (adjusted, rescaled)):
                    scaled = value * base["SCALE"]
                    assert bracket == (floor(scaled), ceil(scaled))
                leaves.append((path, adjusted, signed))
            signed_cover, _ = base["summarize"](connected, rows, base["SIGNED"])
            assert signed_cover["unresolved"] == 4
            new_panels.append(dict(box=box, guards=guards, latitude=latitude, cover=cover,
                                   signed_tree_sha256=signed_cover["tree_sha256"], leaves=leaves))
            panels[i, j] = dict(box=box, paths=[row[0] for row in rows], credit=F(0),
                                latitude=latitude, minimum=minimum, positive=len(rows))

    assert all(count > 0 for count in rounding.values())
    assert all(panel["minimum"] > 0 for panel in panels.values())
    joined = (y, (f_edges[0], f_edges[-1]), (q_bands[0][0], q_bands[-1][1]), slack)
    # The six closed cells tile this product. Check every piece of each internal face.
    seams = []
    for i in range(len(f_bands) - 1):
        pieces = [seam_piece(base, core, connected, 1, panels[i, j], panels[i + 1, j])
                  for j in range(len(q_bands))]
        at = f_edges[i + 1]
        seams.append(dict(axis="f", box=(y, (at, at), joined[2], slack), pieces=pieces))
    pieces = [seam_piece(base, core, connected, 2, panels[i, 0], panels[i, 1])
              for i in range(len(f_bands))]
    at = q_bands[0][1]
    seams.append(dict(axis="q", box=(y, joined[1], (at, at), slack), pieces=pieces))

    weakest = min(panel["minimum"] for panel in panels.values())
    positive = sum(panel["positive"] for panel in panels.values())
    assert (weakest, positive) == (58619622, 50)
    print(base["encode"](dict(
        trial=base["TRIAL"], marked_square=base["MARK"], scale=base["SCALE"],
        coordinate_order=("y", "f", "q", "L"), base_pins=BASE_PINS,
        joined_box=joined, joined_floor_1e12=weakest, positive_leaves=positive,
        new_panels=new_panels, closed_seams=seams, global_trial_status="open",
    )))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    main(Path(__file__).resolve().parent)
