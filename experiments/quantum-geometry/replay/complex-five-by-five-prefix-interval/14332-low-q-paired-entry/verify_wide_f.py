"""Replay the closed high-f extension of the low-q rectangle at trial 3583/250.

From this directory, run with assertions enabled and compare stdout byte for byte
with exact-wide-f.json. The lifted lower bound is k(d + c) - (k - 1)S_up, using
the signed floor d, paired-entry credit c, latitude ratio k and scalar bound S_up.
The two slack slabs each partition the closed deficit square. Ordered clipping
retains ties and saturation, and transposition covers the opposite order.
"""

from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha256
from io import StringIO
import json
from pathlib import Path
from runpy import run_path

BASE_COMMIT = "e39f3171d36c3c69bc2b69c4b9264ae16c0bb956"
BASE_PINS = {
    "verify_larger_slack.py": "95b670bfcd695eaccd66a9979bf70fe4a15cc821f13305063e9f60e7a05d6a51",
    "exact-larger-slack.json": "7c0741538547360a17e4679a0e4cb307c84da0a03847160009e12b634d3b39eb",
}
Y = (F(2827, 8000), F(283, 800))
WIDE_F = (F(29, 8000), F(11, 2000))
Q = (F(1, 4), F(65, 256))
SLACK = (F(0), F(1, 8000))
SEAM = F(1, 16000)
PATHS = ("0000", "0001", "001", "01", "1")
LOWER_TAIL = F(21, 500)


def load_prior(here):
    for name, expected in BASE_PINS.items():
        if sha256((here / name).read_bytes()).hexdigest() != expected:
            raise SystemExit(f"SHA-256 mismatch for {name}")
    band = run_path(str(here / "verify_larger_slack.py"))
    transcript = StringIO()
    with redirect_stdout(transcript):
        band["main"](here)
    assert transcript.getvalue().encode() == (here / "exact-larger-slack.json").read_bytes()
    return band, json.loads(transcript.getvalue())


def rational_box(box):
    return tuple(tuple(map(F, axis)) for axis in box)


def intersection(left, right):
    face = tuple((max(a, c), min(b, d)) for (a, b), (c, d) in zip(left, right, strict=True))
    assert all(lo <= hi for lo, hi in face)
    return face


def weakest(cover):
    return dict(path=cover["weakest"][1], bracket_1e12=cover["weakest_bracket"],
                leaves=cover["positive"])


def slab_proof(band, base, core, connected, slack):
    box = (Y, WIDE_F, Q, slack)
    if slack[0] == 0:
        guards, latitude = base["latitude"](core, box, LOWER_TAIL)
        paired = base["paired_credit"](core, box, guards["retained_square_lower"])
        tail, credit = LOWER_TAIL, paired["added_old_floor"]
        bounds = {name: latitude[name] for name in ("ratio", "scalar_part_upper")}
        margin = latitude["majorization_margin"]
    else:
        guards = band["band_guards"](base, core, box)
        paired = band["paired_guards"](core, box, guards)
        tail, credit = band["TAIL"], paired["signed_floor_credit"]
        bounds = dict(ratio=guards["ratio"], scalar_part_upper=guards["marked_scalar_upper"])
        margin = guards["majorization_margin"]

    check = base["leaf_checker"](core, connected, box, bounds, credit)
    rows = [check(path) for path in PATHS]
    cover, _ = base["summarize"](connected, rows, base["PAIRED"])
    assert cover["outer"] == cover["unresolved"] == 0 and cover["positive"] == len(PATHS)
    assert cover["depth"] == 4 and cover["closed_ordered_area"] == F(1, 2)

    # Each proper prefix fails the strict floor test with these same slab bounds.
    parents = sorted({path[:depth] for path in PATHS for depth in range(len(path))})
    parent_floors = [(path, check(path)[base["PAIRED"]][0]) for path in parents]
    assert all(value <= 0 for _, value in parent_floors)
    controls = {name: sum(row[base[column]][0] > 0 for row in rows)
                for name, column in (("latitude", "LATITUDE"), ("signed", "SIGNED"))}
    return dict(
        closed_box=box, tail_cutoff=tail, latitude_ratio=bounds["ratio"],
        scalar_upper=bounds["scalar_part_upper"], latitude_majorization_margin=margin,
        entry_cap_margin=guards["entry_cap_margin"],
        shifted_deficit_capacity_lower=guards["shifted_deficit_capacity_lower"],
        paired_credit=credit, paired_contradiction_margin=paired["squared_contradiction_margin"],
        bottom_excess_strict_lower=paired["bottom_excess_strict_lower"],
        directed_rows=rows, controls_positive_leaves=controls, parent_floors_1e12=parent_floors,
        tree_sha256=cover["tree_sha256"], weakest=weakest(cover),
    )


def shared_faces(band, base, core, connected, rectangle, prior, slabs):
    lower, upper = slabs
    q_bands = (base["LOW_Q"], base["HIGH_Q"])
    assert q_bands[0][1] == q_bands[1][0] and (q_bands[0][0], q_bands[1][1]) == Q

    def extension(face, slab):
        bounds = dict(ratio=slab["latitude_ratio"], scalar_part_upper=slab["scalar_upper"])
        return weakest(band["evaluate_face"](
            base, core, connected, face, PATHS, bounds, slab["paired_credit"]
        ))

    f_face = (WIDE_F[0],) * 2
    prior_f = (base["HIGH_F"][1], WIDE_F[0])
    lower_panels = {rational_box(panel["box"]): panel for panel in rectangle["new_panels"]}
    pieces = []
    for q in q_bands:
        prior_box = (Y, prior_f, q, base["SLACK"])
        panel = lower_panels[prior_box]
        face = intersection(prior_box, lower["closed_box"])
        assert face == (Y, f_face, q, (SLACK[0], SEAM))
        bounds = {name: F(panel["latitude"][name]) for name in ("ratio", "scalar_part_upper")}
        paths = [row[0] for row in panel["leaves"]]
        prior_side = band["evaluate_face"](base, core, connected, face, paths, bounds, F(0))
        pieces.append(dict(closed_face=face, prior=weakest(prior_side), extension=extension(face, lower)))

    face = intersection(rational_box(prior["band_closed"]), upper["closed_box"])
    assert face == (Y, f_face, Q, (SEAM, SLACK[1]))
    bounds = dict(ratio=F(prior["guards"]["ratio"]),
                  scalar_part_upper=F(prior["guards"]["marked_scalar_upper"]))
    credit = F(prior["paired_entry_guards"]["signed_floor_credit"])
    paths = [row["path"] for row in prior["leaves"]]
    prior_side = band["evaluate_face"](base, core, connected, face, paths, bounds, credit)
    pieces.append(dict(closed_face=face, prior=weakest(prior_side), extension=extension(face, upper)))

    face = intersection(lower["closed_box"], upper["closed_box"])
    assert face == (Y, WIDE_F, Q, (SEAM, SEAM))
    return dict(f_face_pieces=pieces, internal_slack_face=dict(
        closed_face=face, lower=extension(face, lower), upper=extension(face, upper)
    ))


def main(here):
    band, prior = load_prior(here)
    # The larger-slack replay has authenticated the rectangle and paired-entry inputs.
    rectangle = json.loads((here / "exact-rectangle.json").read_bytes())
    base = run_path(str(here / "verify.py"))
    core, connected, _ = run_path(str(here.parent / base["CENTRAL"]))["load_sources"]()
    assert (base["TRIAL"], base["MARK"], base["SCALE"]) == (F(3583, 250), F(5427, 20000), 10**12)
    assert (core["S"], core["SCALE"], connected["TRIAL"]) == (base["MARK"], base["SCALE"], base["TRIAL"])
    assert rational_box(prior["joined_box"]) == (Y, (F(0), WIDE_F[0]), Q, SLACK)
    assert base["SLACK"] == (SLACK[0], SEAM) and band["SLACK"] == (SEAM, SLACK[1])
    assert WIDE_F[1] == base["DOMAIN"][2] and 2 * base["MARK"] < 1

    crossing = connected["crossing_margins"](*Y)
    assert len(crossing) == 4
    slabs = [slab_proof(band, base, core, connected, slack) for slack in (base["SLACK"], band["SLACK"])]
    faces = shared_faces(band, base, core, connected, rectangle, prior, slabs)
    extension_floor = min(slab["weakest"]["bracket_1e12"][0] for slab in slabs)
    prior_floor = prior["joined_floor_1e12"]
    print(base["encode"](dict(
        base_commit=BASE_COMMIT, base_pins=BASE_PINS, coordinate_order=("y", "f", "q", "L"),
        trial=base["TRIAL"], marked_square=base["MARK"], scale=base["SCALE"],
        global_trial_status="open", prior_closed_box=prior["joined_box"], prior_floor_1e12=prior_floor,
        closed_box=(Y, WIDE_F, Q, SLACK), floor_numerator_1e12=extension_floor,
        closed_union_with_prior=(Y, (F(0), WIDE_F[1]), Q, SLACK),
        union_floor_numerator_1e12=min(extension_floor, prior_floor),
        crossing_guards=crossing, positive_leaves=sum(slab["weakest"]["leaves"] for slab in slabs),
        directed_row_order=("path", "lifted_bracket_1e12", "latitude_only_bracket_1e12",
                            "signed_before_latitude_bracket_1e12"),
        slabs=slabs, geometry=dict(deficit_leaf_paths=PATHS, max_depth=4,
                                   ordered_closed_area_per_tree=F(1, 2), **faces),
    )))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    main(Path(__file__).resolve().parent)
