"""Replay the independently pinned exact cover and check its composition."""

import argparse
from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha1, sha256
from io import StringIO
from itertools import pairwise, product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
EXPECTED = HERE / "expected"
PARTS = ("left", "central-0", "central-1", "central-2", "residual", "central", "right")
SCALE = 10**12


def require_matching_output(name, output):
    assert output == (EXPECTED / f"{name}.json").read_bytes(), name


def encode(value):
    return (json.dumps(value, indent=2, default=str, allow_nan=False) + "\n").encode()


def check_inputs():
    provenance = json.loads((HERE / "provenance.json").read_bytes())
    for name, pin in provenance["inputs"].items():
        path = HERE / name
        assert path.is_file() and not path.is_symlink(), name
        assert sha256(path.read_bytes()).hexdigest() == pin["package_sha256"], name
    for name, expected_blob in provenance["correction_git_blobs"].items():
        data = (HERE / "sources" / "correction" / name).read_bytes()
        blob = sha1(f"blob {len(data)}\0".encode() + data).hexdigest()
        assert blob == expected_blob, name
    return provenance


def check_part(part, provenance):
    if part == "left":
        left = runpy.run_path(str(HERE / "left.py"))
        result, leaves = left["experiment"]()
        require_matching_output(part, encode(result))
        assert sha256(leaves).hexdigest() == provenance["left_leaf_table_sha256"]
    elif part.startswith("central-") or part == "residual":
        central = runpy.run_path(str(HERE / "central.py"))
        if part == "residual":
            old, package, *_ = central["load"]()
            result = old["residual_cover"](package)
        else:
            result = central["cover"](int(part[-1]))
        require_matching_output(part, encode(result))
    else:
        script = "central_audit.py" if part == "central" else "right.py"
        out = StringIO()
        with redirect_stdout(out):
            runpy.run_path(str(HERE / script), run_name="__main__")
        require_matching_output(part, out.getvalue().encode())


def fixture(name):
    return json.loads((EXPECTED / f"{name}.json").read_bytes())


def cell(bounds):
    return tuple(map(F, bounds))


def contains(box, point):
    return all(lo <= value <= hi for lo, value, hi in zip(box[::2], point, box[1::2]))


def strata(cuts):
    return sorted([*cuts, *((left + right) / 2 for left, right in pairwise(cuts))])


def compose():
    left, central, right = (fixture(name) for name in ("left", "central", "right"))
    assert {left["trial"], central["trial"], right["trial"]} == {"14333/1000"}
    assert {left["final_crossing"], central["crossing"], right["final_crossing"]} == {"5427/20000"}
    assert left["preliminary"] == right["preliminary"] == fixture("guards")["retargeted_guards"]
    assert not left["missed_tiles"] and not central["uncovered_central_tiles"]

    residual = fixture("residual")
    rows = [row for i in range(3) for row in fixture(f"central-{i}")]
    reused, = [row for row in rows if "reuse_R259_residual" in row]
    assert reused["reuse_R259_residual"] == central["old_root"]["low_spread"] == residual
    assert cell(reused["root"]) == cell(residual["root_y_f_q"])
    high_slack = central["old_root"]["high_slack"]
    assert cell(high_slack["coefficients"]) == (1, F(1, 2), F(4, 5))
    assert F(high_slack["necessary_strict_upper"]) == F(4, 5) * F(residual["Delta_max"])
    assert F(high_slack["minimum_floor_on_excluded_slacks_down_1e12"]) > 0

    left_root = left["coverage"]["inherited_left_wing"]
    left_extension = left["coverage"]["extension_to_residual_face"]
    central_box = cell(central["joins"]["domain_y_f_q"])
    exterior = right["right_exterior_and_seams"]
    right_low, right_extension, low_strip, scalar_lo, scalar_hi, cap = exterior["checked_roots"]
    band = cell(exterior["scalar_band_closed"])
    y_lo, y_hi = band[:2]
    left_join, right_join, _, f_join, _, _ = central_box
    cap_join = F(cap["root_y_f_q"][2])
    right_split = F(right_low["root_y_f_q"][3])
    boxes = {
        "left": cell(left_root["root_y_f_q"]),
        "central": central_box,
        "right low": cell(right_low["root_y_f_q"]),
        "right upper": cell(right_extension["root_y_f_q"]),
        "low-f strip": cell(low_strip["root_y_f_q"]),
        "scalar band": band,
        "high-f cap": cell(cap["root_y_f_q"]),
    }
    assert all(contains(central_box, point) for diagnostic in
               (left_extension["root_y_f_q"], right["right_q_wing"]["root_y_f_q"])
               for point in (cell(diagnostic)[::2], cell(diagnostic)[1::2]))
    for face, f_value in ((scalar_lo, band[2]), (scalar_hi, band[3])):
        assert cell(face["root_y_f_q"]) == (y_lo, y_hi, f_value, f_value, 0, 1)

    predicates = {
        "left": lambda y, f: f < f_join and y < left_join,
        "central": lambda y, f: f < f_join and left_join <= y <= right_join,
        "right low": lambda y, f: f < min(right_split, f_join) and y > right_join,
        "right upper": lambda y, f: right_split <= f < f_join and y > right_join,
        "low-f strip": lambda y, f: f_join <= f < band[2],
        "scalar band": lambda y, f: band[2] <= f < cap_join,
        "high-f cap": lambda y, f: f >= cap_join,
    }
    all_boxes = (*boxes.values(), *(cell(row["root"]) for row in rows))
    cuts = [sorted({value for b in all_boxes for value in b[axis:axis + 2]})
            for axis in (0, 2, 4)]
    assert [(axis[0], axis[-1]) for axis in cuts] == [(y_lo, y_hi), (0, 1), (0, 1)]
    counts = dict.fromkeys(boxes, 0)
    for point in product(*map(strata, cuts)):
        y, f, _ = point
        owner, = [name for name, applies in predicates.items() if applies(y, f)]
        assert contains(boxes[owner], point), (owner, point)
        if owner == "central":
            assert any(contains(cell(row["root"]), point) for row in rows)
        counts[owner] += 1
    assert all(counts.values())

    left_floor = left_root["minimum_floor_interval_numerators"][0]
    central_floor = central["minimum_floor_down_1e12_including_reuse"]
    right_floor = int(F(exterior["minimum_floor_down_1e12"]))
    assert all(F(face["minimum_floor_down_1e12"]) * SCALE >= right_floor
               for face in exterior["checked_roots"])
    assert sum(counts.values()) > 0 and min(left_floor, central_floor, right_floor) > 0
    return {
        "trial": left["trial"],
        "crossing": left["final_crossing"],
        "finite_model_window_y_f_q": (y_lo, y_hi, 0, 1, 0, 1),
        "cartesian_strata": sum(counts.values()),
        "exclusive_owner_strata": counts,
        "floor_scale": SCALE,
        "minimum_floor_down": min(left_floor, central_floor, right_floor),
        "closed_leaf_and_endpoint_checks": {
            "left_wing": left_root["closed_leaves"],
            "central_new": central["new_leaves"],
            "central_reused_residual_low_spread": residual["closed_leaves"],
            "right_exterior_and_scalar_or_cap_checks": exterior["closed_checks"],
        },
        "central_reused_residual_high_slack_grid_tiles": high_slack["grid_closed_tiles"],
        "scope": "All physically admissible crossing parameters under the pinned analytic reductions.",
        "native_interface_obligation_proved": False,
    }


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("part", nargs="?", choices=("full", "composition", *PARTS), default="full")
    args = parser.parse_args()
    provenance = check_inputs()
    if args.part == "full":
        for part in PARTS:
            check_part(part, provenance)
    elif args.part != "composition":
        check_part(args.part, provenance)
        return
    print(encode(compose()).decode(), end="")


if __name__ == "__main__":
    main()
