"""Replay the closed East tiles with the pinned evaluators."""
from fractions import Fraction as F
from hashlib import sha1, sha256
from itertools import pairwise, product
import json
from pathlib import Path
from runpy import run_path
import sys

REPLAY = Path(__file__).resolve().parent.parent
SOURCES = {
    "14332-east/verify.py": "0de42b85a7bbf8f243ec9874d94aa6e675cebf64",
    "14332-east/east_floor.py": "433a4dcd24b5589fa0bd7f30d12790855f6afe57",
    "14332-mixed-core/core_floor.py": "b192ffa909c2952f4c45413ee9e8a1271b9bebd0",
    "14332-mixed-core/verify_mixed_core.py": "a5095c82141a2e5f8f6be8b2fc1dcf4c52272626",
    "14332-connected-core/verify.py": "8ade9b1dab815c9f6aeaaa50753d172505689ba5",
}
CUTS = (".357 .361 .366", ".003 .004", ".48 .485 .49",
        "0 .0005 .001 .002 .004 .007 .0105")
WITNESS_PATH = "010010100"


def load_sources():
    if not __debug__:
        raise RuntimeError("Run this replay with assertions enabled")
    for name, blob in SOURCES.items():
        data = (REPLAY / name).read_bytes()
        assert sha1(f"blob {len(data)}\0".encode() + data).hexdigest() == blob, name

    east = run_path(str(REPLAY / "14332-east/verify.py"))
    floor = east["signed_evaluator"].__globals__
    mixed = run_path(str(REPLAY / "14332-mixed-core/verify_mixed_core.py"))
    connected = run_path(str(REPLAY / "14332-connected-core/verify.py"))
    mixed["check_polarization"]()
    assert connected["first_order_identity"]() == 25

    return east, floor, connected


def replay(sources, grids, target, depth_limit, zero_slack_mode, trace_lower, witness_path):
    east, floor, connected = sources
    cuts = tuple(map(east["endpoints"], grids))
    assert cuts and all(len(grid) == 4 for grid in cuts)
    assert all(len(axis) >= 2 and all(lo < hi for lo, hi in pairwise(axis))
               for grid in cuts for axis in grid)
    assert cuts[0][3][0] == 0
    assert zero_slack_mode in ("tiny", "refined")
    if zero_slack_mode == "tiny":
        assert cuts[0][3][1] == east["PIVOT"]
    assert all(left[3][-1] == right[3][0] for left, right in pairwise(cuts))
    projected = tuple((axis[0], axis[-1]) for axis in cuts[0][:3])
    assert all(tuple((axis[0], axis[-1]) for axis in grid[:3]) == projected for grid in cuts)
    box = projected + ((F(0), cuts[-1][3][-1]),)
    flat = sum(box[:3], ())
    floor["box_guards"](flat, box[3])
    assert floor["trace_lower"](flat) == trace_lower
    connected["crossing_margins"](*box[0])

    rows = []
    for grid in cuts:
        for cell in product(*map(pairwise, grid)):
            mode = zero_slack_mode if cell[3][0] == 0 else "refined"
            rows.append(dict(east["certify"](cell, mode, target, depth_limit), mode=mode))
    worst = min(rows, key=lambda row: row["floor_down_1e12"])
    assert worst["mode"] == "refined"

    weakest_box = worst["box"]
    flat = sum(weakest_box[:3], ())
    cap, evaluate = floor["signed_evaluator"](flat, weakest_box[3], refined=True)
    triangle_box = ((F(0), cap),) * 2
    for depth, bit in enumerate(witness_path):
        axis = depth % 2
        lo, hi = triangle_box[axis]
        parent = east["ordered_part"](triangle_box)
        assert parent is not None and east["bracket"](evaluate(parent))[0] < target
        triangle_box = east["split"](triangle_box, axis, (lo + hi) / 2)[int(bit)]
    ordered = east["ordered_part"](triangle_box)
    value = evaluate(ordered)
    minimum = east["bracket"](value)
    assert minimum[0] == worst["floor_down_1e12"]
    credit = floor["retained_credit"](flat, east["tile"](flat, weakest_box[3][1], domain=east["EAST"]))

    summary = {
        **east["summarize"](rows),
        "scale": east["SCALE"],
        "closed_box": box,
        **({"closed_cuts": cuts[0]} if len(cuts) == 1 else {"closed_grids": grids}),
        "trial": floor["TRIAL"],
        "marked_square": east["S"],
        "bands": [
            [band, min(row["floor_down_1e12"] for row in rows if row["box"][3] == band)]
            for grid in cuts for band in pairwise(grid[3])
        ],
        "rows_sha256": sha256(json.dumps(rows, default=str, sort_keys=True).encode()).hexdigest(),
        "reflected_empty_leaves": sum(row["reflected_leaves"] for row in rows),
        "trace_t_lower": trace_lower,
        "minimum_bracket_1e12": minimum,
        "weakest": {
            "panel": weakest_box, "path": witness_path, "ordered_rectangle": ordered,
            "tree_sha256": worst["tree_sha256"],
            "retained_credit_bracket_1e12": east["bracket"](credit),
            "same_leaf_without_credit_bracket_1e12": east["bracket"](value - credit),
        },
    }

    return summary, rows


def main():
    summary, _ = replay(load_sources(), (CUTS,), 1, 12, "tiny", F(2, 625), WITNESS_PATH)
    return summary


def replay_tile(sources, expected):
    options = expected["replay_options"]
    summary, rows = replay(
        sources, expected["closed_grids"], options["target_down_1e12"], options["depth_limit"],
        options["zero_slack_mode"], F(expected["trace_t_lower"]), expected["weakest"]["path"],
    )
    summary["replay_options"] = options
    assert json.loads(encode(summary)) == expected, summary["closed_box"]
    return summary, rows


def encode(result):
    return json.dumps(result, default=str, sort_keys=True, separators=(",", ":"), allow_nan=False)


def two_tiles():
    expected = json.loads(Path(__file__).with_name("east-two-tiles.exact.json").read_text())
    sources = load_sources()
    return {tile: replay_tile(sources, expected[tile])[0] for tile in ("higher_f", "lower_q")}


if __name__ == "__main__":
    if sys.argv[1:] == ["--two-tiles"]:
        result = two_tiles()
    elif len(sys.argv) == 3 and sys.argv[1] == "--tile":
        expected = json.loads(Path(sys.argv[2]).read_text(encoding="utf-8"))
        result, _ = replay_tile(load_sources(), expected)
        if result["floor_down_1e12"] <= 0:
            sys.exit("The tile must have a strictly positive directed floor")
    elif not sys.argv[1:]:
        result = main()
    else:
        sys.exit("Usage: python3 -IBS verify_moderate_f.py [--two-tiles | --tile FIXTURE]")
    print(encode(result))
