"""Replay the closed moderate-f East extension with the accepted evaluators."""
from fractions import Fraction as F
from hashlib import sha1, sha256
from itertools import pairwise, product
import json
from pathlib import Path
from runpy import run_path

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


def main():
    if not __debug__:
        raise RuntimeError("Run this replay with assertions enabled")
    for name, blob in SOURCES.items():
        data = (REPLAY / name).read_bytes()
        assert sha1(f"blob {len(data)}\0".encode() + data).hexdigest() == blob, name

    east = run_path(str(REPLAY / "14332-east/verify.py"))
    floor = run_path(str(REPLAY / "14332-east/east_floor.py"))
    mixed = run_path(str(REPLAY / "14332-mixed-core/verify_mixed_core.py"))
    connected = run_path(str(REPLAY / "14332-connected-core/verify.py"))
    mixed["check_polarization"]()
    assert connected["first_order_identity"]() == 25

    cuts = east["endpoints"](CUTS)
    assert all(lo < hi for axis in cuts for lo, hi in pairwise(axis))
    pivot = east["PIVOT"]
    assert cuts[3][:2] == (F(0), pivot)
    box = tuple((axis[0], axis[-1]) for axis in cuts)
    floor["box_guards"](sum(box[:3], ()), box[3])
    assert floor["trace_lower"](sum(box[:3], ())) == F(2, 625)
    connected["crossing_margins"](*box[0])

    rows = []
    for cell in product(*map(pairwise, cuts)):
        mode = "tiny" if cell[3][0] == 0 else "refined"
        rows.append(dict(east["certify"](cell, mode, 1, 12), mode=mode))
    worst = min(rows, key=lambda row: row["floor_down_1e12"])
    assert worst["mode"] == "refined"

    weakest_box = worst["box"]
    flat = sum(weakest_box[:3], ())
    cap, evaluate = floor["signed_evaluator"](flat, weakest_box[3], refined=True)
    triangle_box = ((F(0), cap),) * 2
    for depth, bit in enumerate(WITNESS_PATH):
        axis = depth % 2
        lo, hi = triangle_box[axis]
        parent = east["ordered_part"](triangle_box)
        assert parent is not None and east["bracket"](evaluate(parent))[0] < 1
        triangle_box = east["split"](triangle_box, axis, (lo + hi) / 2)[int(bit)]
    ordered = east["ordered_part"](triangle_box)
    value = evaluate(ordered)
    minimum = east["bracket"](value)
    assert minimum[0] == worst["floor_down_1e12"]
    credit = floor["retained_credit"](flat, east["tile"](flat, weakest_box[3][1], domain=east["EAST"]))

    return {
        **east["summarize"](rows),
        "scale": east["SCALE"],
        "closed_box": box,
        "closed_cuts": cuts,
        "trial": floor["TRIAL"],
        "marked_square": east["S"],
        "bands": [
            [band, min(row["floor_down_1e12"] for row in rows if row["box"][3] == band)]
            for band in pairwise(cuts[3])
        ],
        "rows_sha256": sha256(json.dumps(rows, default=str, sort_keys=True).encode()).hexdigest(),
        "reflected_empty_leaves": sum(row["reflected_leaves"] for row in rows),
        "trace_t_lower": floor["trace_lower"](sum(box[:3], ())),
        "minimum_bracket_1e12": minimum,
        "weakest": {
            "panel": weakest_box, "path": WITNESS_PATH, "ordered_rectangle": ordered,
            "tree_sha256": worst["tree_sha256"],
            "retained_credit_bracket_1e12": east["bracket"](credit),
            "same_leaf_without_credit_bracket_1e12": east["bracket"](value - credit),
        },
    }


if __name__ == "__main__":
    print(json.dumps(main(), default=str, sort_keys=True, separators=(",", ":"), allow_nan=False))
