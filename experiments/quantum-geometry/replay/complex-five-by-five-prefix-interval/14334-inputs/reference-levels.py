"""Exact local retargeting of the R253 coupled Gram certificate."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

EVIDENCE = Path(__file__).resolve().parents[3]
R253 = (
    EVIDENCE / "sshx-r253-experiment-refinement.5WdyR1D9"
    / "raw14335-global-coupled-cover/scratch/verify.py"
)
R253_SHA256 = "f4326d2849e8f31f1f04390fcbfe6303d593ec007039af03e552dca5204a1d84"
TRIAL = F(7167, 500)
LOW_REFERENCE = F(3339, 10000)
Y_WINDOW = F(59, 500), F(111, 250)
SPREAD = F(49, 1000)
LOCAL_BOX = (F(681, 2000), F(683, 2000), F(0), F(1, 25000), F(49, 100), F(51, 100))
DEPTH_LIMIT = 9


def load_certificate():
    source = R253.read_bytes()
    assert sha256(source).hexdigest() == R253_SHA256
    code = source.decode()
    spread_line = "D, R_CAP, F_CAP, SPREAD = F(1, 20), F(13, 25), F(9, 100), F(6, 125)"
    spread_line_fresh = spread_line.replace("F(6, 125)", "F(49, 1000)")
    insertion_point = '        "F_JOIN = F(279, 10000)"'
    changes = {
        "TRIAL = F(2867, 200)": "TRIAL = F(7167, 500)",
        ' "LOW_REFERENCE, HIGH_REFERENCE = F(3349, 10000)"': (
            ' "LOW_REFERENCE, HIGH_REFERENCE = F(3339, 10000)"'
        ),
        ' "Y_LO, Y_HI = F(121, 1000), F(221, 500)"': (
            ' "Y_LO, Y_HI = F(59, 500), F(111, 250)"'
        ),
        insertion_point: f"        {spread_line!r}: {spread_line_fresh!r},\n" + insertion_point,
    }
    for old, new in changes.items():
        assert code.count(old) == 1
        code = code.replace(old, new)
    namespace = {"__name__": "local_r253", "__file__": str(R253)}
    exec(compile(code, str(R253), "exec"), namespace)
    ref = namespace["ref"]
    assert ref["TRIAL"] == TRIAL
    assert ref["LOW_REFERENCE"] == LOW_REFERENCE
    assert (ref["Y_LO"], ref["Y_HI"]) == Y_WINDOW
    assert ref["SPREAD"] == SPREAD
    return namespace


def main():
    certificate = load_certificate()
    ref = certificate["ref"]
    preliminary = ref["check_preliminary"]()
    margin = certificate["MARGIN"]
    spread_cut = certificate["SPREAD_CUT"]
    parts = certificate["PARTS"]
    assert 0 < spread_cut < SPREAD
    assert LOCAL_BOX[3] + LOCAL_BOX[5] < 1

    tested_cells = 0
    slices = Counter()

    def coupled_floor(cell):
        nonlocal tested_cells
        tested_cells += 1
        value, methods = certificate["coupled_floors"](cell)
        if value > margin:
            assert len(methods) == parts
            slices.update(methods)
        return value

    methods = (("R253 coupled Gram cofactor", coupled_floor),)
    cover = ref["cover"](LOCAL_BOX, (0, 1, 2), methods, DEPTH_LIMIT)
    assert cover["minimum_floor_down_1e12"] > margin
    assert sum(slices.values()) == parts * cover["closed_leaves"]
    assert tested_cells == 2 * cover["closed_leaves"] - 1
    print(json.dumps({
        "trial": TRIAL,
        "crossing": ref["s"],
        "preliminary": preliminary,
        "y_window": Y_WINDOW,
        "spread_upper": SPREAD,
        "spread_cut": spread_cut,
        "working_margin": margin,
        "deficit_parts": parts,
        "r253_verifier_sha256": R253_SHA256,
        "predecessor_head": certificate["PREDECESSOR_HEAD"],
        "predecessor_verifier_sha256": certificate["PREDECESSOR_SHA256"],
        "tested_local_cells": tested_cells,
        "small_spread_slice_counts": dict(slices),
        **cover,
    }, default=str, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
