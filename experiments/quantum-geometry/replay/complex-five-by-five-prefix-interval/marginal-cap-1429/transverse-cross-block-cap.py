"""Exact trial-14.29 intervals using the stricter transverse mass bound."""

from fractions import Fraction as F
import json
from pathlib import Path
from runpy import run_path


BOXES = (
    ("head_strip_extension", 50, 50, 50, F(29, 50), F(1, 1000)),
    ("comparable_tail_extension", 63, 24, 25, F(29, 50), F(1, 1000)),
    ("narrow_fifth_extension", 80, 12, 75, F(29, 50), F(1, 1000)),
    ("broad_fifth_extension", 95, 16, 18, F(29, 50), F(1, 1000)),
)

PREDECESSOR_BOXES = {
    "pr_3721_head_strip": (F(1, 58**2), F(1, 150**2), F(1, 150**2)),
    "pr_3721_joint_extension": (F(1, 62**2), F(1, 55**2), F(1, 55**2)),
    "pr_3721_equal_tail_ceilings": (F(1, 110**2), F(1, 20**2), F(1, 20**2)),
    "pr_3721_split_tail_ceilings": (F(1, 115**2), F(1, 14**2), F(1, 42**2)),
}

def main():
    coupled = run_path(str(Path(__file__).with_name("least-spread-double-zero-coupled.py")))
    sqrt_bounds = coupled["sqrt_bounds"]
    root_lower, root_upper = sqrt_bounds(F(3, 7))
    cap = 6 - 2 * root_upper, 6 - 2 * root_lower
    assert cap[1] < F(4691, 1000) < 7 - sqrt_bounds(F(5))[1]
    assert F(33, 50)**2 > F(3, 7)
    assert 2 - 2 * F(33, 50) - F(3, 2) * F(33, 50)**2 > 0

    certify = coupled["certify"]
    boxes = [
        certify(*box, predecessors=PREDECESSOR_BOXES, cross_block_cap=cap)
        for box in BOXES
    ]
    print(json.dumps({
        "cross_block_mass_cap_enclosure": cap,
        "radical_scale": coupled["RADICAL_SCALE"],
        "boxes": boxes,
    }, default=str, indent=2))


if __name__ == "__main__":
    main()
