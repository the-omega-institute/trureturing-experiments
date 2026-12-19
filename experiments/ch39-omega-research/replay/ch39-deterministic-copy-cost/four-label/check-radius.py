from fractions import Fraction as Q
from math import prod
from pathlib import Path
import argparse
import json

parser = argparse.ArgumentParser()
parser.add_argument("packet", type=Path)
args = parser.parse_args()
certificate = json.loads((args.packet / "certificate.json").read_text())
retention = Q(4118, 4165)
slopes = (Q(21, 50), Q(1), Q(50, 21))
assert Q(1,2) < retention < 1
lower, upper = Q(49,100), Q(51,100)
assert lower - slopes[0] >= Q(1,16)
assert slopes[1] - upper >= Q(1,4)
assert slopes[2] - upper >= Q(3,2)
denominator_lower = Q(3,1024)
assert Q(1,2)**3 * Q(1,16) * Q(1,4) * Q(3,2) == denominator_lower
assert prod(1 + retention*t for t in slopes) < 16
control_norm = 2**76 * 16 / denominator_lower
target_radius = Q(1,2**180)
margin = Q(1,10**20)
effect = certificate["dual"]["tests"][3]
effect_norm = max(sum(abs(value) for value in row) for row in effect) * Q(1,2**48)
primal_change = 672 * control_norm * target_radius
dual_change = 600 * effect_norm * target_radius
gap_change = 64 * effect_norm * target_radius
assert primal_change < margin
assert dual_change < margin / 4
assert gap_change < Q(1,10**7)
print(json.dumps({
    "fourth_slope_center": "1/2", "fourth_slope_radius": str(target_radius),
    "dual_test_norm_upper": str(effect_norm),
    "primal_change_bound": str(primal_change),
    "dual_change_bound": str(dual_change),
    "dual_gap_change_bound": str(gap_change),
}, indent=2))
