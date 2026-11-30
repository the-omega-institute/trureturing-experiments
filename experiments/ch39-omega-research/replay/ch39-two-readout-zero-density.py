"""在十九站同读数的两个相位附近，给出真实零点的有限精度密度与另一站的分离界。"""
import csv
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
fiber = run_path(str(ROOT / "ch39-two-readout-fiber.py"))
grid = fiber["grid"]
local = fiber["local"]
shell = fiber["shell"]


def reference_angles():
    binary = (ROOT / "ch39-yukawa-strength-holdout16-results.tsv").read_bytes()
    assert sha256(binary).hexdigest() == "ee89a141ba60bd45ab482a531a8e6553846f8bd73cef9038f1cd2e75ebececcf"
    row = next(row for row in csv.DictReader(binary.decode().splitlines(), delimiter="\t")
               if row["index"] == "12182")
    lo, hi = (grid["real"](Fraction(row[key])) for key in ("height_lo", "height_hi"))
    height = lo.union(hi)
    angles = []
    for freq in ("a", "b"):
        phase = shell[freq] * height
        turns = (phase / (2 * arb.pi())).floor().unique_fmpz()
        assert turns is not None
        angles.append(phase - 2 * turns * arb.pi())
    return angles


def projector_motion(motion, gap):
    assert 2 * motion < gap
    return 2 * motion / (gap - 2 * motion)


def test_neighborhood(center, radius, modes, trig, expected_h, expected_f):
    box = [c + arb(0, radius) for c in center]
    assert all(0 < v < 2 * arb.pi() for v in box)
    lip = local["norm_max"](local["jacobian"](*box))
    assert lip < arb(1)/4
    phase = {724: acb(0, box[0]).exp(), 804: acb(0, box[1]).exp()}
    inverse = shell["matrix"](0, phase).inv()
    assert inverse[1,1].imag.contains(0) and inverse[1,1].real > 0
    pivot = 1/inverse[1,1].real

    # 希格斯算子在整个相位方盒上直接用全格区间算术计算。
    one = Fraction(1)
    label, h, _, _, _ = grid["certify"](one, one, *box, trig, modes)
    assert h == expected_h and label != "zero"
    src = fiber["geom"]["scan"]["source"]
    native = src["ground"]["regge"]["native"]
    with patch.dict(native, {"a": center[0], "b": center[1]}):
        # 五条链的范数变化之和至多 8r；Wilson 核还有反向链。
        f, fgap, kernel_gap = fiber["wilson"](arb(1), radius, modes,
                                              fiber["geom"]["approximate_lowest"], src, arb(16))
        assert f == expected_f and fgap > 0
        lower = arb(0)
        if h == f:
            _, _, _, _, higgs_gap = grid["certify"](one, one, *center, trig, modes)
            color_motion = projector_motion(8 * radius, higgs_gap / 2)
            kernel_motion = 16 * radius
            block_motion = 2 * kernel_motion / (kernel_gap - kernel_motion)
            contributions = []
            for k in (h, tuple(-i % 13 for i in h)):
                color, magnitude, gap = fiber["weight"](k, arb(1), src)
                projection_loss = 2 * projector_motion(block_motion, gap) + color_motion
                contributions.append(color * magnitude - 8 * radius - projection_loss)
            lower = ((contributions[0] + contributions[1])/2).lower()
            assert lower > arb(".96")
    print("H、F 动量、全盒费米竞争支间隔下界、强度下界、读数 Lipschitz 界、第一站枢轴",
          h, f, fgap.str(7), lower.str(12), lip.str(10), pivot.str(14), flush=True)
    return pivot


def verify():
    ctx.prec = 288
    radius = arb(1) / 2**30
    angles = reference_angles()
    partner, _, _ = fiber["other_phase"](fiber["readouts"](*angles))
    assert all(abs(a - b) > 2*radius for a,b in zip(angles,partner))
    modes = [(k, (*k, -sum(k) % 13)) for k in product(range(13), repeat=4)
             if k <= tuple(-i % 13 for i in k)]
    assert len(modes) == 14281
    trig = [(2 * arb.pi() * i/13).sin_cos() for i in range(13)]
    actual_pivot = test_neighborhood(angles, radius, modes, trig, (6,8,7,5), (6,7,7,6))
    partner_pivot = test_neighborhood(partner, radius, modes, trig, (6,5,7,8), (6,5,7,8))
    difference = actual_pivot - partner_pivot
    assert difference > arb(".00788") and shell["sites"][1] == (1,29,5)
    print("两邻域第一站枢轴差与各相位方盒的 Haar 份额（取最大半径时）",
          difference.str(13), ((radius / arb.pi())**2).str(12))


if __name__ == "__main__":
    verify()
