"""第 12546 枚的两条全格左谱带取任意非负权重时的三轻子质量误差界。"""
from itertools import product
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
two_bands = run_path(str(ROOT / "ch39-second-left-band-three-levels.py"))
spin, cells, src = (two_bands[key] for key in ("spin", "cells", "src"))
grid = cells["fiber"]["grid"]
CODE = (8344948, 418741)
K = (6, 0, 7, 0)
NEG_K = tuple(-v % 13 for v in K)
PARTS = 8


def line_bounds(k, terms, fields, trig, radius):
    """以小盒中心的单线谱投影和 Wilson 核隙包围两条线的异色色重叠。"""
    _, _, kernel_gap = cells["residual_blocks"](cells["kernel_at"](k, terms), src)
    move = 16 * radius
    assert kernel_gap > move
    delta = 2 * move / (kernel_gap - move)
    color = spin["color_projection"](k, fields, trig)
    opposite = spin["color_projection"](tuple(-v % 13 for v in k), fields, trig)
    identity = src["eye"](4)
    residual_color = src["kron"](src["eye"](2), opposite)
    assert all(z.contains(0) for z in (color + opposite - src["eye"](2)).entries())
    color_error = two_bands["color_motion"](k, fields, trig, radius)
    block = src["at_fiber"](k, terms)[0]
    levels = sorted((z.real for z in block.eig()), key=lambda v: v.mid())
    assert all(a < b for a, b in zip(levels, levels[1:]))
    bounds = []
    for i in (0, 1):
        others = [j for j in range(4) if j != i]
        separation = min(abs(levels[j] - levels[i]).lower() for j in others)
        assert separation > 2 * delta
        sine = delta / (separation - delta)
        chord = sine * (2 / (1 + (1 - sine**2).sqrt())).sqrt()
        projector = identity
        for j in others:
            projector = projector * (block - levels[j] * identity) / (levels[i] - levels[j])
        leakage = (projector * residual_color).trace()
        assert leakage.imag.contains(0) and 0 < leakage.real < 1
        amplitude = leakage.real.sqrt()
        lo = (amplitude - chord - color_error).lower()
        hi = (amplitude + chord + color_error).upper()
        assert 0 < lo < hi < 1
        bounds.append(((lo**2).lower(), (hi**2).upper()))
    return bounds


def weight_independent_bound():
    ctx.prec = 288
    radius = arb.pi() / 2**24
    center = [(2 * code + 1) * radius for code in CODE]
    small_radius = radius / PARTS
    trig = [(2 * arb.pi() * j / 13).sin_cos() for j in range(13)]
    all_bounds = [[], []]
    native = src["ground"]["regge"]["native"]
    for index in product(range(PARTS), repeat=2):
        angles = [x + (2 * j + 1 - PARTS) * small_radius for x, j in zip(center, index)]
        fields = list(grid["words"](arb(1), *angles))
        with patch.dict(native, dict(zip(("a", "b"), angles))):
            terms = src["noncommuting_terms"](arb(1))
        for k in (K, NEG_K):
            bounds = line_bounds(k, terms, fields, trig, small_radius)
            for boxes, band in zip(all_bounds, bounds):
                boxes.append(band)

    lower_bounds = []
    outer = [(arb(".03180741"), arb(".03326864")),
             (arb(".02586976"), arb(".02718914"))]
    for i, (bounds, (lo_limit, hi_limit)) in enumerate(zip(all_bounds, outer), start=1):
        assert len(bounds) == 2 * PARTS**2
        least = min(lo for lo, _ in bounds)
        greatest = max(hi for _, hi in bounds)
        assert 0 < lo_limit < least < greatest < hi_limit < arb(".5")
        print(f"全格第 {i} 带异色重叠的下、上界", least.str(14), greatest.str(14))
        lower_bounds.append(least)
    ratio = min((p / (1 - p)).lower() for p in lower_bounds)
    mass_ratio = ((arb(".5111")**2 + arb("105.67")**2) / arb("1776.8")**2).upper()
    mismatch = (ratio / mass_ratio).sqrt().sqrt().lower()
    assert ratio > arb(".02655678") and mass_ratio < arb(".003537012")
    assert mismatch > arb("1.65533")
    print("两侧档平方强度之和与中心档平方强度之比的下界", ratio.str(14))
    print("实测平方质量比的上界，共同质量尺度的乘性误差下界", mass_ratio.str(14), mismatch.str(14))


if __name__ == "__main__":
    # 先在原角格检验全部动量，确认每一条局部谱线确实属于相应的全格谱带。
    two_bands["verify"]()
    weight_independent_bound()
