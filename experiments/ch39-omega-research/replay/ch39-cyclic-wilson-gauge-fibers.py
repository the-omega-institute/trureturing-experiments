"""检验旋转不变周期的九分支、真实规范窗根以及两个轨道平均读数。"""

from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent


def covering(area):
    origins = [(i, j, width) for width, pairs in area["BOXES"].items() for i, j in pairs]
    assert len(origins) == 90
    # 母格边在 1/256 处。分成 768 格后再于各边之间取一中点，同时检查所有低维面。
    mask = np.zeros((1536, 1536), dtype=bool)
    for i, j, w in origins:
        for a, b in ((i, j), ((-i-w) % 256, (-j-w) % 256)):
            xs = np.arange(6*a, 6*(a+w)+1) % 1536
            ys = np.arange(6*b, 6*(b+w)+1) % 1536
            mask[np.ix_(xs, ys)] = True
    return mask


def fiber_counts(mask):
    return mask.reshape(3, 512, 3, 512).sum(axis=(0, 2))


def exclude_overlaps(mask):
    local = run_path(str(ROOT / "ch39-unit-joint-residual-exclusion.py"))
    square = local["gauge"]["square"]
    model, reference = square["geometry"](acb.zeta_zero(35).imag)
    ctx.prec = 160
    # 四点的全环面逐级初界只供截断，窄带的 4×4 谱盒负责收紧。
    roots = [acb(0, k*arb.pi()/2).exp() for k in range(4)]
    bands = {q: local["tower"]["charge_bounds"](model, q, roots)[1] for q in local["charges"]}
    parameters = (model, bands, reference, None, None)
    regions = ((range(4), range(13, 16)), (range(13, 16), range(4)),
               (range(2), range(141, 144)), (range(2), range(112, 115)),
               (range(13, 16), range(127, 129)), (range(112, 115), (255, 0)))
    refined = mask.copy()
    for xs, ys in regions:
        cells = set(product(xs, ys))
        remaining = local["fine_projection"](parameters, cells)
        print("局部 256 格起点范围、512 格候选", tuple(xs), tuple(ys), sorted(remaining), flush=True)
        assert not remaining
        for i, j in cells:
            for a, b in ((i, j), (255-i, 255-j)):
                x = np.arange(6*a, 6*a+7) % 1536
                y = np.arange(6*b, 6*b+7) % 1536
                refined[np.ix_(x, y)] = False
    return refined


def count_strata(mask):
    sums = fiber_counts(mask)
    expected = {(1, 1): (33568, 31536, 432), (0, 0): (32472, 32470, 594),
                (0, 1): (33024, 32024, 488), (1, 0): (33016, 31992, 528)}
    for (p, q), counts in expected.items():
        observed = tuple(int(n) for n in np.bincount(sums[p::2, q::2].ravel().astype(int)))
        assert observed == counts
        print("基格坐标奇偶（奇为开区间）、零/一/二个覆盖分支", (p, q), observed)
    directions = Counter()
    for i, j in np.argwhere(sums[1::2, 1::2] == 2):
        first, second = np.argwhere(mask[2*i+1::512, 2*j+1::512])
        directions[tuple(first != second)] += 1
    assert directions == {(False, True): 240, (True, False): 192}


def actual_boxes(geo, mask):
    # 直接用已排序的临界线零点验证原盒的位置。整盒规范根来自独立的收缩证书。
    radius = arb(".006")
    for n in (48067, 48068):
        zero = acb.zeta_zero(n)
        assert zero.real.contains(arb(1) / 2)
        phases = geo["phases"](zero.imag)
        for sign in (1, -1):
            bands = [(sign*phases[k].arg() + arb(0, radius.upper())) * 768 / (2*arb.pi())
                     for k in (724, 804)]
            cells = []
            for interval in bands:
                lo = int(interval.lower().floor().unique_fmpz())
                hi = int(interval.upper().floor().unique_fmpz())
                cells.append(np.arange(2*lo, 2*(hi+1)+1))
            for a, b in product(range(3), repeat=2):
                x, y = (cells[0] + 512*a) % 1536, (cells[1] + 512*b) % 1536
                patch = mask[np.ix_(x, y)]
                assert np.all(patch) if a == b == 0 else not np.any(patch)
            print("实际零点与符号、闭方盒每纤维的唯一有根分支", n, sign, 1)


def orbit_averages(geo):
    periods = run_path(str(ROOT / "ch39-shell-cyclic-invariant-periods.py"))
    edges = {(i, j): unit for i, j, _, unit in geo["edges"]}
    sites = geo["sites"]
    pole = sites.index((17, 17, 17))
    rotation = [sites.index((y, z, x)) for x, y, z in sites]
    for d, lo, hi in ((724, ".99833748845958", ".99833748845959"),
                      (804, ".99874213786691", ".99874213786692")):
        chords = {(i, j) for i, j, length, _ in geo["edges"] if length == d}
        assert len(chords) == 6 and {(rotation[i], rotation[j]) for i, j in chords} == chords
        assert all(i < 6 <= j < 9 < pole for i, j in chords)
        constants = [edges[i, pole].conjugate() * edges[i, j] * edges[j, pole] for i, j in chords]
        value = sum(constants) / 6
        assert arb(lo) < value.real < arb(hi) and value.imag.contains(0)
        raw = Counter(periods["berry_numerator"](sites[pole], sites[i], sites[j], d) for i, j in chords)
        (real, imag), = [pair for pair in raw if pair[1] > 0]
        assert raw == {(real, imag): 3, (real, -imag): 3} and real > 0
        squared = Fraction(real**2, real**2 + 867*imag**2)
        assert squared == {724: Fraction(300, 301), 804: Fraction(1587, 1591)}[d]
        print("轨道平均的边类、零钟乘子平方、相位乘子", d, squared, value.str(20))


def main():
    model = run_path(str(ROOT / "ch39-arc-relative-determinant.py"))
    area = run_path(str(ROOT / "ch39-joint-gauge-chiral-index-area.py"))
    ctx.prec = 192
    mask = covering(area)
    count_strata(mask)
    actual_boxes(model, mask)
    orbit_averages(model)
    refined = exclude_overlaps(mask)
    counts = fiber_counts(refined)
    expected = {(0, 0): (32746, 32790), (0, 1): (33292, 32244),
                (1, 0): (33274, 32262), (1, 1): (33820, 31716)}
    for p, q in product(range(2), repeat=2):
        result = tuple(int(v) for v in np.bincount(counts[p::2, q::2].ravel().astype(int)))
        assert result == expected[p, q]
        print("局部排除后的分支计数", (p, q), result)
    assert counts.max() == 1


if __name__ == "__main__":
    main()
