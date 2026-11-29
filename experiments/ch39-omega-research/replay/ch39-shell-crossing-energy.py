"""用实际壳交角计算二维壳动能对不同弧场迹的有限环带代价。"""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import arb

geometry = run_path(str(Path(__file__).with_name("ch39-rational-arc-intersections.py")))
bounds = {(136, 172): (Fraction(22201, 868084), "1.78373306609", "1.78373306611"),
          (372, 724): (Fraction(2265483, 6755644), "2.08785576760", "2.08785576763")}


def verify():
    counts = {pair: 0 for pair in bounds}
    sites, dot = geometry["sites"], geometry["dot"]
    for pair in geometry["rational_crossings"]().values():
        key = tuple(sorted(d for i, j, d in pair))
        n, m = [geometry["cross"](sites[i], sites[j]) for i, j, _ in pair]
        cosine_sq = Fraction(dot(n, m)**2, dot(n, n)*dot(m, m))
        exact, lo, hi = bounds[key]
        assert cosine_sq == exact
        angle = (arb(exact.numerator)/exact.denominator).sqrt().acos()
        assert 0 < angle < arb.pi()/2
        coefficient = arb(2).log()*(2/angle+2/(arb.pi()-angle))
        assert arb(lo) < coefficient < arb(hi)
        counts[key] += 1
    assert list(counts.values()) == [6, 6]
    for key, (cosine_sq, lo, hi) in bounds.items():
        print(key, "交角余弦平方", cosine_sq, "单位权二分环带的锐系数", lo, hi)


if __name__ == "__main__":
    verify()
