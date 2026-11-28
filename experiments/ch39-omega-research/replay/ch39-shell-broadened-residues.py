"""洛伦兹线形有半宽时，以压缩谱的第一与第三本征值之差检测磁平移。"""
from itertools import pairwise
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

geo = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))


def verify(index, lower_end, upper_end, expected):
    h = geo["matrix"](0, geo["phases"](acb.zeta_zero(index).imag))
    levels = sorted((v.real for v in h.eig(multiple=True)), key=float)
    assert all(a < b for a, b in pairwise(levels))
    second_distances = []
    for i, x in enumerate(levels):
        distances = [abs(x-y) for j, y in enumerate(levels) if i != j]
        # 各端点分别取第二小值，即可包住真正的第二近能级距离，容许等距。
        lower = sorted((d.lower() for d in distances), key=float)[1]
        upper = sorted((d.upper() for d in distances), key=float)[1]
        assert sum(d.lower() < lower for d in distances) <= 1
        assert sum(d.upper() <= upper for d in distances) >= 2
        second_distances.append(lower.union(upper))

    def bound(eta):
        eta2 = eta**2
        return (9-sum(eta2/(eta2+d*d) for d in second_distances))/38

    for width, floor in zip(("0.01", "0.1", "0.5"), expected):
        gap = bound(arb(width))
        assert gap > arb(floor)
        print(index, "归一洛伦兹半宽、误差下界", width, gap.str(12))
    assert bound(arb(lower_end)) > 0 and bound(arb(upper_end)) < 0
    print(index, "此下界保持正值的临界半宽区间", lower_end, upper_end)


if __name__ == "__main__":
    ctx.prec = 384
    verify(2345698, "0.65761953", "0.65761955", ("0.18102", "0.10536", "0.01469"))
    verify(2346228, "0.74637440", "0.74637442", ("0.18140", "0.12940", "0.04025"))
