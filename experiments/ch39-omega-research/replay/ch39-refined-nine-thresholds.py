"""对十二种格点选择的完整有限算子包围共同的九层阈值窗口。"""

from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb

finite = run_path(str(Path(__file__).with_name("ch39-refined-first-mass.py")))


def spectrum(scale, zero, far):
    stiffness, mass = finite["pencil"](scale, zero, far)
    roots = [m.sqrt() for m in mass]
    for i, a in enumerate(roots):
        for j, b in enumerate(roots):
            stiffness[i, j] /= a*b
    values = stiffness.eig(multiple=True)
    assert all(z.imag.contains(0) and z.real > 0 for z in values)
    return [z.real for z in sorted(values, key=lambda z: float(z.real.mid()))]


def verify():
    ninth, tenth, all_gaps = [], [], []
    for zero in (35, 36):
        sums = {}
        for scale, classes in ((37257, (632, 804)), (78597, (632, 724, 804))):
            sums[scale] = []
            for n in range(len(classes)+1):
                for far in combinations(classes, n):
                    values = spectrum(scale, zero, far)
                    low, high = values[:9], values[9:]
                    assert all(x < y for x in low for y in high)
                    assert all(x < low[-1] for x in low[:-1])
                    assert all(high[0] < y for y in high[1:])
                    ninth.append(low[-1].sqrt())
                    tenth.append(high[0].sqrt())
                    sums[scale].append(sum(x.log() for x in low)/2)
        gaps = [b-a for a in sums[37257] for b in sums[78597]]
        assert len(gaps) == 32
        print(f"第 {zero} 个零点，跨倍率阈值差的最小、最大值", min(gaps).str(14), max(gaps).str(14))
        all_gaps.extend(gaps)
    left, right = max(ninth), min(tenth)
    print("共同九层开启窗的端点", left.str(14), right.str(14))
    assert all(arb(".000022043") < x < arb(".000067758") for x in all_gaps)
    assert arb("3.28159425") < left < arb("3.28159426")
    assert arb("407.08995780") < right < arb("407.08995781")


if __name__ == "__main__":
    verify()
