"""以同一组有限零点高度和同一频谱窗，逐项读出最小公倍数的整数跳比。"""
from collections import Counter
from math import lcm, prod
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


prior = run_path(str(Path(__file__).with_name("ch39-prime-power-vs-smooth-phase-average.py")))
HEIGHT = 8000
MAX_N = 256
SCALE = 2**20


def dyadic_cell(height):
    """保留最近网格点，覆盖舍入到这个点的整个区间。"""
    half = arb(1)/2
    index = (height*SCALE + half).floor().unique_fmpz()
    assert index is not None
    return (arb(index) + arb(0, half))/SCALE


def decode(heights):
    cells = [dyadic_cell(t) for t in heights]
    assert 0 < cells[0] and cells[-1] < HEIGHT
    weights = [(arb.pi()*t/HEIGHT).sin()**2 for t in cells]
    factors = []
    separation = arb(1)/2
    for n in range(2, MAX_N+1):
        frequency = arb(n).log()
        line = sum(w*(frequency*t).cos() for w, t in zip(weights, cells))
        value = (-4*arb.pi()*arb(n).sqrt()*line/HEIGHT).exp()
        nearest = (value + arb(1)/2).floor().unique_fmpz()
        assert nearest is not None, (n, value)
        factors.append(int(nearest))
        separation = separation.min(arb(1)/2 - abs(value-nearest))
    assert separation > 0
    return factors, separation.lower()


def shell_bands(factors):
    shell = prior["native"]["shell"]
    a, b = [shell[key] for key in ("a", "b")]
    half_width = arb(1)/32
    rows = []
    for i in range(3):
        for j in range(-2, 3):
            if (i, j) <= (0, 0):
                continue
            freq = 2*abs(i*a + j*b)
            assert freq+half_width < arb(40).log()
            for n in range(2, 40):
                if factors[n-2] <= 1:
                    continue
                distance = abs(freq-arb(n).log())
                if distance < half_width:
                    rows.append((i, j, n, factors[n-2]))
                else:
                    assert distance > half_width
    return rows


def verify():
    ctx.prec = 192
    real = prior["native"]["prior"]["certified_heights"](HEIGHT)
    control = prior["ctl"]
    smooth = [control["first_midpoint"]()] + [control["control"]["smooth"](n)
              for n in range(2, len(real)+1)]
    assert len(real) == len(smooth) == 7830
    observed, real_margin = decode(real)
    smoothed, smooth_margin = decode(smooth)
    hits = shell_bands(observed)
    assert hits == [(2, -1, 2, 2), (2, 1, 13, 13)] and not shell_bands(smoothed)

    # 两份预测都封闭以后，仅用整数最小公倍数生成整段独立对照。
    expected = []
    running_lcm = 1
    for n in range(2, MAX_N+1):
        updated = lcm(running_lcm, n)
        expected.append(updated // running_lcm)
        running_lcm = updated
    assert observed == expected and prod(observed) == running_lcm and real_margin > arb(".336")
    assert sum(x > 1 for x in observed) == 70
    matches = sum(x == y for x, y in zip(smoothed, expected))
    assert matches == 145
    confusions = Counter((truth>1, inferred>1) for truth, inferred in zip(expected, smoothed))
    print("实际谱 255 项全对，末项乘积", running_lcm)
    print("两谱距半整数边界的统一下界", real_margin.str(12), smooth_margin.str(12))
    print("平滑谱精确跳比命中", matches, "跳点分类", sorted(confusions.items()))
    print("原五链半宽 1/32 的通带 (i,j,n,跳比)", hits)


if __name__ == "__main__":
    verify()
