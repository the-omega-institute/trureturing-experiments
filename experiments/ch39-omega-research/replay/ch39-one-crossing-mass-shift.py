"""在一个热迹翻号点夹住两个响应零点的距离，并用原谱复核非单位质量步长。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

band = run_path(str(Path(__file__).with_name("ch39-bare-vacuum-curvature-band.py")))


def log_average(step, t):
    return (-(-step * t).expm1() / t).log()


def negative_vacuum_difference(terms, bare_square, step):
    # -Δ_step Δ²V，用三项二差各自在 M 和 M+step 的值相减。
    result = arb(0)
    for mass, weight in terms:
        for j, coefficient in enumerate((1, -2, 1)):
            x = mass + bare_square + j
            for y, sign in ((x, 1), (x + step, -1)):
                e = band["einstein"](y)
                v = (10000 * (-y / 100).exp() - 400 * (-y / 20).exp() - y * e) / 2
                result += sign * coefficient * weight * v
    return result


def verify():
    ctx.prec = 320
    lo, hi = arb(1) / 100, arb(1) / 20
    terms = band["spectral_terms"](2)[1]
    # 两个区间端点的严格异号及唯一性见右侧留出程序。
    turn = arb("0.0173383371720", "0.0000000000001")
    curvature_root = arb("170.30221", "0.00001")
    for step, left, right in ((arb(1) / 2, "170.05248", "170.05293"),
                              (arb(1), "169.80333", "169.80503"),
                              (arb(4), "168.32042", "168.34710")):
        middle = log_average(step, turn)
        lower_gap = (middle - log_average(step, hi)) / (hi - turn)
        upper_gap = (log_average(step, lo) - middle) / (turn - lo)
        left, right = arb(left), arb(right)
        assert 0 < lower_gap < upper_gap < step / 2
        assert left < curvature_root - upper_gap
        assert right > curvature_root - lower_gap
        lower = negative_vacuum_difference(terms, left, step)
        upper = negative_vacuum_difference(terms, right, step)
        assert lower < 0 < upper
        print("步长、偏移下界和上界、预测区间端点的真空差分符号",
              step.str(4), lower_gap.str(9), upper_gap.str(9), lower.str(6), upper.str(6))


if __name__ == "__main__":
    verify()
