"""重放已冻结的双热时间读数，在预先登记的十二枚零点上检验两个迹差。"""
from collections import Counter
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat, ctx

model = run_path(str(Path(__file__).with_name("ch39-two-time-weyl-readout.py")))


def verify():
    ctx.prec = 320
    factors = model["calibrated"]()
    signs = Counter()
    errors = []
    rows = []
    for n in model["FORWARD"]:
        weights = model["weights"](n)
        q0, u0, _, _, e0 = weights
        rows.append([arb(-2), u0/q0, e0/q0])
        blocks = [c*v for c, v in zip(factors, weights)]
        a, b = model["differences"](blocks)
        # 分母是相等式两侧的算术平均值，去除本次输出的共同尺度。
        q, u, d, l, e = blocks
        ra = 2*a/(q+l+u+d)
        rb = 2*b/(2*q+u+e)
        assert not ra.contains(0) and not rb.contains(0)
        signs[(1 if ra > 0 else -1, 1 if rb > 0 else -1)] += 1
        errors.append(max((abs(ra), abs(rb)), key=float))
        print(n, ra.str(8), rb.str(8))
    assert signs == {(-1, 1):1, (1, -1):6, (1, 1):5}
    assert min(errors, key=float) > arb("0.42140726")
    assert max(errors, key=float) > arb("1.99988252")
    det = arb_mat(rows[:3]).det()
    assert arb("3.29935625") < det and det < arb("3.29935626")
    print("前三枚留出、任意共同场归一的超荷方程行列式", det.str(13))
    print("两差符号、最小及最大逐点误差", sorted(signs.items()),
          min(errors, key=float).str(12), max(errors, key=float).str(12))


if __name__ == "__main__":
    verify()
