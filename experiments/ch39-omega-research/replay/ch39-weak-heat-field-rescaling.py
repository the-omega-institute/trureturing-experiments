"""两枚高度对五个独立外尔常数的正热时间检验。"""
from itertools import pairwise
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

heat = run_path(str(Path(__file__).with_name("ch39-charged-weyl-spectral-order.py")))


def product_comparison(low, high, field):
    # 比较 w_Q(high) w_field(low) 与 w_Q(low) w_field(high) 的 Kronecker 和谱。
    positive = [(x+y, 1) for x in high[0] for y in low[field]]
    negative = [(x+y, -1) for x in low[0] for y in high[field]]
    terms = sorted(positive+negative, key=lambda item: float(item[0].mid()))
    assert len(terms) == 722
    assert all(x < y for (x, _), (y, _) in pairwise(terms))
    heat["positive_quadratic_spline"](terms)


def verify():
    ctx.prec = 320
    low, high = (heat["charged_spectra"](n) for n in (2346312, 2346314))
    for field in (1, 4):
        product_comparison(low, high, field)
    ratios = []
    for field in (0, 1, 4):
        first = sum((-v).exp() for v in low[field])
        second = sum((-v).exp() for v in high[field])
        ratios.append(second/first)
    q, u, e = ratios
    assert q > u and u > e
    miss = 1-u/q
    symmetric = (q/u).sqrt()
    assert arb("0.17589216") < miss and miss < arb("0.17589217")
    assert arb("1.10155954") < symmetric and symmetric < arb("1.10155955")
    print("热时间一时 Q、u、e 的跨高度倍率", [v.str(12) for v in ratios])
    print("首点标定后的缺额下限、双点最优乘性误差下确界", miss.str(12), symmetric.str(12))


if __name__ == "__main__":
    verify()
