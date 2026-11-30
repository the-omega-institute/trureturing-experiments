"""在连续分辨尺度区间认证所有完整对角壳中最小的正素数二响应。"""
from math import comb
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

here = Path(__file__).resolve().parent
window = run_path(str(here/"ch39-all-pairs-finite-zero-window.py"))
zero = run_path(str(here/"ch39-prime-two-finite-critical-strip.py"))


def verify():
    ctx.prec = 160
    smaller = 2*((arb(8)/675).sqrt()/2).asin()
    target = 2*(arb(1)/17).asin()
    larger = 2*((arb(24)/1681).sqrt()/2).asin()
    old_low, start = arb(7)/60, arb(19)/160
    assert arb(1)/10 < smaller < old_low < target < start < larger
    # 所有非增权及二倍失衡的下界；原壳上限由单对最大值给出。
    sparse = window["edge_weight"](smaller,target)/comb(1152,2)
    dense = window["edge_weight"](arb(1)/10,old_low)/1152
    max_target = window["edge_weight"](target,larger)
    assert dense > sparse and sparse/2 > 26*max_target
    middle, far = zero["strip_tail"]()
    error = middle+far
    assert error < arb("4.8140e-23")
    min_finite_target = 3*window["edge_weight"](target,start)/(2*171)-error
    assert error < min_finite_target
    assert max_target+error < sparse/2-error
    print("最小角与右邻激活角",target.str(15),larger.str(15))
    print("允许二倍失衡时任意其他正响应的统一下界和目标上界",
          (sparse/2).str(15),max_target.str(15))
    print("有限截止的统一误差、所有可辨目标读数下界",error.str(12),min_finite_target.str(13))


if __name__ == "__main__":
    verify()
