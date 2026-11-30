"""以欧氏连续弧矩阵给点对加权，认证任意能量与单调权的同一全壳判据。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

here = Path(__file__).resolve().parent
arithmetic = run_path(str(here/"ch39-all-pairs-finite-zero-window.py"))
shell = run_path(str(here/"ch39-arc-relative-determinant.py"))


def verify():
    ctx.prec = 160
    s_low, s_high = arb(7)/60, arb(19)/160
    angle = 2*(arb(1)/17).asin()
    maximum = arithmetic["edge_weight"](angle,s_high)
    uniform = maximum*3/171
    error = arithmetic["tail_bound"]()
    # 同序加权不减平均；任意逐边二倍失衡使下界至多损失二倍。
    alpha = (1-arb(4)/675).acos()
    few = arithmetic["edge_weight"](alpha,s_high)/(1152*1151//2)
    many = arithmetic["edge_weight"](arb(1)/10,s_low)/1152
    assert many > few and few/2-error > arb("1e-16")
    assert error < arb("1e-22") < uniform/2-error
    assert maximum+error < arb("1e-16")
    phases = shell["phases"](acb.zeta_zero(35).imag)
    for s in (0, 10000, 40000, 1000000):
        matrix = shell["matrix"](arb(s),phases)
        weight_sum, shortest_sum = arb(0), arb(0)
        for i,j in combinations(range(len(shell["sites"])),2):
            d = sum((x-y)**2 for x,y in zip(shell["sites"][i],shell["sites"][j]))
            weight = abs(matrix[i,j])**2
            weight_sum += weight
            if d == 12:
                shortest_sum += weight
        readout = maximum*shortest_sum/weight_sum
        finite = readout+arb(0,error)
        assert uniform < readout and arb("1e-22") < finite < arb("1e-16")
        print("欧氏能量、矩阵模平方权的素数侧及有限零点的保证区间",
              s,readout.str(14),finite.str(8,more=True))
    print("所有非增权的目标素数读数上限；二倍失衡时目标下限",
          maximum.str(15),(uniform/2).str(15))


if __name__ == "__main__":
    verify()
