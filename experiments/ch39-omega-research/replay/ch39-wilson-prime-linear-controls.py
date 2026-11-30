"""实际零点移窗读数与线性主项、任意三次对数密度的可区分性。"""
from itertools import combinations
from math import factorial

from flint import acb, acb_series, arb, arb_mat


def compare(centers, interval_readings, width):
    moments = []
    for h in centers:
        # 各阶矩等于在实参数 p=1/2 处按 p 微分 Re W(H+ip)。
        z = acb_series([acb(h,arb(1)/2),acb(0,1)],prec=4)*width/12
        window = (z.sin()/z)**12
        moments.append([window[j].real*factorial(j) for j in range(4)])
    x, y = (v[0] for v in moments[:2])
    u, v = interval_readings[:2]
    first_fit = u*y/x
    guaranteed = abs(x*v-y*u)/(x+y)
    assert abs(first_fit-arb(".1807698123")) < arb("1e-9")
    assert guaranteed > arb(".03650689")
    print("线性主项的两窗固定比例、用35预测39、两窗放开实增益的最优绝对误差",
          (y/x).str(14),first_fit.str(14),guaranteed.str(14))
    values = []
    for degree in range(4):
        # q(log x) dx，外加任意仪器零点。放宽谐波与角度，使每列振幅独立。
        columns = degree+2
        design = [[arb(1), *w[:degree+1]] for w in moments]
        for selected in combinations(range(len(centers)), columns):
            assert not arb_mat([design[k] for k in selected]).det().contains(0)
        losses = []
        for selected in combinations(range(len(centers)), columns+1):
            base, last = selected[:-1], selected[-1]
            matrix = arb_mat([design[k] for k in base])
            weights = arb_mat([design[last]])*matrix.inv()
            residual = interval_readings[last]-sum(
                weights[0,k]*interval_readings[j] for k,j in enumerate(base))
            norm = 1+sum(abs(weights[0,k]) for k in range(columns))
            losses.append(abs(residual)/norm)
        loss = max(v.lower() for v in losses).union(max(v.upper() for v in losses))
        assert loss > 0
        values.append(loss)
        print("对数多项式次数、带独立零点偏置的最小绝对误差",degree,loss.str(14))
    assert all(v > arb(".12797") for v in values)
    return values


if __name__ == "__main__":
    from pathlib import Path
    from runpy import run_path

    experiment = run_path(str(Path(__file__).with_name("ch39-wilson-axis-two-zero-centers.py")))
    indices = (35,39,70,140,280,560)
    centers, readings, width = experiment["verify"](indices)
    compare(centers,readings,width)
