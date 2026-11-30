"""用有符号五荷取界，检验零频 Ward 曲率在十一处平方谱力的最小最大误差。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat

ward = run_path(str(Path(__file__).with_name("ch39-native-clock-ward-curvature.py")))


def readings():
    rates = ward["returns"]["expected_ratios"]
    rows = {}
    relative = arb(0)
    for h in ward["heights"]:
        t = acb.zeta_zero(h).imag
        ratio = arb(rates[h][1])**2 if h in rates else arb(1)
        if h in rates:
            true_ratio = arb(rates[h][1], arb(".000001"))**2
            relative = relative.max(abs(true_ratio/ratio - 1))
        rows[h] = [ratio*ward["clock_curvature"](t,q)[2] for q in ward["charges"]]
    return {h:[x/v for x,v in zip(row, rows[36])] for h,row in rows.items()}, relative.upper()


def certify(rows, anchored, indices, signs):
    if anchored:
        # 以 K_q(36) 归一以后，源参考等于一即五个系数和为一。
        x = {h:[v-row[-1] for v in row[:-1]] for h,row in rows.items()}
        y = {h:1-row[-1] for h,row in rows.items()}
    else:
        x = rows
        y = dict.fromkeys(rows, arb(1))
    system = arb_mat([x[h]+[s] for h,s in zip(indices,signs)])
    solution = system.solve(arb_mat([[y[h]] for h in indices]))
    coeff = solution.entries()[:-1]
    eps = solution.entries()[-1]
    dual = system.transpose().solve(arb_mat([[0]]*len(coeff)+[[1]])).entries()
    assert all(s*v > 0 for v,s in zip(dual,signs))
    for h,row in x.items():
        if h not in indices:
            assert abs(y[h]-sum(a*b for a,b in zip(row,coeff))) < eps
    print("固定参考" if anchored else "共同总量自由", "最优最坏误差", eps.str(9),
          "达到的有符号系数", [v.str(6) for v in (coeff+[1-sum(coeff)] if anchored else coeff)], flush=True)
    return eps


if __name__ == "__main__":
    rows, delta = readings()
    free = certify(rows, False, (36,1342,1649,2183,3539,7975), (1,-1,1,1,-1,1))
    fixed = certify(rows, True, (1342,1649,3539,5457,7975), (-1,1,-1,1,1))
    for e, lo, hi in ((free, ".03233", ".03235"), (fixed, ".03635", ".03637")):
        slack = (1+e)*delta
        enclosed = e+arb(0,slack.upper())
        assert arb(lo) < enclosed < arb(hi)
        print("计入原速度比区间后的误差", enclosed.str(10))
