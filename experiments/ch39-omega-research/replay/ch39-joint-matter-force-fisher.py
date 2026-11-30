"""同一复标量物质表沿两壳钟共同运动时，比较自由能梯度与商度量确定的力。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat

fisher = run_path(str(Path(__file__).with_name("ch39-shell-gauge-quotient-fisher.py")))
ward = fisher["ward"]


def readout(t, site_gauge=False):
    total = slope = separate = arb(0)
    gram, change = arb_mat(18,18), arb_mat(18,1)
    for charge, copies in zip(ward["charges"], ward["multiplicities"]):
        h, j, _ = ward["clock_kernel_and_derivatives"](t,charge)
        if site_gauge:
            for i in range(19):
                for k in range(19):
                    j[i,k] += acb(0,charge*(i-k))*h[i,k]
        gj, norm, l, b = fisher["geometry"](h,j)
        total += copies*norm
        slope += copies*ward["trace_real"](gj)
        gram += copies*charge**2*l
        change += copies*charge*b
        separate += copies*(norm-(b.transpose()*l.solve(b))[0,0])
    metric = total-(change.transpose()*gram.solve(change))[0,0]
    assert 0 < separate < metric < total
    force = slope**2/metric
    assert force < 19*sum(ward["multiplicities"])
    return slope, metric, separate, force


if __name__ == "__main__":
    rates = ward["returns"]["expected_ratios"]
    for h in ward["heights"]:
        t = acb.zeta_zero(h).imag
        slope, metric, separate, force = readout(t)
        if h == 36:
            reference = force
        if h in (36,5457):
            alternative = readout(t,True)
            assert all(abs(v-w)<arb("1e-25") for v,w in zip((slope,metric,separate,force),alternative))
        r = arb(rates[h][1],arb(".000001"))**2 if h in rates else arb(1)
        ratio = r*force/reference
        if h == 1138:
            assert arb(".42148") < ratio < arb(".42151")
        if h == 6447:
            assert arb(".47534") < ratio < arb(".47537")
        print(h, "势斜率、共同与分别去规范的度量比、力平方倍率、修正平方比",
              slope.str(7), (metric/separate).str(7), (force/reference).str(9),
              ratio.str(9), flush=True)
