"""固定两点的正热时间混合，并在两个高度解外尔重标。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

source = run_path(str(Path(__file__).with_name("ch39-charged-weyl-spectral-order.py")))
CALIBRATION = (2346312, 2346314)
FORWARD = tuple(range(2346316, 2346339, 2))


def weights(index):
    t = arb(1)/100
    return [sum((-t*x).exp()+10**6*(-10*x).exp() for x in levels)
            for levels in source["charged_spectra"](index)]


def differences(blocks):
    q, u, d, l, e = blocks
    return -q+u+d-l, -2*q+u+e


def calibrated():
    low, high = map(weights, CALIBRATION)
    q, u, d, l, e = [b/a for a, b in zip(low, high)]
    x = 2*(q-e)/(u-e)
    y = (q-l+(l-u)*x)/(d-l)
    assigned = [arb(1), x, y, x+y-1, 2-x]
    assert all(v > 0 for v in assigned)
    factors = [v*low[0]/w for v, w in zip(assigned, low)]
    assert factors[0].contains(1) and all(v > 0 for v in factors)
    for ws in (low, high):
        a, b = differences([c*w for c, w in zip(factors, ws)])
        assert a.contains(0) and b.contains(0) and a.rad() < arb("1e-33") and b.rad() < arb("1e-33")
    spread = max(factors, key=float)/min(factors, key=float)
    assert arb("57716.71") < spread and spread < arb("57716.73")
    return factors


if __name__ == "__main__":
    ctx.prec = 320
    factors = calibrated()
    print("两时间、两高度、Q 归一为一后的五个场系数", [v.str(11) for v in factors])
    print("冻结后检验的偶数编号", list(FORWARD))
