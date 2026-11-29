"""按原超荷传播的十九站矢量型费米塔对三线组合的一圈极化。"""

from fractions import Fraction
from math import prod
from pathlib import Path
from runpy import run_path

from flint import arb, arb_poly, ctx

ledger = run_path(str(Path(__file__).with_name("ch39-charged-weyl-spectral-order.py")))
# -111 倍三线组合在 Q,u,d,L,e 五个表示上的平方迹。
weights = (-90, 67, 44, -44, 23)


def resolvent_numerator(dets):
    return sum(w*det.derivative()*prod((d for j, d in enumerate(dets) if j != i),
                                        start=arb_poly([1]))
               for i, (w, det) in enumerate(zip(weights, dets)))


def finite_window(dets, parts=128):
    # c=0，Q_lo=M/10，Q_hi=10M。H 是有符号对数行列式之和，已证递增。
    def primitive(y):
        return sum(w*det(y).log() for w, det in zip(weights, dets))

    lower = upper = arb(0)
    prev_low = prev_high = primitive(arb(0))
    prev_weight = arb(0)
    for j in range(1, parts+1):
        x = arb(j)/(2*parts)
        h = x*(1-x)
        low, high = primitive(h/100), primitive(100*h)
        weight = x**2/2 - x**3/3
        lower += (weight-prev_weight)*max(arb(0), prev_high-low)
        upper += (weight-prev_weight)*(high-prev_low)
        prev_low, prev_high, prev_weight = low, high, weight
    return lower.union(upper)*4/(111*arb.pi())


def verify():
    ctx.prec = 384
    indices = [(Fraction(1, 10), Fraction(3, 2), 1), (Fraction(4, 5), 0, Fraction(1, 2)),
               (Fraction(1, 5), 0, Fraction(1, 2)), (Fraction(3, 10), Fraction(1, 2), 0),
               (Fraction(3, 5), 0, 0)]
    assert [-(333*weak-115*hyper-218*color)/3 for hyper, weak, color in indices] == list(weights)
    assert sum(weights) == 0
    shifts, windows = [], []
    for z in range(2346268, 2346315, 2):
        levels = ledger["charged_spectra"](z)
        assert all(a > 0 for row in levels for a in row)
        assert len(levels) == 5 and all(len(row) == 19 for row in levels)
        dets = [prod((arb_poly([a, 1]) for a in row), start=arb_poly([1])) for row in levels]
        numerator = resolvent_numerator(dets)
        assert all(numerator[k].contains(0) for k in (92, 93, 94))
        assert all(numerator[k] > 0 for k in range(92))
        change = -sum(w*sum(a.log() for a in row) for w, row in zip(weights, levels))/(333*arb.pi())
        shifts.append(change)
        windows.append(finite_window(dets))
    print("单背景全窗上确界的最小及最大", min(v.lower() for v in shifts), max(v.upper() for v in shifts))
    print("两个有限减法点的全部变化包围", min(v.lower() for v in windows), max(v.upper() for v in windows))
    assert len(shifts) == 24 and all(arb(".01530") < v < arb(".187952") for v in shifts)
    assert all(arb(".01463") < v < arb(".18457") for v in windows)


if __name__ == "__main__":
    verify()
