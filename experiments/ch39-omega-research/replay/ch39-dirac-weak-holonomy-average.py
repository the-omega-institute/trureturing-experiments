"""弱联络 Haar 平均的剩余缺口及两个中心元素等权取样的有限对照。"""

from pathlib import Path
from runpy import run_path

from flint import arb, ctx

weak = run_path(str(Path(__file__).with_name("ch39-dirac-weak-center-stiffness.py")))
phases = weak["phases"]
dirac = weak["dirac"]


def center_average(spectrum, stiffness):
    # y=0 只抬升弱单态，y=1 给整塔同一偏置。
    central = weak["residual"](spectrum, stiffness)
    common = [(w, [a+4*stiffness for a in row]) for w, row in spectrum]
    return (central + weak["residual"](common, arb(0))) / 2


def verify():
    ctx.prec = 256
    data = [(w, phases["spectral_bounds"](q))
            for q, w in zip(dirac["ledger"]["CHARGES"], dirac["weights"])]
    positive = [(w, spectrum) for w, spectrum in data if w > 0]
    negative = [(w, spectrum) for w, spectrum in data if w < 0]
    baseline_loss = phases["bound"](positive, negative)
    coefficient = 19*sum(w for w, _ in positive)/(333*arb.pi())
    haar_loss = coefficient*(2*arb(2).log()-arb(1)/2)
    unconditional = weak["target"] - baseline_loss - haar_loss
    indexed = weak["target"] - haar_loss
    assert unconditional > arb(".94986") and indexed > arb("1.50706")
    print("Haar 平均后全相位与二十四指定背景的剩余下界", unconditional, indexed)
    lower = [(w, hi if w > 0 else lo) for w, (lo, hi) in data]
    upper = [(w, lo if w > 0 else hi) for w, (lo, hi) in data]
    at_fifty = center_average(lower, arb(50))
    at_hundred = center_average(upper, arb(100))
    assert at_fifty > arb(".1948") and at_hundred < arb("-.1697")
    print("等权双中心在刚度50时的下界与100时的上界", at_fifty, at_hundred)


if __name__ == "__main__":
    verify()
