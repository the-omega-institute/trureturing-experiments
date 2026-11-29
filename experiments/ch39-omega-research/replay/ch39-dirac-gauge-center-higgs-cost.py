"""色、弱、超荷的同一中心绕回配平三线响应所需的希格斯质量。"""

from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

weak = run_path(str(Path(__file__).with_name("ch39-dirac-weak-center-stiffness.py")))


def verify():
    ctx.prec = 256
    dirac, phases = weak["dirac"], weak["phases"]
    charges = dirac["ledger"]["CHARGES"]
    triality = (1, -1, -1, 0, 0)
    doublet = (1, 0, 0, 1, 0)
    for n, k in product(range(6), range(3)):
        # 超荷、弱中心和色中心都以 π/3 为单位记录。
        labels = [(q*n+3*n*d+2*k*c) % 6 for q, d, c in zip(charges, doublet, triality)]
        assert labels[0] in (0, 2, 4) and labels[1:] == [(-labels[0]) % 6]*2+[0, 0]
    data = [(w, phases["spectral_bounds"](q)) for q, w in zip(charges, dirac["weights"])]
    baseline = weak["target"]-phases["bound"]([x for x in data if x[0] > 0],
                                              [x for x in data if x[0] < 0])
    protected = baseline - 19*23*arb(4).log()/(333*arb.pi())
    factors = (arb(1)/2, arb(4)/3, arb(3).sqrt()/2, arb(1), arb(2))
    shift = arb("2.36")
    loss = sum(abs(w)*sum(2*(c*shift.sqrt()/(2*v.sqrt())).asinh() for v in low)
               for (w, (low, _)), c in zip(data, factors))/(333*arb.pi())
    print("希格斯平行运输精确不变时的剩余下界", protected.str(12))
    print("希格斯平均平方质量上限、剩余缺口下界", shift.str(4), (protected-loss).str(12))
    assert protected > arb("2.52774") and protected-loss > 0


if __name__ == "__main__":
    verify()
