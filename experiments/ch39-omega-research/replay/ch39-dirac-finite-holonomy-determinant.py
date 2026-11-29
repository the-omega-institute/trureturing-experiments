"""由同一费米子质量谱加权有限弱绕回，包围剩余三线差。"""

from pathlib import Path
from runpy import run_path

from flint import arb, ctx

weak = run_path(str(Path(__file__).with_name("ch39-dirac-weak-center-stiffness.py")))
phases = weak["phases"]
dirac = weak["dirac"]


def verify():
    ctx.prec = 256
    data = [(w, phases["spectral_bounds"](q))
            for q, w in zip(dirac["ledger"]["CHARGES"], dirac["weights"])]
    positive = [(w, bounds) for w, bounds in data if w > 0]
    negative = [(w, bounds) for w, bounds in data if w < 0]
    base = weak["target"] - phases["bound"](positive, negative)
    # 每个四维 Dirac 模给出 (p²+m²)^(2d)，d 是弱二重态的全部规范重数。
    assert [(w, d) for w, d in zip(dirac["weights"], (6, 3, 3, 2, 1)) if w < 0] == [(-90, 6), (-44, 2)]
    loss = arb(11)/(333*arb.pi())
    for states, cap, floor in ((2, ".27847", "3.10390"), (120, "2.765", "3.07775"),
                               (1000000, "10.5", "2.99642")):
        b = arb(cap)
        assert b*(1+b).exp() > states-1
        remainder = base-loss*b
        assert remainder > arb(floor)
        print("等权有限状态数上界与剩余缺口下界", states, remainder.str(12))
    threshold = base/loss
    identity_cap = 1/(1+threshold*(1+threshold).exp())
    assert identity_cap < arb("6e-132")
    print("可能消去缺口所必需的恒等绕回先验概率上界", identity_cap.str(10))


if __name__ == "__main__":
    verify()
