"""从同一有限固有时间作用的零源项和二阶项包围弱中心平均。"""

from pathlib import Path
from runpy import run_path

from flint import arb, ctx

weak = run_path(str(Path(__file__).with_name("ch39-dirac-weak-center-stiffness.py")))
phases = weak["phases"]


def verify():
    ctx.prec = 256
    dirac = weak["dirac"]
    data = [(w, phases["spectral_bounds"](q))
            for q, w in zip(dirac["ledger"]["CHARGES"], dirac["weights"])]
    positive = [(w, bounds) for w, bounds in data if w > 0]
    negative = [(w, bounds) for w, bounds in data if w < 0]
    base = weak["target"]-phases["bound"](positive, negative)
    # 单位四体积热迹为 2d/(16π²τ²)，两点逆耦合中每个整数权为 2/(111π)。
    max_ratio = 176*arb.pi()/333
    center_cap = arb(".27847")
    assert center_cap*(center_cap+1).exp() > 1
    remainder = base-max_ratio*center_cap
    critical = max_ratio*center_cap/base
    assert remainder > arb("2.64445") and critical < arb(".14883")
    print("v≥T² 的双中心剩余下界", remainder.str(12))
    print("足以保证正剩余的 v/T² 临界上界", critical.str(12))


if __name__ == "__main__":
    verify()
