"""四维平直环面上，同一有限固有时间 Dirac 行列式的绕回权与横向极化界。"""

from pathlib import Path
from runpy import run_path

from flint import arb, ctx

common = run_path(str(Path(__file__).with_name("ch39-dirac-common-proper-time.py")))
weak = common["weak"]
phases = common["phases"]


def error_bounds(length_ratio):
    rho = arb(length_ratio)**2/4
    q = (-rho).exp()
    winding = ((1+q)/(1-q))**4-1
    assert winding < 1
    per_momentum = (1/(4*rho)+(rho+2)/arb.pi()**2)*winding
    polarization = 4*19*268*per_momentum/(111*arb.pi())
    statistical = (176*arb.pi()*arb(".27847")
                   / (333*arb(length_ratio)**4*(1-winding)))
    return polarization, statistical


def verify():
    ctx.prec = 256
    dirac = weak["dirac"]
    terms = [(w, phases["spectral_bounds"](q))
             for q, w in zip(dirac["ledger"]["CHARGES"], dirac["weights"])]
    assert sum(abs(w) for w, bounds in terms) == 268
    base = weak["target"]-phases["bound"]([t for t in terms if t[0] > 0],
                                          [t for t in terms if t[0] < 0])
    assert arb(".27847")*(arb("1.27847")).exp() > 1
    for length, floor in ((5, "2.30984"), (6, "3.04056"), (8, "3.10662")):
        response, statistics = error_bounds(length)
        margin = base-response-statistics
        assert margin > arb(floor)
        print("L/√T 下限、三线读数绕回误差、制备损失、净残差下界",
              length, response.str(10), statistics.str(10), margin.str(12))


if __name__ == "__main__":
    verify()
