"""六枚实际零点上的三种活跃质量平方与共同正谱函数的相容性。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb

inner = run_path(str(Path(__file__).with_name("ch39-inner-clock-mass-action.py")))
equal = inner["equal"]
q = equal["q"]


def verify():
    model, schur, _ = equal["shell"]()
    centers = {
        36: ("-.249540", "24.20581"), 38: ("-.250068", "24.21521"),
        39: ("-.249910", "24.21232"), 40: ("-.250037", "24.21464"),
        41: ("-.250118", "24.21615"), 43: ("-.249720", "24.20894"),
    }
    phases = [model["phases"](acb.zeta_zero(h).imag) for h in centers]
    modes = {h:inner["sectors"](schur,ph) for h,ph in zip(centers,phases)}
    tables = equal["spectra"](phases)
    t = {}
    for (h,center),table in zip(centers.items(),tables):
        w = equal["root_boxes"]([table],center=center,iterations=3,
                                rw_text="2e-9",rl_text="8e-8")[0][0]
        t[h] = -1-5*w
        assert 0 < t[h] < q(".26")
    a = {h:v**2 for h,v in t.items()}
    b = {h:(2+v)**2 for h,v in t.items()}
    pivot = modes[41][0]
    assert modes[41][1] < modes[41][2] < pivot
    assert b[41]/a[41] > (pivot/modes[41][1])**107

    for h in (36,43):
        assert modes[h][1] < pivot and modes[h][2] < pivot < modes[h][0]
    tol = max(((pivot/modes[h][0])**107).upper() for h in (36,43))
    q0 = (2+a[36]+a[43])*tol/abs(a[36]-a[43])
    u0 = a[36]*q0+(1+a[36])*tol
    e0 = b[36]*q0+(1+b[36])*tol
    weight = max(v.upper() for v in (q0,u0,e0))
    assert tol < q("4.6e-20") and weight < q("2e-15")
    for h in (38,39,40):
        assert modes[h][0] < modes[h][1] < modes[h][2]
        assert a[h] < 6 and b[h] < 6
    predicted_bound = 18*6**2*weight/(1-q0)
    measured = 4
    for i,j in combinations((38,39,40),2):
        measured *= abs(t[i]-t[j])
    print("两个高层主导输入对共同模式零权重的上界",weight.str(12))
    print("三行平方质量比的行列式：允许上界与实际区间",
          predicted_bound.str(12),measured.str(12))
    assert predicted_bound < q("1.3e-12") and measured > q("2e-10")


if __name__ == "__main__":
    verify()
