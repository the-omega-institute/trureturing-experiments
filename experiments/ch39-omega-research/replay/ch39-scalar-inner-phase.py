"""在整个环面上清点三内站恰为标量矩阵的相位并核验其两圈解。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat

inner = run_path(str(Path(__file__).with_name("ch39-inner-clock-mass-action.py")))
equal = inner["equal"]
q = equal["q"]


def verify():
    _, schur, _ = equal["shell"]()
    offset, linear = inner["affine_clock"](schur)
    direction = linear.solve(arb_mat([[1],[1],[1]])).entries()
    intercept = (-linear.solve(offset)).entries()

    def line(t):
        return [a+b*t for a,b in zip(intercept,direction)]

    def polynomial(t):
        x,y,c = line(t)
        return x*x+y*y+c*c-2*x*y*c-1

    assert not (direction[0]*direction[1]*direction[2]).contains(0)
    windows = (("6.18","6.20"), ("6.24","6.25"), ("6.55","6.57"))
    phases = []
    for a,b in windows:
        lo,hi = q(a),q(b)
        left = polynomial(lo)
        assert left*polynomial(hi) < 0
        for _ in range(110):
            mid = (lo+hi)/2
            value = polynomial(mid)
            assert not value.contains(0)
            if (value>0) == (left>0):
                lo = mid
            else:
                hi = mid
        t = lo.union(hi)
        x,y,c = line(t)
        assert polynomial(t).contains(0)
        if a == "6.55":
            assert x < -1
            continue
        assert -1 < x < 1 and -1 < y < 1 and -1 < c < 1
        sine = (1-x*x).sqrt()
        ph = {724:acb(x,sine), 804:acb(y,(c-x*y)/sine)}
        assert all((v-t).contains(0) for v in inner["sectors"](schur,ph))
        phases.append(ph)
        print("标量内站本征值和三个余弦",t.str(16),[v.str(12) for v in (x,y,c)])
    assert len(phases)==2
    centers = (("-.25028152","24.2192161"), ("-.25034583","24.2204315"))
    for table,center in zip(equal["spectra"](phases),centers):
        w,ell = equal["root_boxes"]([table],center=center,iterations=4,
                                    rw_text="1e-10",rl_text="4e-9")[0]
        assert abs((1-5*w)/(1+5*w)) > q("8.9") and 24 < ell < 25


if __name__ == "__main__":
    verify()
