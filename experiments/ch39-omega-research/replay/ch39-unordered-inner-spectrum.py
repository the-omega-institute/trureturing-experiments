"""同样的三个无序内站本征值可以对应不同的两圈统一解。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat

inner = run_path(str(Path(__file__).with_name("ch39-inner-clock-mass-action.py")))
equal = inner["equal"]
q = equal["q"]


def matched_phases():
    _, schur, _ = equal["shell"]()
    offset, linear = inner["affine_clock"](schur)
    left_z = acb(0,7*arb.pi()/8).exp()

    def swapped(u):
        left_w = acb(0,arb.pi()*u).exp()
        cosines = arb_mat([[left_z.real],[left_w.real],[(left_z*left_w.conjugate()).real]])
        t = (offset+linear*cosines).entries()
        x,y,c = linear.solve(arb_mat([[t[0]],[t[2]],[t[1]]])-offset).entries()
        return x*x+y*y+c*c-2*x*y*c-1, (x,y,c)

    lo, hi = arb(22)/128, arb(23)/128
    low_value, high_value = swapped(lo)[0], swapped(hi)[0]
    assert low_value*high_value < 0
    for _ in range(100):
        mid = (lo+hi)/2
        value = swapped(mid)[0]
        assert not value.contains(0)
        if (value > 0) == (low_value > 0):
            lo = mid
        else:
            hi = mid
    u = lo.union(hi)
    residual, (x,y,c) = swapped(u)
    assert residual.contains(0) and -1 < x < 1 and -1 < y < 1
    sine = (1-x*x).sqrt()
    left = {724:left_z,804:acb(0,arb.pi()*u).exp()}
    right = {724:acb(x,sine),804:acb(y,(c-x*y)/sine)}
    assert left_z.real < 0 < x
    a,b = inner["sectors"](schur,left), inner["sectors"](schur,right)
    for i,j in enumerate((0,2,1)):
        assert (a[i]-b[j]).contains(0)
    assert not (a[1]-a[2]).contains(0)
    print("第一组的第二个角除以 π，第二组的三个余弦",u.str(17),[k.str(14) for k in (x,y,c)])
    return left, right


def verify():
    phases = matched_phases()
    roots = equal["root_boxes"](equal["spectra"](phases), center=("-.250309052","24.21974339"),
                                iterations=5, resolution=128, rw_text="1e-14", rl_text="4e-13")
    dw, dl = [b-a for a,b in zip(*roots)]
    dq = 1000*roots[0][1].exp()*dl.expm1()
    print("无序谱相同的两个低能根之差",equal["flow"]["edges"](dw),equal["flow"]["edges"](dq))
    assert q("-7.160e-10") < dw < q("-7.158e-10") and 104566 < dq < 104620


if __name__ == "__main__":
    verify()
