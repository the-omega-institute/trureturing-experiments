"""开放全部六味与任意归一低内谱，联合排除百万级以下的结点弹簧。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb


def window_strips(h, eps, reference, modes, branch_data, sign=0):
    lo, hi = h-eps,h+eps
    bands = None
    for k in range(32):
        t = (lo+eps*k/16).union(lo+eps*(k+1)/16)
        cosine, sine, labels = branch_data(modes,t)
        assert not sine.contains(0)
        values = [t*(lam-cosine)/(sine*reference) for lam in labels]
        if sign:
            assert all(sign*v>0 for v in values)
        bands = values if bands is None else [a.union(b) for a,b in zip(bands,values,strict=True)]
    return bands,(lo-reference)*(lo+reference)/reference,(hi-reference)*(hi+reference)/reference,lo


def exclude(heaviest, windows, y, reference, feasible, *, gain_floor=None):
    scale = 10**15
    def floor(x):
        return int((scale*x).lower().floor().unique_fmpz())
    # 首条带来自 K≤1200000 或 a_*/K≥gain_floor，两者都保留 K≥0。
    cap = (arb(1200000)/reference, arb(0)) if gain_floor is None else (arb(0), 1/gain_floor)
    spring = ((0, floor(-reference), 0),
              (-floor(-cap[0]), -floor(reference), -floor(-cap[1])))
    options = []
    for bands, a, b, lo in windows:
        by_flavor = []
        for flavor in range(heaviest+1):
            z = arb(1) if flavor==heaviest else (y[flavor]/y[heaviest])**2
            w_lo = floor(-z*lo**2/((lo-300)*(lo+300)))
            w_hi = -floor(z)
            by_flavor.append([((floor(v),floor(a),w_lo),(-floor(-v),-floor(-b),w_hi)) for v in bands])
        options.append(by_flavor)

    visits = 0
    def visit(strips, first_flavor, has_heaviest):
        nonlocal visits
        visits += 1
        index = len(strips)-1
        if index==len(options):
            raise AssertionError("出现仍可行的完整选峰")
        if index==0:
            choices = range(heaviest)
        elif index==1:
            choices = range(first_flavor+1,heaviest+1)
        elif index+1==len(options) and not has_heaviest:
            choices = (heaviest,)
        else:
            choices = range(heaviest+1)
        for flavor in choices:
            for strip in options[index][flavor]:
                extended = (*strips,strip)
                if feasible(extended):
                    visit(extended,flavor if index==0 else first_flavor,has_heaviest or flavor==heaviest)
    visit((spring,),None,False)
    return visits


def verify():
    root = Path(__file__).resolve().parent
    physical = run_path(str(root/"ch39-four-site-physical-cap-window.py"))
    modes = run_path(str(root/"ch39-kirchhoff-circle-spectrum.py"))["circle_modes"]()
    data = run_path(str(root/"ch39-uniform-port-resonances.py"))["branch_data"]
    feasible = run_path(str(root/"ch39-integer-ring-load.py"))["feasible"]
    values = [arb(v)+arb(0,arb(w)) for v,w in zip(physical["CENTERS"][:6],physical["WIDTHS"][:6],strict=True)]
    ordered = [values[i] for i in (0,3,4,1,5,2)]
    assert all(u<v for u,v in zip(ordered[:-1],ordered[1:],strict=True))
    ref, eps = arb("11089.75"),arb(".005")
    windows = [window_strips(acb.zeta_zero(n).imag,eps,ref,modes,data,sign)
               for n,sign in ((11431,-1),(11432,1),(11429,0),(11433,0),(11430,0))]
    for heaviest in range(1,6):
        print("最重味序号",heaviest,"排除后的非空前缀访问数",exclude(heaviest,windows,ordered,ref,feasible))

    theta = run_path(str(root/"ch39-arc-relative-determinant.py"))["theta"]
    length = 2*arb.pi()+theta(244)-theta(804)
    spring = arb(1200000)
    peak = 16/(arb(2).exp()*length**2*spring**2)
    prefactor = 144/(1-peak)**2
    bound = prefactor*peak**2
    integrated = prefactor*16/spring**4*6/(2*length)**4
    assert bound < arb("2.847e-25") and integrated < arb("3.644e-25")
    print("六味绝对曲率和及其对数频率积分的统一上界",bound.str(12),integrated.str(12))


if __name__ == "__main__":
    verify()
